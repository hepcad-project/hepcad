// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A hybrid surface solid: the exact trimmed patches plus a triangle mesh within a measured epsilon of them.
#ifndef HEPCAD_HYBRID_HYBRIDSOLID_H
#define HEPCAD_HYBRID_HYBRIDSOLID_H

#include "hepcad/core/AccelChoice.h"
#include "hepcad/core/Diagnostics.h"
#include "hepcad/core/MeshKernels.h"
#include "hepcad/core/SurfaceKernels.h"
#include "hepcad/core/ThreadLocal.h"
#include "hepcad/core/freeform/FreeFormBoundedSurface.h"
#include "hepcad/core/freeform/TriangleCover.h"
#include "hepcad/core/MeshCrossings.h"
#ifdef HEPCAD_HAS_EMBREE
#include "hepcad/core/EmbreeBackend.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

namespace hepcad::accel
{
class EmbreeBackend;
}

namespace hepcad::hybrid
{
namespace hs = hepcad::surface;

/// Per-thread count of patches whose exact intersection ran in the hybrid ray queries.
inline thread_local long long gHybridCandidateCount = 0;
/// Per-thread count of triangle slabs tested by the hybrid ray queries, with HEPCAD_DIAGNOSTIC_COUNTERS.
inline thread_local long long gSlabTestCount = 0;
/// Per-thread count of points sampled to measure epsilon; a load from a sidecar adds none.
inline thread_local long long gHybridSampleCount = 0;

/// One triangle widened into a convex slab: its plane band and its three edge half-spaces, each pushed out by the pad,
/// within the triangle's box grown by the pad. It holds every point within the pad of the triangle, and no point
/// outside that box, where the edge planes of an acute corner would otherwise meet.
struct Slab {
  hs::Vec3 normal;
  double offset = 0.;
  std::array<hs::Vec3, 3> edgeNormal;
  std::array<double, 3> edgeOffset{};
  double pad = 0.;
  hs::Vec3 lower; ///< the triangle's box grown by the pad
  hs::Vec3 upper;
  bool degenerate = false; ///< no usable plane: only the box applies
};

/// The slab of triangle abc with half-thickness \a pad. Below |n| = 1e-10 L^2 (L the longest edge) the triangle is
/// degenerate. Otherwise the plane and edge offsets are taken over the corners themselves, and the plane band grows by
/// their spread, so that the slab holds its own triangle even when rounding tilts the normal of a sliver.
inline Slab makeSlab(const hs::Vec3& a, const hs::Vec3& b, const hs::Vec3& c, double pad)
{
  Slab slab;
  slab.pad = pad;
  const std::array<hs::Vec3, 3> corners = {a, b, c};
  double longestSq = 0.;
  for (int k = 0; k < 3; ++k) {
    longestSq = std::max(longestSq, hs::normSq(corners[(k + 1) % 3] - corners[k]));
  }
  // the box grown by the pad; a degenerate triangle keeps it, a valid one grows it with its pad below
  auto setBox = [&](double grow) {
    for (int k = 0; k < 3; ++k) {
      const double low = std::min({hs::component(a, k), hs::component(b, k), hs::component(c, k)});
      const double high = std::max({hs::component(a, k), hs::component(b, k), hs::component(c, k)});
      hs::assignComponent(slab.lower, k, low - grow);
      hs::assignComponent(slab.upper, k, high + grow);
    }
  };
  setBox(pad);
  const hs::Vec3 n = hs::cross(b - a, c - a);
  const double length = hs::norm(n);
  if (!(length > 1.e-10 * longestSq) || !(length > 1.e-300)) {
    slab.degenerate = true;
    return slab;
  }
  slab.normal = n * (1. / length);
  double lowest = hs::kBig;
  double highest = -hs::kBig;
  for (const auto& corner : corners) {
    lowest = std::min(lowest, hs::dot(slab.normal, corner));
    highest = std::max(highest, hs::dot(slab.normal, corner));
  }
  slab.offset = 0.5 * (lowest + highest);
  slab.pad = pad + 0.5 * (highest - lowest);
  for (int edge = 0; edge < 3; ++edge) {
    const hs::Vec3& start = corners[edge];
    const hs::Vec3& end = corners[(edge + 1) % 3];
    const hs::Vec3& opposite = corners[(edge + 2) % 3];
    hs::Vec3 outward = hs::normalized(hs::cross(end - start, slab.normal));
    if (hs::dot(outward, opposite - start) > 0.) {
      outward = outward * -1.;
    }
    slab.edgeNormal[edge] = outward;
    // the outermost corner along the edge normal, so that rounding never cuts a corner off
    slab.edgeOffset[edge] = std::max({hs::dot(outward, start), hs::dot(outward, end), hs::dot(outward, opposite)});
  }
  setBox(slab.pad);
  return slab;
}

/// Whether the ray meets the slab within [tmin, tmax]; \a t0 and \a t1 bound the ray's stretch inside it.
inline bool raySlab(const Slab& slab, const hs::Vec3& origin, const hs::Vec3& direction, double tmin, double tmax,
                    double& t0, double& t1)
{
  t0 = tmin;
  t1 = tmax;
  // keep the ray where value + t * rate <= limit
  auto clip = [&](double value, double rate, double limit) {
    if (rate == 0.) {
      return value <= limit;
    }
    const double t = (limit - value) / rate;
    if (rate > 0.) {
      t1 = std::min(t1, t);
    } else {
      t0 = std::max(t0, t);
    }
    return t0 <= t1;
  };
  for (int k = 0; k < 3; ++k) {
    const double o = hs::component(origin, k);
    const double d = hs::component(direction, k);
    if (!clip(o - hs::component(slab.upper, k), d, 0.) || !clip(hs::component(slab.lower, k) - o, -d, 0.)) {
      return false;
    }
  }
  if (slab.degenerate) {
    return true;
  }
  const double height = hs::dot(slab.normal, origin) - slab.offset;
  const double climb = hs::dot(slab.normal, direction);
  if (!clip(height, climb, slab.pad) || !clip(-height, -climb, slab.pad)) {
    return false;
  }
  for (int edge = 0; edge < 3; ++edge) {
    if (!clip(hs::dot(slab.edgeNormal[edge], origin) - slab.edgeOffset[edge], hs::dot(slab.edgeNormal[edge], direction),
              slab.pad)) {
      return false;
    }
  }
  return true;
}

/// Edge census of an indexed triangle mesh; unused vertices are ignored.
struct MeshClosure {
  long boundaryEdges = 0;    ///< used by one triangle
  long nonManifoldEdges = 0; ///< used by more than two
  long misorientedEdges = 0; ///< used twice in the same direction
  long degenerateTriangles = 0;
  bool closed() const { return boundaryEdges == 0 && nonManifoldEdges == 0 && misorientedEdges == 0; }
};

/// The census; \a badTriangles, when given, marks every triangle on a boundary, non-manifold or misoriented edge.
inline MeshClosure checkClosure(const std::vector<hs::Vec3>& vertices, const std::vector<std::array<int, 3>>& triangles,
                                std::vector<char>* badTriangles = nullptr)
{
  (void)vertices;
  MeshClosure report;
  // per undirected edge: uses, uses in the lower-to-higher direction, and the triangles using it
  struct Use {
    int count = 0;
    int forward = 0;
    std::vector<int> triangles;
  };
  std::map<std::pair<int, int>, Use> edges;
  for (size_t t = 0; t < triangles.size(); ++t) {
    const auto& tri = triangles[t];
    if (tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0]) {
      ++report.degenerateTriangles;
      continue;
    }
    for (int k = 0; k < 3; ++k) {
      const int from = tri[k];
      const int to = tri[(k + 1) % 3];
      auto& use = edges[{std::min(from, to), std::max(from, to)}];
      ++use.count;
      use.forward += from < to;
      use.triangles.push_back(int(t));
    }
  }
  if (badTriangles != nullptr) {
    badTriangles->assign(triangles.size(), 0);
  }
  for (const auto& [edge, use] : edges) {
    bool bad = true;
    if (use.count == 1) {
      ++report.boundaryEdges;
    } else if (use.count > 2) {
      ++report.nonManifoldEdges;
    } else if (use.forward != 1) {
      ++report.misorientedEdges;
    } else {
      bad = false;
    }
    if (bad && badTriangles != nullptr) {
      for (int t : use.triangles) {
        (*badTriangles)[t] = 1;
      }
    }
  }
  return report;
}

/// Read a facet sidecar (uint32 count, nine float32 per triangle, cm), welding bit-identical vertices; drops
/// triangles with a repeated vertex. False on an I/O or format error.
inline bool readFacets(const std::string& file, std::vector<hs::Vec3>& vertices,
                       std::vector<std::array<int, 3>>& triangles)
{
  FILE* in = std::fopen(file.c_str(), "rb");
  if (in == nullptr) {
    return false;
  }
  std::fseek(in, 0, SEEK_END);
  const long size = std::ftell(in);
  std::fseek(in, 0, SEEK_SET);
  uint32_t count = 0;
  bool ok = size >= 4 && std::fread(&count, sizeof(count), 1, in) == 1 && 4 + 36 * uint64_t(count) <= uint64_t(size);
  std::vector<float> records(ok ? 9 * size_t(count) : 0);
  ok = ok && std::fread(records.data(), sizeof(float), records.size(), in) == records.size();
  std::fclose(in);
  if (!ok) {
    return false;
  }
  struct KeyHash {
    size_t operator()(const std::array<float, 3>& key) const
    {
      uint32_t bits[3];
      std::memcpy(bits, key.data(), sizeof(bits));
      return (size_t(bits[0]) * 73856093u) ^ (size_t(bits[1]) * 19349663u) ^ (size_t(bits[2]) * 83492791u);
    }
  };
  std::unordered_map<std::array<float, 3>, int, KeyHash> index;
  vertices.clear();
  triangles.clear();
  for (uint32_t t = 0; t < count; ++t) {
    std::array<int, 3> triangle{};
    for (int corner = 0; corner < 3; ++corner) {
      const float* v = &records[9 * size_t(t) + 3 * corner];
      const std::array<float, 3> key = {v[0] + 0.f, v[1] + 0.f, v[2] + 0.f}; // + 0 folds -0 into 0
      const auto [it, inserted] = index.emplace(key, int(vertices.size()));
      if (inserted) {
        vertices.push_back({double(key[0]), double(key[1]), double(key[2])});
      }
      triangle[corner] = it->second;
    }
    if (triangle[0] != triangle[1] && triangle[1] != triangle[2] && triangle[2] != triangle[0]) {
      triangles.push_back(triangle);
    }
  }
  return true;
}

/// The trim band in units of a patch's boundary tolerance: hits may stray this far beyond a trim, as the exact
/// solid's cover boxes allow. Recorded in the sidecar, whose epsilons are measured under it. The free-form edge
/// strips, two bands wide, rely on it being at least 1.
inline constexpr double kTrimBandFactor = 2.;
/// Version of the kernels and conventions epsilon is measured under; a sidecar of another version is refused.
/// Version 3 certifies free-form faces per triangle and keeps their measured epsilon; version 4 samples the trim
/// curves between the chords of the mesh; version 5 draws the random samples per block, for every solid; version 6
/// takes the plane distance in a triangle's face region; version 7 adds the trim curves' representation tolerance
/// to epsilon; version 8 refines B-spline trims to the face's band, which shrinks that term.
inline constexpr uint32_t kHybridKernelVersion = 8;

/// The backend HEPCAD_HYBRID_ACCEL ("bvh2", "embree") names for the walks of a loaded hybrid, bvh v2 when unset.
inline Accel hybridAccelFromEnvironment() { return accelFromEnvironment("HEPCAD_HYBRID_ACCEL"); }

/// How the hybrid data is built.
struct HybridBuildOptions {
  /// The measured deviation is multiplied by this: the samples are a finite set, and the largest distance between
  /// a smooth patch and a chord triangle lies at most this factor beyond the nearest sampled one at the sampling
  /// density used (grid of 4 per edge), which the coverage check then verifies independently.
  double safetyFactor = 2.;
  double epsilonFloor = 1.e-5;  ///< cm added to every epsilon: the float rounding of facet coordinates
  double fixedEpsilon = -1.;    ///< when non-negative, every patch takes this epsilon and nothing is measured
  int triangleSubdivisions = 4; ///< barycentric grid per triangle for the samples
  int randomRays = 4000;        ///< rays through the box that sample the patches
  unsigned seed = 1;            ///< the part's random streams; each block of samples draws from its own
  /// Runs body(b) for each block b in [0, n) on any threads, in any order; empty runs them here. Cleared when built.
  std::function<void(size_t, const std::function<void(size_t)>&)> forBlocks;
  int repairRounds = 8;         ///< refinement rounds against crossing meshes before the mesh stops deciding
  /// The backend of the ray and containment walks; bvh v2 unless set, whatever the environment says.
  Accel accel = Accel::Bvh2;
  double repairGrowth = 4.;     ///< the repair stops once the mesh has grown past this many times its triangles
};

namespace testing
{
/// Broken variants for tests only, each removing one safeguard; production code never sets them.
struct Hooks {
  bool trustDeflection = false;       ///< epsilon is the given deflection; nothing is sampled, checked or flagged
  bool skipMeasurement = false;       ///< epsilon is the given deflection, but the coverage check still runs
  bool verifyCoverage = true;         ///< false skips the coverage check
  bool checkInTrimAgainstPad = false; ///< the coverage check accepts in-trim samples anywhere in the slab
  double trimBandScale = 1.;          ///< 0 leaves the trim band out of the slabs
  bool keepUncovered = true;          ///< false drops uncovered patches from the BVH
  bool bandToPatches = true;          ///< false lets the mesh decide containment inside the epsilon band too
  bool closureFallback = true;        ///< false keeps patches on open or misoriented mesh edges in the slab BVH
  bool checkCrossings = true;         ///< false neither looks for nor repairs crossing meshes
  bool repairCrossings = true;        ///< false finds crossing meshes but does not refine them
  bool relativeTraversal = true;      ///< false walks the slab BVH in absolute float coordinates without a margin
  double freeFormEpsilonScale = 1.;   ///< scales the epsilon of free-form triangles; 0 leaves the floor
  int removeCoverPatch = -1;          ///< with removeCoverCell: that cell is taken out of the patch's cover
  uint32_t removeCoverCell = 0;
  bool volumeGuard = true;            ///< false keeps a hybrid whose mesh volume fails the volume guard
  bool sparseTrimMeasurement = false; ///< true measures each trim curve at its 33 fixed points only
  bool sparseTrimCheck = false;       ///< true checks each trim curve at its 33 fixed points only
};
} // namespace testing

/// What the coverage check did with a patch.
enum class PatchStatus : char { Covered = 0,
                                Widened = 1, ///< its epsilon was raised until its samples lay in its slabs
                                Fallback = 2 ///< navigated exactly through its cover boxes
};

/// A piece of a free-form face that no triangle certifies: its cell, and its control box padded by the trim band.
struct CellBox {
  int patch = 0;
  uint32_t cell = 0;
  hs::Vec3 lower;
  hs::Vec3 upper;
};

/// The default of HybridPreference::threshold: exact candidate patches per ray above which a part without free-form
/// faces prefers the hybrid. Calibrated on one model's kernel times, lowest summed cost at 2.178, held out on another.
inline constexpr double kHybridPreferenceThreshold = 2.2;

/// Which solid solid="auto" takes for a part, and the counts it was decided on: the exact solid's candidate patches
/// and the hybrid's patches and slab leaves, summed over the same queries on the preparation's random lines.
struct HybridPreference {
  bool preferExact = false;
  bool freeForm = false;            ///< the part has a free-form face
  double threshold = kHybridPreferenceThreshold;
  long long queries = 0;
  long long exactCandidates = 0;
  long long hybridCandidates = 0;
  long long hybridLeaves = -1;      ///< slab tests; -1 without HEPCAD_DIAGNOSTIC_COUNTERS
  double exactPerQuery() const { return queries > 0 ? double(exactCandidates) / double(queries) : 0.; }
  double hybridPerQuery() const { return queries > 0 ? double(hybridCandidates) / double(queries) : 0.; }
  double leavesPerQuery() const { return queries > 0 && hybridLeaves >= 0 ? double(hybridLeaves) / double(queries) : -1.; }
};

/// The rule: the hybrid for a part with free-form faces or more than \a threshold exact candidates per ray.
inline bool prefersHybrid(bool freeForm, double exactPerQuery, double threshold)
{
  return freeForm || exactPerQuery > threshold;
}

/// One hybrid solid: the exact data, the mesh with a patch per triangle, an epsilon per patch, a BVH over the slabs.
struct HybridData {
  std::shared_ptr<const hs::SurfaceData> exact;
  std::vector<hs::Vec3> vertices;
  std::vector<std::array<int, 3>> triangles;
  std::vector<int> trianglePatch;    ///< the patch each triangle approximates
  std::vector<double> meshToPatch;   ///< per patch: largest sampled distance from its triangles to it, cm
  std::vector<double> patchToMesh;   ///< per patch: largest sampled distance from it to its triangles, cm
  std::vector<long> patchSamples;    ///< per patch: sampled points on it
  std::vector<double> patchDeflection; ///< per patch: the mesher's own deflection, cm, when it was given
  std::vector<double> patchEpsilon;  ///< per patch: the epsilon, not certified, cm
  std::vector<char> patchUncovered;  ///< per patch: navigated exactly through its cover boxes
  std::vector<PatchStatus> patchStatus; ///< per patch: what the coverage check did
  std::vector<Slab> slabs;           ///< per triangle, padded by epsilon plus the trim band
  std::vector<int> primitivePatch;   ///< per BVH primitive: triangles first, then cover boxes of uncovered patches
  accel::Bvh2Backend accel;          ///< boxes relative to frameCentre, padded by roundPad on top of their own pad
  std::shared_ptr<const hepcad::accel::EmbreeBackend> embree; ///< the same boxes on Embree, when it serves the walks
  hs::Vec3 frameCentre;              ///< the origin of the BVH's float coordinates
  double roundPad = 0.;              ///< bound of the float rounding of a ray or point in those coordinates, cm
  std::shared_ptr<const mesh::MeshData> mesh; ///< the same triangles for containment
  MeshClosure closure;
  HybridBuildOptions options;
  testing::Hooks hooks;
  double maxEpsilon = 0.;
  long uncoveredPatches = 0;
  long widenedPatches = 0;
  long fallbackPatches = 0;
  long suspectPatches = 0;       ///< patches whose given triangles lie further from them than a mesh of them can
  long crossingsFound = -1;      ///< crossing triangle pairs before repair, -1 when not looked for
  long crossingsLeft = -1;       ///< crossing triangle pairs after repair, -1 when not looked for
  int repairRoundsUsed = 0;
  bool meshContainment = false;  ///< closed, uncrossed mesh over every patch: outside the band the mesh decides
  // free-form faces: empty vectors when the solid has none
  std::vector<const hs::FreeFormBoundedSurface*> freeForm; ///< per patch: the free-form face, or null
  long freeFormPatches = 0;
  std::vector<size_t> freeFormCellBase; ///< per patch: the index of its first cell among all free-form cells
  size_t freeFormCells = 0;             ///< the cells of all free-form faces
  std::vector<double> triangleEpsilon;       ///< per triangle, with a free-form face: certified for those, cm
  std::vector<uint32_t> triangleCellOffset;  ///< per triangle and one past: its cells are triangleCells[o[t], o[t+1])
  std::vector<uint32_t> triangleCells;       ///< cell indices into the triangle's free-form face
  std::vector<CellBox> cellBoxes;            ///< pieces no triangle certifies
  size_t cellBoxStart = 0;                   ///< the first BVH primitive of cellBoxes
  long freeFormPieces = 0;                   ///< pieces certified at preparation
  long freeFormDropped = 0;                  ///< pieces dropped at preparation as beyond their face
  /// The classifier's record read from a sidecar; none in an older sidecar, which prefers the hybrid.
  std::optional<HybridPreference> preference;
  size_t triangleCount() const { return triangles.size(); }
  /// Whether the free-form faces are solved by the cells under each triangle.
  bool hasFreeFormCover() const { return !triangleCellOffset.empty(); }
};

namespace detail
{

/// Per-query dedup of patches with a separate test and mark, epoch-stamped over a thread_local array.
inline thread_local std::vector<unsigned long long> gPatchStamps;
inline thread_local unsigned long long gPatchEpoch = 0;

class PatchMarker
{
 public:
  explicit PatchMarker(size_t count) : mStamps(boundThreadLocal(gPatchStamps)), mEpoch(++gPatchEpoch)
  {
    if (mStamps.size() < count) {
      mStamps.resize(count, 0);
    }
  }
  bool visited(size_t patch) const { return mStamps[patch] == mEpoch; }
  void mark(size_t patch) { mStamps[patch] = mEpoch; }

 private:
  std::vector<unsigned long long>& mStamps;
  unsigned long long mEpoch;
};

inline hepcad::Vec3<double> toMesh(const hs::Vec3& v) { return {v.xCoord, v.yCoord, v.zCoord}; }

/// Squared distance from \a point to a triangle (Ericson, as mesh::detail::pointTriangleDistSq), with the plane
/// distance in the face region: on a needle the barycentric projection there loses its digits.
inline double pointTriangleDistanceSq(const HybridData& h, size_t triangle, const hs::Vec3& point)
{
  const auto& t = h.triangles[triangle];
  const hs::Vec3& a = h.vertices[t[0]];
  const hs::Vec3& b = h.vertices[t[1]];
  const hs::Vec3& c = h.vertices[t[2]];
  const hs::Vec3 ab = b - a, ac = c - a, ap = point - a;
  const double d1 = hs::dot(ab, ap), d2 = hs::dot(ac, ap);
  if (d1 <= 0. && d2 <= 0.) {
    return hs::dot(ap, ap);
  }
  const hs::Vec3 bp = point - b;
  const double d3 = hs::dot(ab, bp), d4 = hs::dot(ac, bp);
  if (d3 >= 0. && d4 <= d3) {
    return hs::dot(bp, bp);
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0. && d1 >= 0. && d3 <= 0.) {
    const hs::Vec3 d = point - (a + ab * (d1 / (d1 - d3)));
    return hs::dot(d, d);
  }
  const hs::Vec3 cp = point - c;
  const double d5 = hs::dot(ab, cp), d6 = hs::dot(ac, cp);
  if (d6 >= 0. && d5 <= d6) {
    return hs::dot(cp, cp);
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0. && d2 >= 0. && d6 <= 0.) {
    const hs::Vec3 d = point - (a + ac * (d2 / (d2 - d6)));
    return hs::dot(d, d);
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0. && (d4 - d3) >= 0. && (d5 - d6) >= 0.) {
    const hs::Vec3 d = point - (b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6))));
    return hs::dot(d, d);
  }
  // the face region: the distance to the plane, its normal from the two shortest edges
  const hs::Vec3 bc = c - b;
  const double lab = hs::dot(ab, ab), lac = hs::dot(ac, ac), lbc = hs::dot(bc, bc);
  const hs::Vec3 n = lab >= lac && lab >= lbc ? hs::cross(ac, bc) : lac >= lbc ? hs::cross(ab, bc) : hs::cross(ab, ac);
  const double nn = hs::dot(n, n);
  if (!(nn > 0.)) {
    // a triangle of no area: the nearest of its three edges
    double best = hs::kBig;
    for (const auto& [from, along] : {std::pair{a, ab}, std::pair{a, ac}, std::pair{b, bc}}) {
      const double length2 = hs::dot(along, along);
      const double f = length2 > 0. ? std::clamp(hs::dot(point - from, along) / length2, 0., 1.) : 0.;
      const hs::Vec3 d = point - (from + along * f);
      best = std::min(best, hs::dot(d, d));
    }
    return best;
  }
  const double s = hs::dot(ap, n);
  return s * s / nn;
}

/// A float box around [lower, upper] relative to \a centre, grown by \a pad and rounded outward.
inline bvh2::BBox floatBox(const hs::Vec3& lower, const hs::Vec3& upper, double pad, const hs::Vec3& centre)
{
  bvh2::BBox box;
  for (int k = 0; k < 3; ++k) {
    const double c = hs::component(centre, k);
    box.min[k] = std::nextafterf(float(hs::component(lower, k) - c - pad), -std::numeric_limits<float>::infinity());
    box.max[k] = std::nextafterf(float(hs::component(upper, k) - c + pad), std::numeric_limits<float>::infinity());
  }
  return box;
}

/// The float box of triangle \a t in the frame of the BVH, grown by \a pad.
inline bvh2::BBox triangleBox(const HybridData& h, size_t t, double pad)
{
  hs::Vec3 lower{hs::kBig, hs::kBig, hs::kBig};
  hs::Vec3 upper{-hs::kBig, -hs::kBig, -hs::kBig};
  for (int corner : h.triangles[t]) {
    const hs::Vec3& v = h.vertices[corner];
    lower = {std::min(lower.xCoord, v.xCoord), std::min(lower.yCoord, v.yCoord), std::min(lower.zCoord, v.zCoord)};
    upper = {std::max(upper.xCoord, v.xCoord), std::max(upper.yCoord, v.yCoord), std::max(upper.zCoord, v.zCoord)};
  }
  return floatBox(lower, upper, pad, h.frameCentre);
}

/// The trim band of a patch: how far its hits may stray beyond its trim.
inline double trimBand(const HybridData& h, size_t patch)
{
  return h.hooks.trimBandScale * kTrimBandFactor * h.exact->surfaces[patch]->boundaryTolerance();
}

/// The frame of the BVH: its centre is the exact solid's box centre, and the rounding pad bounds what a float ray
/// or point loses there. With E the largest coordinate in the frame, a point rounds by at most ulp(E)/2 per axis,
/// and a unit direction rounded to float drifts by at most 2^-24 sqrt(3) per unit over at most the diagonal 2 sqrt(3)
/// E of the box; with bvh v2's robust traversal that is below 16 E 2^-24, which is the pad.
inline void chooseFrame(HybridData& h)
{
  if (!h.hooks.relativeTraversal) {
    // the negative control: absolute float coordinates and no rounding pad at all
    h.frameCentre = {0., 0., 0.};
    h.roundPad = 0.;
    return;
  }
  const hs::SurfaceData& e = *h.exact;
  h.frameCentre = {e.origin[0], e.origin[1], e.origin[2]};
  double extent = std::max({e.half[0], e.half[1], e.half[2]});
  for (const auto& v : h.vertices) {
    for (int k = 0; k < 3; ++k) {
      extent = std::max(extent, std::abs(hs::component(v, k) - e.origin[k]));
    }
  }
  h.roundPad = 16. * extent * std::ldexp(1., -24);
}

/// The BVH over the triangles (each box padded by \a pad of its triangle) and the cover boxes of uncovered patches,
/// in the frame of chooseFrame; with \a walks, also the Embree scene of the same boxes when options.accel asks for it.
inline void buildAccel(HybridData& h, const std::vector<double>& trianglePad, bool walks = false)
{
  chooseFrame(h);
  std::vector<bvh2::BBox> boxes;
  std::vector<bvh2::Vec3f> centers;
  h.primitivePatch.clear();
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    boxes.push_back(triangleBox(h, t, trianglePad[t] + h.roundPad));
    centers.push_back(boxes.back().get_center());
    h.primitivePatch.push_back(h.trianglePatch[t]);
  }
  std::vector<hs::BoundedSurface::CoverBox> covers;
  for (size_t p = 0; p < h.patchUncovered.size(); ++p) {
    if (!h.patchUncovered[p] || !h.hooks.keepUncovered) {
      continue;
    }
    covers.clear();
    h.exact->surfaces[p]->appendCoverBoxes(covers);
    const double pad = h.exact->surfaces[p]->trimReach();
    for (const auto& cover : covers) {
      boxes.push_back(floatBox(cover.first, cover.second, pad + h.roundPad, h.frameCentre));
      centers.push_back(boxes.back().get_center());
      h.primitivePatch.push_back(int(p));
    }
  }
  // the pieces of covered free-form faces that no triangle certifies, after every other primitive
  h.cellBoxStart = boxes.size();
  for (const CellBox& box : h.cellBoxes) {
    boxes.push_back(floatBox(box.lower, box.upper, h.roundPad, h.frameCentre));
    centers.push_back(boxes.back().get_center());
    h.primitivePatch.push_back(box.patch);
  }
  h.accel = accel::Bvh2Backend(boxes, centers, {1});
  h.embree.reset();
  if (walks && h.options.accel == Accel::Embree) {
#ifdef HEPCAD_HAS_EMBREE
    // the user geometry of the same framed, padded boxes: Embree too walks in the solid's own frame
    auto embree = std::make_shared<const accel::EmbreeBackend>(boxes);
    if (!embree->empty()) {
      h.embree = std::move(embree);
    }
#else
    accel::detail::warnOnce("Embree was asked for but this build has none; hybrid solids stay on bvh2");
#endif
  }
}

/// A point in the frame of the BVH, in double.
inline hs::Vec3 inFrame(const HybridData& h, const hs::Vec3& point)
{
  return point - h.frameCentre;
}

/// Distance from a point in the frame to a box, from below.
inline double boxDistance(const bvh2::BBox& box, const hs::Vec3& framed)
{
  return std::sqrt(surface::detail::boxDistanceSq(box, framed, false));
}

/// A BVH over some primitives of h.accel, with each of its primitives' index there.
struct SubTree {
  accel::Bvh2Backend bvh;
  std::vector<uint32_t> primitive;
};

/// The preparation's index: a BVH per patch over its triangles, and one per free-form cell over its triangles and boxes.
struct SampleIndex {
  std::vector<SubTree> patches;
  std::vector<SubTree> cells;
};

/// The sample index of the BVH built last, in its frame.
inline SampleIndex buildSampleIndex(const HybridData& h)
{
  struct Boxes {
    std::vector<bvh2::BBox> boxes;
    std::vector<uint32_t> primitive;
    void add(const bvh2::BBox& box, size_t index)
    {
      boxes.push_back(box);
      primitive.push_back(uint32_t(index));
    }
  };
  const size_t patchCount = h.exact->surfaces.size();
  const bool cells = h.hasFreeFormCover();
  std::vector<Boxes> perPatch(patchCount);
  std::vector<Boxes> perCell(cells ? h.freeFormCells : 0);
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    const int patch = h.trianglePatch[t];
    if (patch < 0) {
      continue;
    }
    const bvh2::BBox box = triangleBox(h, t, h.roundPad);
    perPatch[size_t(patch)].add(box, t);
    if (cells) {
      for (uint32_t k = h.triangleCellOffset[t]; k < h.triangleCellOffset[t + 1]; ++k) {
        perCell[h.freeFormCellBase[size_t(patch)] + h.triangleCells[k]].add(box, t);
      }
    }
  }
  for (size_t k = 0; cells && k < h.cellBoxes.size(); ++k) {
    const CellBox& cell = h.cellBoxes[k];
    perCell[h.freeFormCellBase[size_t(cell.patch)] + cell.cell].add(
        floatBox(cell.lower, cell.upper, h.roundPad, h.frameCentre), h.cellBoxStart + k);
  }
  auto build = [](std::vector<Boxes>& from, std::vector<SubTree>& to) {
    to.resize(from.size());
    std::vector<bvh2::Vec3f> centers;
    for (size_t k = 0; k < from.size(); ++k) {
      if (from[k].boxes.empty()) {
        continue;
      }
      centers.clear();
      for (const auto& box : from[k].boxes) {
        centers.push_back(box.get_center());
      }
      to[k].bvh = accel::Bvh2Backend(from[k].boxes, centers, {1});
      to[k].primitive = std::move(from[k].primitive);
    }
  };
  SampleIndex index;
  build(perPatch, index.patches);
  build(perCell, index.cells);
  return index;
}

/// visitPointSafety over \a tree for a visitor of h.accel's primitives.
template <typename Visitor>
inline void visitSubTree(const SubTree& tree, Visitor& visitor)
{
  if (tree.primitive.empty()) {
    return;
  }
  struct Mapped {
    Visitor& visitor;
    const std::vector<uint32_t>& primitive;
    double lowerBoundSq(const bvh2::BBox& box) const { return visitor.lowerBoundSq(box); }
    bool prunedAtPop(double bound) const { return visitor.prunedAtPop(bound); }
    bool prunedAtPush(double bound) const { return visitor.prunedAtPush(bound); }
    bool folds(double bound) { return visitor.folds(bound); }
    void leaf(size_t local) { visitor.leaf(primitive[local]); }
  } mapped{visitor, tree.primitive};
  accel::visitPointSafety(tree.bvh, visitor.lowerBoundSq(tree.bvh.rootBox()), mapped);
}

/// Nearest triangle of patch \a patch to \a point, on the patch's BVH of \a index if given; infinity when it has none.
inline double nearestTriangleOfPatch(const HybridData& h, size_t patch, const hs::Vec3& point,
                                     const SampleIndex* index = nullptr)
{
  const hs::Vec3 framed = inFrame(h, point);
  struct Visitor {
    const HybridData& h;
    const hs::Vec3& point;
    const hs::Vec3& framed;
    size_t patch;
    double bestSq = std::numeric_limits<double>::infinity();
    double lowerBoundSq(const bvh2::BBox& box) const { return surface::detail::boxDistanceSq(box, framed, false); }
    bool prunedAtPop(double bound) const { return bound >= bestSq; }
    bool prunedAtPush(double bound) const { return bound >= bestSq; }
    bool folds(double) { return false; }
    void leaf(size_t primitive)
    {
      if (primitive < h.triangles.size() && size_t(h.trianglePatch[primitive]) == patch) {
        bestSq = std::min(bestSq, pointTriangleDistanceSq(h, primitive, point));
      }
    }
  } visitor{h, point, framed, patch};
  if (index != nullptr) {
    visitSubTree(index->patches[patch], visitor);
  } else {
    accel::visitPointSafety(h.accel, surface::detail::boxDistanceSq(h.accel.rootBox(), framed, false), visitor);
  }
  return std::sqrt(visitor.bestSq);
}

/// For a point of cell \a cell of the covered free-form face \a patch: the smallest distance from a triangle of the
/// patch that lists the cell less that triangle's epsilon, -infinity when the point lies in a cell box of the cell,
/// infinity when neither holds it; walks the cell's BVH of \a index.
inline double cellSlackOfPatch(const HybridData& h, const SampleIndex& index, size_t patch, uint32_t cell,
                               const hs::Vec3& point)
{
  const hs::Vec3 framed = inFrame(h, point);
  struct Visitor {
    const HybridData& h;
    const hs::Vec3& point;
    const hs::Vec3& framed;
    size_t patch;
    uint32_t cell;
    double best = std::numeric_limits<double>::infinity();
    double lowerBoundSq(const bvh2::BBox& box) const { return boxDistance(box, framed); }
    bool prunedAtPop(double bound) const { return bound - h.maxEpsilon >= best; }
    bool prunedAtPush(double bound) const { return bound - h.maxEpsilon >= best; }
    bool folds(double) { return false; }
    void leaf(size_t primitive)
    {
      if (size_t(h.primitivePatch[primitive]) != patch) {
        return;
      }
      if (primitive < h.triangles.size()) {
        const uint32_t* first = h.triangleCells.data() + h.triangleCellOffset[primitive];
        const uint32_t* last = h.triangleCells.data() + h.triangleCellOffset[primitive + 1];
        if (std::find(first, last, cell) != last) {
          best = std::min(best,
                          std::sqrt(pointTriangleDistanceSq(h, primitive, point)) - h.triangleEpsilon[primitive]);
        }
      } else if (primitive >= h.cellBoxStart) {
        const CellBox& box = h.cellBoxes[primitive - h.cellBoxStart];
        if (box.cell == cell && point.xCoord >= box.lower.xCoord && point.xCoord <= box.upper.xCoord &&
            point.yCoord >= box.lower.yCoord && point.yCoord <= box.upper.yCoord &&
            point.zCoord >= box.lower.zCoord && point.zCoord <= box.upper.zCoord) {
          best = -std::numeric_limits<double>::infinity();
        }
      }
    }
  } visitor{h, point, framed, patch, cell};
  visitSubTree(index.cells[h.freeFormCellBase[patch] + cell], visitor);
  return visitor.best;
}

} // namespace detail

namespace detail
{

/// Barycentric grid points of triangle \a t with \a n subdivisions per edge, and its centroid.
inline void triangleSamples(const HybridData& h, size_t t, int n, std::vector<hs::Vec3>& samples)
{
  samples.clear();
  const auto& tri = h.triangles[t];
  const hs::Vec3& a = h.vertices[tri[0]];
  const hs::Vec3& b = h.vertices[tri[1]];
  const hs::Vec3& c = h.vertices[tri[2]];
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; i + j <= n; ++j) {
      const double u = double(i) / n;
      const double v = double(j) / n;
      samples.push_back(a * (1. - u - v) + b * u + c * v);
    }
  }
  samples.push_back((a + b + c) * (1. / 3.));
}

/// Give each triangle the patch nearest to all its samples: the candidates are the nearest patches of its corners,
/// edge midpoints and centroid, and the one with the smallest largest distance wins.
inline void assignPatches(HybridData& h)
{
  const hs::SurfaceData& exact = *h.exact;
  h.trianglePatch.assign(h.triangles.size(), -1);
  std::vector<hs::Vec3> samples;
  std::vector<size_t> candidates;
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    triangleSamples(h, t, 2, samples);
    candidates.clear();
    for (const auto& sample : samples) {
      size_t nearest = exact.surfaces.size();
      hs::detail::nearestPatchDistanceSq<true>(exact, sample, &nearest);
      if (nearest < exact.surfaces.size() &&
          std::find(candidates.begin(), candidates.end(), nearest) == candidates.end()) {
        candidates.push_back(nearest);
      }
    }
    double bestWorst = std::numeric_limits<double>::infinity();
    for (const size_t candidate : candidates) {
      double worst = 0.;
      for (const auto& sample : samples) {
        worst = std::max(worst, exact.surfaces[candidate]->distanceSqToPatch(sample));
        if (worst >= bestWorst) {
          break;
        }
      }
      if (worst < bestWorst) {
        bestWorst = worst;
        h.trianglePatch[t] = int(candidate);
      }
    }
  }
}

/// The next random line through the box of \a exact: false for a direction too short to normalise.
inline bool nextSampleLine(std::mt19937_64& engine, std::uniform_real_distribution<double>& unit,
                           const hs::SurfaceData& exact, double diagonal, hs::Vec3& start, hs::Vec3& direction)
{
  direction = {unit(engine), unit(engine), unit(engine)};
  if (hs::norm(direction) < 1.e-3) {
    return false;
  }
  direction = hs::normalized(direction);
  const double tx = exact.origin[0] + exact.half[0] * unit(engine);
  const double ty = exact.origin[1] + exact.half[1] * unit(engine);
  const double tz = exact.origin[2] + exact.half[2] * unit(engine);
  start = hs::Vec3{tx, ty, tz} - direction * diagonal;
  return true;
}

/// The diagonal the random lines start beyond.
inline double sampleLineDiagonal(const hs::SurfaceData& exact)
{
  return 2. * std::sqrt(exact.half[0] * exact.half[0] + exact.half[1] * exact.half[1] + exact.half[2] * exact.half[2]) +
         1.;
}

/// Triangles, patches and random lines per block of the sampling; the blocks, not the threads, fix the samples.
inline constexpr size_t kTrianglesPerBlock = 2048;
inline constexpr int kLinesPerBlock = 64;

/// The seed of block \a block of phase \a phase of a part's random streams.
inline uint64_t blockSeed(unsigned seed, uint64_t phase, uint64_t block)
{
  auto mix = [](uint64_t z) {
    z += 0x9e3779b97f4a7c15ull;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
  };
  return mix(mix(mix(seed) ^ phase) ^ block);
}

/// Runs body(b) for the blocks b in [0, n) through options.forBlocks, or here in order.
template <class Body>
inline void forEachBlock(const HybridData& h, size_t n, Body&& body)
{
  if (h.options.forBlocks && n > 1) {
    h.options.forBlocks(n, body);
  } else {
    for (size_t b = 0; b < n; ++b) {
      body(b);
    }
  }
}

/// Per patch, the largest sampled distance and the number of samples of one block, merged in block order.
struct PatchSamples {
  std::vector<double> largest;
  std::vector<long> count;
  explicit PatchSamples(size_t patches = 0) : largest(patches, 0.), count(patches, 0) {}
  void mergeInto(std::vector<double>& toLargest, std::vector<long>* toCount) const
  {
    for (size_t p = 0; p < largest.size(); ++p) {
      toLargest[p] = std::max(toLargest[p], largest[p]);
      if (toCount != nullptr) {
        (*toCount)[p] += count[p];
      }
    }
  }
};

/// Record \a point, which lies on patch \a patch, as a sample of the patch-to-mesh deviation.
inline void samplePatchPoint(const HybridData& h, const SampleIndex& index, size_t patch, const hs::Vec3& point,
                             PatchSamples& out)
{
  ++gHybridSampleCount;
  const double distance = nearestTriangleOfPatch(h, patch, point, &index);
  if (std::isfinite(distance)) {
    out.largest[patch] = std::max(out.largest[patch], distance);
    ++out.count[patch];
  }
}

/// Per patch, its border edges as corner pairs: the mesh edges no other triangle of the patch shares.
inline std::vector<std::vector<std::array<int, 2>>> borderEdges(const HybridData& h)
{
  // (low corner, high corner, patch) per triangle edge, sorted so that the uses of an edge are adjacent
  std::vector<std::array<int, 3>> uses;
  uses.reserve(3 * h.triangles.size());
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    const auto& tri = h.triangles[t];
    for (int k = 0; k < 3; ++k) {
      uses.push_back({std::min(tri[k], tri[(k + 1) % 3]), std::max(tri[k], tri[(k + 1) % 3]), h.trianglePatch[t]});
    }
  }
  std::sort(uses.begin(), uses.end());
  std::vector<std::vector<std::array<int, 2>>> edges(h.exact->surfaces.size());
  for (size_t k = 0; k < uses.size(); ++k) {
    const auto same = [&](size_t j) { return uses[j] == uses[k]; };
    if (uses[k][2] >= 0 && !(k > 0 && same(k - 1)) && !(k + 1 < uses.size() && same(k + 1))) {
      edges[size_t(uses[k][2])].push_back({uses[k][0], uses[k][1]});
    }
  }
  return edges;
}

/// Samples of trim curve \a curve, \a fraction of its shortest chord (border edge along it) apart; false past the last.
inline bool trimSamples(const HybridData& h, size_t patch, size_t curve, const std::vector<std::array<int, 2>>& edges,
                        double fraction, std::vector<hs::Vec3>& samples)
{
  const hs::BoundedSurface& surface = *h.exact->surfaces[patch];
  if (!surface.sampleTrimCurve(curve, samples)) {
    return false;
  }
  // a polygon trim gives the two ends of a straight segment, which has no sag
  if (fraction <= 0. || samples.size() < size_t(hs::kSharedEdgeSamples)) {
    return true;
  }
  double length = 0.;
  double step = 0.;
  for (size_t k = 0; k + 1 < samples.size(); ++k) {
    const double segment = hs::norm(samples[k + 1] - samples[k]);
    length += segment;
    step = std::max(step, segment);
  }
  auto nearCurve = [&](const hs::Vec3& point) {
    for (size_t k = 0; k + 1 < samples.size(); ++k) {
      const hs::Vec3 d = samples[k + 1] - samples[k];
      const double u = std::clamp(hs::dot(point - samples[k], d) / std::max(hs::dot(d, d), 1.e-300), 0., 1.);
      if (hs::norm(point - (samples[k] + d * u)) <= 0.5 * step) {
        return true;
      }
    }
    return false;
  };
  double along = std::numeric_limits<double>::infinity();
  double any = std::numeric_limits<double>::infinity();
  for (const auto& edge : edges) {
    const double chord = hs::norm(h.vertices[edge[1]] - h.vertices[edge[0]]);
    if (chord < hs::kTolerance) {
      continue;
    }
    any = std::min(any, chord);
    if (chord < along && nearCurve(h.vertices[edge[0]]) && nearCurve(h.vertices[edge[1]])) {
      along = chord;
    }
  }
  const double chord = std::isfinite(along) ? along : any;
  // at most 2/fraction per border edge, and at least 256/fraction in all, against a stray short chord
  const double fixed = double(samples.size() - 1);
  const double cap = std::max(2. * double(edges.size()), 32. * 8.) / fraction;
  const double wanted = std::min(std::ceil(length / (fraction * chord)), cap);
  // a multiple of the fixed intervals, so that the fixed samples stay among them
  const double intervals = fixed * std::ceil(wanted / fixed);
  if (intervals > fixed) {
    surface.sampleTrimCurve(curve, samples, int(intervals) + 1);
  }
  return true;
}

/// Measure both deviations per patch by sampling: triangle grid points against their patch, and points on each patch
/// (hits of short rays along the triangle normals, trim-curve samples, hits of random lines) against its triangles.
/// The work runs in blocks of triangles, patches and lines.
inline void measureDeviations(HybridData& h, std::vector<double>* triangleWorst = nullptr)
{
  const hs::SurfaceData& exact = *h.exact;
  const size_t patchCount = exact.surfaces.size();
  const int n = std::max(1, h.options.triangleSubdivisions);
  std::fill(h.meshToPatch.begin(), h.meshToPatch.end(), 0.);
  std::fill(h.patchToMesh.begin(), h.patchToMesh.end(), 0.);
  std::fill(h.patchSamples.begin(), h.patchSamples.end(), 0);
  const SampleIndex index = buildSampleIndex(h);
  const size_t triangleBlocks = (h.triangles.size() + kTrianglesPerBlock - 1) / kTrianglesPerBlock;
  // the mesh side: every grid point of a triangle against its own patch
  if (triangleWorst != nullptr) {
    triangleWorst->assign(h.triangles.size(), 0.);
  }
  std::vector<PatchSamples> meshSide(triangleBlocks);
  forEachBlock(h, triangleBlocks, [&](size_t block) {
    PatchSamples out(patchCount);
    std::vector<hs::Vec3> samples;
    const size_t end = std::min(h.triangles.size(), (block + 1) * kTrianglesPerBlock);
    for (size_t t = block * kTrianglesPerBlock; t < end; ++t) {
      const int patch = h.trianglePatch[t];
      if (patch < 0) {
        continue;
      }
      triangleSamples(h, t, n, samples);
      // a free-form face's distanceSqToPatch is a lower bound; its projection gives an upper one
      const hs::FreeFormBoundedSurface* face = h.freeForm.empty() ? nullptr : h.freeForm[patch];
      for (const auto& sample : samples) {
        ++gHybridSampleCount;
        const double distance = std::sqrt(face != nullptr ? face->distanceSqToSupport(sample)
                                                          : exact.surfaces[patch]->distanceSqToPatch(sample));
        out.largest[patch] = std::max(out.largest[patch], distance);
        if (triangleWorst != nullptr) {
          (*triangleWorst)[t] = std::max((*triangleWorst)[t], distance);
        }
      }
    }
    meshSide[block] = std::move(out);
  });
  for (auto& out : meshSide) {
    out.mergeInto(h.meshToPatch, nullptr);
    out = PatchSamples();
  }
  // the patch side, 1: the patch points along each grid point's normal
  std::vector<PatchSamples> normals(triangleBlocks);
  forEachBlock(h, triangleBlocks, [&](size_t block) {
    PatchSamples out(patchCount);
    std::vector<hs::Vec3> samples;
    std::vector<hs::RayHit> hits;
    const size_t end = std::min(h.triangles.size(), (block + 1) * kTrianglesPerBlock);
    for (size_t t = block * kTrianglesPerBlock; t < end; ++t) {
      const int patch = h.trianglePatch[t];
      const Slab& slab = h.slabs[t];
      if (patch < 0 || slab.degenerate) {
        continue;
      }
      const double reach = 2. * h.meshToPatch[patch] + 1.e-3;
      triangleSamples(h, t, n, samples);
      for (const auto& sample : samples) {
        hits.clear();
        const hs::Vec3 start = sample - slab.normal * reach;
        exact.surfaces[patch]->appendIntersections(start, slab.normal, 0., 2. * reach, hits);
        for (const auto& hit : hits) {
          if (!hit.outsideTrim) {
            samplePatchPoint(h, index, size_t(patch), start + slab.normal * hit.distance, out);
          }
        }
      }
    }
    normals[block] = std::move(out);
  });
  for (auto& out : normals) {
    out.mergeInto(h.patchToMesh, &h.patchSamples);
    out = PatchSamples();
  }
  // 2: the trim curves, where a mesh that ignores the trim strays furthest, and where a curved trim bulges past the
  // chords of the mesh: four samples per chord; one block per patch
  const auto edges = borderEdges(h);
  const double fraction = h.hooks.sparseTrimMeasurement ? 0. : 0.25;
  PatchSamples trims(patchCount); // block p writes entry p only
  forEachBlock(h, patchCount, [&](size_t patch) {
    PatchSamples& out = trims;
    std::vector<hs::Vec3> samples;
    for (size_t curve = 0;; ++curve) {
      samples.clear();
      if (!trimSamples(h, patch, curve, edges[patch], fraction, samples)) {
        break;
      }
      for (const auto& sample : samples) {
        samplePatchPoint(h, index, patch, sample, out);
      }
    }
  });
  trims.mergeInto(h.patchToMesh, &h.patchSamples);
  // 3: random lines through the box, every hit on every patch; each block of lines draws from its own stream
  const double diagonal = sampleLineDiagonal(exact);
  const int lines = std::max(0, h.options.randomRays);
  const size_t lineBlocks = size_t((lines + kLinesPerBlock - 1) / kLinesPerBlock);
  std::vector<PatchSamples> random(lineBlocks);
  forEachBlock(h, lineBlocks, [&](size_t block) {
    PatchSamples out(patchCount);
    std::vector<hs::RayHit> hits;
    std::mt19937_64 engine(blockSeed(h.options.seed, 1, block));
    std::uniform_real_distribution<double> unit(-1., 1.);
    std::vector<int> stamp(patchCount, -1);
    const int end = std::min(lines, int(block + 1) * kLinesPerBlock);
    for (int ray = int(block) * kLinesPerBlock; ray < end; ++ray) {
      hs::Vec3 start, direction;
      if (!nextSampleLine(engine, unit, exact, diagonal, start, direction)) {
        continue;
      }
      const double origin[3] = {start.xCoord, start.yCoord, start.zCoord};
      const double rayDirection[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
      float tmax = std::numeric_limits<float>::max();
      const accel::FramedRay walk = hs::detail::framedRay(exact, origin, rayDirection);
      accel::visitRay(exact.accel, walk.start, rayDirection, 0.f, tmax, [&](size_t primitive, float&) {
        const size_t patch = size_t(exact.primitiveSurface[primitive]);
        if (stamp[patch] == ray) {
          return;
        }
        stamp[patch] = ray;
        hits.clear();
        exact.surfaces[patch]->appendIntersections(start, direction, 0., 2. * diagonal, hits);
        for (const auto& hit : hits) {
          if (!hit.outsideTrim) {
            samplePatchPoint(h, index, patch, start + direction * hit.distance, out);
          }
        }
      });
    }
    random[block] = std::move(out);
  });
  for (const auto& out : random) {
    out.mergeInto(h.patchToMesh, &h.patchSamples);
  }
}

/// Hybrid data over \a exact and the mesh, with the per-patch vectors sized and the closure checked.
inline std::shared_ptr<HybridData> newHybrid(std::shared_ptr<const hs::SurfaceData> exact,
                                             std::vector<hs::Vec3> vertices,
                                             std::vector<std::array<int, 3>> triangles, HybridBuildOptions options,
                                             const testing::Hooks& hooks)
{
  auto h = std::make_shared<HybridData>();
  h->exact = std::move(exact);
  h->vertices = std::move(vertices);
  h->triangles = std::move(triangles);
  h->options = options;
  h->hooks = hooks;
  const size_t patchCount = h->exact->surfaces.size();
  h->meshToPatch.assign(patchCount, 0.);
  h->patchToMesh.assign(patchCount, 0.);
  h->patchSamples.assign(patchCount, 0);
  h->patchEpsilon.assign(patchCount, 0.);
  h->patchUncovered.assign(patchCount, 0);
  h->closure = checkClosure(h->vertices, h->triangles);
  for (size_t p = 0; p < patchCount; ++p) {
    const auto* face = dynamic_cast<const hs::FreeFormBoundedSurface*>(h->exact->surfaces[p].get());
    if (face != nullptr) {
      if (h->freeForm.empty()) {
        h->freeForm.assign(patchCount, nullptr);
      }
      h->freeForm[p] = face;
      ++h->freeFormPatches;
    }
  }
  if (h->freeFormPatches > 0) {
    h->freeFormCellBase.assign(patchCount, 0);
    for (size_t p = 0; p < patchCount; ++p) {
      h->freeFormCellBase[p] = h->freeFormCells;
      h->freeFormCells += h->freeForm[p] != nullptr ? h->freeForm[p]->cellCount() : 0;
    }
  }
  return h;
}

/// Sample both deviations of the patch ids in place; \a triangleWorst gets each triangle's largest distance to its
/// patch.
inline void measure(HybridData& h, std::vector<double>* triangleWorst = nullptr)
{
  // unpadded slabs give the normals, and an unpadded BVH the nearest-triangle searches
  h.slabs.clear();
  for (const auto& t : h.triangles) {
    h.slabs.push_back(makeSlab(h.vertices[t[0]], h.vertices[t[1]], h.vertices[t[2]], 0.));
  }
  buildAccel(h, std::vector<double>(h.triangles.size(), 0.));
  measureDeviations(h, triangleWorst);
}

/// The point of patch \a patch nearest to \a point, by a few steps along the patch normal; the start when the patch
/// does not come nearer.
inline hs::Vec3 projectOnPatch(const hs::BoundedSurface& patch, hs::Vec3 point)
{
  for (int step = 0; step < 6; ++step) {
    const double distanceSq = patch.distanceSqToPatch(point);
    const double distance = std::sqrt(distanceSq);
    if (distance < 1.e-12) {
      break;
    }
    const hs::Vec3 normal = hs::normalized(patch.normalAt(point));
    const hs::Vec3 up = point + normal * distance;
    const hs::Vec3 down = point - normal * distance;
    const double upSq = patch.distanceSqToPatch(up);
    const double downSq = patch.distanceSqToPatch(down);
    if (std::min(upSq, downSq) >= distanceSq) {
      break;
    }
    point = upSq < downSq ? up : down;
  }
  return point;
}

/// Split the edges of the marked triangles at their midpoints, moved onto the exact patches of the triangles that
/// share the edge (alternately, for a seam), and split every triangle with a split edge so that the mesh stays
/// conforming: 4 children for 3 split edges, 3 for 2, 2 for 1. Orientation and patch ids are kept.
inline void refine(HybridData& h, const std::vector<char>& marked)
{
  std::map<std::pair<int, int>, std::vector<int>> edgeTriangles;
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    for (int k = 0; k < 3; ++k) {
      const int a = h.triangles[t][k], b = h.triangles[t][(k + 1) % 3];
      edgeTriangles[{std::min(a, b), std::max(a, b)}].push_back(int(t));
    }
  }
  std::map<std::pair<int, int>, int> midpoint;
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    if (!marked[t]) {
      continue;
    }
    for (int k = 0; k < 3; ++k) {
      const int a = h.triangles[t][k], b = h.triangles[t][(k + 1) % 3];
      const std::pair<int, int> edge{std::min(a, b), std::max(a, b)};
      if (midpoint.count(edge) != 0) {
        continue;
      }
      std::vector<int> patches;
      for (int owner : edgeTriangles[edge]) {
        if (std::find(patches.begin(), patches.end(), h.trianglePatch[owner]) == patches.end()) {
          patches.push_back(h.trianglePatch[owner]);
        }
      }
      hs::Vec3 m = (h.vertices[a] + h.vertices[b]) * 0.5;
      for (int pass = 0; pass < (patches.size() > 1 ? 4 : 1); ++pass) {
        for (int patch : patches) {
          m = projectOnPatch(*h.exact->surfaces[patch], m);
        }
      }
      midpoint[edge] = int(h.vertices.size());
      h.vertices.push_back(m);
    }
  }
  std::vector<std::array<int, 3>> triangles;
  std::vector<int> patches;
  auto add = [&](int a, int b, int c, int patch) {
    triangles.push_back({a, b, c});
    patches.push_back(patch);
  };
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    const auto& tri = h.triangles[t];
    const int patch = h.trianglePatch[t];
    int m[3];
    for (int k = 0; k < 3; ++k) {
      const int a = tri[k], b = tri[(k + 1) % 3];
      const auto found = midpoint.find({std::min(a, b), std::max(a, b)});
      m[k] = found == midpoint.end() ? -1 : found->second;
    }
    const int a = tri[0], b = tri[1], c = tri[2];
    const int split = (m[0] >= 0) + (m[1] >= 0) + (m[2] >= 0);
    if (split == 0) {
      add(a, b, c, patch);
    } else if (split == 3) {
      add(a, m[0], m[2], patch);
      add(m[0], b, m[1], patch);
      add(m[2], m[1], c, patch);
      add(m[0], m[1], m[2], patch);
    } else if (split == 1) {
      if (m[0] >= 0) {
        add(a, m[0], c, patch);
        add(m[0], b, c, patch);
      } else if (m[1] >= 0) {
        add(a, b, m[1], patch);
        add(a, m[1], c, patch);
      } else {
        add(a, b, m[2], patch);
        add(m[2], b, c, patch);
      }
    } else if (m[2] < 0) { // edges ab and bc
      add(m[0], b, m[1], patch);
      add(a, m[0], m[1], patch);
      add(a, m[1], c, patch);
    } else if (m[0] < 0) { // edges bc and ca
      add(m[2], m[1], c, patch);
      add(a, b, m[1], patch);
      add(a, m[1], m[2], patch);
    } else { // edges ca and ab
      add(a, m[0], m[2], patch);
      add(m[0], b, c, patch);
      add(m[0], c, m[2], patch);
    }
  }
  h.triangles = std::move(triangles);
  h.trianglePatch = std::move(patches);
}

/// Find triangle pairs of the mesh that cross, and refine their triangles toward their patches until none is left
/// or options.repairRounds rounds are spent. Patch ids must be set.
inline void repairCrossings(HybridData& h)
{
  if (!h.hooks.checkCrossings) {
    // the broken variant: the mesh is taken as uncrossed without looking
    h.crossingsLeft = 0;
    return;
  }
  auto crossings = [&] {
    std::vector<meshcheck::Point> points(h.vertices.size());
    for (size_t v = 0; v < h.vertices.size(); ++v) {
      points[v] = {h.vertices[v].xCoord, h.vertices[v].yCoord, h.vertices[v].zCoord};
    }
    return meshcheck::findCrossings(points, h.triangles);
  };
  auto pairs = crossings();
  h.crossingsFound = long(pairs.size());
  h.repairRoundsUsed = 0;
  const auto vertices = h.vertices;
  const auto triangles = h.triangles;
  const auto patches = h.trianglePatch;
  // faces that touch or overlap never separate: their crossings multiply under refinement, which ends the repair
  // as soon as they outnumber the first count, as does the growth cap
  const double growthLimit = h.options.repairGrowth * double(h.triangles.size()) + 1000.;
  while (!pairs.empty() && h.hooks.repairCrossings && h.repairRoundsUsed < h.options.repairRounds &&
         double(h.triangles.size()) < growthLimit && long(pairs.size()) <= h.crossingsFound) {
    std::vector<char> marked(h.triangles.size(), 0);
    for (const auto& [first, second] : pairs) {
      marked[first] = 1;
      marked[second] = 1;
    }
    refine(h, marked);
    ++h.repairRoundsUsed;
    pairs = crossings();
  }
  if (pairs.empty()) {
    h.crossingsLeft = 0;
  } else {
    // a repair that did not converge leaves the mesher's own mesh, and the mesh no longer decides containment
    h.vertices = vertices;
    h.triangles = triangles;
    h.trianglePatch = patches;
    h.crossingsLeft = h.crossingsFound;
  }
  h.closure = checkClosure(h.vertices, h.triangles);
}

/// Slabs padded by the given epsilons, their BVH and the mesh for containment; uncovered are the patches without
/// triangles, those in \a fallback and those with a triangle on an open, non-manifold or misoriented mesh edge,
/// which are navigated through their cover boxes. Samples nothing.
inline void assemble(HybridData& h, const std::vector<char>& fallback = {})
{
  const size_t patchCount = h.exact->surfaces.size();
  std::vector<long> trianglesOfPatch(patchCount, 0);
  for (const int patch : h.trianglePatch) {
    if (patch >= 0) {
      ++trianglesOfPatch[patch];
    }
  }
  std::vector<char> badTriangles;
  h.closure = checkClosure(h.vertices, h.triangles, &badTriangles);
  std::vector<char> onBadEdge(patchCount, 0);
  if (h.hooks.closureFallback) {
    for (size_t t = 0; t < h.triangles.size(); ++t) {
      if (badTriangles[t] && h.trianglePatch[t] >= 0) {
        onBadEdge[h.trianglePatch[t]] = 1;
      }
    }
  }
  h.uncoveredPatches = 0;
  h.fallbackPatches = 0;
  h.widenedPatches = 0;
  h.maxEpsilon = 0.;
  h.patchStatus.resize(patchCount, PatchStatus::Covered);
  for (size_t patch = 0; patch < patchCount; ++patch) {
    h.patchUncovered[patch] =
      trianglesOfPatch[patch] == 0 || onBadEdge[patch] || (!fallback.empty() && fallback[patch]);
    h.uncoveredPatches += h.patchUncovered[patch];
    if (h.patchUncovered[patch]) {
      h.patchStatus[patch] = PatchStatus::Fallback;
    }
    h.fallbackPatches += h.patchStatus[patch] == PatchStatus::Fallback;
    h.widenedPatches += h.patchStatus[patch] == PatchStatus::Widened;
    if (!h.patchUncovered[patch]) {
      h.maxEpsilon = std::max(h.maxEpsilon, h.patchEpsilon[patch]);
    }
  }
  // a triangle's slab holds its patch's epsilon (its own, on a certified free-form face), the trim band and a hair
  // of rounding; a free-form face the coverage check widened takes its patch's epsilon on every triangle
  if (h.hasFreeFormCover()) {
    for (size_t t = 0; t < h.triangles.size(); ++t) {
      const int patch = h.trianglePatch[t];
      if (h.freeForm[patch] == nullptr || h.patchStatus[patch] == PatchStatus::Widened) {
        h.triangleEpsilon[t] = h.patchEpsilon[patch];
      }
    }
  }
  std::vector<double> pads(h.triangles.size(), 0.);
  h.slabs.resize(h.triangles.size());
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    const int patch = h.trianglePatch[t];
    const double epsilon = patch < 0 ? 0. : h.hasFreeFormCover() ? h.triangleEpsilon[t] : h.patchEpsilon[patch];
    const double band = patch >= 0 ? trimBand(h, size_t(patch)) : 0.;
    const auto& tri = h.triangles[t];
    h.slabs[t] = makeSlab(h.vertices[tri[0]], h.vertices[tri[1]], h.vertices[tri[2]],
                          (epsilon + band) * (1. + 1.e-9) + 1.e-12);
    pads[t] = h.slabs[t].pad;
  }
  buildAccel(h, pads, true);
  std::vector<hepcad::Vec3<double>> meshVertices;
  for (const auto& v : h.vertices) {
    meshVertices.push_back(toMesh(v));
  }
  // the repair above already looked for crossings, and the mesh decides only when it found none left
  h.mesh = mesh::buildMesh(std::move(meshVertices), h.triangles, {}, mesh::MeshBuildOptions{.findCrossings = false});
  // the mesh decides containment only when it is closed, covers every patch and was checked not to cross itself
  h.meshContainment = h.closure.closed() && h.uncoveredPatches == 0 && h.crossingsLeft == 0;
}

/// How far each patch's samples lie outside what its slabs promise (0 when none does), on samples independent of
/// the measurement: points on the patch along random triangle points' normals, every hit of short rays across each
/// trim curve and the band beyond it, and every hit of random lines. An in-trim sample must lie within epsilon of the
/// patch's triangles, as the safety assumes; an outside-trim hit in the band only within the slab. \a samples
/// counts them.
inline std::vector<double> coverageExcess(const HybridData& h, unsigned seed, std::vector<long>& samples)
{
  const hs::SurfaceData& exact = *h.exact;
  const size_t patchCount = exact.surfaces.size();
  std::vector<double> excess(patchCount, 0.);
  samples.assign(patchCount, 0);
  const SampleIndex index = buildSampleIndex(h);
  std::vector<double> pad(patchCount, 0.);
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    pad[h.trianglePatch[t]] = std::max(pad[h.trianglePatch[t]], h.slabs[t].pad);
  }
  // what one block of samples found
  struct Check {
    PatchSamples& out;
    std::vector<hs::RayHit> hits;
    freeform::RayResult found;
  };
  auto record = [&](Check& c, size_t patch, const hs::Vec3& point, bool outsideTrim) {
    if (h.patchUncovered[patch]) {
      return;
    }
    ++gHybridSampleCount;
    ++c.out.count[patch];
    const bool band = outsideTrim || h.hooks.checkInTrimAgainstPad;
    const double allowed = band ? h.patchEpsilon[patch] + trimBand(h, patch) : h.patchEpsilon[patch];
    c.out.largest[patch] = std::max(c.out.largest[patch], nearestTriangleOfPatch(h, patch, point, &index) - allowed);
  };
  // a point of a covered free-form face must be held by its own cell: listed under a triangle within whose epsilon
  // it lies, or in a cell box of that cell, since only listed cells are solved at run time
  auto recordCell = [&](Check& c, size_t patch, uint32_t cell, const hs::Vec3& point, bool outsideTrim) {
    ++gHybridSampleCount;
    ++c.out.count[patch];
    const bool band = outsideTrim || h.hooks.checkInTrimAgainstPad;
    c.out.largest[patch] = std::max(c.out.largest[patch],
                                    cellSlackOfPatch(h, index, patch, cell, point) - (band ? trimBand(h, patch) : 0.));
  };
  auto shoot = [&](Check& c, size_t patch, const hs::Vec3& start, const hs::Vec3& direction, double length) {
    if (h.hasFreeFormCover() && h.freeForm[patch] != nullptr) {
      if (h.patchUncovered[patch]) {
        return;
      }
      const hs::FreeFormBoundedSurface& face = *h.freeForm[patch];
      for (size_t cell = 0; cell < face.cellCount(); ++cell) {
        c.found.hits.clear();
        c.found.grazes.clear();
        face.solveCellInto(cell, start, direction, 0., length, c.found);
        for (const freeform::CellHit& cellHit : c.found.hits) {
          hs::RayHit hit;
          if (face.classifyHit(cellHit, hit)) {
            recordCell(c, patch, uint32_t(cell), start + direction * cellHit.t, hit.outsideTrim);
          }
        }
      }
      return;
    }
    c.hits.clear();
    exact.surfaces[patch]->appendIntersections(start, direction, 0., length, c.hits);
    for (const auto& hit : c.hits) {
      record(c, patch, start + direction * hit.distance, hit.outsideTrim);
    }
  };
  // a phase of blocks, each with its own samples merged as soon as the phase ends
  auto run = [&](size_t blocks, auto&& body) {
    std::vector<PatchSamples> phase(blocks);
    forEachBlock(h, blocks, [&](size_t block) {
      phase[block] = PatchSamples(patchCount);
      Check c{phase[block], {}, {}};
      body(c, block);
    });
    for (const auto& out : phase) {
      out.mergeInto(excess, &samples);
    }
  };
  // interior: random points of each triangle, along its normal; each block of triangles draws from its own stream
  run((h.triangles.size() + kTrianglesPerBlock - 1) / kTrianglesPerBlock, [&](Check& c, size_t block) {
    std::mt19937_64 engine(blockSeed(seed, 2, block));
    std::uniform_real_distribution<double> unit(0., 1.);
    const size_t end = std::min(h.triangles.size(), (block + 1) * kTrianglesPerBlock);
    for (size_t t = block * kTrianglesPerBlock; t < end; ++t) {
      const size_t patch = size_t(h.trianglePatch[t]);
      if (h.slabs[t].degenerate) {
        continue;
      }
      const auto& tri = h.triangles[t];
      for (int k = 0; k < 3; ++k) {
        double u = unit(engine);
        double v = unit(engine);
        if (u + v > 1.) {
          u = 1. - u;
          v = 1. - v;
        }
        const hs::Vec3 q = h.vertices[tri[0]] * (1. - u - v) + h.vertices[tri[1]] * u + h.vertices[tri[2]] * v;
        const double reach = 2. * pad[patch] + 1.e-3;
        shoot(c, patch, q - h.slabs[t].normal * reach, h.slabs[t].normal, 2. * reach);
      }
    }
  });
  // trims: rays along the surface normal at and beside each of the 33 fixed trim samples, into the band beyond it;
  // and the trim curve itself five times per chord of the mesh, except on a covered free-form face, whose cells are
  // certified; one block per patch
  const auto edges = borderEdges(h);
  PatchSamples trims(patchCount); // block p writes entry p only
  forEachBlock(h, patchCount, [&](size_t patch) {
    Check c{trims, {}, {}};
    std::vector<hs::Vec3> curve;
    const double band = exact.surfaces[patch]->boundaryTolerance();
    const double reach = 2. * pad[patch] + 1.e-3;
    const bool certified = h.hasFreeFormCover() && h.freeForm[patch] != nullptr;
    for (size_t trim = 0;; ++trim) {
      if (!h.hooks.sparseTrimCheck && !certified && trimSamples(h, patch, trim, edges[patch], 0.2, curve)) {
        for (const hs::Vec3& sample : curve) {
          record(c, patch, sample, false);
        }
      }
      curve.clear();
      if (!exact.surfaces[patch]->sampleTrimCurve(trim, curve)) {
        break;
      }
      for (size_t k = 0; k + 1 < curve.size(); ++k) {
        const hs::Vec3 tangent = curve[k + 1] - curve[k];
        if (hs::norm(tangent) < hs::kTolerance) {
          continue;
        }
        for (const hs::Vec3& at : {curve[k], (curve[k] + curve[k + 1]) * 0.5}) {
          const hs::Vec3 normal = hs::normalized(exact.surfaces[patch]->normalAt(at));
          const hs::Vec3 across = hs::normalized(hs::cross(normal, tangent));
          for (const double offset : {-2., -1., -0.5, 0., 0.5, 1., 2.}) {
            shoot(c, patch, at + across * (offset * band) - normal * reach, normal, 2. * reach);
          }
        }
      }
    }
  });
  trims.mergeInto(excess, &samples);
  // random lines through the box, at least 4000, whatever the measurement used, so that the check does not share
  // its blind spots; each block of lines draws from its own stream
  const double diagonal =
    2. * std::sqrt(exact.half[0] * exact.half[0] + exact.half[1] * exact.half[1] + exact.half[2] * exact.half[2]) + 1.;
  const int lines = std::max(2 * h.options.randomRays, 4000);
  run(size_t((lines + kLinesPerBlock - 1) / kLinesPerBlock), [&](Check& c, size_t block) {
    std::mt19937_64 engine(blockSeed(seed, 3, block));
    std::uniform_real_distribution<double> symmetric(-1., 1.);
    const int end = std::min(lines, int(block + 1) * kLinesPerBlock);
    for (int ray = int(block) * kLinesPerBlock; ray < end; ++ray) {
      hs::Vec3 direction{symmetric(engine), symmetric(engine), symmetric(engine)};
      if (hs::norm(direction) < 1.e-3) {
        continue;
      }
      direction = hs::normalized(direction);
      const double tx = exact.origin[0] + exact.half[0] * symmetric(engine);
      const double ty = exact.origin[1] + exact.half[1] * symmetric(engine);
      const double tz = exact.origin[2] + exact.half[2] * symmetric(engine);
      const hs::Vec3 start = hs::Vec3{tx, ty, tz} - direction * diagonal;
      for (size_t patch = 0; patch < patchCount; ++patch) {
        shoot(c, patch, start, direction, 2. * diagonal);
      }
    }
  });
  return excess;
}

/// Check the slabs against independent samples. A patch whose samples break its promise is widened by 1.5 times the
/// excess (the excess is itself a sampled maximum), as long as that keeps its epsilon within ten times the old one
/// and 1 % of the solid's diagonal: beyond that the mesh is not a mesh of the patch but a defect, and the patch
/// falls back to its cover boxes, as do the patches in \a fallback. A covered free-form face whose samples fail
/// falls back at once. Three rounds at most; what still fails falls back.
inline void verifyAndAssemble(HybridData& h, std::vector<char> fallback)
{
  const size_t patchCount = h.exact->surfaces.size();
  fallback.resize(patchCount, 0);
  h.patchStatus.assign(patchCount, PatchStatus::Covered);
  for (size_t patch = 0; patch < patchCount; ++patch) {
    if (fallback[patch]) {
      h.patchStatus[patch] = PatchStatus::Fallback;
    }
  }
  assemble(h, fallback);
  if (!h.hooks.verifyCoverage) {
    return;
  }
  const double* half = h.exact->half;
  const double diagonal = 2. * std::sqrt(half[0] * half[0] + half[1] * half[1] + half[2] * half[2]);
  for (int round = 0; round < 3; ++round) {
    std::vector<long> samples;
    const std::vector<double> excess = coverageExcess(h, h.options.seed + 1000u + unsigned(round), samples);
    bool changed = false;
    for (size_t patch = 0; patch < patchCount; ++patch) {
      if (h.patchUncovered[patch] || excess[patch] <= 0.) {
        continue;
      }
      changed = true;
      // a covered free-form face is solved only in the cells its triangles list: a wider slab would not list more
      const bool freeFormCover = h.hasFreeFormCover() && h.freeForm[patch] != nullptr;
      const double widened = h.patchEpsilon[patch] + 1.5 * excess[patch] + h.options.epsilonFloor;
      if (!freeFormCover && round < 2 && widened <= 10. * h.patchEpsilon[patch] && widened <= 0.01 * diagonal) {
        h.patchEpsilon[patch] = widened;
        h.patchStatus[patch] = PatchStatus::Widened;
      } else {
        fallback[patch] = 1;
        h.patchStatus[patch] = PatchStatus::Fallback;
      }
    }
    if (!changed) {
      return;
    }
    assemble(h, fallback);
  }
}

/// The cells under each triangle of the free-form faces not in \a skip, each triangle with its certified epsilon
/// (scaled by the test hook) plus the floor, raised to the safety factor times its sampled distance from the face
/// (\a triangleWorst, when given), and the pieces no triangle certifies as cell boxes padded by the trim band. A face's
/// target is twice its mesher's deflection, or twice its sampled deviation without one, plus the floor. Raises the
/// epsilon of each free-form face to the largest of its triangles'.
inline void coverFreeForm(HybridData& h, const std::vector<double>* triangleWorst, const std::vector<char>& skip)
{
  h.triangleEpsilon.clear();
  h.triangleCellOffset.clear();
  h.triangleCells.clear();
  h.cellBoxes.clear();
  h.freeFormPieces = 0;
  h.freeFormDropped = 0;
  if (h.freeFormPatches == 0) {
    return;
  }
  const size_t patchCount = h.exact->surfaces.size();
  std::vector<std::vector<size_t>> trianglesOf(patchCount);
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    trianglesOf[h.trianglePatch[t]].push_back(t);
  }
  h.triangleEpsilon.assign(h.triangles.size(), 0.);
  std::vector<std::vector<uint32_t>> cellsOf(h.triangles.size());
  // the faces' covers, one block per face, merged in face order below
  std::vector<size_t> faces;
  for (size_t p = 0; p < patchCount; ++p) {
    if (h.freeForm[p] != nullptr && !trianglesOf[p].empty() && !(p < skip.size() && skip[p])) {
      faces.push_back(p);
    }
  }
  std::vector<freeform::TriangleCover> covers(faces.size());
  forEachBlock(h, faces.size(), [&](size_t k) {
    const size_t p = faces[k];
    const hs::FreeFormBoundedSurface* face = h.freeForm[p];
    std::vector<freeform::CoverTriangle> triangles;
    for (size_t t : trianglesOf[p]) {
      const auto& tri = h.triangles[t];
      auto at = [&](int corner) {
        const hs::Vec3& v = h.vertices[tri[corner]];
        return freeform::Vec{v.xCoord, v.yCoord, v.zCoord};
      };
      triangles.push_back({at(0), at(1), at(2)});
    }
    const double deviation = p < h.patchDeflection.size() ? h.patchDeflection[p]
                                                          : std::max(h.meshToPatch[p], h.patchToMesh[p]);
    freeform::CoverOptions options;
    options.target = 2. * deviation + h.options.epsilonFloor;
    options.beyondFace = [face](uint32_t cell, double s0, double s1, double t0, double t1) {
      const freeform::ParamRect& r = face->cellRect(cell);
      const double du = r.u1 - r.u0, dv = r.v1 - r.v0;
      return face->rectBeyondTrim(r.u0 + s0 * du, r.u0 + s1 * du, r.v0 + t0 * dv, r.v0 + t1 * dv);
    };
    covers[k] = face->visitCells([&](const auto& cells) { return freeform::coverCells(cells, triangles, options); });
  });
  for (size_t f = 0; f < faces.size(); ++f) {
    const size_t p = faces[f];
    const freeform::TriangleCover& cover = covers[f];
    h.freeFormPieces += cover.pieces;
    h.freeFormDropped += cover.dropped;
    double largest = 0.;
    for (size_t k = 0; k < trianglesOf[p].size(); ++k) {
      const size_t t = trianglesOf[p][k];
      double epsilon = cover.epsilon[k];
      if (triangleWorst != nullptr) {
        epsilon = std::max(epsilon, h.options.safetyFactor * (*triangleWorst)[t]);
      }
      h.triangleEpsilon[t] = h.hooks.freeFormEpsilonScale * epsilon + h.options.epsilonFloor;
      largest = std::max(largest, h.triangleEpsilon[t]);
      cellsOf[t].assign(cover.cells.begin() + cover.offset[k], cover.cells.begin() + cover.offset[k + 1]);
      if (int(p) == h.hooks.removeCoverPatch) {
        std::erase(cellsOf[t], h.hooks.removeCoverCell);
      }
    }
    h.patchEpsilon[p] = std::max(h.patchEpsilon[p], largest);
    // a box holds its piece; the band holds what the trim accepts beyond it, and the hair the rounding of a ray
    const double pad = trimBand(h, p) * (1. + 1.e-9) + 1.e-12;
    for (const auto& box : cover.fallback) {
      if (int(p) == h.hooks.removeCoverPatch && box.cell == h.hooks.removeCoverCell) {
        continue;
      }
      h.cellBoxes.push_back({int(p), box.cell,
                             {box.box.lower.x - pad, box.box.lower.y - pad, box.box.lower.z - pad},
                             {box.box.upper.x + pad, box.box.upper.y + pad, box.box.upper.z + pad}});
    }
  }
  h.triangleCellOffset.assign(1, 0);
  for (const auto& cells : cellsOf) {
    h.triangleCells.insert(h.triangleCells.end(), cells.begin(), cells.end());
    h.triangleCellOffset.push_back(uint32_t(h.triangleCells.size()));
  }
}

/// Patches without a sample on them, which the measurement cannot vouch for.
inline std::vector<char> unsampledPatches(const HybridData& h)
{
  std::vector<char> unsampled(h.patchSamples.size(), 0);
  for (size_t patch = 0; patch < unsampled.size(); ++patch) {
    unsampled[patch] = h.patchSamples[patch] == 0;
  }
  return unsampled;
}

/// Whether \a patches holds a valid patch index for every one of \a triangleCount triangles.
inline bool validPatchIds(const std::vector<int>& patches, size_t triangleCount, size_t patchCount)
{
  return patches.size() == triangleCount &&
         std::all_of(patches.begin(), patches.end(), [&](int p) { return p >= 0 && size_t(p) < patchCount; });
}

} // namespace detail

/// The volume guard of a hybrid whose mesh decides containment: the mesh's enclosed volume against the exact solid's.
struct VolumeCheck {
  bool applies = false;  ///< the mesh decides containment outside the band, so the guard applies
  double meshVolume = 0.;  ///< signed, positive for an outward mesh, cm^3
  double exactVolume = 0.; ///< cm^3
  double tolerance = 0.;   ///< sum over the patches of area times epsilon, cm^3
  bool freeForm = false;   ///< the exact volume holds the converter's terms of free-form faces
  double excess() const { return std::abs(meshVolume - exactVolume); }
  double ratio() const { return tolerance > 0. ? excess() / tolerance : (excess() > 0. ? std::numeric_limits<double>::infinity() : 0.); }
  bool passes() const { return !applies || excess() <= tolerance; }
};

/// The volume guard: a closed mesh within epsilon of the patches, and they within epsilon of it, encloses the exact
/// volume up to the area times epsilon, to first order in epsilon over the curvature radius. The bound sums over the
/// patches their area times the area-weighted epsilon of their triangles' slabs, never below the rounding floor (which
/// a sidecar's epsilons might be). A free-form face takes its triangles' area, since its exact area is a quadrature.
inline VolumeCheck checkVolume(const HybridData& h)
{
  VolumeCheck check;
  check.applies = h.meshContainment;
  if (!check.applies) {
    return check;
  }
  const size_t patchCount = h.exact->surfaces.size();
  std::vector<double> meshArea(patchCount, 0.), weighted(patchCount, 0.);
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    const auto& tri = h.triangles[t];
    const size_t patch = size_t(h.trianglePatch[t]);
    const double area =
      0.5 * hs::norm(hs::cross(h.vertices[tri[1]] - h.vertices[tri[0]], h.vertices[tri[2]] - h.vertices[tri[0]]));
    const double epsilon = h.hasFreeFormCover() ? h.triangleEpsilon[t] : h.patchEpsilon[patch];
    meshArea[patch] += area;
    weighted[patch] += area * std::max(epsilon, h.options.epsilonFloor);
  }
  for (size_t patch = 0; patch < patchCount; ++patch) {
    const bool freeForm = h.freeFormPatches > 0 && h.freeForm[patch] != nullptr;
    const double exactArea = freeForm ? -1. : h.exact->surfaces[patch]->surfaceArea();
    const double epsilon = meshArea[patch] > 0. ? weighted[patch] / meshArea[patch] : h.options.epsilonFloor;
    check.tolerance += (exactArea >= 0. ? exactArea : meshArea[patch]) * epsilon;
  }
  check.freeForm = h.freeFormPatches > 0;
  check.meshVolume = mesh::capacity(*h.mesh);
  check.exactVolume = std::abs(h.exact->closure.signedVolume); // hs::capacity, as the surfaces' build summed it
  return check;
}

/// Why a hybrid fails the volume guard, in one line.
inline std::string volumeCheckFailure(const VolumeCheck& check)
{
  char line[200];
  std::snprintf(line, sizeof(line),
                "its mesh encloses %.6g cm3 against the exact %.6g cm3, %.3g times the bound of area times epsilon",
                check.meshVolume, check.exactVolume, check.ratio());
  return check.freeForm ? std::string(line) + " (the exact volume takes the converter's terms of its free-form faces)"
                        : std::string(line);
}

/// Build the hybrid data of \a exact with the mesh (\a vertices, \a triangles): a patch per triangle recovered as
/// the nearest one, crossing meshes repaired, an epsilon per patch by measurement (not certified) and checked, the
/// slabs and their BVH, the mesh for containment.
inline std::shared_ptr<const HybridData> buildHybrid(std::shared_ptr<const hs::SurfaceData> exact,
                                                     std::vector<hs::Vec3> vertices,
                                                     std::vector<std::array<int, 3>> triangles,
                                                     HybridBuildOptions options = {},
                                                     const testing::Hooks& hooks = {})
{
  auto h = detail::newHybrid(std::move(exact), std::move(vertices), std::move(triangles), options, hooks);
  if (h->exact->surfaces.empty()) {
    h->options.forBlocks = nullptr;
    return h;
  }
  detail::assignPatches(*h);
  detail::repairCrossings(*h);
  const bool measured = options.fixedEpsilon < 0.;
  std::vector<double> triangleWorst;
  if (measured) {
    detail::measure(*h, &triangleWorst);
  }
  for (size_t patch = 0; patch < h->patchEpsilon.size(); ++patch) {
    h->patchEpsilon[patch] =
      measured ? options.safetyFactor * std::max(h->meshToPatch[patch], h->patchToMesh[patch]) + options.epsilonFloor
               : options.fixedEpsilon;
  }
  if (measured) {
    const std::vector<char> unsampled = detail::unsampledPatches(*h);
    detail::coverFreeForm(*h, &triangleWorst, unsampled);
    detail::verifyAndAssemble(*h, unsampled);
  } else {
    detail::assemble(*h);
  }
  h->options.forBlocks = nullptr;
  return h;
}

/// Build the hybrid data with the patch of each triangle given (\a patches, as the mesher made them) and the
/// mesher's deflection per patch (cm): crossing meshes are refined first, then epsilon is the larger of the
/// deflection and the sampled bound, plus the floor, and checked. A patch is suspect when one of its triangles lies
/// further from it than its longest edge plus the deflection, which no mesh of that patch can; the ids are then wrong
/// and it falls back. Null, with the reason in \a reason, when the ids do not fit or the mesh fails the volume guard
/// (checkVolume), so that the exact solid is used.
inline std::shared_ptr<const HybridData> buildHybridWithPatches(std::shared_ptr<const hs::SurfaceData> exact,
                                                                std::vector<hs::Vec3> vertices,
                                                                std::vector<std::array<int, 3>> triangles,
                                                                std::vector<int> patches,
                                                                std::vector<double> deflection,
                                                                HybridBuildOptions options = {},
                                                                const testing::Hooks& hooks = {},
                                                                std::string* reason = nullptr)
{
  auto h = detail::newHybrid(std::move(exact), std::move(vertices), std::move(triangles), options, hooks);
  const size_t patchCount = h->exact->surfaces.size();
  if (!detail::validPatchIds(patches, h->triangles.size(), patchCount) || deflection.size() != patchCount) {
    if (reason != nullptr) {
      *reason = "its patch ids or deflections do not fit the " + std::to_string(patchCount) + " surfaces";
    }
    return nullptr;
  }
  auto guarded = [&]() -> std::shared_ptr<const HybridData> {
    h->options.forBlocks = nullptr; // it may hold the caller's threads
    const VolumeCheck check = checkVolume(*h);
    if (check.passes() || !h->hooks.volumeGuard) {
      return h;
    }
    if (reason != nullptr) {
      *reason = volumeCheckFailure(check);
    }
    return nullptr;
  };
  h->trianglePatch = std::move(patches);
  h->patchDeflection = std::move(deflection);
  detail::repairCrossings(*h);
  if (hooks.trustDeflection) {
    for (size_t patch = 0; patch < patchCount; ++patch) {
      h->patchEpsilon[patch] = h->patchDeflection[patch] + options.epsilonFloor;
    }
    detail::assemble(*h);
    h->options.forBlocks = nullptr;
    return h;
  }
  if (hooks.skipMeasurement) {
    for (size_t patch = 0; patch < patchCount; ++patch) {
      h->patchEpsilon[patch] = h->patchDeflection[patch] + options.epsilonFloor;
    }
    detail::verifyAndAssemble(*h, {});
    return guarded();
  }
  std::vector<double> triangleWorst;
  detail::measure(*h, &triangleWorst);
  std::vector<char> suspect(patchCount, 0);
  for (size_t t = 0; t < h->triangles.size(); ++t) {
    const auto& tri = h->triangles[t];
    double longest = 0.;
    for (int k = 0; k < 3; ++k) {
      longest = std::max(longest, hs::norm(h->vertices[tri[k]] - h->vertices[tri[(k + 1) % 3]]));
    }
    const int patch = h->trianglePatch[t];
    suspect[patch] |= triangleWorst[t] > longest + h->patchDeflection[patch] + 1.e-6;
  }
  std::vector<char> fallback = detail::unsampledPatches(*h);
  for (size_t patch = 0; patch < patchCount; ++patch) {
    h->suspectPatches += suspect[patch];
    fallback[patch] |= suspect[patch];
    const double sampled = options.safetyFactor * std::max(h->meshToPatch[patch], h->patchToMesh[patch]);
    // a B-spline trim accepts hits up to its representation tolerance beyond the curve, where no sample reaches
    h->patchEpsilon[patch] = std::max(h->patchDeflection[patch], sampled) + options.epsilonFloor +
                             h->exact->surfaces[patch]->trimRepresentationLength();
  }
  detail::coverFreeForm(*h, &triangleWorst, fallback);
  detail::verifyAndAssemble(*h, fallback);
  return guarded();
}

/// The cover of the free-form faces as a sidecar holds it.
struct FreeFormCoverData {
  std::vector<double> triangleEpsilon;
  std::vector<uint32_t> offset;
  std::vector<uint32_t> cells;
  std::vector<CellBox> boxes;
};

/// The hybrid data from its parts, as a sidecar holds them: patch ids, epsilons, the coverage check's status and
/// the crossings left after repair given, nothing sampled. Null when they do not fit the exact data.
inline std::shared_ptr<const HybridData> assembleHybrid(std::shared_ptr<const hs::SurfaceData> exact,
                                                        std::vector<hs::Vec3> vertices,
                                                        std::vector<std::array<int, 3>> triangles,
                                                        std::vector<int> patches, std::vector<double> epsilon,
                                                        HybridBuildOptions options = {},
                                                        std::vector<PatchStatus> status = {},
                                                        long crossingsLeft = 0, FreeFormCoverData cover = {})
{
  auto h = detail::newHybrid(std::move(exact), std::move(vertices), std::move(triangles), options, {});
  const size_t patchCount = h->exact->surfaces.size();
  if (!detail::validPatchIds(patches, h->triangles.size(), patchCount) || epsilon.size() != patchCount) {
    return nullptr;
  }
  h->trianglePatch = std::move(patches);
  h->patchEpsilon = std::move(epsilon);
  h->crossingsLeft = crossingsLeft;
  std::vector<char> fallback(patchCount, 0);
  if (status.size() == patchCount) {
    for (size_t patch = 0; patch < patchCount; ++patch) {
      fallback[patch] = status[patch] == PatchStatus::Fallback;
    }
    h->patchStatus = std::move(status);
  }
  if (!cover.offset.empty()) {
    // the cover must fit: a triangle each, offsets rising to the cell count, cells and boxes of free-form faces
    const size_t triangleCount = h->triangles.size();
    bool fits = h->freeFormPatches > 0 && cover.triangleEpsilon.size() == triangleCount &&
                cover.offset.size() == triangleCount + 1 && cover.offset.front() == 0 &&
                cover.offset.back() == cover.cells.size();
    for (size_t t = 0; fits && t < triangleCount; ++t) {
      const auto* face = h->freeForm[h->trianglePatch[t]];
      fits = cover.offset[t] <= cover.offset[t + 1] && std::isfinite(cover.triangleEpsilon[t]) &&
             cover.triangleEpsilon[t] >= 0. && (face != nullptr || cover.offset[t] == cover.offset[t + 1]);
      for (uint32_t k = cover.offset[t]; fits && k < cover.offset[t + 1]; ++k) {
        fits = cover.cells[k] < face->cellCount();
      }
    }
    for (const CellBox& box : cover.boxes) {
      fits = fits && box.patch >= 0 && size_t(box.patch) < patchCount && h->freeForm[box.patch] != nullptr &&
             box.cell < h->freeForm[box.patch]->cellCount() && hs::finite(box.lower) && hs::finite(box.upper);
    }
    if (!fits) {
      return nullptr;
    }
    h->triangleEpsilon = std::move(cover.triangleEpsilon);
    h->triangleCellOffset = std::move(cover.offset);
    h->triangleCells = std::move(cover.cells);
    h->cellBoxes = std::move(cover.boxes);
  }
  detail::assemble(*h, fallback);
  return h;
}

namespace detail
{

/// Visit once each the patches whose slab (or cover box, when uncovered) the ray meets in [tmin, bound()], in BVH
/// order; \a bound is read per slab test. The visitor gets the patch and a function that lowers the walk's reach to
/// a ray parameter. The walk is in float in the BVH's frame, from the ray advanced in double to just before the root
/// box, so that neither the distance of the origin nor its offset from the world origin costs precision; the slabs
/// and the visitor see the original double ray.
template <typename Bound, typename Visitor>
void visitSlabCandidates(const HybridData& h, const hs::Vec3& rayOrigin, const hs::Vec3& rayDirection, double tmin,
                         Bound&& bound, Visitor&& visitor)
{
  if (h.accel.empty()) {
    return;
  }
  const hs::Vec3 framed = inFrame(h, rayOrigin);
  double advance = 0.;
  if (h.hooks.relativeTraversal) {
    // the ray's stretch inside the root box, in double
    const auto root = h.accel.rootBox();
    double enter = -hs::kBig;
    double leave = hs::kBig;
    for (int k = 0; k < 3; ++k) {
      const double o = hs::component(framed, k);
      const double d = hs::component(rayDirection, k);
      const double lower = root.min[k];
      const double upper = root.max[k];
      if (d == 0.) {
        if (o < lower || o > upper) {
          return;
        }
        continue;
      }
      const double ta = (lower - o) / d;
      const double tb = (upper - o) / d;
      enter = std::max(enter, std::min(ta, tb));
      leave = std::min(leave, std::max(ta, tb));
    }
    if (enter > leave || leave < tmin || enter > bound()) {
      return;
    }
    // also the double rounding of the framed origin, as accel::frameRay
    const double rounding =
      4. * std::ldexp(std::abs(framed.xCoord) + std::abs(framed.yCoord) + std::abs(framed.zCoord), -53);
    advance = std::max(0., enter - h.roundPad - rounding);
  }
  const double start[3] = {framed.xCoord + rayDirection.xCoord * advance, framed.yCoord + rayDirection.yCoord * advance,
                           framed.zCoord + rayDirection.zCoord * advance};
  const double direction[3] = {rayDirection.xCoord, rayDirection.yCoord, rayDirection.zCoord};
  const size_t triangleCount = h.triangles.size();
  PatchMarker marker(h.exact->surfaces.size());
  const double reach = bound();
  float tmax = reach >= hs::kBig ? std::numeric_limits<float>::max()
                                 : hs::detail::truncateRoundUp(std::max(0., reach - advance));
  auto leaf = [&](size_t primitive, float& rayTmax) {
    const size_t patch = size_t(h.primitivePatch[primitive]);
    if (marker.visited(patch)) {
      return;
    }
    if (primitive < triangleCount) {
      HEPCAD_COUNT(gSlabTestCount);
      double t0 = 0.;
      double t1 = 0.;
      if (!raySlab(h.slabs[primitive], rayOrigin, rayDirection, tmin, bound(), t0, t1)) {
        return;
      }
    }
    marker.mark(patch);
    // lower the walk's reach to the ray parameter t of the original ray
    auto lower = [&](double t) {
      rayTmax = std::min(rayTmax, hs::detail::truncateRoundUp(std::max(0., t - advance)));
    };
    visitor(patch, lower);
  };
#ifdef HEPCAD_HAS_EMBREE
  if (h.embree) {
    accel::visitRay(*h.embree, start, direction, 0.f, tmax, leaf);
    return;
  }
#endif
  accel::visitRay(h.accel, start, direction, 0.f, tmax, leaf);
}

/// The exact solid's nearestCrossing with the slab BVH in place of the cover boxes: the same hits, fewer patches.
/// The patches are intersected from the exact solid's advanced origin, the slabs from the caller's.
template <bool wantEntering>
double nearestCrossing(const HybridData& h, const hs::Vec3& rayOrigin, const hs::Vec3& rayDirection, double stepmax,
                       hs::Vec3* normal = nullptr)
{
  static thread_local std::vector<hs::RayHit> collectedHitsStore;
  auto& collectedHits = boundThreadLocal(collectedHitsStore);
  std::vector<hs::detail::GrazeMark> grazes;
  constexpr auto wanted = wantEntering ? hs::detail::CrossingSense::Entering : hs::detail::CrossingSense::Exiting;
  long long candidates = 0;
  const hs::detail::AdvancedOrigin start = hs::detail::advancedOrigin(*h.exact, rayOrigin, rayDirection);
  const double reach = stepmax - start.advance;
  for (int attempt = 0; attempt < 2; ++attempt) {
    const bool pruning = hs::gRayTMaxPruning && attempt == 0;
    collectedHits.clear();
    grazes.clear();
    double bestCandidate = hs::kBig;
    // in distances from the advanced origin, and the same bound as a parameter of the caller's ray
    auto patchBound = [&] {
      return pruning ? std::min(reach, bestCandidate + hs::detail::clusterMargin(bestCandidate)) : reach;
    };
    auto bound = [&] { return start.advance + patchBound(); };
    visitSlabCandidates(
      h, rayOrigin, rayDirection, hs::detail::kDistanceRayTolerance, bound, [&](size_t patch, auto&& lower) {
        ++candidates;
        const size_t firstNewHit = collectedHits.size();
        h.exact->surfaces[patch]->appendIntersections(start.origin, rayDirection,
                                                      hs::detail::kDistanceRayTolerance - start.advance,
                                                      patchBound(), collectedHits);
        hs::detail::dropOutsideTrimHits(collectedHits, firstNewHit, &grazes, start.advance, &rayDirection, wanted);
        for (size_t index = firstNewHit; index < collectedHits.size(); ++index) {
          const hs::RayHit& hit = collectedHits[index];
          if (hs::detail::crossingSense(hit, rayDirection) == wanted && hit.distance < bestCandidate) {
            bestCandidate = hit.distance;
          }
        }
        if (pruning && bestCandidate < reach) {
          // past the whole cluster of the candidate and the rounding pad of the boxes
          lower(start.advance + bestCandidate + hs::detail::clusterMargin(bestCandidate) + h.roundPad);
        }
      });
    bool grazedFirst = false;
    const double distance =
      hs::detail::nearestCrossingInHits<wantEntering>(
        collectedHits, rayDirection, grazedFirst, start.advance, normal,
        hs::detail::bandCrossingCheck<wantEntering>(*h.exact, rayOrigin, rayDirection, stepmax, !pruning));
    if (!pruning || !grazedFirst) {
      gHybridCandidateCount += candidates;
      return grazes.empty() ? distance
                            : hs::detail::resolvedWithNormal<wantEntering>(*h.exact, distance, rayOrigin, rayDirection,
                                                                           stepmax, grazes, normal);
    }
  }
  gHybridCandidateCount += candidates;
  return hs::kBig;
}

/// The exact solid's firstHitAlong over the slab BVH.
inline hs::detail::FirstHit firstHitAlong(const HybridData& h, const hs::Vec3& point, const hs::Vec3& direction)
{
  static thread_local std::vector<hs::RayHit> firstHitsStore;
  auto& firstHits = boundThreadLocal(firstHitsStore);
  firstHits.clear();
  const hs::detail::AdvancedOrigin start = hs::detail::advancedOrigin(*h.exact, point, direction);
  double nearest = hs::kBig;
  auto patchBound = [&] { return std::min(hs::kBig, nearest + hs::detail::clusterMargin(nearest)); };
  auto bound = [&] { return start.advance + patchBound(); };
  visitSlabCandidates(h, point, direction, hs::kRayTolerance, bound, [&](size_t patch, auto&& lower) {
    const size_t firstNewHit = firstHits.size();
    h.exact->surfaces[patch]->appendIntersections(start.origin, direction, hs::kRayTolerance - start.advance,
                                                  patchBound(), firstHits);
    for (size_t index = firstNewHit; index < firstHits.size(); ++index) {
      nearest = std::min(nearest, firstHits[index].distance);
    }
    if (nearest < hs::kBig) {
      lower(start.advance + nearest + hs::detail::clusterMargin(nearest) + h.roundPad);
    }
  });
  if (firstHits.empty()) {
    return hs::detail::FirstHit::Outside;
  }
  auto answer = hs::detail::FirstHit::Undecided;
  hs::detail::forEachCrossingCluster(
    firstHits, direction, [&](size_t first, size_t end, hs::detail::CrossingSense sense) {
      const bool onBand = std::any_of(firstHits.begin() + first, firstHits.begin() + end,
                                      [](const hs::RayHit& hit) { return hit.onTrimBoundary; });
      if (!onBand && sense != hs::detail::CrossingSense::Tangential) {
        answer = sense == hs::detail::CrossingSense::Exiting ? hs::detail::FirstHit::Inside
                                                             : hs::detail::FirstHit::Outside;
      }
      return false;
    });
  return answer;
}

/// visitSlabCandidates for a solid with a free-form cover: a covered free-form face is not visited once per patch but
/// per slab or cell box the ray meets, through \a cellVisitor with the cells and the ray's stretch [t0, t1] in it.
template <typename Bound, typename Visitor, typename CellVisitor>
void visitFreeFormSlabs(const HybridData& h, const hs::Vec3& rayOrigin, const hs::Vec3& rayDirection, double tmin,
                Bound&& bound, Visitor&& visitor, CellVisitor&& cellVisitor)
{
  if (h.accel.empty()) {
    return;
  }
  const hs::Vec3 framed = inFrame(h, rayOrigin);
  double advance = 0.;
  if (h.hooks.relativeTraversal) {
    // the ray's stretch inside the root box, in double
    const auto root = h.accel.rootBox();
    double enter = -hs::kBig;
    double leave = hs::kBig;
    for (int k = 0; k < 3; ++k) {
      const double o = hs::component(framed, k);
      const double d = hs::component(rayDirection, k);
      const double lower = root.min[k];
      const double upper = root.max[k];
      if (d == 0.) {
        if (o < lower || o > upper) {
          return;
        }
        continue;
      }
      const double ta = (lower - o) / d;
      const double tb = (upper - o) / d;
      enter = std::max(enter, std::min(ta, tb));
      leave = std::min(leave, std::max(ta, tb));
    }
    if (enter > leave || leave < tmin || enter > bound()) {
      return;
    }
    // also the double rounding of the framed origin, as accel::frameRay
    const double rounding =
      4. * std::ldexp(std::abs(framed.xCoord) + std::abs(framed.yCoord) + std::abs(framed.zCoord), -53);
    advance = std::max(0., enter - h.roundPad - rounding);
  }
  const double start[3] = {framed.xCoord + rayDirection.xCoord * advance, framed.yCoord + rayDirection.yCoord * advance,
                           framed.zCoord + rayDirection.zCoord * advance};
  const double direction[3] = {rayDirection.xCoord, rayDirection.yCoord, rayDirection.zCoord};
  const size_t triangleCount = h.triangles.size();
  PatchMarker marker(h.exact->surfaces.size());
  const double reach = bound();
  float tmax = reach >= hs::kBig ? std::numeric_limits<float>::max()
                                 : hs::detail::truncateRoundUp(std::max(0., reach - advance));
  auto leaf = [&](size_t primitive, float& rayTmax) {
    const size_t patch = size_t(h.primitivePatch[primitive]);
    {
      // a covered free-form face: the cells of each slab or cell box the ray meets, over the ray's stretch in it
      if (h.freeForm[patch] != nullptr && !h.patchUncovered[patch]) {
        double t0 = 0.;
        double t1 = 0.;
        const uint32_t* cells = nullptr;
        size_t count = 0;
        if (primitive < triangleCount) {
          HEPCAD_COUNT(gSlabTestCount);
          if (!raySlab(h.slabs[primitive], rayOrigin, rayDirection, tmin, bound(), t0, t1)) {
            return;
          }
          cells = h.triangleCells.data() + h.triangleCellOffset[primitive];
          count = h.triangleCellOffset[primitive + 1] - h.triangleCellOffset[primitive];
        } else {
          const CellBox& box = h.cellBoxes[primitive - h.cellBoxStart];
          Slab only;
          only.degenerate = true;
          only.lower = box.lower;
          only.upper = box.upper;
          if (!raySlab(only, rayOrigin, rayDirection, tmin, bound(), t0, t1)) {
            return;
          }
          cells = &box.cell;
          count = 1;
        }
        auto lower = [&](double t) {
          rayTmax = std::min(rayTmax, hs::detail::truncateRoundUp(std::max(0., t - advance)));
        };
        cellVisitor(patch, cells, count, t0, t1, lower);
        return;
      }
    }
    if (marker.visited(patch)) {
      return;
    }
    if (primitive < triangleCount) {
      HEPCAD_COUNT(gSlabTestCount);
      double t0 = 0.;
      double t1 = 0.;
      if (!raySlab(h.slabs[primitive], rayOrigin, rayDirection, tmin, bound(), t0, t1)) {
        return;
      }
    }
    marker.mark(patch);
    // lower the walk's reach to the ray parameter t of the original ray
    auto lower = [&](double t) {
      rayTmax = std::min(rayTmax, hs::detail::truncateRoundUp(std::max(0., t - advance)));
    };
    visitor(patch, lower);
  };
#ifdef HEPCAD_HAS_EMBREE
  if (h.embree) {
    accel::visitRay(*h.embree, start, direction, 0.f, tmax, leaf);
    return;
  }
#endif
  accel::visitRay(h.accel, start, direction, 0.f, tmax, leaf);
}

/// Per query, the crossings found so far on each free-form face and their trim classification, and per cell the
/// stretch it was solved over, so that a cell is solved again only over a stretch it was not; thread-local storage,
/// reset by an epoch.
class FreeFormQuery
{
 public:
  explicit FreeFormQuery(const HybridData& h) : mH(h), mStorage(boundThreadLocal(storage())), mEpoch(++epoch())
  {
    auto& s = mStorage;
    const size_t patchCount = h.exact->surfaces.size();
    if (s.found.size() < patchCount) {
      s.found.resize(patchCount);
      s.classified.resize(patchCount);
      s.patchStamp.resize(patchCount, 0);
    }
    if (s.stretch.size() < h.freeFormCells) {
      s.stretch.resize(h.freeFormCells);
    }
    s.touched.clear();
  }

  /// Solves \a cells of free-form face \a patch over [low, high] (distances from \a origin), each one not solved
  /// over a stretch holding it yet. \a onHit gets the ray hit of each new crossing nearer than \a below that the trim
  /// keeps, and a mark per new graze site; farther crossings are classified only when flushed. Returns the cells
  /// solved.
  template <typename OnHit>
  long solve(size_t patch, const uint32_t* cells, size_t count, const hs::Vec3& origin, const hs::Vec3& direction,
             double low, double high, double below, OnHit&& onHit)
  {
    if (!(low <= high)) {
      return 0;
    }
    auto& s = mStorage;
    const hs::FreeFormBoundedSurface& face = *mH.freeForm[patch];
    if (s.patchStamp[patch] != mEpoch) {
      s.patchStamp[patch] = mEpoch;
      s.found[patch].hits.clear();
      s.found[patch].grazes.clear();
      s.classified[patch].clear();
      s.touched.push_back(patch);
    }
    freeform::RayResult& found = s.found[patch];
    std::vector<Classified>& classified = s.classified[patch];
    long solved = 0;
    for (size_t k = 0; k < count; ++k) {
      Stretch& stretch = s.stretch[mH.freeFormCellBase[patch] + cells[k]];
      if (stretch.epoch == mEpoch && stretch.low <= low && stretch.high >= high) {
        continue;
      }
      const size_t firstHit = found.hits.size();
      const size_t firstGraze = found.grazes.size();
      face.solveCellInto(cells[k], origin, direction, low, high, found);
      ++solved;
      if (stretch.epoch == mEpoch && low <= stretch.high && high >= stretch.low) {
        stretch.low = std::min(stretch.low, low);
        stretch.high = std::max(stretch.high, high);
      } else {
        stretch = {mEpoch, low, high};
      }
      for (size_t index = firstHit; index < found.hits.size(); ++index) {
        const freeform::CellHit& cellHit = found.hits[index];
        if (!(cellHit.t < below) || find(classified, cellHit) != nullptr) {
          continue;
        }
        classified.push_back({cellHit, {}, false});
        Classified& entry = classified.back();
        entry.kept = face.classifyHit(cellHit, entry.hit);
        if (entry.kept) {
          onHit(entry.hit);
        }
      }
      for (size_t index = firstGraze; index < found.grazes.size(); ++index) {
        const double start = std::clamp(found.grazes[index].tLow, low, high);
        hs::RayHit mark;
        mark.distance = start;
        mark.normal = direction;
        mark.onTrimBoundary = true;
        mark.outsideTrim = true;
        mark.grazeWidth = static_cast<float>(
          std::max(std::clamp(found.grazes[index].tHigh, low, high) - start, hs::kTolerance));
        onHit(mark);
      }
    }
    return solved;
  }

  /// Appends the crossings of every face solved, merged and trim-classified as the exact solid does, reusing the
  /// classifications made while solving.
  void flush(const hs::Vec3& direction, double minDistance, double maxDistance, std::vector<hs::RayHit>& hits)
  {
    auto& s = mStorage;
    for (size_t patch : s.touched) {
      const hs::FreeFormBoundedSurface& face = *mH.freeForm[patch];
      const std::vector<Classified>& classified = s.classified[patch];
      face.appendFound(s.found[patch], direction, minDistance, maxDistance, hits,
                       [&](const freeform::CellHit& cellHit, hs::RayHit& hit) {
                         if (const Classified* known = find(classified, cellHit)) {
                           hit = known->hit;
                           return known->kept;
                         }
                         return face.classifyHit(cellHit, hit);
                       });
    }
    s.touched.clear();
  }

 private:
  struct Stretch {
    unsigned long long epoch = 0;
    double low = 0.;
    double high = 0.;
  };
  /// A crossing and its trim classification.
  struct Classified {
    freeform::CellHit cellHit;
    hs::RayHit hit;
    bool kept = false;
  };
  struct Storage {
    std::vector<freeform::RayResult> found;
    std::vector<std::vector<Classified>> classified;
    std::vector<unsigned long long> patchStamp;
    std::vector<size_t> touched;
    std::vector<Stretch> stretch; ///< per free-form cell of the solid
  };
  static const Classified* find(const std::vector<Classified>& classified, const freeform::CellHit& cellHit)
  {
    for (const Classified& entry : classified) {
      if (entry.cellHit.t == cellHit.t && entry.cellHit.u == cellHit.u && entry.cellHit.v == cellHit.v) {
        return &entry;
      }
    }
    return nullptr;
  }
  static Storage& storage()
  {
    static thread_local Storage s;
    return s;
  }
  static unsigned long long& epoch()
  {
    static thread_local unsigned long long e = 0;
    return e;
  }

  const HybridData& mH;
  Storage& mStorage;
  unsigned long long mEpoch;
};

/// nearestCrossing for a solid with a free-form cover: a free-form face solves only the cells under the slabs and
/// cell boxes the ray meets, each over the ray's stretch in it, and its hits are finished once, after the walk.
template <bool wantEntering>
double nearestCrossingFreeForm(const HybridData& h, const hs::Vec3& rayOrigin, const hs::Vec3& rayDirection,
                               double stepmax, hs::Vec3* normal = nullptr)
{
  static thread_local std::vector<hs::RayHit> collectedHitsStore;
  auto& collectedHits = boundThreadLocal(collectedHitsStore);
  std::vector<hs::detail::GrazeMark> grazes;
  constexpr auto wanted = wantEntering ? hs::detail::CrossingSense::Entering : hs::detail::CrossingSense::Exiting;
  long long candidates = 0;
  const hs::detail::AdvancedOrigin start = hs::detail::advancedOrigin(*h.exact, rayOrigin, rayDirection);
  const double reach = stepmax - start.advance;
  for (int attempt = 0; attempt < 2; ++attempt) {
    const bool pruning = hs::gRayTMaxPruning && attempt == 0;
    collectedHits.clear();
    grazes.clear();
    double bestCandidate = hs::kBig;
    // in distances from the advanced origin, and the same bound as a parameter of the caller's ray
    auto patchBound = [&] {
      return pruning ? std::min(reach, bestCandidate + hs::detail::clusterMargin(bestCandidate)) : reach;
    };
    auto bound = [&] { return start.advance + patchBound(); };
    const double low = hs::detail::kDistanceRayTolerance - start.advance;
    FreeFormQuery query(h);
    auto cellVisitor = [&](size_t patch, const uint32_t* cells, size_t count, double, double, auto&& lower) {
      const double from = low, to = patchBound();
      // only a crossing nearer than the best so far can lower it, so only those are classified now
      candidates += query.solve(patch, cells, count, start.origin, rayDirection, from, to, bestCandidate,
                                [&](const hs::RayHit& hit) {
                                  if (!hit.outsideTrim && hs::detail::crossingSense(hit, rayDirection) == wanted &&
                                      hit.distance < bestCandidate) {
                                    bestCandidate = hit.distance;
                                  }
                                });
      if (pruning && bestCandidate < reach) {
        lower(start.advance + bestCandidate + hs::detail::clusterMargin(bestCandidate) + h.roundPad);
      }
    };
    visitFreeFormSlabs(
      h, rayOrigin, rayDirection, hs::detail::kDistanceRayTolerance, bound, [&](size_t patch, auto&& lower) {
        ++candidates;
        const size_t firstNewHit = collectedHits.size();
        h.exact->surfaces[patch]->appendIntersections(start.origin, rayDirection,
                                                      hs::detail::kDistanceRayTolerance - start.advance,
                                                      patchBound(), collectedHits);
        hs::detail::dropOutsideTrimHits(collectedHits, firstNewHit, &grazes, start.advance, &rayDirection, wanted);
        for (size_t index = firstNewHit; index < collectedHits.size(); ++index) {
          const hs::RayHit& hit = collectedHits[index];
          if (hs::detail::crossingSense(hit, rayDirection) == wanted && hit.distance < bestCandidate) {
            bestCandidate = hit.distance;
          }
        }
        if (pruning && bestCandidate < reach) {
          // past the whole cluster of the candidate and the rounding pad of the boxes
          lower(start.advance + bestCandidate + hs::detail::clusterMargin(bestCandidate) + h.roundPad);
        }
      },
      cellVisitor);
    const size_t firstFreeFormHit = collectedHits.size();
    query.flush(rayDirection, low, reach, collectedHits);
    hs::detail::dropOutsideTrimHits(collectedHits, firstFreeFormHit, &grazes, start.advance, &rayDirection, wanted);
    bool grazedFirst = false;
    const double distance =
      hs::detail::nearestCrossingInHits<wantEntering>(
        collectedHits, rayDirection, grazedFirst, start.advance, normal,
        hs::detail::bandCrossingCheck<wantEntering>(*h.exact, rayOrigin, rayDirection, stepmax, !pruning));
    if (!pruning || !grazedFirst) {
      gHybridCandidateCount += candidates;
      return grazes.empty() ? distance
                            : hs::detail::resolvedWithNormal<wantEntering>(*h.exact, distance, rayOrigin, rayDirection,
                                                                           stepmax, grazes, normal);
    }
  }
  gHybridCandidateCount += candidates;
  return hs::kBig;
}

/// firstHitAlong for a solid with a free-form cover, as nearestCrossingFreeForm.
inline hs::detail::FirstHit firstHitAlongFreeForm(const HybridData& h, const hs::Vec3& point, const hs::Vec3& direction)
{
  static thread_local std::vector<hs::RayHit> firstHitsStore;
  auto& firstHits = boundThreadLocal(firstHitsStore);
  firstHits.clear();
  const hs::detail::AdvancedOrigin start = hs::detail::advancedOrigin(*h.exact, point, direction);
  double nearest = hs::kBig;
  auto patchBound = [&] { return std::min(hs::kBig, nearest + hs::detail::clusterMargin(nearest)); };
  auto bound = [&] { return start.advance + patchBound(); };
  const double low = hs::kRayTolerance - start.advance;
  FreeFormQuery query(h);
  auto cellVisitor = [&](size_t patch, const uint32_t* cells, size_t count, double, double, auto&& lower) {
    const double from = low, to = patchBound();
    query.solve(patch, cells, count, start.origin, direction, from, to, nearest,
                [&](const hs::RayHit& hit) { nearest = std::min(nearest, hit.distance); });
    if (nearest < hs::kBig) {
      lower(start.advance + nearest + hs::detail::clusterMargin(nearest) + h.roundPad);
    }
  };
  visitFreeFormSlabs(h, point, direction, hs::kRayTolerance, bound, [&](size_t patch, auto&& lower) {
    const size_t firstNewHit = firstHits.size();
    h.exact->surfaces[patch]->appendIntersections(start.origin, direction, hs::kRayTolerance - start.advance,
                                                  patchBound(), firstHits);
    for (size_t index = firstNewHit; index < firstHits.size(); ++index) {
      nearest = std::min(nearest, firstHits[index].distance);
    }
    if (nearest < hs::kBig) {
      lower(start.advance + nearest + hs::detail::clusterMargin(nearest) + h.roundPad);
    }
  }, cellVisitor);
  query.flush(direction, low, patchBound(), firstHits);
  if (firstHits.empty()) {
    return hs::detail::FirstHit::Outside;
  }
  auto answer = hs::detail::FirstHit::Undecided;
  hs::detail::forEachCrossingCluster(
    firstHits, direction, [&](size_t first, size_t end, hs::detail::CrossingSense sense) {
      const bool onBand = std::any_of(firstHits.begin() + first, firstHits.begin() + end,
                                      [](const hs::RayHit& hit) { return hit.onTrimBoundary; });
      if (!onBand && sense != hs::detail::CrossingSense::Tangential) {
        answer = sense == hs::detail::CrossingSense::Exiting ? hs::detail::FirstHit::Inside
                                                             : hs::detail::FirstHit::Outside;
      }
      return false;
    });
  return answer;
}

/// Outside the exact solid's bounding box, which its classify tests first.
inline bool outsideBounds(const HybridData& h, const hs::Vec3& p)
{
  const hs::SurfaceData& e = *h.exact;
  return std::abs(p.xCoord - e.origin[0]) > e.half[0] + hs::kTolerance ||
         std::abs(p.yCoord - e.origin[1]) > e.half[1] + hs::kTolerance ||
         std::abs(p.zCoord - e.origin[2]) > e.half[2] + hs::kTolerance;
}

/// Visit once each the patches whose slab (or cover box) holds the point, until the visitor returns true. The boxes
/// are walked with the point in the BVH's frame, in float, within the rounding pad of the boxes.
template <typename Visitor>
bool visitBandPatches(const HybridData& h, const hs::Vec3& point, Visitor&& visitor)
{
  const hs::Vec3 framed = inFrame(h, point);
  const double p[3] = {framed.xCoord, framed.yCoord, framed.zCoord};
  const size_t triangleCount = h.triangles.size();
  PatchMarker marker(h.exact->surfaces.size());
  auto leaf = [&](size_t primitive) {
    const size_t patch = size_t(h.primitivePatch[primitive]);
    if (marker.visited(patch)) {
      return false;
    }
    if (primitive < triangleCount) {
      const double pad = h.slabs[primitive].pad;
      if (pointTriangleDistanceSq(h, primitive, point) > pad * pad) {
        return false;
      }
    }
    marker.mark(patch);
    return bool(visitor(patch));
  };
#ifdef HEPCAD_HAS_EMBREE
  if (h.embree) {
    return accel::visitContaining(*h.embree, p, leaf);
  }
#endif
  return accel::visitContaining(h.accel, p, leaf);
}

/// The exact classify with the slabs choosing the patches: on-surface tests near the point only, culled first hits.
inline PointClass classifyCulled(const HybridData& h, const hs::Vec3& point)
{
  const hs::SurfaceData& exact = *h.exact;
  if (visitBandPatches(h, point, [&](size_t patch) { return exact.surfaces[patch]->containsPointOnSurface(point); })) {
    return PointClass::Surface;
  }
  if (!(hs::gFirstHitContainment && exact.reliable && exact.outwardOriented)) {
    return hs::detail::containsByParity(exact, point, true) ? PointClass::Inside : PointClass::Outside;
  }
  const auto& reshoot = hs::detail::reshootDirections();
  const std::array<const hs::Vec3*, 3> directions = {&hs::detail::containsTestDirection(), &reshoot[0], &reshoot[1]};
  for (const hs::Vec3* direction : directions) {
    const auto answer =
      h.hasFreeFormCover() ? firstHitAlongFreeForm(h, point, *direction) : firstHitAlong(h, point, *direction);
    if (answer != hs::detail::FirstHit::Undecided) {
      return answer == hs::detail::FirstHit::Inside ? PointClass::Inside : PointClass::Outside;
    }
  }
  return hs::detail::containsByParity(exact, point, true) ? PointClass::Inside : PointClass::Outside;
}

} // namespace detail

/// The ray distance to the nearest entering crossing within \a stepmax, else kBig: the exact solid's answer.
inline double distanceToIn(const HybridData& h, const double* point, const double* dir, double stepmax)
{
  const hs::SurfaceData& e = *h.exact;
  if (e.surfaces.empty()) {
    return hs::kBig;
  }
  for (int k = 0; k < 3; ++k) {
    if (e.origin[k] - e.half[k] - point[k] > stepmax + hs::kBVHBoxTolerance ||
        point[k] - e.origin[k] - e.half[k] > stepmax + hs::kBVHBoxTolerance) {
      return hs::kBig;
    }
  }
  if (h.hasFreeFormCover()) {
    return detail::nearestCrossingFreeForm<true>(h, hs::detail::toVec3(point), hs::detail::toVec3(dir), stepmax);
  }
  return detail::nearestCrossing<true>(h, hs::detail::toVec3(point), hs::detail::toVec3(dir), stepmax);
}

/// The ray distance to the nearest exiting crossing within \a stepmax, else kBig: the exact solid's answer.
/// With \a normal, the exit's patch normal, pointing out of the solid, or zero where none is known.
inline double distanceToOut(const HybridData& h, const double* point, const double* dir, double stepmax,
                            double* normal = nullptr)
{
  hs::Vec3 exitNormal{0., 0., 0.};
  hs::Vec3* wanted = normal != nullptr ? &exitNormal : nullptr;
  double distance = hs::kBig;
  if (!h.exact->surfaces.empty()) {
    distance = h.hasFreeFormCover()
                 ? detail::nearestCrossingFreeForm<false>(h, hs::detail::toVec3(point), hs::detail::toVec3(dir),
                                                         stepmax, wanted)
                 : detail::nearestCrossing<false>(h, hs::detail::toVec3(point), hs::detail::toVec3(dir), stepmax,
                                                  wanted);
    if (distance >= hs::kBig) {
      distance = hs::detail::exitThroughCrack(*h.exact, hs::detail::toVec3(point), hs::detail::toVec3(dir), stepmax);
    }
  }
  if (normal != nullptr) {
    normal[0] = exitNormal.xCoord;
    normal[1] = exitNormal.yCoord;
    normal[2] = exitNormal.zCoord;
  }
  return distance;
}

namespace detail
{
/// The safety walk; with \a PerTriangle each triangle subtracts its own epsilon and cell boxes their box distance.
template <bool PerTriangle>
double safetyIn(const HybridData& h, const double* point, bool approximate)
{
  struct Visitor {
    const HybridData& h;
    const hs::Vec3 point;
    const hs::Vec3 framed;
    const bool approximate;
    double best = std::numeric_limits<double>::infinity();
    // distances, not squares, since the epsilon subtracts; the boxes are in the BVH's frame
    double lowerBoundSq(const bvh2::BBox& box) const { return detail::boxDistance(box, framed); }
    bool prunedAtPop(double bound) const { return bound >= best; }
    bool prunedAtPush(double bound) const { return bound >= best; }
    bool folds(double bound)
    {
      if (approximate && bound > hs::kSafetyApproxThreshold) {
        best = std::min(best, bound);
        return true;
      }
      return false;
    }
    void leaf(size_t primitive)
    {
      const size_t patch = size_t(h.primitivePatch[primitive]);
      double distance = 0.;
      if (primitive < h.triangles.size()) {
        distance = std::sqrt(detail::pointTriangleDistanceSq(h, primitive, point)) -
                   (PerTriangle ? h.triangleEpsilon[primitive] : h.patchEpsilon[patch]);
      } else if (PerTriangle && primitive >= h.cellBoxStart) {
        // a piece no triangle certifies lies in its box
        const CellBox& box = h.cellBoxes[primitive - h.cellBoxStart];
        const double dx = std::max({box.lower.xCoord - point.xCoord, 0., point.xCoord - box.upper.xCoord});
        const double dy = std::max({box.lower.yCoord - point.yCoord, 0., point.yCoord - box.upper.yCoord});
        const double dz = std::max({box.lower.zCoord - point.zCoord, 0., point.zCoord - box.upper.zCoord});
        distance = std::sqrt(dx * dx + dy * dy + dz * dz);
      } else {
        distance = std::sqrt(h.exact->surfaces[patch]->distanceSqToPatch(point));
      }
      best = std::min(best, distance);
    }
  };
  const hs::Vec3 p = hs::detail::toVec3(point);
  Visitor visitor{h, p, detail::inFrame(h, p), approximate};
  if (h.accel.empty()) {
    return 0.;
  }
  const double rootBound = detail::boxDistance(h.accel.rootBox(), visitor.framed);
  if (approximate && rootBound > hs::kSafetyApproxThreshold) {
    return rootBound;
  }
  accel::visitPointSafety(h.accel, rootBound, visitor);
  return std::max(0., std::nextafter(visitor.best, 0.));
}
} // namespace detail

/// A lower bound of the distance to the solid: the distance to the mesh less each triangle's epsilon (exact for
/// uncovered patches, the box distance for free-form pieces no triangle certifies), never below zero;
/// \a approximate stops at boxes beyond kSafetyApproxThreshold.
inline double safety(const HybridData& h, const double* point, bool approximate = false)
{
  if (h.exact->surfaces.empty()) {
    return hs::kBig;
  }
  return h.hasFreeFormCover() ? detail::safetyIn<true>(h, point, approximate)
                              : detail::safetyIn<false>(h, point, approximate);
}

/// Where the point is: outside every slab a closed, uncrossed mesh decides; within one, or when the mesh may not
/// decide, the patches as classifyCulled.
inline PointClass classify(const HybridData& h, const double* point)
{
  if (h.exact->surfaces.empty()) {
    return PointClass::Outside;
  }
  const hs::Vec3 p = hs::detail::toVec3(point);
  if (detail::outsideBounds(h, p)) {
    return PointClass::Outside;
  }
  if (h.meshContainment &&
      (!h.hooks.bandToPatches || !detail::visitBandPatches(h, p, [](size_t) { return true; }))) {
    return mesh::contains(*h.mesh, point) ? PointClass::Inside : PointClass::Outside;
  }
  return detail::classifyCulled(h, p);
}

/// The exact solid's classify with the slabs choosing the patches.
inline PointClass classifyCulled(const HybridData& h, const double* point)
{
  if (h.exact->surfaces.empty()) {
    return PointClass::Outside;
  }
  const hs::Vec3 p = hs::detail::toVec3(point);
  if (detail::outsideBounds(h, p)) {
    return PointClass::Outside;
  }
  return detail::classifyCulled(h, p);
}

/// Distinct patches whose slab (or cover box) the unbounded ray meets.
inline int countSlabCandidates(const HybridData& h, const double* point, const double* direction)
{
  int count = 0;
  detail::visitSlabCandidates(
    h, hs::detail::toVec3(point), hs::detail::toVec3(direction), 0., [] { return hs::kBig; },
    [&](size_t, auto&&) { ++count; });
  return count;
}

/// Serve the ray and containment walks of \a h on \a accel from now on, rebuilding its BVH from its own slabs;
/// to be called before \a h is shared. Without Embree in the build an Embree request warns once and stays on bvh v2.
inline void setAccel(HybridData& h, Accel accel)
{
  h.options.accel = accel;
  if (h.exact->surfaces.empty()) {
    return;
  }
  std::vector<double> pads(h.triangles.size());
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    pads[t] = h.slabs[t].pad;
  }
  detail::buildAccel(h, pads, true);
}

/// Bytes the hybrid adds to its exact data: mesh, patch ids and epsilons, slabs, their BVH and the containment mesh.
inline size_t memoryBytes(const HybridData& h)
{
  auto bytesOf = [](const auto& vector) { return vector.capacity() * sizeof(vector[0]); };
  size_t bytes = sizeof(HybridData) + bytesOf(h.vertices) + bytesOf(h.triangles) + bytesOf(h.trianglePatch) +
                 bytesOf(h.meshToPatch) + bytesOf(h.patchToMesh) + bytesOf(h.patchSamples) +
                 bytesOf(h.patchDeflection) + bytesOf(h.patchEpsilon) + bytesOf(h.patchUncovered) +
                 bytesOf(h.patchStatus) + bytesOf(h.slabs) + bytesOf(h.primitivePatch) + bytesOf(h.freeForm) +
                 bytesOf(h.triangleEpsilon) + bytesOf(h.triangleCellOffset) + bytesOf(h.triangleCells) +
                 bytesOf(h.cellBoxes);
  if (!h.accel.empty()) {
    bytes += bytesOf(h.accel.bvh().nodes) + bytesOf(h.accel.bvh().prim_ids);
  }
  if (h.mesh) {
    const mesh::MeshData& m = *h.mesh;
    bytes += sizeof(mesh::MeshData) + bytesOf(m.vertices) + bytesOf(m.triangles) + bytesOf(m.normals);
    if (!m.accel.empty()) {
      bytes += bytesOf(m.accel.bvh().nodes) + bytesOf(m.accel.bvh().prim_ids);
    }
  }
  return bytes;
}

/// The preference of \a h, counted on random lines of its own (the options' seed and count, a stream per block) on
/// the threads of \a forBlocks: per line the distance in from outside the box and, from its point inside, out or in.
inline HybridPreference measurePreference(
  const HybridData& h, double threshold = kHybridPreferenceThreshold,
  const std::function<void(size_t, const std::function<void(size_t)>&)>& forBlocks = {})
{
  const hs::SurfaceData& exact = *h.exact;
  HybridPreference preference;
  preference.threshold = threshold;
  preference.freeForm = h.freeFormPatches > 0;
  const double diagonal = detail::sampleLineDiagonal(exact);
  const int lines = std::max(0, h.options.randomRays);
  const size_t blocks = size_t((lines + detail::kLinesPerBlock - 1) / detail::kLinesPerBlock);
  struct Counts {
    long long queries = 0, exact = 0, hybrid = 0, leaves = 0;
  };
  std::vector<Counts> counts(blocks);
  // each block reads the per-thread counters around its own queries
  auto body = [&](size_t block) {
    Counts& c = counts[block];
    const long long exactBefore = hs::gRayCandidateCount;
    const long long hybridBefore = gHybridCandidateCount;
    const long long leavesBefore = gSlabTestCount;
    auto query = [&](const double* point, const double* direction, bool inside) {
      ++c.queries;
      if (inside) {
        hs::distanceToOut(exact, point, direction, hs::kBig);
        distanceToOut(h, point, direction, hs::kBig);
      } else {
        hs::distanceToIn(exact, point, direction, hs::kBig);
        distanceToIn(h, point, direction, hs::kBig);
      }
    };
    std::mt19937_64 engine(detail::blockSeed(h.options.seed, 4, block));
    std::uniform_real_distribution<double> unit(-1., 1.);
    const int end = std::min(lines, int(block + 1) * detail::kLinesPerBlock);
    for (int ray = int(block) * detail::kLinesPerBlock; ray < end; ++ray) {
      hs::Vec3 start, direction;
      if (!detail::nextSampleLine(engine, unit, exact, diagonal, start, direction)) {
        continue;
      }
      const double dir[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
      const double from[3] = {start.xCoord, start.yCoord, start.zCoord};
      query(from, dir, false);
      const hs::Vec3 mid = start + direction * diagonal;
      const double at[3] = {mid.xCoord, mid.yCoord, mid.zCoord};
      const PointClass where = hs::classify(exact, at);
      if (where != PointClass::Surface) {
        query(at, dir, where == PointClass::Inside);
      }
    }
    c.exact = hs::gRayCandidateCount - exactBefore;
    c.hybrid = gHybridCandidateCount - hybridBefore;
    c.leaves = gSlabTestCount - leavesBefore;
  };
  if (forBlocks && blocks > 1) {
    forBlocks(blocks, body);
  } else {
    for (size_t block = 0; block < blocks; ++block) {
      body(block);
    }
  }
  long long leaves = 0;
  for (const Counts& c : counts) {
    preference.queries += c.queries;
    preference.exactCandidates += c.exact;
    preference.hybridCandidates += c.hybrid;
    leaves += c.leaves;
  }
#ifdef HEPCAD_DIAGNOSTIC_COUNTERS
  preference.hybridLeaves = leaves;
#else
  (void)leaves;
#endif
  preference.preferExact = !prefersHybrid(preference.freeForm, preference.exactPerQuery(), threshold);
  return preference;
}

} // namespace hepcad::hybrid

#endif
