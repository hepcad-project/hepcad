// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The data the surface kernels run on: shared faces, display mesh, safety anchors, a BVH over cover boxes, the closure verdict.
#ifndef HEPCAD_CORE_SURFACEDATA_H
#define HEPCAD_CORE_SURFACEDATA_H

#include "hepcad/core/BoundedSurface.h"
#include "hepcad/core/Acceleration.h"
#include "hepcad/core/AccelChoice.h"
#ifdef HEPCAD_HAS_EMBREE
#include "hepcad/core/EmbreeBackend.h"
#endif

#include <algorithm>
#include <cstdio>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <vector>

namespace hepcad::accel
{
class EmbreeBackend;
}

namespace hepcad::surface
{

constexpr double kBig = 1.e30;

/// How far navigation can be trusted, ordered by severity; see HEPCadSurfaceSolid::NavigationReliability.
enum class Reliability { Undetermined = 0,
                         Reliable,
                         ReversedFaces,
                         OpenSurfaceSet,
                         NonManifold };

/// One exact surface solid's navigation data, in cm; immutable once buildSurfaceData has returned it.
/// How a surface solid's navigation data is built.
struct SurfaceBuildOptions {
  Accel accel = Accel::Bvh2;     ///< Embree serves the ray queries when asked for and available
  bool embreeContaining = true;  ///< Embree also serves the containment queries
};

struct SurfaceData {
  SurfaceList surfaces;
  std::vector<Vec3> displayVertices;
  std::vector<std::array<int, 3>> displayTriangles;
  std::vector<int> displayTriangleSurface; ///< the surface of each display triangle
  std::vector<Vec3> safetyAnchors;         ///< on-patch display vertices seeding the nearest-patch bound
  accel::Bvh2Backend accel;                ///< empty until built; its boxes are relative to frame
  accel::Frame frame;                      ///< where the BVH stores its boxes, and their rounding pad
  std::vector<int> primitiveSurface;       ///< the surface of each cover box, by box index
  std::shared_ptr<const accel::EmbreeBackend> embree; ///< null unless Embree serves this solid
  SurfaceBuildOptions options;
  ClosureReport closure;
  Reliability reliability = Reliability::Undetermined;
  bool reliable = false;
  bool outwardOriented = false; ///< every probe ray met alternately entering and exiting patches, starting entering
  bool finished = false; ///< built by buildSurfaceData from at least one surface
  double origin[3] = {0., 0., 0.};
  double half[3] = {0., 0., 0.};
  double radius = 0.; ///< the half-diagonal of the box, 0 until finished
};

/// The worst defect of a closure report; edge identities, when available, decide.
inline Reliability reliabilityOf(const ClosureReport& closure)
{
  // With edge identities their counts are the verdict, read directly so that faces without rims still report.
  if (closure.edgeIdentityAvailable) {
    if (closure.edgeNonManifoldCount > 0) {
      return Reliability::NonManifold;
    }
    if (closure.edgeBoundaryCount > 0) {
      return Reliability::OpenSurfaceSet;
    }
    if (closure.edgeReversedCount > 0) {
      return Reliability::ReversedFaces;
    }
    return Reliability::Reliable;
  }
  if (closure.nonManifoldRims > 0) {
    return Reliability::NonManifold;
  }
  if (closure.boundaryRims > 0) {
    return Reliability::OpenSurfaceSet;
  }
  if (closure.reversedRims > 0) {
    return Reliability::ReversedFaces;
  }
  return Reliability::Reliable;
}

/// The bounding box of the surfaces, clipped by the BVH's root box when there is one; zeros without surfaces.
inline void computeBounds(const SurfaceData& data, double origin[3], double half[3])
{
  if (data.surfaces.empty()) {
    for (int dimension = 0; dimension < 3; ++dimension) {
      origin[dimension] = 0.;
      half[dimension] = 0.;
    }
    return;
  }

  Vec3 lowerCorner{kBig, kBig, kBig};
  Vec3 upperCorner{-kBig, -kBig, -kBig};
  for (const auto& surface : data.surfaces) {
    surface->conservativeBounds(lowerCorner, upperCorner);
  }

  // A surface's own bounds ignore its trim wires, so half a cylinder is bounded like a whole one. The BVH is
  // built over boxes that follow the trims and hold every patch, so its root box bounds the solid as well.
  double rootLower[3] = {-kBig, -kBig, -kBig};
  double rootUpper[3] = {kBig, kBig, kBig};
  if (!data.accel.empty()) {
    const auto rootBox = data.accel.rootBox();
    for (int dimension = 0; dimension < 3; ++dimension) {
      rootLower[dimension] = rootBox.min[dimension] + data.frame.centre[dimension];
      rootUpper[dimension] = rootBox.max[dimension] + data.frame.centre[dimension];
    }
  }

  for (int dimension = 0; dimension < 3; ++dimension) {
    const double lowerValue = std::max(component(lowerCorner, dimension) - kTolerance, rootLower[dimension]);
    const double upperValue = std::min(component(upperCorner, dimension) + kTolerance, rootUpper[dimension]);
    origin[dimension] = 0.5 * (lowerValue + upperValue);
    half[dimension] = 0.5 * (upperValue - lowerValue);
  }
}

/// Build the BVH over the surfaces' cover boxes in the frame of their union, each widened by its trim reach and the
/// frame's rounding pad and rounded outward to float.
inline void buildBVH(SurfaceData& data)
{
  data.accel = {};
  data.frame = {};
  data.primitiveSurface.clear();
  data.embree.reset();
  if (data.surfaces.empty()) {
    return;
  }

  std::vector<BoundedSurface::CoverBox> coverBoxes;
  std::vector<int> coverSurface;
  std::vector<double> coverPad;
  double lower[3] = {kBig, kBig, kBig};
  double upper[3] = {-kBig, -kBig, -kBig};
  for (size_t surfaceIndex = 0; surfaceIndex < data.surfaces.size(); ++surfaceIndex) {
    const size_t first = coverBoxes.size();
    data.surfaces[surfaceIndex]->appendCoverBoxes(coverBoxes);
    // a hit outside the trim but in its band must still be visited
    const double padding = data.surfaces[surfaceIndex]->trimReach();
    for (size_t box = first; box < coverBoxes.size(); ++box) {
      coverSurface.push_back(static_cast<int>(surfaceIndex));
      coverPad.push_back(padding);
      for (int dimension = 0; dimension < 3; ++dimension) {
        lower[dimension] = std::min(lower[dimension], component(coverBoxes[box].first, dimension) - padding);
        upper[dimension] = std::max(upper[dimension], component(coverBoxes[box].second, dimension) + padding);
      }
    }
  }
  data.frame = accel::frameOf(lower, upper);

  std::vector<bvh2::BBox> primitiveBoxes;
  std::vector<bvh2::Vec3f> primitiveCenters;
  for (size_t box = 0; box < coverBoxes.size(); ++box) {
    const double boxLower[3] = {coverBoxes[box].first.xCoord, coverBoxes[box].first.yCoord,
                                coverBoxes[box].first.zCoord};
    const double boxUpper[3] = {coverBoxes[box].second.xCoord, coverBoxes[box].second.yCoord,
                                coverBoxes[box].second.zCoord};
    primitiveBoxes.push_back(accel::framedBox(data.frame, boxLower, boxUpper, coverPad[box]));
    primitiveCenters.emplace_back(primitiveBoxes.back().get_center());
  }

  // One cover box per leaf: bvh2 enters a leaf without a box test, and a patch intersection costs far more than one.
  data.accel = accel::Bvh2Backend(primitiveBoxes, primitiveCenters, {1});
  data.primitiveSurface = std::move(coverSurface);
  if (data.options.accel == Accel::Embree) {
#ifdef HEPCAD_HAS_EMBREE
    auto embree = std::make_shared<const accel::EmbreeBackend>(primitiveBoxes);
    if (!embree->empty()) {
      data.embree = std::move(embree);
    }
#else
    accel::detail::warnOnce("Embree was asked for but this build has none; surface solids stay on bvh2");
#endif
  }
}

/// Subsample the display vertices, which lie on their patches, as safety anchors.
inline void collectSafetyAnchors(SurfaceData& data)
{
  constexpr size_t kAnchorCount = 24;
  data.safetyAnchors.clear();
  if (data.displayVertices.empty()) {
    return;
  }
  const size_t stride = std::max<size_t>(1, data.displayVertices.size() / kAnchorCount);
  for (size_t index = 0; index < data.displayVertices.size() && data.safetyAnchors.size() < kAnchorCount;
       index += stride) {
    data.safetyAnchors.push_back(data.displayVertices[index]);
  }
}

namespace detail
{
/// The origin patch intersections are computed from. A ray that starts more than twice the box's half-diagonal R
/// short of its closest approach to the box centre is advanced in double to where it enters the box (R short of the
/// closest approach if it misses it), so that the quadrics and the torus quartic see an origin as a ray started at
/// the solid does; a patch distance from it is the caller's less advance.
struct AdvancedOrigin {
  Vec3 origin;
  double advance = 0.;
};

inline AdvancedOrigin advancedOrigin(const SurfaceData& data, const Vec3& origin, const Vec3& direction)
{
  const Vec3 centre{data.origin[0], data.origin[1], data.origin[2]};
  const double ahead = dot(centre - origin, direction);
  if (!(ahead > 2. * data.radius) || data.radius <= 0.) {
    return {origin, 0.};
  }
  const double from[3] = {origin.xCoord, origin.yCoord, origin.zCoord};
  const double along[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
  const double entry = accel::boxEntry(data.origin, data.half, from, along);
  const double advance = entry > 0. ? entry : ahead - data.radius;
  return {origin + direction * advance, advance};
}

/// The ray of a walk over the cover boxes: in the BVH's frame, advanced to its root box.
inline accel::FramedRay framedRay(const SurfaceData& data, const double* origin, const double* direction)
{
  return accel::frameRay(data.frame, data.accel.rootBox(), origin, direction);
}

/// Which side of the surface a hit is on for a ray along \a rayDirection; Tangential within kTolerance of tangency.
enum class CrossingSense { Entering,
                           Exiting,
                           Tangential };

inline CrossingSense crossingSense(const RayHit& hit, const Vec3& rayDirection)
{
  const double alignment = dot(hit.normal, rayDirection);
  if (alignment < -kTolerance) {
    return CrossingSense::Entering;
  }
  if (alignment > kTolerance) {
    return CrossingSense::Exiting;
  }
  return CrossingSense::Tangential;
}

/// Sort \a hits and visit their clusters in increasing distance; a cluster with both senses is a graze and reports Tangential.
template <typename ClusterVisitor>
void forEachCrossingCluster(std::vector<RayHit>& hits, const Vec3& rayDirection, ClusterVisitor&& visitor)
{
  std::sort(hits.begin(), hits.end(),
            [](const RayHit& firstHit, const RayHit& secondHit) { return firstHit.distance < secondHit.distance; });

  size_t hitIndex = 0;
  while (hitIndex < hits.size()) {
    bool entering = false;
    bool exiting = false;
    size_t clusterEnd = hitIndex;
    // Compared against the cluster's first member, not its predecessor: chaining would merge thin features at large t.
    while (clusterEnd < hits.size() &&
           (clusterEnd == hitIndex || sameIntersection(hits[clusterEnd].distance, hits[hitIndex].distance))) {
      switch (crossingSense(hits[clusterEnd], rayDirection)) {
        case CrossingSense::Entering:
          entering = true;
          break;
        case CrossingSense::Exiting:
          exiting = true;
          break;
        case CrossingSense::Tangential:
          break;
      }
      ++clusterEnd;
    }
    // both, or neither: nothing was crossed
    const CrossingSense sense = entering == exiting ? CrossingSense::Tangential
                                                    : (entering ? CrossingSense::Entering : CrossingSense::Exiting);
    if (!visitor(hitIndex, clusterEnd, sense)) {
      return;
    }
    hitIndex = clusterEnd;
  }
}

enum class Probe { Pass,
                   Fail,
                   Skip };

/// Whether a ray from far outside through \a target crosses alternately entering and exiting, starting entering;
/// Skip for a ray with a graze or a trim-band hit, which settles nothing. \a crossed lists the surfaces the ray hit.
inline Probe probeAlternation(const SurfaceData& data, const Vec3& target, const Vec3& direction, double reach,
                              std::vector<size_t>& visited, size_t stamp, std::vector<RayHit>& hits,
                              std::vector<size_t>& crossed)
{
  const Vec3 centre{data.origin[0], data.origin[1], data.origin[2]};
  const Vec3 start = target - direction * (reach + norm(target - centre));
  const double origin[3] = {start.xCoord, start.yCoord, start.zCoord};
  const double rayDirection[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
  hits.clear();
  crossed.clear();
  const accel::FramedRay walk = framedRay(data, origin, rayDirection);
  float tmax = std::numeric_limits<float>::max();
  // the start is about 3 R from the centre, well conditioned: its intersections stay as they were
  accel::visitRay(data.accel, walk.start, rayDirection, 0.f, tmax, [&](size_t primitive, float&) {
    const size_t candidate = static_cast<size_t>(data.primitiveSurface[primitive]);
    if (visited[candidate] != stamp) {
      visited[candidate] = stamp;
      const size_t before = hits.size();
      data.surfaces[candidate]->appendIntersections(start, direction, 0., kBig, hits);
      if (hits.size() > before) {
        crossed.push_back(candidate);
      }
    }
  });
  if (std::any_of(hits.begin(), hits.end(), [](const RayHit& hit) { return hit.onTrimBoundary; })) {
    return Probe::Skip;
  }
  bool expectEntering = true;
  bool grazed = false;
  bool alternates = true;
  forEachCrossingCluster(hits, direction, [&](size_t, size_t, CrossingSense sense) {
    if (sense == CrossingSense::Tangential) {
      grazed = true;
      return false;
    }
    alternates = (sense == CrossingSense::Entering) == expectEntering;
    expectEntering = !expectEntering;
    return alternates;
  });
  if (grazed) {
    return Probe::Skip;
  }
  return alternates && expectEntering ? Probe::Pass : Probe::Fail;
}

/// The shell of each surface: surfaces sharing an identified edge are one shell, whose orientation the closure check
/// already proved consistent; without edge identities every surface is its own shell.
inline std::vector<size_t> shellOfSurface(const SurfaceData& data)
{
  std::vector<size_t> parent(data.surfaces.size());
  for (size_t index = 0; index < parent.size(); ++index) {
    parent[index] = index;
  }
  auto root = [&](size_t index) {
    while (parent[index] != index) {
      parent[index] = parent[parent[index]];
      index = parent[index];
    }
    return index;
  };
  if (data.closure.edgeIdentityAvailable) {
    std::map<uint32_t, size_t> firstOwner;
    for (size_t surfaceIndex = 0; surfaceIndex < data.surfaces.size(); ++surfaceIndex) {
      for (const auto& ref : data.surfaces[surfaceIndex]->boundaryEdges()) {
        if (ref.degenerate) {
          continue;
        }
        const auto [owner, inserted] = firstOwner.emplace(ref.edgeId, surfaceIndex);
        if (!inserted) {
          parent[root(surfaceIndex)] = root(owner->second);
        }
      }
    }
  }
  for (size_t index = 0; index < parent.size(); ++index) {
    parent[index] = root(index);
  }
  return parent;
}

/// Whether the patches face outward. A probe ray per shell not yet crossed by a passing ray, from outside the bounding
/// box through a display triangle, must alternate; a failing point is probed again along two other directions, since a
/// reversed patch fails along every direction while a defect elsewhere on one ray (near-coincident faces) does not.
/// A skipped ray is no evidence: the next direction or triangle is tried; a shell no ray passed through keeps parity.
inline bool outwardOrientedByProbes(const SurfaceData& data)
{
  if (data.accel.empty()) {
    return false;
  }
  static const std::array<Vec3, 3> directions = {normalized({1., 1.41421356237, 1.73205080757}),
                                                 normalized({-0.6123, 0.3015, 0.7311}),
                                                 normalized({0.5527, -0.7421, 0.3793})};
  constexpr int kTargetsPerShell = 64; // triangles tried before a shell without a passing ray gives up
  const double reach = 2. * std::sqrt(data.half[0] * data.half[0] + data.half[1] * data.half[1] + data.half[2] * data.half[2]) + 1.;
  const std::vector<size_t> shell = shellOfSurface(data);
  std::vector<char> vouched(data.surfaces.size(), 0); ///< per shell, by its root surface: a ray passed through it
  std::vector<int> targets(data.surfaces.size(), 0);  ///< per shell: triangles tried
  std::vector<size_t> visited(data.surfaces.size(), 0);
  std::vector<RayHit> hits;
  std::vector<size_t> crossed;
  size_t stamp = 0;
  for (size_t triangle = 0; triangle < data.displayTriangles.size(); ++triangle) {
    const size_t surfaceIndex = static_cast<size_t>(data.displayTriangleSurface[triangle]);
    const size_t root = shell[surfaceIndex];
    if (vouched[root] || targets[root] >= kTargetsPerShell) {
      continue;
    }
    ++targets[root];
    const auto& corners = data.displayTriangles[triangle];
    const Vec3 target = (data.displayVertices[corners[0]] + data.displayVertices[corners[1]] + data.displayVertices[corners[2]]) * (1. / 3.);
    bool failed = false;
    for (size_t attempt = 0; attempt < directions.size() && !vouched[root]; ++attempt) {
      const Probe result = probeAlternation(data, target, directions[(surfaceIndex + attempt) % directions.size()], reach,
                                            visited, ++stamp, hits, crossed);
      if (result == Probe::Pass) {
        // a passing ray vouches for the shell of every patch it crossed
        for (const size_t crossedSurface : crossed) {
          vouched[shell[crossedSurface]] = 1;
        }
        vouched[root] = 1;
      }
      failed = failed || result == Probe::Fail;
    }
    if (failed && !vouched[root]) {
      return false;
    }
  }
  for (size_t surfaceIndex = 0; surfaceIndex < data.surfaces.size(); ++surfaceIndex) {
    if (!vouched[shell[surfaceIndex]]) {
      return false;
    }
  }
  return true;
}
} // namespace detail

/// A finished data object over \a surfaces; unfinished, without a BVH, when there are none.
inline std::shared_ptr<SurfaceData> buildSurfaceData(SurfaceList surfaces, double modelTolerance,
                                                     SurfaceBuildOptions options = {})
{
  auto data = std::make_shared<SurfaceData>();
  data->surfaces = std::move(surfaces);
  data->options = options;
  if (data->surfaces.empty()) {
    return data;
  }
  // neighbouring faces meet only within the model tolerance, so their trims' bands are that wide. A surface keeps
  // the band of the first data built on it, whose boxes are padded for it; a later build with another tolerance
  // keeps it too, so no data's boxes go stale and no rebuild writes to surfaces that queries may be reading.
  const double boundaryTolerance = std::max(kTolerance, modelTolerance);
  int coarseTrims = 0;
  double worstReach = 0.;
  for (const auto& surface : data->surfaces) {
    if (!surface->boundaryStamped()) {
      surface->setBoundaryTolerance(boundaryTolerance);
      surface->stampBoundary();
      // a reach below kTolerance is below every band's resolution
      const double length = surface->trimRepresentationLength();
      if (length > kTolerance && length > 0.5 * boundaryTolerance * (1. + 1.e-9)) {
        ++coarseTrims;
        worstReach = std::max(worstReach, length / boundaryTolerance);
      }
    } else if (surface->boundaryTolerance() != boundaryTolerance) {
      accel::detail::warnOnce("a surface solid was built again with another model tolerance; its surfaces keep the "
                              "trim band of the first build");
    }
  }
  if (coarseTrims > 0 && modelTolerance > 0.) {
    // a stated band that the segment cap or the flatness floor kept a trim from reaching
    std::fprintf(stderr, "hepcad: %d face(s) keep a B-spline trim reach above half the band, at most %.3g bands\n",
                 coarseTrims, worstReach);
  }
  // the display mesh feeds the safety anchors, so it is assembled before the BVH machinery
  for (size_t surfaceIndex = 0; surfaceIndex < data->surfaces.size(); ++surfaceIndex) {
    data->surfaces[surfaceIndex]->appendDisplayMesh(data->displayVertices, data->displayTriangles);
    // resize() only writes the entries it adds, so each surface stamps exactly its own triangles.
    data->displayTriangleSurface.resize(data->displayTriangles.size(), static_cast<int>(surfaceIndex));
  }
  collectSafetyAnchors(*data);
  buildBVH(*data);
  computeBounds(*data, data->origin, data->half);
  data->radius =
    std::sqrt(data->half[0] * data->half[0] + data->half[1] * data->half[1] + data->half[2] * data->half[2]);
  data->closure = validateClosure(data->surfaces, modelTolerance);
  data->reliability = reliabilityOf(data->closure);
  data->reliable = data->reliability == Reliability::Reliable;
  data->outwardOriented = data->reliable && detail::outwardOrientedByProbes(*data);
  data->finished = true;
  return data;
}

} // namespace hepcad::surface

#endif
