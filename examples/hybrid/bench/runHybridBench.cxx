// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid solid against the exact surface solid, per part of a converted folder with surfaces_ and facets_ sidecars:
// epsilon, mesh closure, answers compared, candidate hit share, and per-call timings (best and worst of the passes).
// With HEPCAD_HYBRID_SIDECAR set the hybrid is loaded from hybrid_<part>.bin, which must sample nothing; without it,
// it is built from facets_<part>.bin with recovered patch ids and sampling. HEPCAD_HYBRID_NEAR=<n> sets the rays per
// part of the near-surface differential (default 50000), HEPCAD_HYBRID_FAR=<n> the rays per part and distance of
// the far differential (default 2000), HEPCAD_HYBRID_PROBE=<n> the directions of the safety probe (default 4000, 0
// skips it for timing runs); HEPCAD_HYBRID_EPS_SCALE=<f>, a broken variant for tests, multiplies every
// epsilon by f.

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/hybrid/HybridSidecar.h"

#include "TGeoManager.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <random>
#include <string>
#include <typeinfo>
#include <unistd.h>
#include <vector>

namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;

namespace
{
/// Best and worst nanoseconds per call over \a passes runs of \a work, after one warm-up run.
template <typename F>
std::pair<double, double> timed(F&& work, int count, int passes)
{
  work();
  double best = 1.e300;
  double worst = 0.;
  for (int pass = 0; pass < passes; ++pass) {
    const auto start = std::chrono::steady_clock::now();
    work();
    const auto elapsed = std::chrono::steady_clock::now() - start;
    const double ns = std::chrono::duration<double, std::nano>(elapsed).count() / count;
    best = std::min(best, ns);
    worst = std::max(worst, ns);
  }
  return {best, worst};
}

std::unique_ptr<hepcad::HEPCadSurfaceSolid> load(const std::filesystem::path& file, const char* accel)
{
  auto solid = std::make_unique<hepcad::HEPCadSurfaceSolid>(file.stem().c_str());
  if (!hepcad::LoadSurfaceSolid(file.string(), *solid)) {
    return nullptr;
  }
  solid->SetAccel(accel);
  solid->CloseShape(false);
  return solid;
}

/// The nearest in-trim hit of \a directions rays from \a point: an upper bound of the true distance to the surface,
/// which the exact patch distance of a wire-trimmed quadric is not (it measures to the untrimmed window).
double rayProbeDistance(const hs::SurfaceData& data, const hs::Vec3& point, int directions)
{
  double best = hs::kBig;
  if (directions == 0) {
    return best;
  }
  std::vector<hs::RayHit> hits;
  for (int k = 0; k < directions; ++k) {
    const double z = 1. - 2. * (k + 0.5) / directions;
    const double r = std::sqrt(1. - z * z);
    const double phi = 2.399963229728653 * k;
    const hs::Vec3 direction{r * std::cos(phi), r * std::sin(phi), z};
    hits.clear();
    hs::visitRayCandidates(data, point, direction, [&](const hs::BoundedSurface& surface) {
      surface.appendIntersections(point, direction, 0., best, hits);
    });
    for (const auto& hit : hits) {
      if (!hit.outsideTrim) {
        best = std::min(best, hit.distance);
      }
    }
  }
  return best;
}

/// The resident set of this process, MB, from /proc/self/statm.
double residentMB()
{
  long pages = 0, resident = 0;
  if (FILE* f = std::fopen("/proc/self/statm", "r")) {
    if (std::fscanf(f, "%ld %ld", &pages, &resident) != 2) {
      resident = 0;
    }
    std::fclose(f);
  }
  return double(resident) * double(sysconf(_SC_PAGESIZE)) / 1048576.;
}

/// Directions of the safety probe, HEPCAD_HYBRID_PROBE (default 4000); 0 skips the probe, for timing runs.
int probeDirections()
{
  static const int directions = std::getenv("HEPCAD_HYBRID_PROBE") ? std::stoi(std::getenv("HEPCAD_HYBRID_PROBE")) : 4000;
  return directions;
}

double median(std::vector<double> values)
{
  if (values.empty()) {
    return 0.;
  }
  std::nth_element(values.begin(), values.begin() + values.size() / 2, values.end());
  return values[values.size() / 2];
}

struct Totals {
  double time[12] = {};
  long embree[2] = {};
  double embreeTime[2] = {};
  long differ[6] = {};
  long candidates[4] = {};
  long near[4] = {};
  long far[6] = {};
  /// per far distance: hybrid-exact on bvh2, on Embree, exact Embree-bvh2, hybrid Embree-bvh2, hybrid and exact
  /// against the loop, then hybrid, exact, exact Embree and hybrid Embree against the near start, loose and strict
  long farBy[5][14] = {};
  bool farEmbree = false; ///< the Embree columns were measured
};

/// The far distances of the differential, cm.
constexpr double kFarDistances[5] = {1.e3, 3.e3, 1.e4, 1.e5, 1.e6};
} // namespace

int main(int argc, char** argv)
{
  if (argc < 2) {
    std::fprintf(stderr, "Usage: %s <converted folder> [points] [passes] [part filter]\n", argv[0]);
    return 2;
  }
  const int count = argc > 2 ? std::stoi(argv[2]) : 20000;
  const int passes = argc > 3 ? std::stoi(argv[3]) : 5;
  const std::string filter = argc > 4 ? argv[4] : "";
  std::vector<std::filesystem::path> files;
  for (const auto& entry : std::filesystem::directory_iterator(argv[1])) {
    const std::string name = entry.path().filename().string();
    if (name.rfind("surfaces_", 0) == 0 && entry.path().extension() == ".bin" &&
        name.find(filter) != std::string::npos) {
      files.push_back(entry.path());
    }
  }
  std::sort(files.begin(), files.end());
  new TGeoManager("bench", "bench");
  const bool withEmbree = hepcad::embreeAvailable();

  std::printf("# epsilon and mesh (load_s: build or load time; samples: points sampled while doing so; mem_MB: memory "
              "the hybrid adds; rssEx_MB, rssHy_MB: resident memory the exact solid and the hybrid's load add, one part per "
              "process for a clean number)\n%-32s %6s %7s %6s %6s %5s %4s %9s %9s %9s %9s %7s %9s %7s %8s %8s\n", "part",
              "patch", "tris", "bound",
              "nonman", "misor", "unc", "eps_max", "eps_med", "m2p_max", "p2m_max", "load_s", "samples", "mem_MB",
              "rssEx_MB", "rssHy_MB");
  std::vector<std::string> answerLines, timingLines, nearLines, farLines, embreeLines;
  Totals totals;
  for (const auto& file : files) {
    const std::string stem = file.stem().string().substr(std::string("surfaces_").size());
    const auto facetFile = file.parent_path() / ("facets_" + stem + ".bin");
    const double rssBefore = residentMB();
    const auto plain = load(file, "bvh2");
    const double rssExact = residentMB() - rssBefore;
    const bool fromSidecar = std::getenv("HEPCAD_HYBRID_SIDECAR") != nullptr;
    if (!plain || !plain->GetSurfaceData() || (!fromSidecar && !std::filesystem::exists(facetFile))) {
      continue;
    }
    const auto exact = plain->GetSurfaceData();
    const auto embreeSolid = withEmbree ? load(file, "embree") : nullptr;
    const hs::SurfaceData* fast = embreeSolid && embreeSolid->GetSurfaceData() && embreeSolid->GetSurfaceData()->embree
                                    ? embreeSolid->GetSurfaceData().get()
                                    : nullptr;
    std::vector<hs::Vec3> vertices;
    std::vector<std::array<int, 3>> triangles;
    if (!fromSidecar && !hy::readFacets(facetFile.string(), vertices, triangles)) {
      continue;
    }
    hy::gHybridSampleCount = 0;
    const auto buildStart = std::chrono::steady_clock::now();
    // the baseline hybrid always on bvh v2, whatever HEPCAD_HYBRID_ACCEL says
    hy::HybridBuildOptions onBvh2;
    onBvh2.accel = hepcad::Accel::Bvh2;
    const auto hybrid = fromSidecar ? hy::loadHybridFor(file.string(), exact, onBvh2)
                                    : hy::buildHybrid(exact, vertices, triangles, onBvh2);
    const double buildSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - buildStart).count();
    const double rssHybrid = residentMB() - rssBefore - rssExact;
    const long long loadSamples = hy::gHybridSampleCount;
    if (!hybrid) {
      std::printf("%-32s no usable hybrid data\n", stem.c_str());
      continue;
    }
    std::shared_ptr<const hy::HybridData> scaled;
    if (const char* scale = std::getenv("HEPCAD_HYBRID_EPS_SCALE")) {
      // the broken variant: every epsilon shrunk, nothing else changed
      std::vector<double> epsilon = hybrid->patchEpsilon;
      for (double& e : epsilon) {
        e *= std::stod(scale);
      }
      scaled = hy::assembleHybrid(exact, hybrid->vertices, hybrid->triangles, hybrid->trianglePatch, epsilon,
                                  hybrid->options, hybrid->patchStatus, hybrid->crossingsLeft);
    }
    const hy::HybridData& h = scaled ? *scaled : *hybrid;
    // the same sidecar with its walks on Embree, compared bit for bit with the bvh v2 hybrid in every differential
    std::shared_ptr<const hy::HybridData> onEmbree;
    if (fromSidecar && !scaled && hepcad::embreeAvailable()) {
      hy::HybridBuildOptions embreeOptions;
      embreeOptions.accel = hepcad::Accel::Embree;
      onEmbree = hy::loadHybridFor(file.string(), exact, embreeOptions);
    }
    long embreeDiffer = 0;
    long embreeQueries = 0;
    auto compareEmbree = [&](const double* p, const double* d) {
      if (!onEmbree) {
        return;
      }
      const hy::HybridData& e = *onEmbree;
      ++embreeQueries;
      const double answers[6][2] = {
        {hy::distanceToIn(e, p, d, hs::kBig), hy::distanceToIn(h, p, d, hs::kBig)},
        {hy::distanceToOut(e, p, d, hs::kBig), hy::distanceToOut(h, p, d, hs::kBig)},
        {double(int(hy::classify(e, p))), double(int(hy::classify(h, p)))},
        {double(int(hy::classifyCulled(e, p))), double(int(hy::classifyCulled(h, p)))},
        {hy::safety(e, p), hy::safety(h, p)},
        {double(hy::countSlabCandidates(e, p, d)), double(hy::countSlabCandidates(h, p, d))}};
      static const char* names[6] = {"in", "out", "classify", "culled", "safety", "candidates"};
      for (int q = 0; q < 6; ++q) {
        if (answers[q][0] != answers[q][1]) {
          ++embreeDiffer;
          if (std::getenv("HEPCAD_HYBRID_EMBREE_VERBOSE")) {
            std::printf("  embree %s %s: %.17g bvh2 %.17g at (%.17g %.17g %.17g) dir (%.17g %.17g %.17g)\n",
                        stem.c_str(), names[q], answers[q][0], answers[q][1], p[0], p[1], p[2], d[0], d[1], d[2]);
          }
        }
      }
    };
    std::vector<double> epsilons;
    double meshToPatch = 0.;
    double patchToMesh = 0.;
    for (size_t p = 0; p < exact->surfaces.size(); ++p) {
      if (!h.patchUncovered[p]) {
        epsilons.push_back(h.patchEpsilon[p]);
        meshToPatch = std::max(meshToPatch, h.meshToPatch[p]);
        patchToMesh = std::max(patchToMesh, h.patchToMesh[p]);
      }
    }
    std::printf("%-32s %6zu %7zu %6ld %6ld %5ld %4ld %9.2e %9.2e %9.2e %9.2e %7.3f %9lld %7.2f %8.2f %8.2f\n", stem.c_str(),
                exact->surfaces.size(), h.triangles.size(), h.closure.boundaryEdges, h.closure.nonManifoldEdges,
                h.closure.misorientedEdges, h.uncoveredPatches, h.maxEpsilon, median(epsilons), meshToPatch,
                patchToMesh, buildSeconds, loadSamples, hy::memoryBytes(h) / 1048576., rssExact, rssHybrid);
    std::fflush(stdout);

    // points in the union of the surfaces' own bounds, as runSurfaceAccelBench
    hs::Vec3 lower{hs::kBig, hs::kBig, hs::kBig};
    hs::Vec3 upper{-hs::kBig, -hs::kBig, -hs::kBig};
    for (const auto& surface : exact->surfaces) {
      surface->conservativeBounds(lower, upper);
    }
    std::mt19937_64 engine(1);
    std::uniform_real_distribution<double> unit(-1., 1.);
    std::vector<double> points(3 * size_t(count)), dirs(3 * size_t(count));
    for (int i = 0; i < count; ++i) {
      double norm = 0.;
      for (int k = 0; k < 3; ++k) {
        const double low = hs::component(lower, k);
        const double high = hs::component(upper, k);
        points[3 * i + k] = 0.5 * (low + high) + 0.5 * (high - low) * unit(engine);
        dirs[3 * i + k] = unit(engine);
        norm += dirs[3 * i + k] * dirs[3 * i + k];
      }
      for (int k = 0; k < 3; ++k) {
        dirs[3 * i + k] /= std::sqrt(norm);
      }
    }
    const double* P = points.data();
    const double* D = dirs.data();

    // answers
    std::vector<int> cls(count);
    std::vector<double> exactIn(count), exactOut(count), exactSafety(count);
    long inside = 0;
    for (int i = 0; i < count; ++i) {
      cls[i] = int(hs::classify(*exact, P + 3 * i));
      inside += cls[i] != int(hepcad::PointClass::Outside);
    }
    long safetyViolations = 0;
    double worstAboveRatio = 0.;
    long differIn = 0, differOut = 0, safetyAbove = 0, differCls = 0, differCulled = 0, differMeshOnly = 0;
    long bandPoints = 0;
    double maxRayDiff = 0., sumExactSafety = 0., sumHybridSafety = 0.;
    long long exactCells = 0, hybridCells = 0;
    for (int i = 0; i < count; ++i) {
      const double* p = P + 3 * i;
      const double* d = D + 3 * i;
      const bool in = cls[i] != int(hepcad::PointClass::Outside);
      // the free-form cells each solid hands the solver for this ray
      hepcad::freeform::gCellSolves = 0;
      const double a = in ? hs::distanceToOut(*exact, p, d, hs::kBig) : hs::distanceToIn(*exact, p, d, hs::kBig);
      exactCells += hepcad::freeform::gCellSolves;
      hepcad::freeform::gCellSolves = 0;
      const double b = in ? hy::distanceToOut(h, p, d, hs::kBig) : hy::distanceToIn(h, p, d, hs::kBig);
      hybridCells += hepcad::freeform::gCellSolves;
      if (a != b) {
        (in ? differOut : differIn) += 1;
        maxRayDiff = std::max(maxRayDiff, std::abs(a - b));
        if (std::getenv("HEPCAD_HYBRID_VERBOSE")) {
          std::printf("  ray %d %s exact %.17g hybrid %.17g\n", i, in ? "out" : "in", a, b);
        }
      }
      const double se = hs::safety(*exact, p, false);
      const double sh = hy::safety(h, p);
      const double sha = hy::safety(h, p, true);
      safetyAbove += sh > se;
      safetyAbove += sha > se;
      if (sh > se || sha > se) {
        // the exact safety is only a lower bound here; the ray probe bounds the true distance from above
        const double probe = rayProbeDistance(*exact, hs::detail::toVec3(p), probeDirections());
        safetyViolations += std::max(sh, sha) > probe;
        worstAboveRatio = std::max(worstAboveRatio, std::max(sh, sha) / probe);
      }
      if ((sh > se || sha > se) && std::getenv("HEPCAD_HYBRID_SAFETY_DIAG")) {
        // which patch is nearest, how far its own triangles are, and its epsilon
        size_t nearest = exact->surfaces.size();
        hs::detail::nearestPatchDistanceSq<true>(*exact, hs::detail::toVec3(p), &nearest);
        size_t loopNearest = exact->surfaces.size();
        const double loopSafety =
          std::sqrt(hs::detail::nearestPatchDistanceSqLoop(*exact, hs::detail::toVec3(p), &loopNearest));
        const double ownMesh = hy::detail::nearestTriangleOfPatch(h, nearest, hs::detail::toVec3(p));
        std::printf("  safety %d exact %.6g loop %.6g (patch %zu/%zu %s) hybrid %.6g approx %.6g own-mesh %.6g "
                    "eps %.3g "
                    "samples %ld\n",
                    i, se, loopSafety, nearest, loopNearest, typeid(*exact->surfaces[nearest]).name(), sh, sha, ownMesh,
                    h.patchEpsilon[nearest], h.patchSamples[nearest]);
      }
      sumExactSafety += se;
      sumHybridSafety += sh;
      differCls += int(hy::classify(h, p)) != cls[i];
      differCulled += int(hy::classifyCulled(h, p)) != cls[i];
      compareEmbree(p, d);
      const bool inBand = hy::detail::visitBandPatches(h, hs::detail::toVec3(p), [](size_t) { return true; });
      bandPoints += inBand;
      // the facet mesh alone, as an independent containment check
      const bool meshInside = hepcad::mesh::contains(*h.mesh, p);
      differMeshOnly += meshInside != (cls[i] != int(hepcad::PointClass::Outside));
    }
    // candidate hit share on unbounded rays, as runSurfaceAccelBench
    long exactCandidates = 0, slabCandidates = 0, hit = 0;
    std::vector<hs::RayHit> hits;
    const int shareRays = std::min(count, 2000);
    for (int i = 0; i < shareRays; ++i) {
      exactCandidates += std::max(0, hs::countRayCandidates(*exact, P + 3 * i, D + 3 * i));
      slabCandidates += hy::countSlabCandidates(h, P + 3 * i, D + 3 * i);
      const hs::Vec3 p{P[3 * i], P[3 * i + 1], P[3 * i + 2]};
      const hs::Vec3 d{D[3 * i], D[3 * i + 1], D[3 * i + 2]};
      for (const auto& surface : exact->surfaces) {
        hits.clear();
        surface->appendIntersections(p, d, -hs::kRayTolerance, hs::kBig, hits);
        hit += !hits.empty();
      }
    }
    char line[1024];
    std::snprintf(line, sizeof(line),
                  "%-32s %6d %6ld %6ld %7.1e %6ld %5ld %6.4f %9.5f %9.5f %6ld %6ld %6ld %7ld %8.3f %8.3f %7.2f %7.2f "
                  "%7.2f %7.2f",
                  stem.c_str(), count, differIn, differOut, maxRayDiff, safetyAbove, safetyViolations, worstAboveRatio,
                  sumExactSafety / count,
                  sumHybridSafety / count, differCls, differCulled, differMeshOnly, bandPoints,
                  exactCandidates ? double(hit) / exactCandidates : 0.,
                  slabCandidates ? double(hit) / slabCandidates : 0.,
                  double(exactCandidates) / shareRays, double(slabCandidates) / shareRays, double(exactCells) / count,
                  double(hybridCells) / count);
    answerLines.push_back(line);
    // the near-surface differential: rays at triangle corners, edge midpoints and centroids, offset by 0 to 2 epsilon,
    // aimed at random or along the triangle; every answer of every ray against the exact solid
    {
      const int nearCount = std::getenv("HEPCAD_HYBRID_NEAR") ? std::stoi(std::getenv("HEPCAD_HYBRID_NEAR")) : 50000;
      std::mt19937_64 nearEngine(7);
      std::uniform_real_distribution<double> symmetric(-1., 1.);
      std::uniform_int_distribution<size_t> pick(0, h.triangles.size() - 1);
      auto randomUnit = [&] {
        hs::Vec3 v;
        do {
          v = {symmetric(nearEngine), symmetric(nearEngine), symmetric(nearEngine)};
        } while (hs::norm(v) < 1.e-3 || hs::norm(v) > 1.);
        return hs::normalized(v);
      };
      long nearDistance = 0, nearBeyond = 0, nearClassify = 0, nearSafetyViolation = 0, nearInBand = 0;
      for (int i = 0; i < nearCount; ++i) {
        const auto& t = h.triangles[pick(nearEngine)];
        const hs::Vec3& a = h.vertices[t[0]];
        const hs::Vec3& b = h.vertices[t[1]];
        const hs::Vec3& c = h.vertices[t[2]];
        const int where = i % 4;
        hs::Vec3 p = where == 0 ? a : where == 1 ? (a + b) * 0.5 : where == 2 ? (a + b + c) * (1. / 3.) : (b + c) * 0.5;
        const double eps = h.patchEpsilon[h.trianglePatch[&t - h.triangles.data()]];
        const double scales[] = {0., 1.e-7, 1.e-5, 2.e-4, 5.e-4, 1.e-3, 0.5 * eps, eps, 2. * eps};
        p = p + randomUnit() * scales[i % 9];
        hs::Vec3 d = randomUnit();
        if (i % 3 == 0) {
          const hs::Vec3 n = hs::normalized(hs::cross(b - a, c - a));
          d = hs::normalized(d - n * hs::dot(d, n) + n * (1.e-3 * symmetric(nearEngine)));
        }
        const double point[3] = {p.xCoord, p.yCoord, p.zCoord};
        const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
        const double answers[2][2] = {{hy::distanceToIn(h, point, dir, hs::kBig), hs::distanceToIn(*exact, point, dir, hs::kBig)},
                                      {hy::distanceToOut(h, point, dir, hs::kBig), hs::distanceToOut(*exact, point, dir, hs::kBig)}};
        for (const auto& pair : answers) {
          nearDistance += pair[0] != pair[1];
          nearBeyond += std::abs(pair[0] - pair[1]) > 1.e-9 * std::max(1., std::abs(pair[1]));
          if (pair[0] != pair[1] && std::getenv("HEPCAD_HYBRID_VERBOSE")) {
            std::printf("  near %s %d hybrid %.17g exact %.17g at (%.17g %.17g %.17g) dir (%.17g %.17g %.17g)\n",
                        stem.c_str(), i, pair[0], pair[1], point[0], point[1], point[2], dir[0], dir[1], dir[2]);
          }
        }
        nearClassify += hy::classify(h, point) != hs::classify(*exact, point);
        compareEmbree(point, dir);
        nearInBand += hy::detail::visitBandPatches(h, p, [](size_t) { return true; });
        const double sh = hy::safety(h, point);
        if (sh > hs::safety(*exact, point, false)) {
          nearSafetyViolation += sh > rayProbeDistance(*exact, p, probeDirections());
        }
      }
      char nearLine[512];
      std::snprintf(nearLine, sizeof(nearLine), "%-32s %7d %7ld %7ld %7ld %7ld %7ld", stem.c_str(), nearCount,
                    nearDistance, nearClassify, nearSafetyViolation, nearInBand, nearBeyond);
      nearLines.push_back(nearLine);
      totals.near[0] += nearCount;
      totals.near[1] += nearDistance;
      totals.near[2] += nearClassify;
      totals.near[3] += nearSafetyViolation;
    }
    // the far-ray differential: rays from 10 m to 10 km aimed at random triangle points, against the exact solid
    // without a BVH, whose answers do not depend on any float walk; the exact solid's own BVH is counted as well
    {
      const int farCount = std::getenv("HEPCAD_HYBRID_FAR") ? std::stoi(std::getenv("HEPCAD_HYBRID_FAR")) : 2000;
      std::mt19937_64 farEngine(11);
      std::uniform_real_distribution<double> unitFar(0., 1.);
      std::uniform_real_distribution<double> symmetricFar(-1., 1.);
      std::uniform_int_distribution<size_t> pickFar(0, h.triangles.size() - 1);
      std::string farLine = stem;
      for (int farIndex = 0; farIndex < 5; ++farIndex) {
        const double far = kFarDistances[farIndex];
        long* by = totals.farBy[farIndex];
        long hybridVsExact = 0, hybridWrong = 0, exactWrong = 0, hybridVsNear = 0, exactVsNear = 0;
        for (int i = 0; i < farCount; ++i) {
          const auto& t = h.triangles[pickFar(farEngine)];
          double u = unitFar(farEngine), v = unitFar(farEngine);
          if (u + v > 1.) {
            u = 1. - u;
            v = 1. - v;
          }
          const hs::Vec3 target = h.vertices[t[0]] * (1. - u - v) + h.vertices[t[1]] * u + h.vertices[t[2]] * v;
          hs::Vec3 d;
          do {
            d = {symmetricFar(farEngine), symmetricFar(farEngine), symmetricFar(farEngine)};
          } while (hs::norm(d) < 1.e-3 || hs::norm(d) > 1.);
          d = hs::normalized(d);
          const hs::Vec3 o = target - d * far;
          const double point[3] = {o.xCoord, o.yCoord, o.zCoord};
          const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
          const double oracle = hs::distanceToInLoop(*exact, point, dir, hs::kBig);
          const double mine = hy::distanceToIn(h, point, dir, hs::kBig);
          const double theirs = hs::distanceToIn(*exact, point, dir, hs::kBig);
          hybridVsExact += mine != theirs;
          compareEmbree(point, dir);
          hybridWrong += mine != oracle;
          exactWrong += theirs != oracle;
          // the reference free of far-origin numerics: the exact loop from just outside the part (twice its
          // diagonal before the target), shifted back, compared within the cluster window
          const double closeDistance = std::min(far, 4. * std::sqrt(exact->half[0] * exact->half[0] +
                                                                   exact->half[1] * exact->half[1] +
                                                                   exact->half[2] * exact->half[2]) + 10.);
          const hs::Vec3 close = target - d * closeDistance;
          const double closePoint[3] = {close.xCoord, close.yCoord, close.zCoord};
          const double fromClose = hs::distanceToInLoop(*exact, closePoint, dir, hs::kBig);
          const double reference = fromClose >= hs::kBig ? hs::kBig : fromClose + (far - closeDistance);
          auto differs = [&](double answer) {
            return (answer >= hs::kBig) != (reference >= hs::kBig) ||
                   (answer < hs::kBig && std::abs(answer - reference) > 1.e-7 * far);
          };
          // strict: the far-ray test's tolerance, far below any cluster window
          auto differsStrictly = [&](double answer) {
            return (answer >= hs::kBig) != (reference >= hs::kBig) ||
                   (answer < hs::kBig && std::abs(answer - reference) > 1.e-8 + 1.e-14 * far);
          };
          hybridVsNear += differs(mine);
          exactVsNear += differs(theirs);
          const double theirsEmbree = fast ? hs::distanceToIn(*fast, point, dir, hs::kBig) : theirs;
          const double mineEmbree = onEmbree ? hy::distanceToIn(*onEmbree, point, dir, hs::kBig) : mine;
          totals.farEmbree = totals.farEmbree || (fast != nullptr && onEmbree != nullptr);
          by[0] += mine != theirs;
          by[1] += mineEmbree != theirsEmbree;
          by[2] += theirsEmbree != theirs;
          by[3] += mineEmbree != mine;
          by[4] += mine != oracle;
          by[5] += theirs != oracle;
          by[6] += differs(mine);
          by[7] += differs(theirs);
          by[8] += differs(theirsEmbree);
          by[9] += differs(mineEmbree);
          by[10] += differsStrictly(mine);
          by[11] += differsStrictly(theirs);
          by[12] += differsStrictly(theirsEmbree);
          by[13] += differsStrictly(mineEmbree);
        }
        char cell[64];
        std::snprintf(cell, sizeof(cell), " %5ld/%5ld/%5ld|%4ld/%-4ld", hybridVsExact, hybridWrong, exactWrong,
                      hybridVsNear, exactVsNear);
        farLine += cell;
        totals.far[4] += hybridVsNear;
        totals.far[5] += exactVsNear;
        totals.far[0] += hybridWrong;
        totals.far[1] += exactWrong;
        totals.far[2] += farCount;
        totals.far[3] += hybridVsExact;
      }
      farLines.push_back(farLine);
    }
    totals.differ[0] += differIn;
    totals.differ[1] += differOut;
    totals.differ[2] += safetyAbove;
    totals.differ[5] += safetyViolations;
    totals.differ[3] += differCls;
    totals.differ[4] += differCulled;
    totals.candidates[0] += exactCandidates;
    totals.candidates[1] += slabCandidates;
    totals.candidates[2] += hit;

    // timings; each loop stores its answers so nothing is optimised away
    std::vector<double> sink(count);
    auto loop = [&](auto&& query) {
      return timed([&] { for (int i = 0; i < count; ++i) sink[i] = query(i); }, count, passes);
    };
    auto distance = [&](const hs::SurfaceData& data) {
      return loop([&](int i) {
        const double* p = P + 3 * i;
        const double* d = D + 3 * i;
        return cls[i] != int(hepcad::PointClass::Outside) ? hs::distanceToOut(data, p, d, hs::kBig)
                                                         : hs::distanceToIn(data, p, d, hs::kBig);
      });
    };
    hs::gRayCandidateCount = 0;
    const auto rayExact = distance(*exact);
    const double exactRayCandidates = double(hs::gRayCandidateCount) / ((passes + 1) * double(count));
    const auto rayEmbree = fast ? distance(*fast) : std::pair<double, double>{0., 0.};
    hy::gHybridCandidateCount = 0;
    hy::gSlabTestCount = 0;
    const auto rayHybrid = loop([&](int i) {
      const double* p = P + 3 * i;
      const double* d = D + 3 * i;
      return cls[i] != int(hepcad::PointClass::Outside) ? hy::distanceToOut(h, p, d, hs::kBig)
                                                       : hy::distanceToIn(h, p, d, hs::kBig);
    });
    const double hybridRayCandidates = double(hy::gHybridCandidateCount) / ((passes + 1) * double(count));
    // the hybrid's own facet mesh as a mesh solid, on the same rays
    const auto rayMesh = loop([&](int i) {
      const double* p = P + 3 * i;
      const double* d = D + 3 * i;
      return cls[i] != int(hepcad::PointClass::Outside) ? hepcad::mesh::distanceToOut(*h.mesh, p, d)
                                                       : hepcad::mesh::distanceToIn(*h.mesh, p, d, hs::kBig);
    });
    const double hybridSlabTests = double(hy::gSlabTestCount) / ((passes + 1) * double(count));
    const auto safExact = loop([&](int i) { return hs::safety(*exact, P + 3 * i, false); });
    const auto safExactApprox = loop([&](int i) { return hs::safety(*exact, P + 3 * i, true); });
    const auto safHybrid = loop([&](int i) { return hy::safety(h, P + 3 * i); });
    const auto safHybridApprox = loop([&](int i) { return hy::safety(h, P + 3 * i, true); });
    const auto clsExact = loop([&](int i) { return double(int(hs::classify(*exact, P + 3 * i))); });
    const auto clsEmbree =
      fast ? loop([&](int i) { return double(int(hs::classify(*fast, P + 3 * i))); })
           : std::pair<double, double>{0., 0.};
    const auto clsHybrid = loop([&](int i) { return double(int(hy::classify(h, P + 3 * i))); });
    const auto clsCulled = loop([&](int i) { return double(int(hy::classifyCulled(h, P + 3 * i))); });
    // the hybrid with its walks on Embree, on the same points and rays
    std::pair<double, double> rayHybridEmbree{0., 0.};
    std::pair<double, double> clsHybridEmbree{0., 0.};
    if (onEmbree) {
      const hy::HybridData& e = *onEmbree;
      rayHybridEmbree = loop([&](int i) {
        const double* p = P + 3 * i;
        const double* d = D + 3 * i;
        return cls[i] != int(hepcad::PointClass::Outside) ? hy::distanceToOut(e, p, d, hs::kBig)
                                                         : hy::distanceToIn(e, p, d, hs::kBig);
      });
      clsHybridEmbree = loop([&](int i) { return double(int(hy::classify(e, P + 3 * i))); });
    }
    char embreeLine[512];
    std::snprintf(embreeLine, sizeof(embreeLine),
                  "%-32s %9ld %6ld | %7.0f %7.0f %7.0f %7.0f/%-5.0f | %7.0f %7.0f %7.0f %7.0f/%-5.0f", stem.c_str(),
                  embreeQueries, embreeDiffer, rayExact.first, rayEmbree.first, rayHybrid.first,
                  rayHybridEmbree.first, rayHybridEmbree.second, clsExact.first, clsEmbree.first, clsHybrid.first,
                  clsHybridEmbree.first, clsHybridEmbree.second);
    embreeLines.push_back(embreeLine);
    totals.embree[0] += embreeQueries;
    totals.embree[1] += embreeDiffer;
    totals.embreeTime[0] += rayHybridEmbree.first;
    totals.embreeTime[1] += clsHybridEmbree.first;
    std::snprintf(line, sizeof(line),
                  "%-32s %7.0f/%-5.0f %7.0f %7.0f/%-5.0f %5.2f %5.2f %6.1f | %7.0f/%-5.0f %6.0f %6.0f/%-5.0f %6.0f | "
                  "%6.0f/%-5.0f %6.0f %6.0f/%-5.0f %6.0f | %7.0f",
                  stem.c_str(), rayExact.first, rayExact.second, rayEmbree.first, rayHybrid.first, rayHybrid.second,
                  exactRayCandidates, hybridRayCandidates, hybridSlabTests, safExact.first, safExact.second,
                  safExactApprox.first, safHybrid.first, safHybrid.second, safHybridApprox.first, clsExact.first,
                  clsExact.second,
                  clsEmbree.first, clsHybrid.first, clsHybrid.second, clsCulled.first, rayMesh.first);
    timingLines.push_back(line);
    const double t[] = {rayExact.first, rayEmbree.first, rayHybrid.first, safExact.first, safExactApprox.first,
                        safHybrid.first, clsExact.first, clsEmbree.first, clsHybrid.first, clsCulled.first,
                        safHybridApprox.first};
    for (int k = 0; k < 11; ++k) {
      totals.time[k] += t[k];
    }
  }
  std::printf("\n# answers against the exact solid (inDiff/outDiff: ray distances not bit-identical; safAbove: hybrid "
              "safety (exact or approximate) above exact safety, which ignores wire trims of quadrics; viol: above "
              "the nearest in-trim hit of 4000 probe rays, a proven error; ratio: largest hybrid/probe; cls: "
              "classify differs; meshOnly: facet-mesh containment alone differs; band: points "
              "in a slab; share: patches hit / candidates on unbounded rays; cellsEx/cellsHy: free-form cells solved "
              "per ray distance)\n");
  std::printf("%-32s %6s %6s %6s %7s %6s %5s %6s %9s %9s %6s %6s %6s %7s %8s %8s %7s %7s %7s %7s\n", "part", "points",
              "inDiff",
              "outDiff", "maxDiff", "safAbv", "viol", "ratio", "safExact", "safHybrid", "cls", "clsCul", "meshOn",
              "band",
              "shareEx",
              "shareHy", "candEx", "candHy", "cellsEx", "cellsHy");
  for (const auto& line : answerLines) {
    std::printf("%s\n", line.c_str());
  }
  std::printf("TOTAL inDiff %ld outDiff %ld safAbove %ld safViolations %ld cls %ld clsCulled %ld; "
              "share exact %.3f hybrid %.3f\n",
              totals.differ[0], totals.differ[1], totals.differ[2], totals.differ[5], totals.differ[3],
              totals.differ[4],
              totals.candidates[0] ? double(totals.candidates[2]) / totals.candidates[0] : 0.,
              totals.candidates[1] ? double(totals.candidates[2]) / totals.candidates[1] : 0.);
  std::printf("\n# near-surface differential (rays: queried rays, each with distanceToIn, distanceToOut, classify and "
              "safety; dist: ray distances not bit-identical; cls: classify differs; safViol: safety above the probe "
              "bound; band: points inside a slab; beyond: ray distances more than 1e-9 apart)\n"
              "%-32s %7s %7s %7s %7s %7s %7s\n",
              "part", "rays", "dist", "cls", "safViol", "band", "beyond");
  for (const auto& line : nearLines) {
    std::printf("%s\n", line.c_str());
  }
  std::printf("\n# far-ray differential: distanceToIn from 10 m, 30 m, 100 m, 1 km and 10 km at random triangle "
              "points; "
              "answers differing: hybrid from exact BVH / hybrid from exact loop / exact BVH from exact loop | "
              "hybrid / exact BVH from the exact loop started just outside the part\n");
  for (const auto& line : farLines) {
    std::printf("%s\n", line.c_str());
  }
  std::printf("FAR TOTAL rays %ld hybrid vs exact BVH %ld, hybrid vs loop %ld, exact BVH vs loop %ld; against the "
              "loop from just outside: hybrid %ld, exact BVH %ld\n",
              totals.far[2], totals.far[3], totals.far[0], totals.far[1], totals.far[4], totals.far[5]);
  std::printf("\n# far rays by distance, %s; rays per distance %ld\n"
              "# not bit-identical: hyb/ex bvh2, hyb/ex Embree, ex Embree/bvh2, hyb Embree/bvh2, hyb/loop, ex/loop |\n"
              "# against the start near the part (1e-7 far | strict 1e-8 + 1e-14 far): hyb, ex, ex Embree, "
              "hyb Embree\n",
              totals.farEmbree ? "Embree columns measured" : "Embree columns repeat bvh2 (no Embree)",
              totals.far[2] / 5);
  for (int farIndex = 0; farIndex < 5; ++farIndex) {
    const long* by = totals.farBy[farIndex];
    std::printf("FAR %7.0f m %5ld %5ld %5ld %5ld %5ld %5ld | %5ld %5ld %5ld %5ld | %5ld %5ld %5ld %5ld\n",
                kFarDistances[farIndex] / 100., by[0], by[1], by[2], by[3], by[4], by[5], by[6], by[7], by[8], by[9],
                by[10], by[11], by[12], by[13]);
  }
  std::printf("NEAR TOTAL rays %ld dist %ld cls %ld safViol %ld\n", totals.near[0], totals.near[1], totals.near[2],
              totals.near[3]);
  std::printf("\n# ns per call, best/worst of %d passes (ray: distanceToIn outside, distanceToOut inside; cand: exact "
              "patches per ray query; slab: slab tests per hybrid query)\n",
              passes);
  std::printf("%-32s %13s %7s %13s %5s %5s %6s | %13s %6s %12s %6s | %12s %6s %12s %6s | %7s\n", "part", "ray_exact",
              "ray_emb", "ray_hybrid", "candE", "candH", "slab", "saf_exact", "saf_apx", "saf_hybrid", "saf_hapx",
              "cls_exact", "cls_emb",
              "cls_hybrid", "cls_cul", "ray_mesh");
  for (const auto& line : timingLines) {
    std::printf("%s\n", line.c_str());
  }
  std::printf("SUM ray exact %.0f embree %.0f hybrid %.0f | safety exact %.0f approx %.0f hybrid %.0f "
              "hybrid-approx %.0f | classify exact "
              "%.0f embree %.0f hybrid %.0f culled %.0f\n",
              totals.time[0], totals.time[1], totals.time[2], totals.time[3], totals.time[4], totals.time[5],
              totals.time[10], totals.time[6], totals.time[7], totals.time[8], totals.time[9]);
  std::printf("\n# hybrid on Embree (queries: points and rays of all differentials, each with both distances, two "
              "classifies, safety and slab candidates; differ: answers not bit-identical to the bvh v2 hybrid), "
              "ns per call, best of %d passes\n%-32s %9s %6s | %7s %7s %7s %13s | %7s %7s %7s %13s\n",
              passes, "part", "queries", "differ", "ray_ex", "ray_exE", "ray_hy", "ray_hyE", "cls_ex", "cls_exE",
              "cls_hy", "cls_hyE");
  for (const auto& line : embreeLines) {
    std::printf("%s\n", line.c_str());
  }
  std::printf("EMBREE TOTAL queries %ld differ %ld | SUM ray exact %.0f exact-embree %.0f hybrid %.0f hybrid-embree "
              "%.0f | classify exact %.0f exact-embree %.0f hybrid %.0f hybrid-embree %.0f\n",
              totals.embree[0], totals.embree[1], totals.time[0], totals.time[1], totals.time[2], totals.embreeTime[0],
              totals.time[6], totals.time[7], totals.time[8], totals.embreeTime[1]);
  return 0;
}
