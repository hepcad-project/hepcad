// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Times the mesh's containment tests on every facet file of a converted folder: parity, first hit, winding number,
// and the crossing check at build.

#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/core/MeshCrossings.h"
#include "hepcad/core/MeshKernels.h"

#include "TGeoManager.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <random>
#include <string>
#include <vector>

using namespace hepcad::mesh;

namespace
{
template <typename F>
double nanosecondsPerCall(F&& work, int count)
{
  const auto start = std::chrono::steady_clock::now();
  work();
  return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start).count() / count;
}
} // namespace

int main(int argc, char** argv)
{
  if (argc < 2) {
    std::fprintf(stderr, "Usage: %s <converted folder> [points]\n", argv[0]);
    return 2;
  }
  const int count = argc > 2 ? std::stoi(argv[2]) : 100000;
  std::vector<std::filesystem::path> files;
  for (const auto& entry : std::filesystem::directory_iterator(argv[1])) {
    const std::string name = entry.path().filename().string();
    if (name.rfind("facets_", 0) == 0 && entry.path().extension() == ".bin") {
      files.push_back(entry.path());
    }
  }
  std::sort(files.begin(), files.end());
  new TGeoManager("bench", "bench");
  std::printf("%-40s %8s %8s %10s %10s %7s %7s %8s %9s %8s %9s %10s %10s %10s %8s %6s\n", "part", "facets", "inside%",
              "parity_ns", "first_ns", "speedup", "differ", "retries", "fallbacks", "crossing", "check_ms", "winding_ns",
              "contains_ns", "twodir_ns", "changed", "votes");
  for (const auto& file : files) {
    hepcad::HEPCadTessellated solid(file.stem().c_str());
    if (!hepcad::LoadFacetSolid(file.string(), solid)) {
      continue;
    }
    solid.CloseShape(true, true, false);
    const MeshData& m = *solid.GetMeshData();
    // the same random points in the part's box for both methods
    std::mt19937_64 engine(1);
    std::uniform_real_distribution<double> unit(-1., 1.);
    std::vector<double> points(3 * size_t(count));
    for (int i = 0; i < count; ++i) {
      for (int k = 0; k < 3; ++k) {
        points[3 * i + k] = m.origin[k] + m.half[k] * unit(engine);
      }
    }
    std::vector<char> parity(count), first(count);
    // an untimed pass warms the caches and the per-thread stacks
    for (int i = 0; i < std::min(count, 1000); ++i) {
      parity[i] = containsByParity(m, &points[3 * i]);
      first[i] = containsByFirstHit(m, &points[3 * i]);
    }
    gContainsRetryCount = gContainsFallbackCount = 0;
    const double parityNs = nanosecondsPerCall(
      [&] {
        for (int i = 0; i < count; ++i) {
          parity[i] = containsByParity(m, &points[3 * i]);
        }
      },
      count);
    const double firstNs = nanosecondsPerCall(
      [&] {
        for (int i = 0; i < count; ++i) {
          first[i] = containsByFirstHit(m, &points[3 * i]);
        }
      },
      count);
    const long long retries = gContainsRetryCount, fallbacks = gContainsFallbackCount;
    std::vector<char> winding(count), chosen(count), twoDirections(count);
    gContainsWindingVoteCount = 0;
    const double windingNs = nanosecondsPerCall(
      [&] {
        for (int i = 0; i < count; ++i) {
          winding[i] = containsByWinding(m, &points[3 * i]);
        }
      },
      count);
    const long long votes = gContainsWindingVoteCount;
    const double containsNs = nanosecondsPerCall(
      [&] {
        for (int i = 0; i < count; ++i) {
          chosen[i] = contains(m, &points[3 * i]);
        }
      },
      count);
    // the alternative of confirming every first hit along a second direction, on every mesh
    const auto& directions = detail::firstHitDirections();
    const double twoDirectionsNs = nanosecondsPerCall(
      [&] {
        for (int i = 0; i < count; ++i) {
          if (!boxContains(m, &points[3 * i])) {
            twoDirections[i] = 0;
            continue;
          }
          const auto a = detail::firstHitAlong(m, &points[3 * i], directions[0].data());
          const auto b = detail::firstHitAlong(m, &points[3 * i], directions[1].data());
          twoDirections[i] = a == b && a == detail::FirstHit::Inside;
        }
      },
      count);
    std::vector<hepcad::meshcheck::Point> corners(m.vertices.size());
    for (size_t v = 0; v < m.vertices.size(); ++v) {
      corners[v] = {m.vertices[v].x, m.vertices[v].y, m.vertices[v].z};
    }
    size_t pairs = 0;
    const hepcad::meshcheck::CrossingSearch search{.samePositionShares = true, .boxesOverlap = true};
    const double checkMs =
      nanosecondsPerCall([&] { pairs = hepcad::meshcheck::findCrossings(corners, m.triangles, search).size(); }, 1) *
      1.e-6;
    int differ = 0, inside = 0, changed = 0;
    for (int i = 0; i < count; ++i) {
      differ += parity[i] != first[i];
      inside += chosen[i];
      changed += chosen[i] != first[i];
    }
    std::printf("%-40s %8zu %7.1f%% %10.1f %10.1f %7.2f %7d %8lld %9lld %8zu %9.1f %10.1f %10.1f %10.1f %8d %6lld\n",
                file.stem().c_str(), m.triangles.size(), 100. * inside / count, parityNs, firstNs, parityNs / firstNs,
                differ, retries, fallbacks, pairs, checkMs, windingNs, containsNs, twoDirectionsNs, changed, votes);
  }
  return 0;
}
