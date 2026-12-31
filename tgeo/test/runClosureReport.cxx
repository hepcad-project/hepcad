// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Prints what CloseShape() found out about each exact solid of a converted folder, and how long it took.
// The numbers are printed in full precision so that two versions of the kernel can be compared with diff.
//
// hepcad-closure-report <converted folder> [--times]

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"

#include "TGeoManager.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

int main(int argc, char** argv)
{
  if (argc < 2) {
    std::fprintf(stderr, "Usage: %s <converted folder> [--times]\n", argv[0]);
    return 2;
  }
  const bool times = argc > 2 && std::string(argv[2]) == "--times";
  std::vector<std::filesystem::path> files;
  for (const auto& entry : std::filesystem::directory_iterator(argv[1])) {
    const std::string name = entry.path().filename().string();
    if (name.rfind("surfaces_", 0) == 0 && entry.path().extension() == ".bin") {
      files.push_back(entry.path());
    }
  }
  std::sort(files.begin(), files.end());
  new TGeoManager("closure", "closure");
  double total = 0.;
  for (const auto& file : files) {
    hepcad::HEPCadSurfaceSolid solid(file.stem().c_str());
    if (!hepcad::LoadSurfaceSolid(file.string(), solid)) {
      std::printf("%s: does not load\n", file.filename().c_str());
      continue;
    }
    const auto start = std::chrono::steady_clock::now();
    solid.CloseShape(false);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    total += seconds;
    using Solid = hepcad::HEPCadSurfaceSolid;
    std::printf("%s: faces %d, %s, rims %d matched %d boundary %d nonmanifold %d reversed %d, isolation %.17g, "
                "resolution %.17g, length %.17g unmatched %.17g, capacity %.17g, box %.17g %.17g %.17g",
                file.filename().c_str(), solid.GetNsurfaces(), Solid::GetNavigationReliabilityName(solid.GetNavigationReliability()),
                solid.GetRimCount(), solid.GetMatchedRimCount(), solid.GetBoundaryRimCount(), solid.GetNonManifoldRimCount(),
                solid.GetReversedRimCount(), solid.GetMaxRimIsolation(), solid.GetRimChordResolution(), solid.GetTotalRimLength(),
                solid.GetUnmatchedRimLength(), solid.Capacity(), solid.GetDX(), solid.GetDY(), solid.GetDZ());
    if (times) {
      std::printf(", %.2f s", seconds);
    }
    std::printf("\n");
  }
  if (times) {
    std::printf("total %.1f s for %zu solids\n", total, files.size());
  }
  return 0;
}
