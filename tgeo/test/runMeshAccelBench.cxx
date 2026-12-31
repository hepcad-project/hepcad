// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Times the mesh kernels on bvh v2 and on Embree, per part of a converted folder, and compares their answers.

#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/core/MeshKernels.h"

#include "TGeoManager.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <random>
#include <string>
#include <vector>

using namespace hepcad;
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

std::unique_ptr<hepcad::HEPCadTessellated> load(const std::filesystem::path& file, const char* accel)
{
  auto solid = std::make_unique<hepcad::HEPCadTessellated>(file.stem().c_str());
  if (!hepcad::LoadFacetSolid(file.string(), *solid)) {
    return nullptr;
  }
  solid->SetMeshAccel(accel);
  solid->CloseShape(true, true, false);
  return solid;
}

/// The same mesh data on Embree, with or without Embree serving the containment queries.
std::shared_ptr<const MeshData> onEmbree(const MeshData& m, bool containing)
{
  MeshBuildOptions options = m.options;
  options.accel = Accel::Embree;
  options.embreeContaining = containing;
  return buildMesh(m.vertices, m.triangles, m.normals, options);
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
  std::printf("%-40s %8s %9s %9s %9s %9s %9s %9s %9s %9s %9s %7s\n", "part", "facets", "in_bvh2", "in_embree",
              "out_bvh2", "out_embree", "con_bvh2", "con_embree", "cls_bvh2", "cls_embree", "clsC_embr", "differ");
  for (const auto& file : files) {
    const auto plain = load(file, "bvh2");
    const auto fast = load(file, "embree");
    if (!plain || !fast || !fast->GetMeshData()->embree) {
      continue;
    }
    const MeshData& a = *plain->GetMeshData();
    // b: Embree rays with bvh v2 containment; c: Embree for both
    const auto raysOnly = onEmbree(*fast->GetMeshData(), false);
    const MeshData& b = *raysOnly;
    const auto c = onEmbree(b, true);
    std::mt19937_64 engine(1);
    std::uniform_real_distribution<double> unit(-1., 1.);
    std::vector<double> points(3 * size_t(count)), dirs(3 * size_t(count));
    for (int i = 0; i < count; ++i) {
      double norm = 0.;
      for (int k = 0; k < 3; ++k) {
        points[3 * i + k] = a.origin[k] + a.half[k] * unit(engine);
        dirs[3 * i + k] = unit(engine);
        norm += dirs[3 * i + k] * dirs[3 * i + k];
      }
      for (int k = 0; k < 3; ++k) {
        dirs[3 * i + k] /= std::sqrt(norm);
      }
    }
    std::vector<char> inside(count);
    for (int i = 0; i < count; ++i) {
      inside[i] = contains(a, &points[3 * i]);
    }
    std::vector<double> ra(count), rb(count);
    int differ = 0;
    auto timeBoth = [&](auto&& query, double& ta, double& tb) {
      for (int pass = 0; pass < 2; ++pass) { // the first pass warms the caches, the second is kept
        const double t1 = nanosecondsPerCall([&] { for (int i = 0; i < count; ++i) ra[i] = query(a, i); }, count);
        const double t2 = nanosecondsPerCall([&] { for (int i = 0; i < count; ++i) rb[i] = query(b, i); }, count);
        ta = t1;
        tb = t2;
      }
      for (int i = 0; i < count; ++i) {
        differ += ra[i] != rb[i];
      }
    };
    double inA, inB, outA, outB, conA, conB, clsA, clsB;
    timeBoth([&](const MeshData& m, int i) { return inside[i] ? 0. : distanceToIn(m, &points[3 * i], &dirs[3 * i], kBig); }, inA, inB);
    timeBoth([&](const MeshData& m, int i) { return inside[i] ? distanceToOut(m, &points[3 * i], &dirs[3 * i]) : 0.; }, outA, outB);
    timeBoth([&](const MeshData& m, int i) { return double(contains(m, &points[3 * i])); }, conA, conB);
    timeBoth([&](const MeshData& m, int i) { return double(int(classify(m, &points[3 * i], 1.e-9))); }, clsA, clsB);
    const double clsC = nanosecondsPerCall(
      [&] {
        for (int i = 0; i < count; ++i) {
          rb[i] = double(int(classify(*c, &points[3 * i], 1.e-9)));
        }
      },
      count);
    for (int i = 0; i < count; ++i) {
      differ += rb[i] != ra[i];
    }
    std::printf("%-40s %8zu %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %7d\n", file.stem().c_str(),
                a.triangles.size(), inA, inB, outA, outB, conA, conB, clsA, clsB, clsC, differ);
  }
  return 0;
}
