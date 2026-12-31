// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Times the surface kernels on bvh v2 and on Embree, classify by parity and the safety, per surface solid of a converted folder; compares their answers.
// HEPCAD_BENCH_DUMP=<file> writes every bvh v2 answer in hex, to compare builds point by point.

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/core/SurfaceKernels.h"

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
#include <vector>

namespace hs = hepcad::surface;

namespace
{
template <typename F>
double nanosecondsPerCall(F&& work, int count)
{
  const auto start = std::chrono::steady_clock::now();
  work();
  return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start).count() / count;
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
} // namespace

int main(int argc, char** argv)
{
  if (argc < 2) {
    std::fprintf(stderr, "Usage: %s <converted folder> [points]\n", argv[0]);
    return 2;
  }
  const int count = argc > 2 ? std::stoi(argv[2]) : 20000;
  std::vector<std::filesystem::path> files;
  for (const auto& entry : std::filesystem::directory_iterator(argv[1])) {
    const std::string name = entry.path().filename().string();
    if (name.rfind("surfaces_", 0) == 0 && entry.path().extension() == ".bin") {
      files.push_back(entry.path());
    }
  }
  std::sort(files.begin(), files.end());
  new TGeoManager("bench", "bench");
  FILE* dump = std::getenv("HEPCAD_BENCH_DUMP") ? std::fopen(std::getenv("HEPCAD_BENCH_DUMP"), "w") : nullptr;
  std::printf("%-40s %6s %6s %9s %9s %9s %9s %9s %9s %9s %9s %8s %8s %7s %9s %9s %7s\n", "part", "surfs", "boxes",
              "in_bvh2", "in_embree", "out_bvh2", "out_embree", "cls_bvh2", "cls_embree", "clsC_embr", "clsP_bvh2",
              "cand_bv2", "cand_emb", "differ", "saf_bvh2", "saf_mean", "hit_shr");
  for (const auto& file : files) {
    const auto plain = load(file, "bvh2");
    const auto fast = load(file, "embree");
    if (!plain || !fast || !fast->GetSurfaceData() || !fast->GetSurfaceData()->embree) {
      continue;
    }
    const hs::SurfaceData& a = *plain->GetSurfaceData();
    // b: Embree rays with bvh v2 containment; c: Embree for both
    hs::SurfaceBuildOptions options = fast->GetSurfaceData()->options;
    options.embreeContaining = false;
    const auto raysOnly = hs::buildSurfaceData(fast->GetSurfaceData()->surfaces, plain->GetModelTolerance(), options);
    const hs::SurfaceData& b = *raysOnly;
    options.embreeContaining = true;
    const auto c = hs::buildSurfaceData(b.surfaces, plain->GetModelTolerance(), options);
    // points in the union of the surfaces' own bounds, which do not depend on the cover boxes, so builds compare
    hs::Vec3 lower{hs::kBig, hs::kBig, hs::kBig};
    hs::Vec3 upper{-hs::kBig, -hs::kBig, -hs::kBig};
    for (const auto& surface : a.surfaces) {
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
    // every answer on bvh v2, in hex, for comparing builds
    if (dump != nullptr) {
      for (int i = 0; i < count; ++i) {
        const double* p = &points[3 * i];
        const double* d = &dirs[3 * i];
        std::fprintf(dump, "%s %d %a %a %d %a\n", file.stem().c_str(), i, hs::distanceToIn(a, p, d, hs::kBig),
                     hs::distanceToOut(a, p, d, hs::kBig), int(hs::classify(a, p)), hs::safety(a, p, false));
      }
    }
    std::vector<char> inside(count);
    for (int i = 0; i < count; ++i) {
      inside[i] = hs::classify(a, &points[3 * i]) != hepcad::PointClass::Outside;
    }
    std::vector<double> ra(count), rb(count);
    int differ = 0;
    // times one query on both backends; the first pass warms the caches, the second is kept
    auto timeBoth = [&](auto&& query, double& ta, double& tb, long long& ca, long long& cb) {
      for (int pass = 0; pass < 2; ++pass) {
        hs::gRayCandidateCount = 0;
        ta = nanosecondsPerCall([&] { for (int i = 0; i < count; ++i) ra[i] = query(a, i); }, count);
        ca = hs::gRayCandidateCount;
        hs::gRayCandidateCount = 0;
        tb = nanosecondsPerCall([&] { for (int i = 0; i < count; ++i) rb[i] = query(b, i); }, count);
        cb = hs::gRayCandidateCount;
      }
      for (int i = 0; i < count; ++i) {
        differ += ra[i] != rb[i];
      }
    };
    double inA, inB, outA, outB, clsA, clsB;
    long long inCa, inCb, outCa, outCb, unusedA, unusedB;
    timeBoth([&](const hs::SurfaceData& m, int i) {
      return inside[i] ? 0. : hs::distanceToIn(m, &points[3 * i], &dirs[3 * i], hs::kBig); }, inA, inB, inCa, inCb);
    timeBoth([&](const hs::SurfaceData& m, int i) {
      return inside[i] ? hs::distanceToOut(m, &points[3 * i], &dirs[3 * i], hs::kBig) : 0.; }, outA, outB, outCa, outCb);
    timeBoth([&](const hs::SurfaceData& m, int i) { return double(int(hs::classify(m, &points[3 * i]))); }, clsA, clsB,
             unusedA, unusedB);
    const double clsC = nanosecondsPerCall(
      [&] {
        for (int i = 0; i < count; ++i) {
          rb[i] = double(int(hs::classify(*c, &points[3 * i])));
        }
      },
      count);
    for (int i = 0; i < count; ++i) {
      differ += rb[i] != ra[i];
    }
    // classify by parity on bvh v2, the containment before the first-hit one
    double clsP = 0.;
    hs::gFirstHitContainment = false;
    for (int pass = 0; pass < 2; ++pass) {
      clsP = nanosecondsPerCall(
        [&] {
          for (int i = 0; i < count; ++i) {
            rb[i] = double(int(hs::classify(a, &points[3 * i])));
          }
        },
        count);
    }
    hs::gFirstHitContainment = true;
    for (int i = 0; i < count; ++i) {
      differ += rb[i] != ra[i];
    }
    // the safety on bvh v2, and its mean value, which a tighter patch distance raises
    double safA = 0.;
    for (int pass = 0; pass < 2; ++pass) {
      safA = nanosecondsPerCall(
        [&] {
          for (int i = 0; i < count; ++i) {
            ra[i] = hs::safety(a, &points[3 * i], false);
          }
        },
        count);
    }
    double safMean = 0.;
    for (int i = 0; i < count; ++i) {
      safMean += ra[i] / count;
    }
    // the share of ray candidates (surfaces whose boxes an unbounded ray crosses) that the ray hits, on a subset
    long candidates = 0;
    long hit = 0;
    std::vector<hs::RayHit> hits;
    for (int i = 0; i < std::min(count, 2000); ++i) {
      candidates += std::max(0, hs::countRayCandidates(a, &points[3 * i], &dirs[3 * i]));
      const hs::Vec3 p{points[3 * i], points[3 * i + 1], points[3 * i + 2]};
      const hs::Vec3 d{dirs[3 * i], dirs[3 * i + 1], dirs[3 * i + 2]};
      for (const auto& surface : a.surfaces) {
        hits.clear();
        surface->appendIntersections(p, d, -hs::kRayTolerance, hs::kBig, hits);
        hit += !hits.empty();
      }
    }
    std::printf("%-40s %6zu %6zu %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f %8.2f %8.2f %7d %9.1f %9.4f %7.3f\n",
                file.stem().c_str(), a.surfaces.size(), a.primitiveSurface.size(), inA, inB, outA, outB, clsA, clsB, clsC, clsP,
                double(inCa + outCa) / count, double(inCb + outCb) / count, differ, safA, safMean,
                candidates > 0 ? double(hit) / candidates : 0.);
  }
  if (dump != nullptr) {
    std::fclose(dump);
  }
  return 0;
}
