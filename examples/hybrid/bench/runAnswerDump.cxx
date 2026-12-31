// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Every answer of the exact, mesh and hybrid solids, on bvh v2 and Embree, at near-surface, inside and nearby queries
// of each part of a converted folder, printed exactly (%a) so that two builds can be compared bit for bit.
// The queries are written to <query dir>/<part>.q on the first run and read back on later ones, so that every build
// answers the very same doubles whatever its compiler does with the arithmetic that made them.

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/core/MeshKernels.h"
#include "hepcad/hybrid/HybridSidecar.h"

#include "TGeoManager.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace fs = std::filesystem;
namespace hs = hepcad::surface;
namespace hm = hepcad::mesh;
namespace hy = hepcad::hybrid;

namespace
{
using Query = std::array<double, 6>;

std::unique_ptr<hepcad::HEPCadSurfaceSolid> loadExact(const fs::path& file, const char* accel)
{
  auto solid = std::make_unique<hepcad::HEPCadSurfaceSolid>(file.stem().c_str());
  if (!hepcad::LoadSurfaceSolid(file.string(), *solid)) {
    return nullptr;
  }
  solid->SetAccel(accel);
  solid->CloseShape(false);
  return solid;
}

std::unique_ptr<hepcad::HEPCadTessellated> loadMesh(const fs::path& file, const char* accel)
{
  auto solid = std::make_unique<hepcad::HEPCadTessellated>(file.stem().c_str());
  if (!hepcad::LoadFacetSolid(file.string(), *solid)) {
    return nullptr;
  }
  solid->SetMeshAccel(accel);
  solid->CloseShape(true, true, false);
  return solid;
}

/// Near-surface queries at triangle corners, edge midpoints and centroids, offset by 0 to 0.1 cm, a third of them aimed
/// nearly along the triangle, then points in the box and points within 1.5 half-diagonals of its centre, each with a
/// random direction. Kept out of line so that it is compiled alike in every build.
[[gnu::noinline]] std::vector<Query> makeQueries(const hm::MeshData& m, int count)
{
  std::mt19937_64 engine(7);
  std::uniform_real_distribution<double> symmetric(-1., 1.);
  std::uniform_int_distribution<size_t> pick(0, m.triangles.size() - 1);
  auto randomUnit = [&] {
    std::array<double, 3> v;
    double n = 0.;
    do {
      v = {symmetric(engine), symmetric(engine), symmetric(engine)};
      n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    } while (n < 1.e-3 || n > 1.);
    return std::array<double, 3>{v[0] / n, v[1] / n, v[2] / n};
  };
  const double scales[] = {0., 1.e-7, 1.e-5, 2.e-4, 5.e-4, 1.e-3, 1.e-2, 0.1};
  std::vector<Query> queries;
  for (int i = 0; i < count; ++i) {
    const auto& t = m.triangles[pick(engine)];
    const auto& a = m.vertices[t[0]];
    const auto& b = m.vertices[t[1]];
    const auto& c = m.vertices[t[2]];
    const int where = i % 4;
    const double w[3] = {where == 0 ? 1. : where == 2 ? 1. / 3. : where == 1 ? 0.5 : 0.,
                         where == 1 ? 0.5 : where == 2 ? 1. / 3. : where == 3 ? 0.5 : 0.,
                         where == 2 ? 1. / 3. : where == 3 ? 0.5 : 0.};
    const auto offset = randomUnit();
    const double s = scales[i % 8];
    auto d = randomUnit();
    if (i % 3 == 0) {
      // nearly along the triangle, as the near-surface differential of hepcad-hybrid-bench
      const double e1[3] = {b.x - a.x, b.y - a.y, b.z - a.z};
      const double e2[3] = {c.x - a.x, c.y - a.y, c.z - a.z};
      double n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]};
      const double length = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      if (length > 0.) {
        const double along = (d[0] * n[0] + d[1] * n[1] + d[2] * n[2]) / (length * length);
        const double lift = 1.e-3 * symmetric(engine) / length;
        double t[3];
        for (int k = 0; k < 3; ++k) {
          t[k] = d[k] - n[k] * along + n[k] * lift;
        }
        const double tl = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
        d = {t[0] / tl, t[1] / tl, t[2] / tl};
      }
    }
    queries.push_back({w[0] * a.x + w[1] * b.x + w[2] * c.x + s * offset[0],
                       w[0] * a.y + w[1] * b.y + w[2] * c.y + s * offset[1],
                       w[0] * a.z + w[1] * b.z + w[2] * c.z + s * offset[2], d[0], d[1], d[2]});
  }
  const double radius = std::sqrt(m.half[0] * m.half[0] + m.half[1] * m.half[1] + m.half[2] * m.half[2]);
  for (int i = 0; i < count / 2; ++i) {
    const auto d = randomUnit();
    const bool inBox = i % 2 == 0;
    Query q{};
    for (int k = 0; k < 3; ++k) {
      q[k] = m.origin[k] + (inBox ? m.half[k] : 1.5 * radius / std::sqrt(3.)) * symmetric(engine);
      q[k + 3] = d[k];
    }
    queries.push_back(q);
  }
  return queries;
}

std::vector<Query> queriesFor(const fs::path& file, const hm::MeshData& m, int count)
{
  std::vector<Query> queries;
  if (std::ifstream in{file, std::ios::binary}) {
    in.seekg(0, std::ios::end);
    queries.resize(size_t(in.tellg()) / sizeof(Query));
    in.seekg(0);
    in.read(reinterpret_cast<char*>(queries.data()), std::streamsize(queries.size() * sizeof(Query)));
    return queries;
  }
  queries = makeQueries(m, count);
  std::ofstream out{file, std::ios::binary};
  out.write(reinterpret_cast<const char*>(queries.data()), std::streamsize(queries.size() * sizeof(Query)));
  return queries;
}

void put(FILE* out, double value)
{
  std::fprintf(out, " %a", value);
}
} // namespace

int main(int argc, char** argv)
{
  if (argc < 4) {
    std::fprintf(stderr, "Usage: %s <converted folder> <query dir> <output> [near queries per part]\n", argv[0]);
    return 2;
  }
  const fs::path folder = argv[1];
  const fs::path queryDir = argv[2];
  const int count = argc > 4 ? std::stoi(argv[4]) : 20000;
  fs::create_directories(queryDir);
  FILE* out = std::fopen(argv[3], "w");
  if (out == nullptr) {
    return 1;
  }
  std::vector<fs::path> files;
  for (const auto& entry : fs::directory_iterator(folder)) {
    const std::string name = entry.path().filename().string();
    if (name.rfind("facets_", 0) == 0 && entry.path().extension() == ".bin") {
      files.push_back(entry.path());
    }
  }
  std::sort(files.begin(), files.end());
  new TGeoManager("dump", "dump");
  std::fprintf(out, "# part index | mesh bvh2: in out cls safety approx normal | mesh embree: in out cls | "
                    "exact bvh2: in out cls safety approx normal | exact embree: in out cls | "
                    "hybrid bvh2: in out cls culled safety approx | hybrid embree: in out cls\n");
  for (const auto& facets : files) {
    const std::string stem = facets.stem().string().substr(std::string("facets_").size());
    const auto mesh = loadMesh(facets, "bvh2");
    const auto meshEmbree = loadMesh(facets, "embree");
    if (!mesh || !mesh->GetMeshData() || mesh->GetMeshData()->triangles.empty()) {
      continue;
    }
    const hm::MeshData& m = *mesh->GetMeshData();
    const hm::MeshData* me = meshEmbree ? meshEmbree->GetMeshData().get() : nullptr;
    const fs::path surfaces = folder / ("surfaces_" + stem + ".bin");
    const auto exact = fs::exists(surfaces) ? loadExact(surfaces, "bvh2") : nullptr;
    const auto exactEmbree = fs::exists(surfaces) ? loadExact(surfaces, "embree") : nullptr;
    const hs::SurfaceData* e = exact && exact->GetSurfaceData() ? exact->GetSurfaceData().get() : nullptr;
    const hs::SurfaceData* ee =
      exactEmbree && exactEmbree->GetSurfaceData() ? exactEmbree->GetSurfaceData().get() : nullptr;
    std::shared_ptr<const hy::HybridData> hybrid;
    std::shared_ptr<const hy::HybridData> hybridEmbree;
    if (e != nullptr && fs::exists(folder / ("hybrid_" + stem + ".bin"))) {
      hy::HybridBuildOptions options;
      options.accel = hepcad::Accel::Bvh2;
      hybrid = hy::loadHybridFor(surfaces.string(), exact->GetSurfaceData(), options);
      options.accel = hepcad::Accel::Embree;
      hybridEmbree = hy::loadHybridFor(surfaces.string(), exact->GetSurfaceData(), options);
    }
    const auto queries = queriesFor(queryDir / (stem + ".q"), m, count);
    for (size_t i = 0; i < queries.size(); ++i) {
      const double* p = queries[i].data();
      const double* d = queries[i].data() + 3;
      double n[3];
      std::fprintf(out, "%s %zu |", stem.c_str(), i);
      put(out, hm::distanceToIn(m, p, d, hm::kBig));
      put(out, hm::distanceToOut(m, p, d));
      put(out, double(int(hm::classify(m, p, 1.e-9))));
      put(out, hm::safety<false>(m, p, false));
      put(out, hm::safety<true>(m, p, true));
      hm::normal(m, p, d, n);
      put(out, n[0]);
      put(out, n[1]);
      put(out, n[2]);
      std::fprintf(out, " |");
      if (me != nullptr) {
        put(out, hm::distanceToIn(*me, p, d, hm::kBig));
        put(out, hm::distanceToOut(*me, p, d));
        put(out, double(int(hm::classify(*me, p, 1.e-9))));
      }
      std::fprintf(out, " |");
      if (e != nullptr) {
        put(out, hs::distanceToIn(*e, p, d, hs::kBig));
        put(out, hs::distanceToOut(*e, p, d, hs::kBig));
        put(out, double(int(hs::classify(*e, p))));
        put(out, hs::safety(*e, p, false));
        put(out, hs::safety(*e, p, true));
        hs::normal(*e, p, d, n);
        put(out, n[0]);
        put(out, n[1]);
        put(out, n[2]);
      }
      std::fprintf(out, " |");
      if (ee != nullptr) {
        put(out, hs::distanceToIn(*ee, p, d, hs::kBig));
        put(out, hs::distanceToOut(*ee, p, d, hs::kBig));
        put(out, double(int(hs::classify(*ee, p))));
      }
      std::fprintf(out, " |");
      if (hybrid) {
        put(out, hy::distanceToIn(*hybrid, p, d, hs::kBig));
        put(out, hy::distanceToOut(*hybrid, p, d, hs::kBig));
        put(out, double(int(hy::classify(*hybrid, p))));
        put(out, double(int(hy::classifyCulled(*hybrid, p))));
        put(out, hy::safety(*hybrid, p, false));
        put(out, hy::safety(*hybrid, p, true));
      }
      std::fprintf(out, " |");
      if (hybridEmbree) {
        put(out, hy::distanceToIn(*hybridEmbree, p, d, hs::kBig));
        put(out, hy::distanceToOut(*hybridEmbree, p, d, hs::kBig));
        put(out, double(int(hy::classify(*hybridEmbree, p))));
      }
      std::fprintf(out, "\n");
    }
  }
  std::fclose(out);
  return 0;
}
