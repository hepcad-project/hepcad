// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid against the exact solid on the OCCT oracle's own queries of one part: the points, rays and X-ray
// raster of occtOracle.py and xrayOracle.py, each answer of both solids compared, and both scored the same plain
// way against OCCT's answers. Usage: hepcad-hybrid-oracle-diff <surfaces_part.bin> <oracle dir> [json out]

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/hybrid/HybridSidecar.h"

#include "TGeoManager.h"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{
/// The crossings of a ray up to tmax, from its origin's class, by alternate distances to in and to out.
template <typename In, typename Out>
std::vector<double> crossings(bool startInside, const double* o, const double* d, double tmax, In&& in, Out&& out)
{
  std::vector<double> list;
  bool inside = startInside;
  double t = 0.;
  for (int k = 0; k < 400; ++k) {
    const double p[3] = {o[0] + d[0] * t, o[1] + d[1] * t, o[2] + d[2] * t};
    const double step = inside ? out(p, d) : in(p, d);
    if (!(step < hs::kBig) || t + step > tmax) {
      break;
    }
    t += step;
    list.push_back(t);
    inside = !inside;
  }
  return list;
}
} // namespace

int main(int argc, char** argv)
{
  if (argc < 3) {
    std::fprintf(stderr, "Usage: %s <surfaces_part.bin> <oracle dir> [json out]\n", argv[0]);
    return 2;
  }
  const fs::path surfaces = argv[1];
  const fs::path dir = argv[2];
  new TGeoManager("oraclediff", "oraclediff");
  hepcad::HEPCadSurfaceSolid solid(surfaces.stem().c_str());
  if (!hepcad::LoadSurfaceSolid(surfaces.string(), solid)) {
    std::fprintf(stderr, "cannot load %s\n", surfaces.c_str());
    return 1;
  }
  solid.CloseShape(false);
  const auto exact = solid.GetSurfaceData();
  hy::HybridBuildOptions walks;
  walks.accel = hy::hybridAccelFromEnvironment();
  const auto hybrid = hy::loadHybridFor(surfaces.string(), exact, walks);
  if (!hybrid) {
    std::fprintf(stderr, "no hybrid sidecar for %s\n", surfaces.c_str());
    return 1;
  }
  json samples, answers, rays;
  std::ifstream(dir / "samples_adhoc.json") >> samples;
  std::ifstream(dir / "answers_adhoc.json") >> answers;
  std::ifstream(dir / "xrays_adhoc.json") >> rays;
  const double tolerance = answers.value("tolerance", 1.e-6);
  json out;
  out["part"] = surfaces.stem().string();
  // points: classify and safety of both solids, and both against OCCT
  long classifyDiffer = 0, safetyDiffer = 0, points = 0;
  long containsWrong[2] = {}, safetyAbove[2] = {};
  for (const auto& [category, list] : samples["points"].items()) {
    for (size_t i = 0; i < list.size(); ++i) {
      const double p[3] = {list[i][0], list[i][1], list[i][2]};
      ++points;
      const auto e = hs::classify(*exact, p);
      const auto h = hy::classify(*hybrid, p);
      classifyDiffer += e != h;
      const double se = hs::safety(*exact, p, false);
      const double sh = hy::safety(*hybrid, p);
      safetyDiffer += se != sh;
      // OCCT leaves an answer null where it could not decide; such a query is not scored
      if (answers["contains"].contains(category) && answers["contains"][category][i].is_number()) {
        const bool occtInside = answers["contains"][category][i].get<int>() != 0;
        containsWrong[0] += (e == hepcad::PointClass::Inside) != occtInside && e != hepcad::PointClass::Surface;
        containsWrong[1] += (h == hepcad::PointClass::Inside) != occtInside && h != hepcad::PointClass::Surface;
      }
      if (answers["safetyUpperBound"].contains(category) && answers["safetyUpperBound"][category][i].is_number()) {
        const double bound = answers["safetyUpperBound"][category][i].get<double>();
        safetyAbove[0] += se > bound + tolerance;
        safetyAbove[1] += sh > bound + tolerance;
      }
    }
  }
  // rays: the distance each solid gives from outside and from inside, and both against OCCT
  long rayDiffer = 0, rayBeyond = 0, rayCount = 0;
  long rayWrong[2] = {};
  for (const auto& [category, list] : samples["rays"].items()) {
    const bool inside = category == "inside";
    const char* key = inside ? "distFromInside" : "distFromOutside";
    for (size_t i = 0; i < list.size(); ++i) {
      const double o[3] = {list[i]["o"][0], list[i]["o"][1], list[i]["o"][2]};
      const double d[3] = {list[i]["d"][0], list[i]["d"][1], list[i]["d"][2]};
      ++rayCount;
      const double e = inside ? hs::distanceToOut(*exact, o, d, hs::kBig) : hs::distanceToIn(*exact, o, d, hs::kBig);
      const double h = inside ? hy::distanceToOut(*hybrid, o, d, hs::kBig) : hy::distanceToIn(*hybrid, o, d, hs::kBig);
      rayDiffer += e != h;
      rayBeyond += std::abs(e - h) > 1.e-9 * std::max(1., std::abs(e));
      if (answers[key].contains(category) && answers[key][category][i].is_number()) {
        const double occt = answers[key][category][i].get<double>();
        auto wrong = [&](double v) {
          return (v >= 1.e29) != (occt >= 1.e29) || (v < 1.e29 && std::abs(v - occt) > 10. * tolerance);
        };
        rayWrong[0] += wrong(e);
        rayWrong[1] += wrong(h);
      }
    }
  }
  // the X-ray raster: every crossing of each ray, both solids
  long xrayDiffer = 0, xrayCount = 0;
  for (const auto& ray : rays["rays"]) {
    const double o[3] = {ray["o"][0], ray["o"][1], ray["o"][2]};
    const double d[3] = {ray["d"][0], ray["d"][1], ray["d"][2]};
    const double tmax = ray["tmax"];
    ++xrayCount;
    const auto e = crossings(
      hs::classify(*exact, o) == hepcad::PointClass::Inside, o, d, tmax,
      [&](const double* p, const double* v) { return hs::distanceToIn(*exact, p, v, hs::kBig); },
      [&](const double* p, const double* v) { return hs::distanceToOut(*exact, p, v, hs::kBig); });
    const auto h = crossings(
      hy::classify(*hybrid, o) == hepcad::PointClass::Inside, o, d, tmax,
      [&](const double* p, const double* v) { return hy::distanceToIn(*hybrid, p, v, hs::kBig); },
      [&](const double* p, const double* v) { return hy::distanceToOut(*hybrid, p, v, hs::kBig); });
    xrayDiffer += e != h;
  }
  out["points"] = points;
  out["classify_differ"] = classifyDiffer;
  out["safety_differ"] = safetyDiffer;
  out["contains_vs_occt"] = {containsWrong[0], containsWrong[1]};
  out["safety_above_occt"] = {safetyAbove[0], safetyAbove[1]};
  out["rays"] = rayCount;
  out["ray_differ"] = rayDiffer;
  out["ray_beyond_1e-9"] = rayBeyond;
  out["ray_vs_occt"] = {rayWrong[0], rayWrong[1]};
  out["xrays"] = xrayCount;
  out["xray_lists_differ"] = xrayDiffer;
  std::printf("%-32s points %ld cls %ld saf %ld | contains vs OCCT %ld/%ld safety above OCCT %ld/%ld | rays %ld differ "
              "%ld beyond %ld vs OCCT %ld/%ld | xrays %ld lists differ %ld   (exact/hybrid)\n",
              out["part"].get<std::string>().c_str(), points, classifyDiffer, safetyDiffer, containsWrong[0],
              containsWrong[1], safetyAbove[0], safetyAbove[1], rayCount, rayDiffer, rayBeyond, rayWrong[0],
              rayWrong[1], xrayCount, xrayDiffer);
  if (argc > 3) {
    std::ofstream(argv[3]) << out.dump(1);
  }
  return 0;
}
