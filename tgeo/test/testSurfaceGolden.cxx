// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// HEPCadSurfaceSolid's answers on fixed points and rays, recorded before the core split; the split must not change one bit.

#define BOOST_TEST_MODULE Test surface golden answers
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "../../geant4/test/Fixtures.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>
#include <string>

using namespace hepcad::test;

namespace
{
std::string hex(double value)
{
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%a", value);
  return buffer;
}

/// A full circle as one rational quadratic B-spline of nine poles.
std::vector<BoundaryCurve> splineCircle(double r)
{
  const double w = std::sqrt(0.5);
  return {BoundaryCurve::makeBSpline(2, {{r, 0.}, {r, r}, {0., r}, {-r, r}, {-r, 0.}, {-r, -r}, {0., -r}, {r, -r}, {r, 0.}},
                                     {1., w, 1., w, 1., w, 1., w, 1.},
                                     {0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.})};
}

/// A cylinder whose caps are bounded by B-spline circles.
std::unique_ptr<SurfaceSolid> makeSplineCappedCylinder(const char* name, double r, double hz)
{
  auto solid = std::make_unique<SurfaceSolid>(name);
  require(solid->AddCylindricalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, r, -hz, hz), "wall rejected");
  require(solid->AddCurvedPlanarSurface({0., 0., hz}, {1., 0., 0.}, {0., 1., 0.}, splineCircle(r)), "top rejected");
  require(solid->AddCurvedPlanarSurface({0., 0., -hz}, {1., 0., 0.}, {0., -1., 0.}, splineCircle(r)), "bottom rejected");
  solid->CloseShape(false);
  return solid;
}

/// One line per query point: every answer of the solid at 2000 points in a cube of half side \a extent.
std::string record(const SurfaceSolid& solid, double extent)
{
  std::ostringstream out;
  std::mt19937 engine(20261020);
  std::uniform_real_distribution<double> unit(-1., 1.);
  SurfaceSolid::ResetRayCandidateCounter();
  SurfaceSolid::ResetSafetyCandidateCounter();
  out << solid.GetName() << " " << SurfaceSolid::GetNavigationReliabilityName(solid.GetNavigationReliability())
      << " surfaces " << solid.GetNsurfaces() << " capacity " << hex(solid.Capacity()) << " box "
      << hex(solid.GetDX()) << " " << hex(solid.GetDY()) << " " << hex(solid.GetDZ()) << "\n";
  for (int i = 0; i < 2000; ++i) {
    double p[3], d[3];
    for (int k = 0; k < 3; ++k) {
      p[k] = extent * unit(engine);
      d[k] = unit(engine);
    }
    const double norm = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& c : d) {
      c /= norm;
    }
    const bool in = solid.Contains(p);
    double n[3], nLoop[3];
    solid.ComputeNormal(p, d, n);
    solid.ComputeNormal_Loop(p, d, nLoop);
    out << i << " " << in << " " << int(solid.Classify(p)) << " " << solid.Contains_Loop(p) << " "
        << solid.ContainsAlongDirection(p, d) << " " << hex(solid.Safety(p, in)) << " " << hex(solid.SafetyApprox(p))
        << " " << hex(solid.Safety_Loop(p, in)) << " "
        << hex(in ? solid.DistFromInside(p, d, 3) : solid.DistFromOutside(p, d, 3)) << " "
        << hex(in ? solid.DistFromInside_Loop(p, d) : solid.DistFromOutside_Loop(p, d)) << " " << hex(n[0]) << " "
        << hex(n[1]) << " " << hex(n[2]) << " " << hex(nLoop[0]) << " " << hex(nLoop[1]) << " " << hex(nLoop[2])
        << "\n";
  }
  out << "candidates ray " << SurfaceSolid::GetRayCandidateCount() << " safety "
      << SurfaceSolid::GetSafetyCandidateCount() << "\n";
  return out.str();
}

std::string recordAll()
{
  return record(*makeSurfaceBox("goldenBox", 10., 20., 30.), 40.) +
         record(*makeSurfaceTube("goldenTube", 5., 10., 20.), 26.) +
         record(*makeSurfaceCone("goldenCone", 4., 8., 15.), 20.) +
         record(*makeSurfaceSphere("goldenSphere", 12.), 16.) +
         record(*makeSurfaceTorus("goldenTorus", 20., 5.), 33.) +
         record(*makeSplineCappedCylinder("goldenSplineCaps", 5., 10.), 14.) +
         record(*makeSurfaceBoxFaces("goldenOpenBox", 10., 20., 30., 0, true), 40.) +
         record(*makeSurfaceBoxFaces("goldenUnclosedBox", 10., 20., 30., -1, false), 40.);
}

/// The record without its candidate-count lines, which depend on the backend's visit order.
std::string withoutCandidateCounts(const std::string& text)
{
  std::istringstream in(text);
  std::string line;
  std::string kept;
  while (std::getline(in, line)) {
    if (line.rfind("candidates ", 0) != 0) {
      kept += line + "\n";
    }
  }
  return kept;
}
} // namespace

BOOST_AUTO_TEST_CASE(AnswersEqualTheGoldenFile)
{
  const std::string now = recordAll();
  if (const char* path = std::getenv("HEPCAD_WRITE_GOLDEN")) {
    std::ofstream(path) << now;
    return;
  }
  std::ifstream in(HEPCAD_SURFACE_GOLDEN_FILE);
  BOOST_REQUIRE(in);
  std::stringstream golden;
  golden << in.rdbuf();
  std::string expected = golden.str();
  std::string actual = now;
  const char* surfaceAccel = std::getenv("HEPCAD_SURFACE_ACCEL");
  if (surfaceAccel != nullptr && std::string(surfaceAccel) == "embree") {
    expected = withoutCandidateCounts(expected);
    actual = withoutCandidateCounts(actual);
  }
  BOOST_REQUIRE_EQUAL(actual.size(), expected.size());
  BOOST_CHECK(actual == expected);
}
