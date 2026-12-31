// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The surface solid's choice of acceleration, and Embree's answers against bvh v2 on curved surfaces.

#define BOOST_TEST_MODULE Test surface acceleration choice
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/core/SurfaceKernels.h"

#include "../../geant4/test/Fixtures.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <random>
#include <vector>

using namespace hepcad::test;
namespace hs = hepcad::surface;

namespace
{
/// The solid's data rebuilt on \a accel, with the solid's own model tolerance.
std::shared_ptr<hs::SurfaceData> rebuilt(const SurfaceSolid& solid, hepcad::Accel accel, bool containing = false)
{
  hs::SurfaceBuildOptions options;
  options.accel = accel;
  options.embreeContaining = containing;
  return hs::buildSurfaceData(solid.GetSurfaceData()->surfaces, solid.GetModelTolerance(), options);
}

/// Bit-for-bit differences of two data objects over the given rays (origin, direction).
long differingAnswers(const hs::SurfaceData& a, const hs::SurfaceData& b, const std::vector<std::array<double, 6>>& rays)
{
  long differ = 0;
  for (const auto& ray : rays) {
    const double* p = ray.data();
    const double* d = ray.data() + 3;
    differ += hs::classify(a, p) != hs::classify(b, p);
    differ += hs::distanceToIn(a, p, d, hs::kBig) != hs::distanceToIn(b, p, d, hs::kBig);
    differ += hs::distanceToOut(a, p, d, hs::kBig) != hs::distanceToOut(b, p, d, hs::kBig);
    differ += hs::containsAlongDirection(a, p, d) != hs::containsAlongDirection(b, p, d);
  }
  return differ;
}

/// Random rays around the data's box: near points, and origins 10^4 cm away aimed into the box.
std::vector<std::array<double, 6>> randomRays(const hs::SurfaceData& data, unsigned seed)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  std::vector<std::array<double, 6>> rays;
  for (int i = 0; i < 20000; ++i) {
    std::array<double, 6> ray{};
    double len = 0.;
    for (int k = 0; k < 3; ++k) {
      ray[k] = data.origin[k] + 1.3 * data.half[k] * unit(engine);
      ray[k + 3] = unit(engine);
      len += ray[k + 3] * ray[k + 3];
    }
    for (int k = 0; k < 3; ++k) {
      ray[k + 3] /= std::sqrt(len);
      if (i % 2 == 1) {
        ray[k] -= 1.e4 * ray[k + 3];
      }
    }
    rays.push_back(ray);
  }
  return rays;
}

std::vector<std::unique_ptr<SurfaceSolid>> curvedFixtures()
{
  std::vector<std::unique_ptr<SurfaceSolid>> solids;
  solids.push_back(makeSurfaceBox("accelBox", 10., 20., 30.));
  solids.push_back(makeSurfaceTube("accelTube", 5., 10., 20.));
  solids.push_back(makeSurfaceCone("accelCone", 4., 8., 15.));
  solids.push_back(makeSurfaceSphere("accelSphere", 12.));
  solids.push_back(makeSurfaceTorus("accelTorus", 20., 5.));
  return solids;
}
} // namespace

BOOST_AUTO_TEST_CASE(SetterChoosesTheBackend)
{
  unsetenv("HEPCAD_SURFACE_ACCEL");
  auto tube = makeSurfaceTube("plainTube", 5., 10., 20.);
  BOOST_CHECK(tube->GetSurfaceData()->embree == nullptr);
  tube->SetAccel("embree");
  tube->CloseShape();
  BOOST_CHECK_EQUAL(tube->GetSurfaceData()->embree != nullptr, hepcad::embreeAvailable());
  // closing again with bvh2 drops the Embree scene
  tube->SetAccel("bvh2");
  tube->CloseShape();
  BOOST_CHECK(tube->GetSurfaceData()->embree == nullptr);
}

BOOST_AUTO_TEST_CASE(EnvironmentChoosesTheBackend)
{
  setenv("HEPCAD_SURFACE_ACCEL", "embree", 1);
  auto tube = makeSurfaceTube("envTube", 5., 10., 20.);
  BOOST_CHECK_EQUAL(tube->GetSurfaceData()->embree != nullptr, hepcad::embreeAvailable());
  // the setter wins over the environment
  tube->SetAccel("bvh2");
  tube->CloseShape();
  BOOST_CHECK(tube->GetSurfaceData()->embree == nullptr);
  // the mesh knob does not choose for surfaces
  unsetenv("HEPCAD_SURFACE_ACCEL");
  setenv("HEPCAD_MESH_ACCEL", "embree", 1);
  BOOST_CHECK(makeSurfaceBox("meshKnobBox", 10., 20., 30.)->GetSurfaceData()->embree == nullptr);
  unsetenv("HEPCAD_MESH_ACCEL");
}

BOOST_AUTO_TEST_CASE(UnknownAccelFallsBackToBvh2)
{
  auto box = makeSurfaceBox("oddBox", 10., 20., 30.);
  box->SetAccel("nonsense");
  box->CloseShape();
  BOOST_CHECK(box->GetSurfaceData()->embree == nullptr);
  const double centre[3] = {0., 0., 0.};
  BOOST_CHECK(box->Contains(centre));
}

BOOST_AUTO_TEST_CASE(CurvedSurfacesAnswerAlikeOnEmbree)
{
  unsigned seed = 40;
  for (const auto& solid : curvedFixtures()) {
    const auto& data = *solid->GetSurfaceData();
    const auto rays = randomRays(data, ++seed);
    BOOST_TEST_CONTEXT(solid->GetName())
    {
      BOOST_CHECK_EQUAL(differingAnswers(data, *rebuilt(*solid, hepcad::Accel::Embree), rays), 0);
      BOOST_CHECK_EQUAL(differingAnswers(data, *rebuilt(*solid, hepcad::Accel::Embree, true), rays), 0);
    }
  }
}

BOOST_AUTO_TEST_CASE(FarAndGrazingRaysAnswerAlikeOnEmbree)
{
  // rays tangent to the tube's outer cylinder and through its rim edges, from near and from 10^4 cm
  auto tube = makeSurfaceTube("grazeTube", 5., 10., 20.);
  const auto& data = *tube->GetSurfaceData();
  std::mt19937 engine(50);
  std::uniform_real_distribution<double> unit(-1., 1.);
  std::vector<std::array<double, 6>> rays;
  for (int i = 0; i < 20000; ++i) {
    const double distance = i % 2 == 0 ? 50. : 1.e4;
    const double phi = std::acos(-1.) * unit(engine);
    const double z = i % 3 == 0 ? (unit(engine) < 0. ? -20. : 20.) : 20. * unit(engine);
    const double r = i % 5 == 0 ? 5. : 10.;
    // a point on the cylinder of radius r, and the tangent there, tilted in z on the rim
    const double target[3] = {r * std::cos(phi), r * std::sin(phi), z};
    double d[3] = {-std::sin(phi), std::cos(phi), i % 3 == 0 ? 0.3 * unit(engine) : 0.};
    const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    rays.push_back({target[0] - distance * d[0] / len, target[1] - distance * d[1] / len,
                    target[2] - distance * d[2] / len, d[0] / len, d[1] / len, d[2] / len});
  }
  BOOST_CHECK_EQUAL(differingAnswers(data, *rebuilt(*tube, hepcad::Accel::Embree), rays), 0);
}

BOOST_AUTO_TEST_CASE(FirstHitEqualsParityOnCurvedSurfaces)
{
  unsigned seed = 60;
  for (const auto& solid : curvedFixtures()) {
    const auto& data = *solid->GetSurfaceData();
    std::vector<std::array<double, 3>> points;
    for (const auto& ray : randomRays(data, ++seed)) {
      points.push_back({ray[0], ray[1], ray[2]});
    }
    // and points just off the patches, on either side
    std::mt19937 engine(seed);
    std::uniform_real_distribution<double> unit(-1., 1.);
    for (const auto& vertex : data.displayVertices) {
      for (double offset : {1.e-8, 1.e-6, 1.e-3}) {
        points.push_back({vertex.xCoord + offset * unit(engine), vertex.yCoord + offset * unit(engine),
                          vertex.zCoord + offset * unit(engine)});
      }
    }
    BOOST_TEST_CONTEXT(solid->GetName())
    {
      BOOST_REQUIRE(data.reliable);
      const long long decided = hs::gContainsFirstHitCount;
      std::vector<hepcad::PointClass> firstHit;
      for (const auto& p : points) {
        firstHit.push_back(hs::classify(data, p.data()));
      }
      BOOST_CHECK_GT(hs::gContainsFirstHitCount - decided, 0);
      hs::gFirstHitContainment = false;
      long differ = 0;
      for (size_t i = 0; i < points.size(); ++i) {
        differ += firstHit[i] != hs::classify(data, points[i].data());
      }
      hs::gFirstHitContainment = true;
      BOOST_CHECK_EQUAL(differ, 0);
    }
  }
}
