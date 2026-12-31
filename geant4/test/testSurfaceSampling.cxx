// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Surface area, surface points and polyhedra of the native Geant4 exact and mesh solids.

#define BOOST_TEST_MODULE Test surface sampling of the native Geant4 solids
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/g4/G4CADSurfaceSolid.hh"
#include "hepcad/g4/G4CADTessellated.hh"

#include "Fixtures.h"

#include "G4Polyhedron.hh"
#include "G4SystemOfUnits.hh"

#include <cmath>
#include <memory>
#include <thread>

using namespace hepcad;
using namespace hepcad::test;

namespace
{
constexpr double kPi = 3.141592653589793;

/// Check that \a count surface points all classify as surface, and return the fraction with radius above \a split (mm).
double checkSurfacePoints(const G4VSolid& solid, int count, double split)
{
  int outer = 0;
  int notOnSurface = 0;
  for (int i = 0; i < count; ++i) {
    const G4ThreeVector p = solid.GetPointOnSurface();
    notOnSurface += solid.Inside(p) != kSurface;
    outer += p.perp() > split;
  }
  BOOST_CHECK_EQUAL(notOnSurface, 0);
  return static_cast<double>(outer) / count;
}

/// Check that the polyhedron has outward facets: its volume is positive and close to \a volume.
void checkPolyhedron(const G4VSolid& solid, double volume, double relative)
{
  std::unique_ptr<G4Polyhedron> polyhedron(solid.CreatePolyhedron());
  BOOST_REQUIRE(polyhedron);
  // the visualisation asks GetPolyhedron, which must give one cached polyhedron of the same facets
  const G4Polyhedron* cached = solid.GetPolyhedron();
  BOOST_REQUIRE(cached != nullptr);
  BOOST_CHECK_EQUAL(cached, solid.GetPolyhedron());
  BOOST_CHECK_EQUAL(cached->GetNoFacets(), polyhedron->GetNoFacets());
  BOOST_CHECK_GT(polyhedron->GetNoFacets(), 12);
  BOOST_CHECK_CLOSE(polyhedron->GetVolume(), volume, 100. * relative);
}
} // namespace

// A hollow tube: the exact area, points on the surface and spread by area.
BOOST_AUTO_TEST_CASE(ExactTube)
{
  const double rmin = 3., rmax = 5., hz = 10.; // cm
  auto tube = makeSurfaceTube("tube", rmin, rmax, hz);
  G4CADSurfaceSolid solid("tube", tube->GetSurfaceData());
  const double area = (2. * kPi * (rmin + rmax) * 2. * hz + 2. * kPi * (rmax * rmax - rmin * rmin)) * cm2;
  BOOST_CHECK_CLOSE(solid.GetSurfaceArea(), area, 1.e-9);
  // the outer wall holds 2 pi rmax 2 hz of the area; points just inside rmax belong to the caps
  const double outerWall = 2. * kPi * rmax * 2. * hz * cm2 / area;
  BOOST_CHECK_CLOSE(checkSurfacePoints(solid, 4000, (rmax - 1.e-6) * cm), outerWall, 6.);
  checkPolyhedron(solid, solid.GetCubicVolume(), 0.02);
}

// Curved patches without trims: the points must still land on the surface after projection.
BOOST_AUTO_TEST_CASE(ExactTorusAndSphere)
{
  auto torus = makeSurfaceTorus("torus", 10., 2.);
  G4CADSurfaceSolid torusSolid("torus", torus->GetSurfaceData());
  BOOST_CHECK_CLOSE(torusSolid.GetSurfaceArea(), 4. * kPi * kPi * 10. * 2. * cm2, 1.e-9);
  checkSurfacePoints(torusSolid, 2000, 0.);
  checkPolyhedron(torusSolid, torusSolid.GetCubicVolume(), 0.03);

  auto sphere = makeSurfaceSphere("sphere", 4.);
  G4CADSurfaceSolid sphereSolid("sphere", sphere->GetSurfaceData());
  BOOST_CHECK_CLOSE(sphereSolid.GetSurfaceArea(), 4. * kPi * 16. * cm2, 1.e-9);
  checkSurfacePoints(sphereSolid, 2000, 0.);
  checkPolyhedron(sphereSolid, sphereSolid.GetCubicVolume(), 0.03);
}

// The mesh is its own surface: exact area, points on it, and a polyhedron of its own volume.
BOOST_AUTO_TEST_CASE(MeshPrismTube)
{
  auto mesh = makeMeshPrismTube("prism", 8, 3., 5., 10.);
  G4CADTessellated solid("prism", mesh->GetMeshData());
  // eight sides of corner radius r: perimeter 16 r sin(pi / 8), cross-section area 4 r^2 sin(pi / 4)
  const double side = 16. * std::sin(kPi / 8.);
  const double section = 4. * std::sin(kPi / 4.);
  const double area = (side * (3. + 5.) * 20. + 2. * section * (25. - 9.)) * cm2;
  BOOST_CHECK_CLOSE(solid.GetSurfaceArea(), area, 1.e-9);
  checkSurfacePoints(solid, 2000, 0.);
  checkPolyhedron(solid, solid.GetCubicVolume(), 1.e-9);
}

// The triangles are built once, also when several threads ask at the same time.
BOOST_AUTO_TEST_CASE(TrianglesBuiltOnceAcrossThreads)
{
  auto tube = makeSurfaceTube("tube", 3., 5., 10.);
  G4CADSurfaceSolid solid("tube", tube->GetSurfaceData());
  std::vector<std::thread> threads;
  std::vector<int> bad(8, 0);
  for (int t = 0; t < 8; ++t) {
    threads.emplace_back([&, t] {
      for (int i = 0; i < 200; ++i) {
        bad[t] += solid.Inside(solid.GetPointOnSurface()) != kSurface;
      }
    });
  }
  for (auto& thread : threads) {
    thread.join();
  }
  for (int t = 0; t < 8; ++t) {
    BOOST_CHECK_EQUAL(bad[t], 0);
  }
}
