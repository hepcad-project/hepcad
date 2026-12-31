// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Under G4Navigator, a geometry of adapter solids must give the same tracks as the same geometry of stock solids.

#define BOOST_TEST_MODULE Test navigation through G4CADShapeAdapter
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/g4/G4CADShapeAdapter.hh"

#include "Fixtures.h"
#include "NavigatorScan.h"

#include "G4Box.hh"
#include "G4Cons.hh"
#include "G4Material.hh"
#include "G4Orb.hh"
#include "G4PVPlacement.hh"
#include "G4Polyhedra.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4Torus.hh"
#include "G4Tubs.hh"

#include <algorithm>
#include <cmath>
#include <random>
#include <string>

using hepcad::G4CADShapeAdapter;
using namespace hepcad::test;

namespace
{
constexpr long kRays = 100000;
const std::string kTarget = "target";

G4Material* vacuum()
{
  static G4Material* material = new G4Material("TestVacuum", 1., 1.008 * CLHEP::g / CLHEP::mole,
                                               1.e-25 * CLHEP::g / CLHEP::cm3);
  return material;
}

/// A world with \a perAxis^3 rotated copies of \a solid on a grid of \a pitch mm.
/// \a daughter, if given, is placed inside every copy at \a daughterPosition.
G4VPhysicalVolume* makeGridWorld(const std::string& tag, G4VSolid* solid, int perAxis, double pitch,
                                 G4VSolid* daughter = nullptr, const G4ThreeVector& daughterPosition = {})
{
  const double half = 0.5 * perAxis * pitch + pitch;
  auto* worldLogical = new G4LogicalVolume(new G4Box(tag + "/worldSolid", half, half, half), vacuum(), "world");
  auto* targetLogical = new G4LogicalVolume(solid, vacuum(), kTarget);
  if (daughter != nullptr) {
    auto* daughterLogical = new G4LogicalVolume(daughter, vacuum(), "daughter");
    new G4PVPlacement(nullptr, daughterPosition, daughterLogical, tag + "/daughter", targetLogical, false, 0);
  }
  int copy = 0;
  for (int ix = 0; ix < perAxis; ++ix) {
    for (int iy = 0; iy < perAxis; ++iy) {
      for (int iz = 0; iz < perAxis; ++iz, ++copy) {
        auto* rotation = new G4RotationMatrix();
        rotation->rotateX(17. * copy * CLHEP::deg);
        rotation->rotateY(29. * copy * CLHEP::deg);
        rotation->rotateZ(41. * copy * CLHEP::deg);
        const G4ThreeVector position((ix - 0.5 * (perAxis - 1)) * pitch, (iy - 0.5 * (perAxis - 1)) * pitch,
                                     (iz - 0.5 * (perAxis - 1)) * pitch);
        new G4PVPlacement(rotation, position, targetLogical, tag + "/target", worldLogical, false, copy);
      }
    }
  }
  return new G4PVPlacement(nullptr, {}, worldLogical, tag + "/world", nullptr, false, 0);
}

/// Scan the same rays through a grid of \a shape and a grid of \a reference and require identical tracks.
void expectSameTracks(const std::string& tag, const TGeoShape& shape, G4VSolid* reference, double pitch,
                      G4VSolid* daughterInAdapter = nullptr, G4VSolid* daughterInReference = nullptr,
                      const G4ThreeVector& daughterPosition = {})
{
  constexpr int perAxis = 3;
  auto* adapter = new G4CADShapeAdapter(tag + "/adapter", &shape);
  G4VPhysicalVolume* testWorld = makeGridWorld(tag + "/test", adapter, perAxis, pitch, daughterInAdapter, daughterPosition);
  G4VPhysicalVolume* referenceWorld =
    makeGridWorld(tag + "/reference", reference, perAxis, pitch, daughterInReference, daughterPosition);

  const auto rays = randomRays(kRays, 0.5 * perAxis * pitch + 0.9 * pitch);
  const ScanResult test = scanWorld(testWorld, rays, kTarget);
  const ScanResult expected = scanWorld(referenceWorld, rays, kTarget);
  const ScanDifference difference = compareScans(test, expected);

  BOOST_TEST_MESSAGE(tag << ": steps " << test.steps << " (reference " << expected.steps << "), zero steps "
                         << test.zeroSteps << " (reference " << expected.zeroSteps << "), stuck " << test.stuckRays
                         << ", path mismatches " << difference.pathMismatch << ", step-count mismatches "
                         << difference.stepMismatch << ", largest path difference "
                         << difference.largestPathDifference << " mm");
  BOOST_CHECK_GT(test.steps, kRays);
  BOOST_CHECK_EQUAL(test.stuckRays, 0);
  BOOST_CHECK_EQUAL(test.endlessRays, 0);
  BOOST_CHECK_EQUAL(difference.pathMismatch, 0);
  BOOST_CHECK_EQUAL(difference.stepMismatch, 0);
  BOOST_CHECK_LE(test.zeroSteps, expected.zeroSteps);
}
} // namespace

BOOST_AUTO_TEST_CASE(SurfaceBoxGrid)
{
  const auto shape = makeSurfaceBox("navBox", 10., 20., 30.);
  expectSameTracks("box", *shape, new G4Box("box/ref", 100., 200., 300.), 900.);
}

BOOST_AUTO_TEST_CASE(SurfaceTubeGrid)
{
  const auto shape = makeSurfaceTube("navTube", 5., 10., 20.);
  expectSameTracks("tube", *shape, new G4Tubs("tube/ref", 50., 100., 200., 0., CLHEP::twopi), 600.);
}

BOOST_AUTO_TEST_CASE(SurfaceConeGrid)
{
  const auto shape = makeSurfaceCone("navCone", 12., 4., 15.);
  expectSameTracks("cone", *shape, new G4Cons("cone/ref", 0., 120., 0., 40., 150., 0., CLHEP::twopi), 500.);
}

BOOST_AUTO_TEST_CASE(SurfaceSphereGrid)
{
  const auto shape = makeSurfaceSphere("navSphere", 10.);
  expectSameTracks("sphere", *shape, new G4Orb("sphere/ref", 100.), 300.);
}

BOOST_AUTO_TEST_CASE(SurfaceTorusGrid)
{
  const auto shape = makeSurfaceTorus("navTorus", 20., 5.);
  expectSameTracks("torus", *shape, new G4Torus("torus/ref", 0., 50., 200., 0., CLHEP::twopi), 700.);
}

BOOST_AUTO_TEST_CASE(MeshBoxGrid)
{
  const auto shape = makeMeshBox("navMeshBox", 10., 20., 30.);
  expectSameTracks("meshBox", *shape, new G4Box("meshBox/ref", 100., 200., 300.), 900.);
}

BOOST_AUTO_TEST_CASE(MeshPrismTubeGrid)
{
  constexpr int sides = 16;
  const auto shape = makeMeshPrismTube("navMeshPrism", sides, 5., 10., 20.);
  const double toApothem = std::cos(CLHEP::pi / sides);
  const double z[2] = {-200., 200.};
  const double rInner[2] = {50. * toApothem, 50. * toApothem};
  const double rOuter[2] = {100. * toApothem, 100. * toApothem};
  expectSameTracks("meshPrism", *shape, new G4Polyhedra("meshPrism/ref", 0., CLHEP::twopi, sides, 2, z, rInner, rOuter),
                   600.);
}

// A stock box sits in the wall of the tube, so the adapter is a mother with a daughter.
BOOST_AUTO_TEST_CASE(SurfaceTubeWithDaughter)
{
  const auto shape = makeSurfaceTube("navTubeMother", 5., 10., 20.);
  expectSameTracks("tubeMother", *shape, new G4Tubs("tubeMother/ref", 50., 100., 200., 0., CLHEP::twopi), 600.,
                   new G4Box("tubeMother/daughterA", 10., 10., 100.), new G4Box("tubeMother/daughterB", 10., 10., 100.),
                   G4ThreeVector(75., 0., 0.));
}

BOOST_AUTO_TEST_CASE(MeshPrismTubeWithDaughter)
{
  constexpr int sides = 16;
  const auto shape = makeMeshPrismTube("navMeshMother", sides, 5., 10., 20.);
  const double toApothem = std::cos(CLHEP::pi / sides);
  const double z[2] = {-200., 200.};
  const double rInner[2] = {50. * toApothem, 50. * toApothem};
  const double rOuter[2] = {100. * toApothem, 100. * toApothem};
  expectSameTracks("meshMother", *shape,
                   new G4Polyhedra("meshMother/ref", 0., CLHEP::twopi, sides, 2, z, rInner, rOuter), 600.,
                   new G4Box("meshMother/daughterA", 10., 10., 100.), new G4Box("meshMother/daughterB", 10., 10., 100.),
                   G4ThreeVector(75., 0., 0.));
}

BOOST_AUTO_TEST_CASE(OverlappingBoxesWithASharedFaceAreLeftWithoutAPush)
{
  // Two daughters overlap and share their face x = 100 mm
  const auto big = makeSurfaceBox("sharedBig", 10., 20., 30.);
  const auto small = makeSurfaceBox("sharedSmall", 5., 10., 15.);
  auto* worldLogical = new G4LogicalVolume(new G4Box("shared/world", 1000., 1000., 1000.), vacuum(), "shared/world");
  auto* world = new G4PVPlacement(nullptr, {}, worldLogical, "shared/world", nullptr, false, 0);
  new G4PVPlacement(nullptr, {}, new G4LogicalVolume(new G4CADShapeAdapter("shared/big", big.get()), vacuum(), "big"),
                    "shared/big", worldLogical, false, 0);
  new G4PVPlacement(nullptr, {50., 0., 0.},
                    new G4LogicalVolume(new G4CADShapeAdapter("shared/small", small.get()), vacuum(), "small"),
                    "shared/small", worldLogical, false, 1);
  G4Navigator navigator;
  navigator.SetWorldVolume(world);
  navigator.SetPushVerbosity(false);
  std::mt19937 engine(13);
  std::uniform_real_distribution<double> unit(0., 1.);
  int longest = 0;
  for (int i = 0; i < 300; ++i) {
    G4ThreeVector p(10. + 80. * unit(engine), 90. * (2. * unit(engine) - 1.), 140. * (2. * unit(engine) - 1.));
    const G4ThreeVector v = G4ThreeVector(1., 0.3 * (2. * unit(engine) - 1.), 0.3 * (2. * unit(engine) - 1.)).unit();
    G4VPhysicalVolume* now = navigator.LocateGlobalPointAndSetup(p, &v, false);
    int run = 0;
    for (int step = 0; step < 40 && now != nullptr; ++step) {
      G4double safety = 0.;
      const G4double s = navigator.ComputeStep(p, v, 1.e4, safety);
      if (s >= 1.e4) {
        break;
      }
      p += s * v;
      navigator.SetGeometricallyLimitedStep();
      now = navigator.LocateGlobalPointAndSetup(p, &v, true);
      run = s <= 1.e-6 ? run + 1 : 0;
      longest = std::max(longest, run);
    }
  }
  // Geant4 pushes after ten zero steps; an exact zero lets it see the edge after two
  BOOST_CHECK_LE(longest, 2);
}
