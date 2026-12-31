// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The adapter must answer like the stock Geant4 solid of the same body.

#define BOOST_TEST_MODULE Test G4CADShapeAdapter
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/g4/G4CADShapeAdapter.hh"

#include "ContractCheck.h"
#include "Fixtures.h"

#include "G4AffineTransform.hh"
#include "G4Box.hh"
#include "G4Cons.hh"
#include "G4Orb.hh"
#include "G4Polyhedra.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4Torus.hh"
#include "G4Tubs.hh"
#include "G4VoxelLimits.hh"

#include "TGeoBBox.h"
#include "TGeoTube.h"

#include <cmath>
#include <sstream>
#include <thread>
#include <vector>

using hepcad::G4CADShapeAdapter;
using namespace hepcad::test;

namespace
{
constexpr long kTrials = 200000;

void expectSameBody(const TGeoShape& shape, const G4VSolid& reference, double extent)
{
  const G4CADShapeAdapter adapter("adapter", &shape);
  const ContractReport report = checkContract(adapter, reference, extent, kTrials);
  BOOST_TEST_MESSAGE(reference.GetName() << ": " << report);
  BOOST_CHECK_GT(report.points, kTrials / 2);
  BOOST_CHECK_GT(report.surfacePoints, kTrials / 100);
  BOOST_CHECK_EQUAL(report.insideMismatch, 0);
  BOOST_CHECK_EQUAL(report.distanceToInMismatch, 0);
  BOOST_CHECK_EQUAL(report.distanceToOutMismatch, 0);
  BOOST_CHECK_EQUAL(report.safetyNegative, 0);
  BOOST_CHECK_EQUAL(report.safetyOverestimate, 0);
  BOOST_CHECK_EQUAL(report.entryNotSurface, 0);
  BOOST_CHECK_EQUAL(report.entryNotZero, 0);
  BOOST_CHECK_EQUAL(report.chordMismatch, 0);
  BOOST_CHECK_EQUAL(report.entryBackwardMismatch, 0);
  BOOST_CHECK_EQUAL(report.normalMismatch, 0);
  BOOST_CHECK_EQUAL(report.exitNotSurface, 0);
  BOOST_CHECK_EQUAL(report.exitNotZero, 0);
  BOOST_CHECK_EQUAL(report.reentryMismatch, 0);
  BOOST_CHECK_EQUAL(report.exitBackwardMismatch, 0);
}
} // namespace

BOOST_AUTO_TEST_CASE(TGeoBoxAnswersLikeG4Box)
{
  const TGeoBBox shape("box", 10., 20., 30.);
  const G4Box reference("G4Box", 100., 200., 300.);
  expectSameBody(shape, reference, 450.);
}

BOOST_AUTO_TEST_CASE(SurfaceBoxAnswersLikeG4Box)
{
  const auto shape = makeSurfaceBox("surfaceBox", 10., 20., 30.);
  const G4Box reference("G4Box/surface", 100., 200., 300.);
  expectSameBody(*shape, reference, 450.);
}

BOOST_AUTO_TEST_CASE(SurfaceTubeAnswersLikeG4Tubs)
{
  const auto shape = makeSurfaceTube("surfaceTube", 5., 10., 20.);
  const G4Tubs reference("G4Tubs/surface", 50., 100., 200., 0., CLHEP::twopi);
  expectSameBody(*shape, reference, 300.);
}

BOOST_AUTO_TEST_CASE(SurfaceConeAnswersLikeG4Cons)
{
  const auto shape = makeSurfaceCone("surfaceCone", 12., 4., 15.);
  const G4Cons reference("G4Cons/surface", 0., 120., 0., 40., 150., 0., CLHEP::twopi);
  expectSameBody(*shape, reference, 225.);
}

BOOST_AUTO_TEST_CASE(SurfaceSphereAnswersLikeG4Orb)
{
  const auto shape = makeSurfaceSphere("surfaceSphere", 10.);
  const G4Orb reference("G4Orb/surface", 100.);
  expectSameBody(*shape, reference, 150.);
}

BOOST_AUTO_TEST_CASE(SurfaceTorusAnswersLikeG4Torus)
{
  const auto shape = makeSurfaceTorus("surfaceTorus", 20., 5.);
  const G4Torus reference("G4Torus/surface", 0., 50., 200., 0., CLHEP::twopi);
  expectSameBody(*shape, reference, 375.);
}

BOOST_AUTO_TEST_CASE(MeshBoxAnswersLikeG4Box)
{
  const auto shape = makeMeshBox("meshBox", 10., 20., 30.);
  const G4Box reference("G4Box/mesh", 100., 200., 300.);
  expectSameBody(*shape, reference, 450.);
}

BOOST_AUTO_TEST_CASE(MeshPrismTubeAnswersLikeG4Polyhedra)
{
  constexpr int sides = 16;
  const auto shape = makeMeshPrismTube("meshPrism", sides, 5., 10., 20.);
  const double toApothem = std::cos(CLHEP::pi / sides);
  const double z[2] = {-200., 200.};
  const double rInner[2] = {50. * toApothem, 50. * toApothem};
  const double rOuter[2] = {100. * toApothem, 100. * toApothem};
  const G4Polyhedra reference("G4Polyhedra/mesh", 0., CLHEP::twopi, sides, 2, z, rInner, rOuter);
  expectSameBody(*shape, reference, 300.);
}

// Inside() asks the kernel where the point is; it must not derive "surface" from a safety, which is slow
// and only right where the safety is an exact distance.
BOOST_AUTO_TEST_CASE(InsideUsesTheKernelsClassification)
{
  const auto surfaceBox = makeSurfaceBox("insideSurfaceBox", 10., 20., 30.);
  const auto meshBox = makeMeshBox("insideMeshBox", 10., 20., 30.);
  for (const TGeoShape* shape : {static_cast<const TGeoShape*>(surfaceBox.get()), static_cast<const TGeoShape*>(meshBox.get())}) {
    const G4CADShapeAdapter adapter("adapter", shape);
    BOOST_CHECK_EQUAL(adapter.Inside({0., 0., 0.}), kInside);
    BOOST_CHECK_EQUAL(adapter.Inside({100., 30., -70.}), kSurface);
    // 5e-9 mm off the face: inside the kernel's surface band of 1e-8 mm
    BOOST_CHECK_EQUAL(adapter.Inside({100. + 5.e-9, 30., -70.}), kSurface);
    BOOST_CHECK_EQUAL(adapter.Inside({100. - 5.e-9, 30., -70.}), kSurface);
    BOOST_CHECK_EQUAL(adapter.Inside({100. + 1.e-5, 30., -70.}), kOutside);
    BOOST_CHECK_EQUAL(adapter.Inside({100. - 1.e-5, 30., -70.}), kInside);
  }

  const G4CADShapeAdapter adapter("adapter", surfaceBox.get());
  hepcad::HEPCadSurfaceSolid::ResetSafetyCandidateCounter();
  for (int i = 0; i < 1000; ++i) {
    adapter.Inside({0.19 * i - 95., 0.37 * i - 180., 0.55 * i - 270.});
  }
  BOOST_CHECK_EQUAL(hepcad::HEPCadSurfaceSolid::GetSafetyCandidateCount(), 0);
}

// In a multithreaded run every worker asks the same solid object. Eight threads run the contract check on
// one adapter at once, each with its own points; any interference shows as a failed rule.
BOOST_AUTO_TEST_CASE(ContractHoldsWhenThreadsShareTheSolid)
{
  // The references must be solids without per-thread state of their own; G4Polyhedra is not one of them.
  const auto surfaceTube = makeSurfaceTube("sharedSurfaceTube", 5., 10., 20.);
  const G4Tubs tubeReference("G4Tubs/shared", 50., 100., 200., 0., CLHEP::twopi);
  const auto meshBox = makeMeshBox("sharedMeshBox", 10., 20., 30.);
  const G4Box boxReference("G4Box/shared", 100., 200., 300.);

  const std::pair<const TGeoShape*, const G4VSolid*> cases[] = {{surfaceTube.get(), &tubeReference},
                                                                {meshBox.get(), &boxReference}};
  for (const auto& [shape, reference] : cases) {
    const G4CADShapeAdapter adapter("shared", shape);
    std::vector<ContractReport> reports(8);
    std::vector<std::thread> threads;
    for (std::size_t index = 0; index < reports.size(); ++index) {
      threads.emplace_back([&, index] { reports[index] = checkContract(adapter, *reference, 400., 50000, {}, 1000 + index); });
    }
    for (auto& thread : threads) {
      thread.join();
    }
    for (const ContractReport& report : reports) {
      BOOST_CHECK_GT(report.surfacePoints, 1000);
      BOOST_CHECK_EQUAL(report.failures(), 0);
    }
  }
}

BOOST_AUTO_TEST_CASE(BookkeepingMatchesG4Box)
{
  const auto shape = makeSurfaceBox("bookkeepingBox", 10., 20., 30.);
  G4CADShapeAdapter adapter("adapter", shape.get());
  G4Box reference("G4Box", 100., 200., 300.);

  G4ThreeVector lower, upper;
  adapter.BoundingLimits(lower, upper);
  BOOST_CHECK_SMALL((lower - G4ThreeVector(-100., -200., -300.)).mag(), 1.e-2);
  BOOST_CHECK_SMALL((upper - G4ThreeVector(100., 200., 300.)).mag(), 1.e-2);

  BOOST_CHECK_CLOSE(adapter.GetCubicVolume(), reference.GetCubicVolume(), 1.e-6);
  BOOST_CHECK_EQUAL(adapter.GetEntityType(), "G4CADShapeAdapter");

  G4RotationMatrix rotation;
  rotation.rotateZ(30. * CLHEP::deg);
  const G4AffineTransform transform(rotation, G4ThreeVector(50., -20., 10.));
  const G4VoxelLimits unlimited;
  for (const EAxis axis : {kXAxis, kYAxis, kZAxis}) {
    double lo = 0., hi = 0., refLo = 0., refHi = 0.;
    BOOST_CHECK(adapter.CalculateExtent(axis, unlimited, transform, lo, hi));
    BOOST_CHECK(reference.CalculateExtent(axis, unlimited, transform, refLo, refHi));
    BOOST_CHECK_SMALL(lo - refLo, 1.e-1);
    BOOST_CHECK_SMALL(hi - refHi, 1.e-1);
  }

  std::unique_ptr<G4VSolid> clone(adapter.Clone());
  BOOST_CHECK_EQUAL(clone->Inside({0., 0., 0.}), kInside);
  BOOST_CHECK_EQUAL(clone->Inside({500., 0., 0.}), kOutside);

  std::ostringstream text;
  adapter.StreamInfo(text);
  BOOST_CHECK(text.str().find("HEPCadSurfaceSolid") != std::string::npos);

  std::unique_ptr<G4Polyhedron> polyhedron(adapter.CreatePolyhedron());
  BOOST_REQUIRE(polyhedron != nullptr);
  BOOST_CHECK_GT(polyhedron->GetNoFacets(), 0);
}

BOOST_AUTO_TEST_CASE(ADistanceWithinHalfAToleranceIsExactlyZero)
{
  // G4Navigator sees an edge only after a step of exactly 0, so a residue loops
  const auto shape = makeSurfaceBox("zeroBox", 10., 20., 30.);
  const ZeroStepReport report = zeroStepResidues(G4CADShapeAdapter("adapter", shape.get()), 100., 200., 300.);
  BOOST_CHECK_EQUAL(report.outNonZero, 0);
  BOOST_CHECK_EQUAL(report.inNonZero, 0);
  BOOST_CHECK_EQUAL(report.leavingFinite, 0);
}
