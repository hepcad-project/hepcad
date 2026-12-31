// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The native Geant4 exact solid answers exactly as the adapter over the same HEPCadSurfaceSolid, and keeps the solid contract.

#define BOOST_TEST_MODULE Test native Geant4 exact solid
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/g4/G4CADShapeAdapter.hh"
#include "hepcad/g4/G4CADSurfaceSolid.hh"

#include "ContractCheck.h"
#include "Fixtures.h"

#include "G4Box.hh"
#include "G4Tubs.hh"

#include <random>
#include <thread>

using namespace hepcad;
using namespace hepcad::test;

namespace
{
/// Number of queries on which the two solids differ in any bit.
long differences(const G4VSolid& a, const G4VSolid& b, double extent, unsigned seed)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long diff = 0;
  for (int i = 0; i < 20000; ++i) {
    const G4ThreeVector p(extent * unit(engine), extent * unit(engine), extent * unit(engine));
    const G4ThreeVector v = G4ThreeVector(unit(engine), unit(engine), unit(engine)).unit();
    const EInside in = a.Inside(p);
    diff += in != b.Inside(p);
    diff += a.DistanceToIn(p) != b.DistanceToIn(p);
    diff += a.DistanceToOut(p) != b.DistanceToOut(p);
    if (in != kInside) {
      diff += a.DistanceToIn(p, v) != b.DistanceToIn(p, v);
    }
    if (in != kOutside) {
      diff += a.DistanceToOut(p, v) != b.DistanceToOut(p, v);
      diff += a.SurfaceNormal(p) != b.SurfaceNormal(p);
    }
  }
  return diff;
}
} // namespace

namespace
{
void checkEqualToAdapter(const SurfaceSolid& solid, double extentMm, unsigned seed)
{
  const G4CADShapeAdapter adapter("adapter", &solid);
  const G4CADSurfaceSolid native("native", solid.GetSurfaceData());
  BOOST_CHECK_EQUAL(differences(adapter, native, extentMm, seed), 0);
  G4ThreeVector aMin, aMax, nMin, nMax;
  adapter.BoundingLimits(aMin, aMax);
  native.BoundingLimits(nMin, nMax);
  BOOST_CHECK(aMin == nMin && aMax == nMax);
  BOOST_CHECK_EQUAL(const_cast<G4CADShapeAdapter&>(adapter).GetCubicVolume(),
                    const_cast<G4CADSurfaceSolid&>(native).GetCubicVolume());
}
} // namespace

BOOST_AUTO_TEST_CASE(PrimitivesEqualTheAdapterBitForBit)
{
  checkEqualToAdapter(*makeSurfaceBox("feBox", 10., 20., 30.), 400., 1);
  checkEqualToAdapter(*makeSurfaceTube("feTube", 5., 10., 20.), 260., 2);
  checkEqualToAdapter(*makeSurfaceCone("feCone", 4., 8., 15.), 200., 3);
  checkEqualToAdapter(*makeSurfaceSphere("feSphere", 12.), 160., 4);
  checkEqualToAdapter(*makeSurfaceTorus("feTorus", 20., 5.), 330., 5);
}

BOOST_AUTO_TEST_CASE(OpenBoxEqualsTheAdapter)
{
  const auto solid = makeSurfaceBoxFaces("feOpenBox", 10., 20., 30., 0, true);
  BOOST_REQUIRE(!solid->IsNavigable());
  checkEqualToAdapter(*solid, 400., 6);
}

BOOST_AUTO_TEST_CASE(BoxAndTubeKeepTheContract)
{
  const auto box = makeSurfaceBox("ctBox", 10., 20., 30.);
  const G4CADSurfaceSolid nativeBox("native", box->GetSurfaceData());
  const ContractReport boxReport = checkContract(nativeBox, G4Box("G4Box/native", 100., 200., 300.), 450., 200000);
  BOOST_TEST_MESSAGE(boxReport);
  BOOST_CHECK_EQUAL(boxReport.failures(), 0);
  const auto tube = makeSurfaceTube("ctTube", 5., 10., 20.);
  const G4CADSurfaceSolid nativeTube("native", tube->GetSurfaceData());
  const ContractReport tubeReport =
    checkContract(nativeTube, G4Tubs("G4Tubs/native", 50., 100., 200., 0., kTwoPi), 300., 200000);
  BOOST_TEST_MESSAGE(tubeReport);
  BOOST_CHECK_EQUAL(tubeReport.failures(), 0);
}

BOOST_AUTO_TEST_CASE(ExitNormalComesWithTheDistance)
{
  const auto tube = makeSurfaceTube("exitTube", 5., 10., 20.);
  const G4CADSurfaceSolid native("native", tube->GetSurfaceData());
  BOOST_CHECK_EQUAL(exitNormalMismatches(native, G4Tubs("G4Tubs/exit", 50., 100., 200., 0., kTwoPi), 300., 20000), 0);
}

BOOST_AUTO_TEST_CASE(ADistanceWithinHalfAToleranceIsExactlyZero)
{
  // G4Navigator sees an edge only after a step of exactly 0, so a residue loops
  const auto box = makeSurfaceBox("zeroBox", 10., 20., 30.);
  const ZeroStepReport report = zeroStepResidues(G4CADSurfaceSolid("native", box->GetSurfaceData()), 100., 200., 300.);
  BOOST_CHECK_EQUAL(report.outNonZero, 0);
  BOOST_CHECK_EQUAL(report.inNonZero, 0);
  BOOST_CHECK_EQUAL(report.leavingFinite, 0);
}

BOOST_AUTO_TEST_CASE(CloneSharesTheDataAndAnswersAlike)
{
  const auto solid = makeSurfaceTorus("cloneTorus", 20., 5.);
  const G4CADSurfaceSolid native("native", solid->GetSurfaceData());
  std::unique_ptr<G4VSolid> clone(native.Clone());
  BOOST_CHECK_EQUAL(differences(native, *clone, 330., 7), 0);
}

BOOST_AUTO_TEST_CASE(ThreadsSharingTheDataAgreeWithOneThread)
{
  const auto solid = makeSurfaceTube("threadTube", 5., 10., 20.);
  const G4CADSurfaceSolid native("native", solid->GetSurfaceData());
  const G4CADShapeAdapter adapter("adapter", solid.get());
  std::vector<long> diffs(8);
  std::vector<std::thread> threads;
  for (int t = 0; t < 8; ++t) {
    threads.emplace_back([&, t] { diffs[t] = differences(adapter, native, 260., 100 + t); });
  }
  for (auto& thread : threads) {
    thread.join();
  }
  for (long d : diffs) {
    BOOST_CHECK_EQUAL(d, 0);
  }
}

BOOST_AUTO_TEST_CASE(DiagnosticsSeeTheNativeSolid)
{
  const auto solid = makeSurfaceTube("diagTube", 5., 10., 20.);
  const G4CADSurfaceSolid native("native", solid->GetSurfaceData());
  SurfaceSolid::ResetRayCandidateCounter();
  native.DistanceToIn(G4ThreeVector(-300., 1., 2.), G4ThreeVector(1., 0., 0.));
  BOOST_CHECK_GT(SurfaceSolid::GetRayCandidateCount(), 0);
}
