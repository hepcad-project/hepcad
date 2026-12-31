// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The native Geant4 hybrid solid answers as the native exact solid, with lower safeties, and keeps the solid contract.

#define BOOST_TEST_MODULE Test hybrid Geant4 solid
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/g4/G4CADHybridSolid.hh"
#include "HybridTestOptions.h"
#include "hepcad/g4/G4CADSurfaceSolid.hh"
#include "hepcad/core/SurfaceKernels.h"

#include "ContractCheck.h"
#include "Fixtures.h"

#include "G4Box.hh"
#include "G4Tubs.hh"

#include <random>

using namespace hepcad;
using namespace hepcad::test;
namespace hy = hepcad::hybrid;

namespace
{
std::shared_ptr<const hy::HybridData> hybridOf(const SurfaceSolid& solid)
{
  const auto data = solid.GetSurfaceData();
  // display meshes are not welded across faces; the closure fallback would send every patch to its cover boxes and
  // leave the slabs untested, so it is off here
  hy::testing::Hooks unwelded;
  unwelded.closureFallback = false;
  return hy::buildHybrid(data, data->displayVertices, data->displayTriangles, hy::testOptions(), unwelded);
}

/// Queries on which the hybrid differs from the exact solid; a safety above the exact kernel distance (not the
/// approximate one Geant4 is given, which may stop at a different box) counts as a difference.
long differences(const G4VSolid& exact, const G4VSolid& hybrid, const surface::SurfaceData& data, double extent,
                 unsigned seed)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long diff = 0;
  for (int i = 0; i < 20000; ++i) {
    const G4ThreeVector p(extent * unit(engine), extent * unit(engine), extent * unit(engine));
    const G4ThreeVector v = G4ThreeVector(unit(engine), unit(engine), unit(engine)).unit();
    const EInside in = exact.Inside(p);
    diff += in != hybrid.Inside(p);
    const double point[3] = {p.x() / CLHEP::cm, p.y() / CLHEP::cm, p.z() / CLHEP::cm};
    const double distance = surface::safety(data, point, false) * CLHEP::cm;
    diff += hybrid.DistanceToIn(p) > distance || hybrid.DistanceToIn(p) < 0.;
    diff += hybrid.DistanceToOut(p) > distance || hybrid.DistanceToOut(p) < 0.;
    if (in != kInside) {
      diff += exact.DistanceToIn(p, v) != hybrid.DistanceToIn(p, v);
    }
    if (in != kOutside) {
      diff += exact.DistanceToOut(p, v) != hybrid.DistanceToOut(p, v);
      diff += exact.SurfaceNormal(p) != hybrid.SurfaceNormal(p);
    }
  }
  return diff;
}

void checkEqual(const SurfaceSolid& solid, double extentMm, unsigned seed)
{
  const G4CADSurfaceSolid exact("exact", solid.GetSurfaceData());
  const hy::G4CADHybridSolid hybrid("hybrid", hybridOf(solid));
  BOOST_CHECK_EQUAL(differences(exact, hybrid, *solid.GetSurfaceData(), extentMm, seed), 0);
  G4ThreeVector eMin, eMax, hMin, hMax;
  exact.BoundingLimits(eMin, eMax);
  hybrid.BoundingLimits(hMin, hMax);
  BOOST_CHECK(eMin == hMin && eMax == hMax);
}
} // namespace

BOOST_AUTO_TEST_CASE(PrimitivesAnswerAsTheExactSolid)
{
  checkEqual(*makeSurfaceBox("g4hyBox", 10., 20., 30.), 400., 1);
  checkEqual(*makeSurfaceTube("g4hyTube", 5., 10., 20.), 260., 2);
  checkEqual(*makeSurfaceSphere("g4hySphere", 12.), 160., 3);
  checkEqual(*makeSurfaceTorus("g4hyTorus", 20., 5.), 330., 4);
}

BOOST_AUTO_TEST_CASE(BoxAndTubeKeepTheContract)
{
  const auto box = makeSurfaceBox("g4hyCtBox", 10., 20., 30.);
  const hy::G4CADHybridSolid hybridBox("hybrid", hybridOf(*box));
  const ContractReport boxReport = checkContract(hybridBox, G4Box("G4Box/hybrid", 100., 200., 300.), 450., 200000);
  BOOST_TEST_MESSAGE(boxReport);
  BOOST_CHECK_EQUAL(boxReport.failures(), 0);
  const auto tube = makeSurfaceTube("g4hyCtTube", 5., 10., 20.);
  const hy::G4CADHybridSolid hybridTube("hybrid", hybridOf(*tube));
  const ContractReport tubeReport =
    checkContract(hybridTube, G4Tubs("G4Tubs/hybrid", 50., 100., 200., 0., kTwoPi), 300., 200000);
  BOOST_TEST_MESSAGE(tubeReport);
  BOOST_CHECK_EQUAL(tubeReport.failures(), 0);
}

BOOST_AUTO_TEST_CASE(ExitNormalComesWithTheDistance)
{
  const auto tube = makeSurfaceTube("exitTube", 5., 10., 20.);
  const hy::G4CADHybridSolid hybrid("hybrid", hybridOf(*tube));
  BOOST_CHECK_EQUAL(exitNormalMismatches(hybrid, G4Tubs("G4Tubs/exit", 50., 100., 200., 0., kTwoPi), 300., 20000), 0);
}

BOOST_AUTO_TEST_CASE(CloneSharesTheData)
{
  const auto torus = makeSurfaceTorus("g4hyClone", 20., 5.);
  const hy::G4CADHybridSolid hybrid("hybrid", hybridOf(*torus));
  std::unique_ptr<G4VSolid> clone(hybrid.Clone());
  BOOST_CHECK_EQUAL(differences(hybrid, *clone, *torus->GetSurfaceData(), 330., 7), 0);
}

BOOST_AUTO_TEST_CASE(ADistanceWithinHalfAToleranceIsExactlyZero)
{
  // G4Navigator sees an edge only after a step of exactly 0, so a residue loops
  const auto box = makeSurfaceBox("zeroBox", 10., 20., 30.);
  const ZeroStepReport report = zeroStepResidues(hy::G4CADHybridSolid("hybrid", hybridOf(*box)), 100., 200., 300.);
  BOOST_CHECK_EQUAL(report.outNonZero, 0);
  BOOST_CHECK_EQUAL(report.inNonZero, 0);
  BOOST_CHECK_EQUAL(report.leavingFinite, 0);
}
