// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The native Geant4 mesh answers exactly as the adapter over the same HEPCadTessellated, and keeps the solid contract.

#define BOOST_TEST_MODULE Test native Geant4 mesh
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/g4/G4CADShapeAdapter.hh"
#include "hepcad/g4/G4CADTessellated.hh"
#include "hepcad/tgeo/SurfaceSolidIO.h"

#include "ContractCheck.h"
#include "Fixtures.h"

#include "G4Box.hh"

#include <filesystem>
#include <random>
#include <string>
#include <thread>

#include <unistd.h>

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

BOOST_AUTO_TEST_CASE(PrismEqualsTheAdapterBitForBit)
{
  const auto mesh = makeMeshPrismTube("frontPrism", 96, 5., 10., 20.);
  const G4CADShapeAdapter adapter("adapter", mesh.get());
  const G4CADTessellated native("native", mesh->GetMeshData());
  BOOST_CHECK_EQUAL(differences(adapter, native, 130., 1), 0);
  G4ThreeVector aMin, aMax, nMin, nMax;
  adapter.BoundingLimits(aMin, aMax);
  native.BoundingLimits(nMin, nMax);
  BOOST_CHECK(aMin == nMin && aMax == nMax);
  BOOST_CHECK_EQUAL(const_cast<G4CADShapeAdapter&>(adapter).GetCubicVolume(),
                    const_cast<G4CADTessellated&>(native).GetCubicVolume());
}

BOOST_AUTO_TEST_CASE(BoxKeepsTheContract)
{
  const auto mesh = makeMeshBox("frontBox", 10., 20., 30.);
  const G4CADTessellated native("native", mesh->GetMeshData());
  const G4Box reference("G4Box/native", 100., 200., 300.);
  const ContractReport report = checkContract(native, reference, 450., 200000);
  BOOST_TEST_MESSAGE(report);
  BOOST_CHECK_EQUAL(report.failures(), 0);
}

BOOST_AUTO_TEST_CASE(ExitNormalComesWithTheDistance)
{
  const auto mesh = makeMeshBox("exitBox", 10., 20., 30.);
  const G4CADTessellated native("native", mesh->GetMeshData());
  BOOST_CHECK_EQUAL(exitNormalMismatches(native, G4Box("G4Box/exit", 100., 200., 300.), 450., 20000), 0);
}

BOOST_AUTO_TEST_CASE(CloneSharesTheDataAndAnswersAlike)
{
  const auto mesh = makeMeshPrismTube("clonePrism", 32, 5., 10., 20.);
  const G4CADTessellated native("native", mesh->GetMeshData());
  std::unique_ptr<G4VSolid> clone(native.Clone());
  BOOST_CHECK_EQUAL(differences(native, *clone, 130., 2), 0);
}

BOOST_AUTO_TEST_CASE(ThreadsSharingTheDataAgreeWithOneThread)
{
  const auto mesh = makeMeshPrismTube("threadPrism", 96, 5., 10., 20.);
  const G4CADTessellated native("native", mesh->GetMeshData());
  const G4CADShapeAdapter adapter("adapter", mesh.get());
  std::vector<long> diffs(8);
  std::vector<std::thread> threads;
  for (int t = 0; t < 8; ++t) {
    threads.emplace_back([&, t] { diffs[t] = differences(adapter, native, 130., 100 + t); });
  }
  for (auto& thread : threads) {
    thread.join();
  }
  for (long d : diffs) {
    BOOST_CHECK_EQUAL(d, 0);
  }
}

BOOST_AUTO_TEST_CASE(CrossedWallInsideByWinding)
{
  const auto mesh = makeMeshFromWelded("crossedWall", crossedWall());
  const G4CADTessellated native("native", mesh->GetMeshData());
  for (const auto& point : crossedWallPoints()) {
    const G4ThreeVector p(point.p[0] * CLHEP::cm, point.p[1] * CLHEP::cm, point.p[2] * CLHEP::cm);
    BOOST_CHECK_MESSAGE(native.Inside(p) == (point.inside ? kInside : kOutside), point.what);
  }
}

BOOST_AUTO_TEST_CASE(ThinWallMeshInsideByWinding, *boost::unit_test::label("model"))
{
  // A thin-walled part of model-01 at 0.25 mm deflection: Geant4 relocated scan rays into its empty inside with
  // Inside = kInside
  hepcad::HEPCadTessellated mesh("thin-wall");
  BOOST_REQUIRE(hepcad::LoadFacetSolid(testModel(HEPCAD_THIN_WALL_FACETS), mesh));
  mesh.CloseShape(true, true, false);
  const G4CADTessellated native("native", mesh.GetMeshData());
  const auto probes = readProbes(testModel(HEPCAD_THIN_WALL_PROBES));
  BOOST_REQUIRE(probes.ok && probes.points.size() == 5u);
  for (const auto& point : probes.points) {
    const G4ThreeVector p(point.p[0] * CLHEP::cm, point.p[1] * CLHEP::cm, point.p[2] * CLHEP::cm);
    BOOST_CHECK_MESSAGE(native.Inside(p) == (point.inside ? kInside : kOutside), point.what);
  }
}

BOOST_AUTO_TEST_CASE(ThinWallMeshRaysThatEnterAlsoLeave, *boost::unit_test::label("model"))
{
  // Geant4 entered these rays at a crossed outer wall and found no exit, which cost zero steps and the wall
  hepcad::HEPCadTessellated mesh("thin-wall");
  BOOST_REQUIRE(hepcad::LoadFacetSolid(testModel(HEPCAD_THIN_WALL_FACETS), mesh));
  mesh.CloseShape(true, true, false);
  const G4CADTessellated native("native", mesh.GetMeshData());
  const auto probes = readProbes(testModel(HEPCAD_THIN_WALL_PROBES));
  BOOST_REQUIRE(probes.ok && probes.rays.size() == 2u);
  for (const auto& ray : probes.rays) {
    const G4ThreeVector start(ray.start[0] * CLHEP::cm, ray.start[1] * CLHEP::cm, ray.start[2] * CLHEP::cm);
    const G4ThreeVector d(ray.direction[0], ray.direction[1], ray.direction[2]);
    const double in = native.DistanceToIn(start, d);
    if (in == kInfinity) {
      continue;
    }
    const G4ThreeVector past = start + (in + 1.e-6) * d;
    BOOST_CHECK_MESSAGE(native.Inside(past) == kInside, ray.what);
    BOOST_CHECK_MESSAGE(native.DistanceToOut(past, d, false) < kInfinity, ray.what);
  }
}

BOOST_AUTO_TEST_CASE(CrossedWallFlaggedCrossingInsideByWinding)
{
  // the converter's record says crossing with 3 pairs, which the check would count as 6
  const auto base = std::filesystem::temp_directory_path() / ("hepcad_frontend_" + std::to_string(::getpid()) + "_");
  const auto plain = base.string() + "tube.bin", file = base.string() + "crossing.bin";
  BOOST_REQUIRE(writeFacets(crossedWall(), plain));
  BOOST_REQUIRE(writeFacetsWithStatus(plain, file, 2, 0.025, 3));
  hepcad::HEPCadTessellated mesh("tube");
  BOOST_REQUIRE(hepcad::LoadFacetSolid(file, mesh));
  mesh.CloseShape(true, true, false);
  std::filesystem::remove(plain);
  std::filesystem::remove(file);
  BOOST_CHECK_EQUAL(mesh.GetMeshData()->crossingPairs, 3);
  const G4CADTessellated native("native", mesh.GetMeshData());
  for (const auto& point : crossedWallPoints()) {
    const G4ThreeVector p(point.p[0] * CLHEP::cm, point.p[1] * CLHEP::cm, point.p[2] * CLHEP::cm);
    BOOST_CHECK_MESSAGE(native.Inside(p) == (point.inside ? kInside : kOutside), point.what);
  }
}

BOOST_AUTO_TEST_CASE(ADistanceWithinHalfAToleranceIsExactlyZero)
{
  // G4Navigator sees an edge only after a step of exactly 0, so a residue loops
  const auto mesh = makeMeshBox("zeroBox", 10., 20., 30.);
  const ZeroStepReport report = zeroStepResidues(G4CADTessellated("native", mesh->GetMeshData()), 100., 200., 300.);
  BOOST_CHECK_EQUAL(report.outNonZero, 0);
  BOOST_CHECK_EQUAL(report.inNonZero, 0);
  BOOST_CHECK_EQUAL(report.leavingFinite, 0);
}
