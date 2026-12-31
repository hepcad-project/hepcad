// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The imported scene through DDG4's converter: which Geant4 solids come out, and whether Geant4 and TGeo then
// see the same geometry. Run with "own" or "tgeo" as the mesh choice and optionally "auto", "exact" or "hybrid" as the
// form of the exact surface solid; one conversion per process.

#include "hepcad/dd4hep/Geant4Converter.h"

#include "CompactFixture.h"
#include "NavigatorScan.h"

#include <DD4hep/Detector.h>
#include <DDG4/Geant4GeometryInfo.h>

#include <G4LogicalVolume.hh>
#include <G4VSolid.hh>

#include <TGeoManager.h>

#include <iostream>
#include <map>
#include <string>

using namespace hepcad::test;

namespace
{
int failures = 0;

void check(bool ok, const std::string& what)
{
  std::cout << (ok ? "ok   " : "FAIL ") << what << "\n";
  failures += !ok;
}
} // namespace

int main(int argc, char** argv)
{
  const std::string mesh = argc > 1 ? argv[1] : "own";
  const std::string form = argc > 2 ? argv[2] : "auto";
  SceneFolder fixture("dd4hep_conversion_" + mesh + "_" + form, true);
  fixture.addSurfaceRod();
  CompactOptions options;
  options.sceneAttributes = "unmapped=\"manifest\" mesh=\"" + mesh + "\" solid=\"" + form + "\"";
  dd4hep::Detector& description = dd4hep::Detector::getInstance("conversion");
  description.fromXML(writeCompact(fixture, options));

  hepcad::Geant4Converter converter(description, dd4hep::DEBUG);
  dd4hep::sim::Geant4GeometryInfo* geometry = converter.create(description.world()).detach();
  G4VPhysicalVolume* world = geometry->world();
  check(world != nullptr, "the converter returns a Geant4 world");

  std::map<std::string, std::string> solidTypeOf;
  for (const auto& [volume, logical] : geometry->g4Volumes) {
    if (logical != nullptr && logical->GetSolid() != nullptr) {
      solidTypeOf[volume.name()] = logical->GetSolid()->GetEntityType();
    }
  }
  const std::string expectedMesh = mesh == "own" ? "G4CADTessellated" : "G4TessellatedSolid";
  check(solidTypeOf["box"] == expectedMesh, "the mesh is a " + expectedMesh + " (got " + solidTypeOf["box"] + ")");
  check(solidTypeOf["tube"] == "G4Tubs", "the stored tube is a G4Tubs (got " + solidTypeOf["tube"] + ")");
  check(solidTypeOf["exact"] == "G4CADSurfaceSolid",
        "the stored exact solid is a G4CADSurfaceSolid (got " + solidTypeOf["exact"] + ")");
  const std::string expectedRod = form == "exact" ? "G4CADSurfaceSolid" : "G4CADHybridSolid";
  check(solidTypeOf["rod"] == expectedRod, "the exact surface rod is a " + expectedRod + " (got " + solidTypeOf["rod"] + ")");

  // Rays through the region of the detector: Geant4 and TGeo must see the same path in each solid.
  // The detector is at z = 1 m; inner sits 1 m above and below it, with the box at x = 10 cm, the tube at y = 20 cm
  // the Boolean bracket at y = -30 cm, the offset box at z = +40 cm and the exact tube at x = -20 cm. Every ray is aimed at
  // a point near one of the solids; the rod is at x = y = 30 cm.
  const G4ThreeVector aims[] = {{100., 0., 2000.}, {100., 0., 0.},   {0., 200., 2070.},
                                {0., 200., 70.},   {0., -300., 2020.}, {0., -300., 20.},
                                {50., -20., 2410.}, {50., -20., 410.}, {-200., 0., 2000.}, {-200., 0., 0.},
                                {300., 300., 2000.}, {300., 300., 0.}};
  constexpr std::size_t kAims = sizeof(aims) / sizeof(aims[0]);
  std::vector<Ray> rays = randomRays(200000, 1500.);
  const std::vector<Ray> jitter = randomRays(rays.size(), 60., 99);
  for (std::size_t index = 0; index < rays.size(); ++index) {
    rays[index].start += G4ThreeVector(0., 0., 1000.);
    rays[index].direction = (aims[index % kAims] + jitter[index].start - rays[index].start).unit();
  }
  for (const char* target : {"box", "tube", "bracket", "offset", "exact", "rod"}) {
    const ScanResult geant4 = scanWorld(world, rays, target);
    const ScanResult tgeo = scanTGeo(description.manager(), rays, target);
    const ScanDifference difference = compareScans(geant4, tgeo);
    long through = 0;
    for (const RayRecord& record : tgeo.rays) {
      through += record.pathInTarget > 0.;
    }
    std::cout << target << ": " << through << " rays through it, path mismatches " << difference.pathMismatch
              << ", largest difference " << difference.largestPathDifference << " mm, stuck " << geant4.stuckRays << "\n";
    check(through > 5000, std::string("rays reach ") + target);
    check(difference.pathMismatch == 0 && difference.referenceFailures == 0, std::string("Geant4 and TGeo agree on ") + target);
    check(geant4.stuckRays == 0 && geant4.endlessRays == 0, std::string("no stuck ray in ") + target);
  }
  return failures == 0 ? 0 : 1;
}
