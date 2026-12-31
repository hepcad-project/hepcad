// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Stated values arriving in Geant4 unchanged through Geant4Converter, from the compact file or from the manifest.
// Run with "compact" or "manifest"; one conversion per process.

#include "hepcad/dd4hep/Geant4Converter.h"

#include "CompactFixture.h"

#include <DD4hep/Detector.h>
#include <DDG4/Geant4GeometryInfo.h>

#include <G4Material.hh>
#include <G4SystemOfUnits.hh>

#include <cmath>
#include <iostream>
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

const G4Material* find(const std::string& name)
{
  for (const G4Material* material : *G4Material::GetMaterialTable()) {
    if (material->GetName() == name) {
      return material;
    }
  }
  return nullptr;
}

} // namespace

int main(int argc, char** argv)
{
  const std::string route = argc > 1 ? argv[1] : "compact";
  SceneFolder fixture("dd4hep_materials_" + route);
  auto& water = fixture.manifest["materials"][2];
  water["state"] = "liquid";
  water["radlen_cm"] = 36.083;
  water["intlen_cm"] = 75.375;
  CompactOptions options;
  if (route == "compact") {
    writeCompactMaterials(fixture);
    options.sceneAttributes = "materials=\"compact\"";
    options.includes = "<gdmlFile ref=\"materials.gdml\"/>";
  } else {
    // A name without a NIST meaning, so that Geant4 cannot look anything up by it.
    water["name"] = "W2";
    fixture.manifest["solids"][1]["material"] = "W2";
  }
  dd4hep::Detector& description = dd4hep::Detector::getInstance("materials");
  description.fromXML(writeCompact(fixture, options));
  hepcad::Geant4Converter converter(description, dd4hep::DEBUG);
  converter.create(description.world()).detach();

  const G4Material* arrived = find(route == "compact" ? "CAD_WATER" : "W2");
  check(arrived != nullptr, "the water reaches Geant4");
  if (arrived != nullptr) {
    check(std::abs(arrived->GetDensity() / (g / cm3) - 1.) < 1.e-9, "its stated density");
    check(std::abs(arrived->GetFractionVector()[0] - 0.112) < 1.e-9, "its stated mass fraction");
    check(route == "compact" || arrived->GetState() == kStateLiquid, "its stated state, where the route carries it");
  }
  check(find(route == "compact" ? "CAD_ALUMINIUM" : "ALUMINIUM") != nullptr, "the aluminium reaches Geant4");
  return failures == 0 ? 0 : 1;
}
