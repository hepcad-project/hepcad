// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A material-budget scan of a converted folder along one ray up the z axis, and its materials against a reference.

#include "hepcad/tgeo/Scan.h"
#include "hepcad/tgeo/SceneBuilder.h"
R__LOAD_LIBRARY(libHEPCadTGeo)

#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMedium.h"
#include "TGeoVolume.h"

#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <utility>

/// Scans the ray from (x, y, -2) cm up the z axis for 10 cm through the model in \a folder, then compares each
/// material that \a reference names (standard_reference.csv of the library) with its density and X0 there.
void scan(const char* folder, double x, double y, const char* reference = "")
{
  new TGeoManager("scan", "material-budget scan");
  auto* vacuum = new TGeoMedium("Vacuum", 1, new TGeoMaterial("Vacuum", 0., 0., 0.));
  TGeoVolume* world = gGeoManager->MakeBox("world", vacuum, 50., 50., 50.);
  gGeoManager->SetTopVolume(world);
  hepcad::SceneBuildOptions options;
  options.medium = [vacuum](const hepcad::SceneMaterial& material) {
    TGeoMedium* medium = hepcad::makeMedium(material);
    return medium != nullptr ? medium : vacuum; // a material without composition, such as Default, is vacuum here
  };
  world->AddNode(hepcad::loadScene(folder, options).built.top, 1);
  gGeoManager->CloseGeometry();

  const double origin[3] = {x, y, -2.}, up[3] = {0., 0., 1.};
  const hepcad::ScanResult result = hepcad::scanRay(*gGeoManager, origin, up, 10.);
  printf("%-30s %-10s %7s\n", "placement", "material", "cm");
  for (const auto& step : result.steps) {
    printf("%-30s %-10s %7.3f\n", step.node->GetName(), step.material->GetName(), step.length);
  }
  printf("\n%-10s %7s %7s %7s\n", "material", "cm", "X0 cm", "x/X0");
  for (const auto& [material, length] : result.lengthByMaterial) {
    if (material->GetDensity() > 0.) {
      printf("%-10s %7.3f %7.3f %7.4f\n", material->GetName(), length, material->GetRadLen(), length / material->GetRadLen());
    }
  }
  printf("total x/X0 %.4f, x/lambda %.4f\n", result.radiationLengths, result.interactionLengths);

  // the reference: entry,density_g_cm3,reference,x0_g_cm2,...
  std::map<std::string, std::pair<double, double>> expected;
  std::ifstream csv(reference);
  if (*reference != '\0' && !csv) {
    printf("\ncannot read the reference %s\n", reference);
    return;
  }
  for (std::string line; std::getline(csv, line);) {
    std::stringstream cells(line);
    std::string entry, density, source, x0;
    std::getline(cells, entry, ',');
    std::getline(cells, density, ',');
    std::getline(cells, source, ',');
    std::getline(cells, x0, ',');
    if (!entry.empty() && entry[0] != '#' && entry != "entry") {
      expected[entry] = {std::stod(density), std::stod(x0)};
    }
  }
  if (expected.empty()) {
    return;
  }
  printf("\n%-10s %7s %7s %9s %9s %7s\n", "material", "g/cm3", "ref", "X0 g/cm2", "ref", "X0 %");
  for (const auto* object : *gGeoManager->GetListOfMaterials()) {
    const auto* material = static_cast<const TGeoMaterial*>(object);
    const auto found = expected.find(material->GetName());
    if (found != expected.end()) {
      const double x0 = material->GetRadLen() * material->GetDensity();
      printf("%-10s %7.3f %7.3f %9.3f %9.3f %+7.2f\n", material->GetName(), material->GetDensity(), found->second.first,
             x0, found->second.second, 100. * (x0 / found->second.second - 1.));
    }
  }
}
