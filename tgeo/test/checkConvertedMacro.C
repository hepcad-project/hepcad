// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Plain ROOT builds a converted folder's geom.C and compares the facet count of each mesh with its scene.json.
R__LOAD_LIBRARY(libHEPCadTGeo)
#include "hepcad/tgeo/Scene.h"

#include <TGeoManager.h>
#include <TGeoTessellated.h>
#include <TGeoVolume.h>
#include <TROOT.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <tuple>
#include <vector>

void checkConvertedMacro(const char* folder, const char* meshClass = "hepcad::HEPCadTessellated")
{
  const hepcad::Scene scene = hepcad::readScene(folder);
  std::vector<std::tuple<std::string, std::string, long>> expected, built;
  for (const auto& solid : scene.solids) {
    if (solid.kind == hepcad::SolidKind::Mesh) {
      expected.emplace_back(solid.name, meshClass, solid.triangles);
    }
  }
  gROOT->ProcessLine((".L " + scene.path("geom.C")).c_str());
  new TGeoManager("geom", "geom");
  auto* top = reinterpret_cast<TGeoVolume*>(gROOT->ProcessLine("build(true);"));
  if (top == nullptr) {
    printf("FAIL: build(true) of %s gave no volume\n", scene.path("geom.C").c_str());
    return;
  }
  for (TObject* object : *gGeoManager->GetListOfVolumes()) {
    auto* volume = static_cast<TGeoVolume*>(object);
    if (auto* mesh = dynamic_cast<TGeoTessellated*>(volume->GetShape())) {
      built.emplace_back(volume->GetName(), mesh->ClassName(), mesh->GetNfacets());
    }
  }
  std::sort(expected.begin(), expected.end());
  std::sort(built.begin(), built.end());
  long facets = 0;
  for (const auto& [name, kind, count] : built) {
    printf("%s: %s, %ld facets\n", name.c_str(), kind.c_str(), count);
    facets += count;
  }
  if (expected.empty() || built != expected) {
    printf("FAIL: %zu meshes built, scene.json has %zu; they differ by name, class or facet count\n", built.size(),
           expected.size());
    for (const auto& [name, kind, count] : expected) {
      printf("  scene.json: %s, %s, %ld facets\n", name.c_str(), kind.c_str(), count);
    }
    return;
  }
  printf("converted macro ok: %zu meshes, %ld facets\n", built.size(), facets);
}
