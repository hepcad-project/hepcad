// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The same materials as a TGeo C++ header, for the TGeo C++ route.
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMedium.h"

inline void defineDemoMaterials()
{
  Double_t stdParams[8] = {0.0, 2.0, 10.0, -20.0, -0.01, -0.3, 0.1, -0.8};
  Double_t airParams[8] = {0.0, 1.0, 15.0, 10.0, -1.0, -0.1, 0.1, -10.0};

  auto *m46j = new TGeoMixture("CARBONFIBERM46J", 3, 1.48);
  m46j->DefineElement(0, 12.0107, 6.0, 0.89335);
  m46j->DefineElement(1, 1.00794, 1.0, 0.03042);
  m46j->DefineElement(2, 15.9994, 8.0, 0.07623);
  new TGeoMedium("DEMO_CARBONFIBERM46J", 5001, m46j, stdParams);

  auto *peek = new TGeoMixture("TECAPEEKCF30", 3, 1.38);
  peek->DefineElement(0, 12.0107, 6.0, 0.85409);
  peek->DefineElement(1, 1.00794, 1.0, 0.02937);
  peek->DefineElement(2, 15.9994, 8.0, 0.11654);
  new TGeoMedium("DEMO_TECAPEEKCF30", 5002, peek, stdParams);

  auto *kapton = new TGeoMixture("Kapton", 4, 1.42);
  kapton->DefineElement(0, 12.0107, 6.0, 0.6911278);
  kapton->DefineElement(1, 1.00794, 1.0, 0.0263634);
  kapton->DefineElement(2, 14.0067, 7.0, 0.0732713);
  kapton->DefineElement(3, 15.9994, 8.0, 0.2092375);
  new TGeoMedium("DEMO_Kapton", 5003, kapton, stdParams);

  auto *water = new TGeoMixture("WATER", 2, 1.0);
  water->DefineElement(0, 1.00794, 1.0, 0.1118983);
  water->DefineElement(1, 15.9994, 8.0, 0.8881017);
  new TGeoMedium("DEMO_WATER", 5004, water, stdParams);

  auto *air = new TGeoMixture("Air", 4, 0.00114063);
  air->DefineElement(0, 12.0107, 6.0, 0.000124);
  air->DefineElement(1, 14.0067, 7.0, 0.755268);
  air->DefineElement(2, 15.9994, 8.0, 0.231781);
  air->DefineElement(3, 39.948, 18.0, 0.012827);
  new TGeoMedium("DEMO_Air", 5005, air, airParams);

  auto *steel = new TGeoMixture("Steel304L", 4, 7.9);
  steel->DefineElement(0, 55.845, 26.0, 0.695);
  steel->DefineElement(1, 51.9961, 24.0, 0.19);
  steel->DefineElement(2, 58.6934, 28.0, 0.10);
  steel->DefineElement(3, 54.938, 25.0, 0.015);
  new TGeoMedium("DEMO_Steel304L", 5006, steel, stdParams);
}
