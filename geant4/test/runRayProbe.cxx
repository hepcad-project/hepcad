// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Replays one ray on a converted part and prints what every kernel says about it, step by step.
//
// hepcad-ray-probe --surfaces <file> [--facets <file>] --start x y z --dir dx dy dz   (start in mm)

#include "hepcad/g4/G4CADShapeAdapter.hh"

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"

#include "TGeoManager.h"
#include "TGeoShape.h"

#include <cstdio>
#include <iostream>
#include <string>

namespace
{

const char* name(EInside where)
{
  return where == kInside ? "inside" : where == kSurface ? "surface" : "outside";
}

/// Walk the ray through one solid the way a navigator would: alternate entry and exit distances.
void walk(const char* label, const TGeoShape& shape, G4ThreeVector point, const G4ThreeVector& direction)
{
  const hepcad::G4CADShapeAdapter solid(label, &shape);
  std::printf("== %s (%s)\n", label, shape.ClassName());
  for (int step = 0; step < 12; ++step) {
    const double tgeoPoint[3] = {point.x() / CLHEP::cm, point.y() / CLHEP::cm, point.z() / CLHEP::cm};
    const double tgeoDirection[3] = {direction.x(), direction.y(), direction.z()};
    const bool contains = shape.Contains(tgeoPoint);
    const EInside where = solid.Inside(point);
    const double toIn = solid.DistanceToIn(point, direction);
    const double toOut = solid.DistanceToOut(point, direction);
    std::printf("  step %d at (%.12g, %.12g, %.12g) mm: Contains %d, Inside %s, safety %.6g mm\n", step, point.x(), point.y(),
                point.z(), contains, name(where), shape.Safety(tgeoPoint, contains) * CLHEP::cm);
    std::printf("    G4   DistanceToIn %.15g  DistanceToOut %.15g mm\n", toIn, toOut);
    std::printf("    TGeo DistFromOutside %.15g  DistFromInside %.15g cm\n", shape.DistFromOutside(tgeoPoint, tgeoDirection, 3),
                shape.DistFromInside(tgeoPoint, tgeoDirection, 3));
    if (const auto* surface = dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(&shape)) {
      std::printf("    loop DistFromOutside %.15g  DistFromInside %.15g cm, Contains_Loop %d\n",
                  surface->DistFromOutside_Loop(tgeoPoint, tgeoDirection), surface->DistFromInside_Loop(tgeoPoint, tgeoDirection),
                  surface->Contains_Loop(tgeoPoint));
    }
    const double advance = where == kOutside ? toIn : toOut;
    if (advance == kInfinity) {
      break;
    }
    point += advance * direction;
  }
}

} // namespace

int main(int argc, char** argv)
{
  std::string surfaces;
  std::string facets;
  G4ThreeVector start;
  G4ThreeVector direction(0., 0., 1.);
  for (int i = 1; i < argc; ++i) {
    const std::string argument = argv[i];
    if (argument == "--surfaces" && i + 1 < argc) {
      surfaces = argv[++i];
    } else if (argument == "--facets" && i + 1 < argc) {
      facets = argv[++i];
    } else if (argument == "--start" && i + 3 < argc) {
      start.set(std::stod(argv[i + 1]), std::stod(argv[i + 2]), std::stod(argv[i + 3]));
      i += 3;
    } else if (argument == "--dir" && i + 3 < argc) {
      direction.set(std::stod(argv[i + 1]), std::stod(argv[i + 2]), std::stod(argv[i + 3]));
      i += 3;
    } else {
      std::cerr << "Usage: " << argv[0] << " --surfaces <file> [--facets <file>] --start x y z --dir dx dy dz\n";
      return 2;
    }
  }
  direction = direction.unit();
  new TGeoManager("probe", "probe");
  if (!surfaces.empty()) {
    auto* solid = new hepcad::HEPCadSurfaceSolid("surface");
    if (!hepcad::LoadSurfaceSolid(surfaces, *solid)) {
      return 1;
    }
    solid->CloseShape(false);
    walk("surface", *solid, start, direction);
  }
  if (!facets.empty()) {
    auto* mesh = new hepcad::HEPCadTessellated("mesh");
    if (!hepcad::LoadFacetSolid(facets, *mesh)) {
      return 1;
    }
    mesh->CloseShape(true, true, false);
    walk("mesh", *mesh, start, direction);
  }
  return 0;
}
