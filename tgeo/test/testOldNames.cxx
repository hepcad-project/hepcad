// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Files written before the rename to HEPCad read as the renamed classes (tgeo/src/OldNames.cxx), without a warning.
// data/old-names.root was written by the library under its former name: a mesh box, a surface tube, a flat-CSG box
// and an assembly, as keys and in a geometry, and two mesh boxes whose facets needed flips.

#define BOOST_TEST_MODULE Test old class names
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadAssembly.h"
#include "hepcad/tgeo/HEPCadFlatCSG.h"
#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#include "TError.h"
#include "TFile.h"
#include "TGeoManager.h"
#include "TGeoNode.h"
#include "TGeoVolume.h"

#include <array>
#include <memory>
#include <string>

namespace
{
int warnings = 0;

void countWarnings(int level, bool abort, const char* location, const char* message)
{
  if (level >= kWarning) {
    ++warnings;
  }
  DefaultErrorHandler(level, abort, location, message);
}

std::unique_ptr<TFile> openOldFile()
{
  return std::unique_ptr<TFile>(TFile::Open(HEPCAD_OLD_NAMES_FILE));
}
} // namespace

BOOST_AUTO_TEST_CASE(EachShapeReadsAsItsNewClass)
{
  warnings = 0;
  SetErrorHandler(countWarnings);
  auto file = openOldFile();
  BOOST_REQUIRE(file && !file->IsZombie());
  auto* mesh = file->Get<hepcad::HEPCadTessellated>("mesh");
  auto* surface = file->Get<hepcad::HEPCadSurfaceSolid>("surface");
  auto* flat = file->Get<hepcad::HEPCadFlatCSG>("flat");
  auto* assembly = file->Get<hepcad::HEPCadAssembly>("assembly");
  SetErrorHandler(DefaultErrorHandler);
  BOOST_REQUIRE(mesh != nullptr && surface != nullptr && flat != nullptr && assembly != nullptr);
  BOOST_CHECK_EQUAL(warnings, 0);
  BOOST_CHECK_EQUAL(std::string(mesh->ClassName()), "hepcad::HEPCadTessellated");
  BOOST_CHECK_EQUAL(std::string(surface->ClassName()), "hepcad::HEPCadSurfaceSolid");
  BOOST_CHECK_EQUAL(std::string(flat->ClassName()), "hepcad::HEPCadFlatCSG");
  BOOST_CHECK_EQUAL(std::string(assembly->ClassName()), "hepcad::HEPCadAssembly");

  // the box 1 x 2 x 3, the tube of radii 1 and 2, the box 2 x 1 x 3, each about its origin
  const double centre[3] = {0., 0., 0.}, ring[3] = {1.5, 0., 0.}, far[3] = {2.5, 0., 0.};
  BOOST_CHECK(mesh->Contains(centre));
  BOOST_CHECK(!mesh->Contains(ring));
  BOOST_CHECK(surface->Contains(ring));
  BOOST_CHECK(!surface->Contains(centre));
  BOOST_CHECK(flat->IsClosed()); // the read rule ran for the old name
  BOOST_CHECK(flat->Contains(ring));
  BOOST_CHECK(!flat->Contains(far));
  // the shapes made ROOT's default geometry, which owns them; it goes, so that the next case loads its own silently
  delete gGeoManager;
}

BOOST_AUTO_TEST_CASE(TheGeometryReadsAndNavigates)
{
  warnings = 0;
  SetErrorHandler(countWarnings);
  auto file = openOldFile();
  BOOST_REQUIRE(file && !file->IsZombie());
  auto* geometry = file->Get<TGeoManager>("geometry");
  SetErrorHandler(DefaultErrorHandler);
  BOOST_REQUIRE(geometry != nullptr);
  BOOST_CHECK_EQUAL(warnings, 0);
  BOOST_CHECK_EQUAL(std::string(geometry->GetVolume("meshVolume")->GetShape()->ClassName()), "hepcad::HEPCadTessellated");
  BOOST_CHECK_EQUAL(std::string(geometry->GetVolume("surfaceVolume")->GetShape()->ClassName()),
                    "hepcad::HEPCadSurfaceSolid");
  BOOST_CHECK_EQUAL(std::string(geometry->GetVolume("flatVolume")->GetShape()->ClassName()), "hepcad::HEPCadFlatCSG");
  BOOST_CHECK_EQUAL(std::string(geometry->GetVolume("group")->GetShape()->ClassName()), "hepcad::HEPCadAssembly");
  const std::pair<std::array<double, 3>, std::string> points[] = {
    {{-20., 0., 0.}, "meshVolume"}, {{1.5, 0., 0.}, "surfaceVolume"}, {{21.5, 0., 0.}, "flatVolume"},
    {{0., 20., 0.}, "piece"}, {{0., 0., 0.}, "top"}};
  for (const auto& [point, volume] : points) {
    const TGeoNode* node = geometry->FindNode(point[0], point[1], point[2]);
    BOOST_REQUIRE(node != nullptr);
    BOOST_CHECK_EQUAL(std::string(node->GetVolume()->GetName()), volume);
  }
}

BOOST_AUTO_TEST_CASE(TheStoredNormalsAreRead)
{
  auto file = openOldFile();
  BOOST_REQUIRE(file && !file->IsZombie());
  // the box 1 x 2 x 3, whose faces y = -2 and x = +1 the old library flipped outward when it closed the box
  auto* flipped = file->Get<hepcad::HEPCadTessellated>("flipped");
  // the same, with the stored normal of one facet of x = +1 turned inward after the close
  auto* marked = file->Get<hepcad::HEPCadTessellated>("marked");
  BOOST_REQUIRE(flipped != nullptr && marked != nullptr);
  const double centre[3] = {0., 0., 0.}, outside[3] = {0., -2.5, 0.};
  BOOST_CHECK(flipped->Contains(centre));
  BOOST_CHECK(!flipped->Contains(outside));
  const double down[3] = {0., -1., 0.}, east[3] = {1., 0., 0.};
  BOOST_CHECK_CLOSE(flipped->DistFromInside(centre, down), 2., 1.e-9);
  // a point below the diagonal of x = +1, so that the ray leaves through the facet whose normal the marked box turned
  const double belowDiagonal[3] = {0., 1., -1.5};
  BOOST_CHECK_CLOSE(flipped->DistFromInside(belowDiagonal, east), 1., 1.e-9);
  // the turned facet is not left, so the ray finds no way out; a reader that recomputed the normals would answer 1
  BOOST_CHECK_GE(marked->DistFromInside(belowDiagonal, east), TGeoShape::Big());
  delete gGeoManager;
}
