// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Reading a scene manifest and building its TGeo volumes.

#define BOOST_TEST_MODULE Test scene manifest
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/Scene.h"
#include "hepcad/tgeo/SceneBuilder.h"

#include "SceneFixture.h"

#include <TGeoSystemOfUnits.h>

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/tgeo/HEPCadHybridSolid.h"

#include "../src/Sha256.h"

#include "TEnv.h"
#include "TFile.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMatrix.h"
#include "TGeoMedium.h"
#include "TGeoNode.h"
#include "TObjArray.h"
#include "TGeoTessellated.h"
#include "TGeoTube.h"
#include "TGeoVolume.h"

#include <nlohmann/json.hpp>

#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <string>

#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

using json = nlohmann::json;
namespace fs = std::filesystem;
using namespace hepcad;
using hepcad::test::SceneFolder;

namespace
{

/// A fresh TGeoManager per test, with media built from the manifest and vacuum for anything unresolved.
SceneBuildOptions freshGeometry(const std::string& name)
{
  new TGeoManager(name.c_str(), "scene test");
  SceneBuildOptions options;
  options.medium = [](const SceneMaterial& material) {
    TGeoMedium* medium = makeMedium(material);
    return medium != nullptr ? medium : new TGeoMedium(material.name.c_str(), 1, new TGeoMaterial(material.name.c_str(), 0., 0., 0.));
  };
  return options;
}

/// How many nodes the tree below \a id has, itself included, counted on the manifest alone.
int countNodes(const Scene& scene, const std::string& id)
{
  int count = 1;
  for (const ScenePlacement& placement : scene.placements) {
    if (placement.parent == id) {
      count += countNodes(scene, placement.child);
    }
  }
  return count;
}

void expectRejected(const SceneFolder& fixture, const json& document, const std::string& expected)
{
  const std::string path = fixture.write(document);
  BOOST_CHECK_EXCEPTION(readScene(path), std::runtime_error, [&](const std::runtime_error& error) {
    const bool named = std::string(error.what()).find(expected) != std::string::npos;
    if (!named) {
      BOOST_TEST_MESSAGE("got: " << error.what());
    }
    return named;
  });
}

} // namespace

BOOST_AUTO_TEST_CASE(ReadsEverythingTheManifestStates)
{
  const SceneFolder fixture("read");
  const Scene scene = readScene(fixture.write());
  BOOST_CHECK_EQUAL(scene.folder, fixture.folder.string());
  BOOST_CHECK(scene.complete);
  BOOST_REQUIRE_EQUAL(scene.solids.size(), 5u);
  BOOST_REQUIRE_EQUAL(scene.placements.size(), 5u);
  BOOST_REQUIRE_EQUAL(scene.materials.size(), 3u);

  const SceneSolid* tube = scene.findSolid("0:2");
  BOOST_REQUIRE(tube != nullptr);
  BOOST_CHECK(tube->kind == SolidKind::Shape);
  BOOST_CHECK_EQUAL(tube->file, "shape_tube.root");
  BOOST_CHECK_EQUAL(tube->mesh, "facets_tube.bin");
  BOOST_CHECK_EQUAL(tube->triangles, 12);
  BOOST_CHECK_EQUAL(scene.path(tube->file), (fixture.folder / "shape_tube.root").string());

  const SceneMaterial* water = scene.findMaterial("WATER");
  BOOST_REQUIRE(water != nullptr);
  BOOST_CHECK(water->resolved);
  BOOST_REQUIRE_EQUAL(water->elements.size(), 2u);
  BOOST_CHECK_EQUAL(water->elements[1].symbol, "O");
  BOOST_CHECK_CLOSE(water->elements[1].massFraction, 0.888, 1.e-9);
  BOOST_CHECK(!scene.findMaterial("Default")->resolved);

  BOOST_CHECK_EQUAL(scene.placements[1].copy, 2);
  BOOST_CHECK_EQUAL(scene.placements[1].rotation[1], -1.);
  BOOST_CHECK_EQUAL(scene.placements[1].translation[1], 20.);
  BOOST_CHECK(scene.findSolid("nope") == nullptr);
}

BOOST_AUTO_TEST_CASE(ReadsAndBuildsTheOptionalMaterialFields)
{
  SceneFolder fixture("newfields");
  fixture.manifest["materials"].push_back(
    {{"name", "Gas"},
     {"resolved", true},
     {"nist", "G4_AIR"},
     {"density_g_cm3", 0.0012},
     {"radlen_cm", 30000.},
     {"intlen_cm", 70000.},
     {"state", "gas"},
     {"temperature_K", 293.15},
     {"pressure_Pa", 101325.},
     {"mee_eV", 85.7},
     {"origin", "materials.csv:6"},
     {"compact_name", "CAD_Gas"},
     {"medium", {{"isvol", 0.}, {"ifield", 1.}, {"fieldm", 15.}, {"tmaxfd", 10.}, {"stemax", -1.}, {"deemax", -0.1}, {"epsil", 0.1}, {"stmin", -10.}}},
     {"elements", {{{"symbol", "N"}, {"Z", 7}, {"A_g_mol", 14.}, {"mass_fraction", 0.8}}, {{"symbol", "O"}, {"Z", 8}, {"A_g_mol", 16.}, {"mass_fraction", 0.2}}}}});
  const Scene scene = readScene(fixture.write());
  const SceneMaterial* gas = scene.findMaterial("Gas");
  BOOST_REQUIRE(gas != nullptr);
  BOOST_CHECK_EQUAL(gas->state, "gas");
  BOOST_CHECK_EQUAL(gas->temperature, 293.15);
  BOOST_CHECK_EQUAL(gas->pressure, 101325.);
  BOOST_CHECK_EQUAL(gas->origin, "materials.csv:6");
  BOOST_CHECK_EQUAL(gas->compactName, "CAD_Gas");
  BOOST_REQUIRE(gas->hasMedium);
  BOOST_CHECK_EQUAL(gas->medium[2], 15.);
  BOOST_CHECK_EQUAL(gas->medium[7], -10.);

  TGeoManager manager("newfields", "newfields");
  TGeoMedium* medium = makeMedium(*gas);
  BOOST_REQUIRE(medium != nullptr);
  BOOST_CHECK_EQUAL(medium->GetParam(1), 1.);
  BOOST_CHECK_EQUAL(medium->GetParam(2), 15.);
  BOOST_CHECK_EQUAL(medium->GetParam(7), -10.);
  // TGeoMedium copies more parameters than the eight given, and those after them must arrive as zero
  BOOST_CHECK_EQUAL(medium->GetParam(8), 0.);
  BOOST_CHECK_EQUAL(medium->GetParam(9), 0.);
  const TGeoMaterial* built = medium->GetMaterial();
  BOOST_CHECK_EQUAL(built->GetRadLen(), 30000.);
  BOOST_CHECK_EQUAL(built->GetIntLen(), 70000.);
  BOOST_CHECK(built->GetState() == TGeoMaterial::kMatStateGas);
  BOOST_CHECK_EQUAL(built->GetTemperature(), 293.15);
  BOOST_CHECK_CLOSE(built->GetPressure(), 101325. * TGeoUnit::pascal, 1.e-9);
  // An old manifest may hold a mean excitation energy; nothing reads it.
  Bool_t missing = kFALSE;
  const_cast<TGeoMaterial*>(built)->GetConstProperty("MeanExcitationEnergy", &missing);
  BOOST_CHECK(missing);
}

BOOST_AUTO_TEST_CASE(AnOldManifestStillLoadsWithoutTheOptionalFields)
{
  const SceneFolder fixture("oldfields");
  const Scene scene = readScene(fixture.write());
  const SceneMaterial* water = scene.findMaterial("WATER");
  BOOST_REQUIRE(water != nullptr);
  BOOST_CHECK(water->state.empty());
  BOOST_CHECK_EQUAL(water->temperature, 0.);
  BOOST_CHECK_EQUAL(water->pressure, 0.);
  BOOST_CHECK(water->origin.empty());
  BOOST_CHECK(water->compactName.empty());
  BOOST_CHECK(!water->hasMedium);
  TGeoManager manager("oldfields", "oldfields");
  TGeoMedium* medium = makeMedium(*water);
  BOOST_REQUIRE(medium != nullptr);
  BOOST_CHECK_EQUAL(medium->GetParam(1), 0.);
  BOOST_CHECK(medium->GetMaterial()->GetState() == TGeoMaterial::kMatStateUndefined);
}

BOOST_AUTO_TEST_CASE(AVersionTwoManifestWithItsConverterRecordLoads)
{
  const SceneFolder fixture("version2");
  json document = fixture.manifest;
  document["version"] = 2;
  document["converter"] = {{"version", "v1-2-gabc"},
                           {"mesh", {{"meshed", true}, {"linear_deflection_cm", 0.01}, {"angular_deflection_rad", 0.1}}},
                           {"options", {{"csg", "auto"}}}};
  const Scene scene = readScene(fixture.write(document));
  BOOST_CHECK_EQUAL(scene.solids.size(), fixture.manifest["solids"].size());
}

BOOST_AUTO_TEST_CASE(RefusesWhatItCannotBuild)
{
  const SceneFolder fixture("refuse");
  BOOST_CHECK_THROW(readScene((fixture.folder / "missing.json").string()), std::runtime_error);

  json document = fixture.manifest;
  document["format"] = "something-else";
  expectRejected(fixture, document, "is not a 'hepcad-scene' file");

  document = fixture.manifest;
  document["version"] = 3;
  expectRejected(fixture, document, "has version 3");

  document = fixture.manifest;
  document["version"] = 0;
  expectRejected(fixture, document, "has version 0");

  document = fixture.manifest;
  document["length_unit"] = "mm";
  expectRejected(fixture, document, "only cm is supported");

  document = fixture.manifest;
  document["solids"][0]["file"] = "/etc/passwd";
  expectRejected(fixture, document, "not relative to the manifest");

  document = fixture.manifest;
  document["solids"][0]["mesh"] = "../elsewhere/facets.bin";
  expectRejected(fixture, document, "not relative to the manifest");

  document = fixture.manifest;
  document["solids"][0]["kind"] = "nurbs";
  expectRejected(fixture, document, "unknown solid kind 'nurbs'");

  document = fixture.manifest;
  document["solids"][0].erase("file");
  expectRejected(fixture, document, "names no file");

  document = fixture.manifest;
  document["solids"][0]["material"] = "UNOBTAINIUM";
  expectRejected(fixture, document, "names material 'UNOBTAINIUM'");

  document = fixture.manifest;
  document["solids"][1]["id"] = "0:1";
  expectRejected(fixture, document, "appears twice");

  document = fixture.manifest;
  document["placements"][0]["child"] = "0:77";
  expectRejected(fixture, document, "names solid '0:77'");

  document = fixture.manifest;
  document["placements"][0]["rotation"] = {1, 0, 0};
  expectRejected(fixture, document, "9 numbers under 'rotation'");

  document = fixture.manifest;
  document["tops"] = json::array();
  expectRejected(fixture, document, "names no top solid");

  document = fixture.manifest;
  document.erase("solids");
  expectRejected(fixture, document, "is missing a field");

  std::ofstream(fixture.folder / "scene.json") << "{ not json";
  BOOST_CHECK_THROW(readScene((fixture.folder / "scene.json").string()), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(BuildsTheTree)
{
  const SceneFolder fixture("build");
  const Scene scene = readScene(fixture.write());
  const BuiltScene built = buildScene(scene, freshGeometry("build"));

  BOOST_REQUIRE(built.top != nullptr);
  BOOST_CHECK_EQUAL(std::string(built.top->GetName()), "outer");
  BOOST_CHECK(built.top->IsAssembly());
  BOOST_CHECK_EQUAL(built.top->GetNdaughters(), 3);
  BOOST_CHECK_EQUAL(built.volumes.size(), 5u);

  TGeoVolume* inner = built.volumes.at("0:8");
  BOOST_CHECK_EQUAL(inner->GetNdaughters(), 2);
  BOOST_CHECK_EQUAL(built.top->GetNode(0)->GetVolume(), inner);
  BOOST_CHECK_EQUAL(built.top->GetNode(1)->GetVolume(), inner); // one definition, placed twice
  BOOST_CHECK_EQUAL(built.top->GetNode(0)->GetNumber(), 3);
  BOOST_CHECK_CLOSE(built.top->GetNode(1)->GetMatrix()->GetTranslation()[2], -100., 1.e-12);

  TGeoVolume* box = built.volumes.at("0:1");
  BOOST_CHECK_EQUAL(std::string(box->GetShape()->ClassName()), "hepcad::HEPCadTessellated");
  BOOST_CHECK_CLOSE(box->GetShape()->Capacity(), 2. * 4. * 6., 1.e-6);
  BOOST_CHECK_EQUAL(std::string(box->GetMedium()->GetName()), "ALUMINIUM");
  BOOST_CHECK_CLOSE(box->GetMaterial()->GetDensity(), 2.699, 1.e-9);
  BOOST_CHECK_CLOSE(box->GetMaterial()->GetZ(), 13., 1.e-9);
  BOOST_CHECK_CLOSE(box->GetMaterial()->GetRadLen(), 8.9, 1.e-6); // the manifest's value, not TGeo's own estimate
  BOOST_CHECK_CLOSE(box->GetMaterial()->GetIntLen(), 38.9, 1.e-6);

  TGeoVolume* tube = built.volumes.at("0:2");
  BOOST_CHECK_EQUAL(std::string(tube->GetShape()->ClassName()), "TGeoTube");
  BOOST_CHECK_EQUAL(std::string(tube->GetShape()->GetName()), "tube");
  BOOST_CHECK(tube->GetMaterial()->IsMixture());
  BOOST_CHECK_EQUAL(tube->GetMaterial()->GetNelements(), 2);

  BOOST_CHECK_EQUAL(std::string(built.volumes.at("0:3")->GetShape()->ClassName()), "TGeoBBox");
}

// The entry point of a detector builder: a converted folder, built for a mother volume of the builder's own.
BOOST_AUTO_TEST_CASE(LoadSceneBuildsAFolderForAMotherVolume)
{
  const SceneFolder fixture("load");
  fixture.write();
  // without a medium, the material that the manifest does not resolve is an error that names it
  new TGeoManager("load", "scene test");
  BOOST_CHECK_EXCEPTION(loadScene(fixture.folder.string()), std::runtime_error, [](const std::runtime_error& error) {
    return std::string(error.what()).find("'Default'") != std::string::npos;
  });
  const LoadedScene loaded = loadScene(fixture.folder.string(), freshGeometry("load2"));
  BOOST_CHECK_EQUAL(loaded.built.volumes.size(), 5u);
  auto* air = new TGeoMedium("air", 1, new TGeoMaterial("air", 0., 0., 0.));
  TGeoVolume* world = gGeoManager->MakeBox("world", air, 300., 300., 300.);
  TGeoVolume* mother = gGeoManager->MakeBox("mother", air, 200., 200., 200.);
  gGeoManager->SetTopVolume(world);
  world->AddNode(mother, 1);
  mother->AddNode(loaded.built.top, 1, new TGeoTranslation(0., 0., 50.));
  gGeoManager->CloseGeometry();
  gGeoManager->CheckOverlaps(1.e-4);
  BOOST_CHECK_EQUAL(gGeoManager->GetListOfOverlaps()->GetEntries(), 0);
  // the box of inner, placed at (10, 0, 100) in the model, which is at z = 50 in the mother
  const TGeoNode* node = gGeoManager->FindNode(10., 0., 150.);
  BOOST_REQUIRE(node != nullptr);
  BOOST_CHECK_EQUAL(std::string(node->GetVolume()->GetName()), "box");
}

// A node's TGeoCombiTrans owns its rotation, so that TGeo frees the rotation with the matrix.
BOOST_AUTO_TEST_CASE(ANodeMatrixOwnsItsRotation)
{
  SceneFolder fixture("owned");
  // the box has no shape placement, so a rotation of its placement makes a rotating TGeoCombiTrans
  fixture.manifest["placements"][0]["rotation"] = {0, -1, 0, 1, 0, 0, 0, 0, 1};
  const BuiltScene built = buildScene(readScene(fixture.write()), freshGeometry("owned"));
  int rotating = 0;
  for (const auto& [id, volume] : built.volumes) {
    for (int i = 0; i < volume->GetNdaughters(); ++i) {
      const auto* combi = dynamic_cast<const TGeoCombiTrans*>(volume->GetNode(i)->GetMatrix());
      if (combi != nullptr && combi->IsRotation()) {
        ++rotating;
        BOOST_CHECK_MESSAGE(combi->IsOwned(),
                            "node " << volume->GetNode(i)->GetName() << " does not own its rotation");
      }
    }
  }
  BOOST_CHECK_GT(rotating, 0);
}

// The node matrix is partPlacement * shapePlacement: the tube's own +7 cm along z is applied first,
// then the part's rotation about z and its translation.
BOOST_AUTO_TEST_CASE(ComposesTheShapePlacement)
{
  const SceneFolder fixture("compose");
  const BuiltScene built = buildScene(readScene(fixture.write()), freshGeometry("compose"));
  const TGeoNode* node = built.volumes.at("0:8")->GetNode(1);
  BOOST_REQUIRE_EQUAL(node->GetVolume(), built.volumes.at("0:2"));
  const double local[3] = {1., 0., 0.};
  double master[3];
  node->GetMatrix()->LocalToMaster(local, master);
  BOOST_CHECK_SMALL(master[0] - 0., 1.e-12);
  BOOST_CHECK_SMALL(master[1] - 21., 1.e-12);
  BOOST_CHECK_SMALL(master[2] - 7., 1.e-12);

  // The box has no shape placement, so its node carries the part placement alone.
  BOOST_CHECK_CLOSE(built.volumes.at("0:8")->GetNode(0)->GetMatrix()->GetTranslation()[0], 10., 1.e-12);
}

BOOST_AUTO_TEST_CASE(MeshBackendAndMeshOnlyAreChoices)
{
  const SceneFolder fixture("mesh");
  const Scene scene = readScene(fixture.write());

  SceneBuildOptions options = freshGeometry("mesh-tgeo");
  options.mesh = MeshBackend::TGeo;
  BuiltScene built = buildScene(scene, options);
  BOOST_CHECK_EQUAL(std::string(built.volumes.at("0:1")->GetShape()->ClassName()), "TGeoTessellated");
  BOOST_CHECK_EQUAL(static_cast<TGeoTessellated*>(built.volumes.at("0:1")->GetShape())->GetNfacets(), 12);
  BOOST_CHECK_EQUAL(std::string(built.volumes.at("0:2")->GetShape()->ClassName()), "TGeoTube");

  options = freshGeometry("mesh-only");
  options.meshOnly = true;
  built = buildScene(scene, options);
  BOOST_CHECK_EQUAL(std::string(built.volumes.at("0:2")->GetShape()->ClassName()), "hepcad::HEPCadTessellated");
  // The mesh is already in the part's frame, so the stored shape's own placement must not be applied.
  BOOST_CHECK_SMALL(built.volumes.at("0:8")->GetNode(1)->GetMatrix()->GetTranslation()[2], 1.e-12);
  BOOST_CHECK_EQUAL(std::string(built.volumes.at("0:3")->GetShape()->ClassName()), "TGeoBBox");
}

BOOST_AUTO_TEST_CASE(ExactOnlyRefusesAMeshedSolidAndNamesIt)
{
  const SceneFolder fixture("exact-only");
  const Scene scene = readScene(fixture.write());
  SceneBuildOptions options = freshGeometry("exact-only");
  options.exactOnly = true;
  BOOST_CHECK_EXCEPTION(buildScene(scene, options), std::runtime_error, [](const std::runtime_error& error) {
    const std::string what = error.what();
    return what.find("exact only") != std::string::npos && what.find("'box' [0:1]") != std::string::npos;
  });
  options = freshGeometry("exact-only-and-mesh-only");
  options.exactOnly = true;
  options.meshOnly = true;
  BOOST_CHECK_THROW(buildScene(scene, options), std::runtime_error);

  // without the mesh solid the same scene builds
  Scene exact = scene;
  for (SceneSolid& solid : exact.solids) {
    if (solid.kind == SolidKind::Mesh) {
      solid.kind = SolidKind::Placeholder;
    }
  }
  options = freshGeometry("exact-only-exact");
  options.exactOnly = true;
  BOOST_CHECK_NO_THROW(buildScene(exact, options));
}

// A stored shape that is itself a mesh is a mesh too: exact only refuses it after loading, by its class.
BOOST_AUTO_TEST_CASE(ExactOnlyRefusesAStoredShapeThatIsAMesh)
{
  const SceneFolder fixture("exact-only-stored-mesh");
  {
    TFile file((fixture.folder / "shape_tess.root").c_str(), "RECREATE");
    TGeoTessellated tess("stored", 4);
    const ROOT::Geom::Vertex_t a{0., 0., 0.}, b{1., 0., 0.}, c{0., 1., 0.}, d{0., 0., 1.};
    tess.AddFacet(a, c, b);
    tess.AddFacet(a, b, d);
    tess.AddFacet(a, d, c);
    tess.AddFacet(b, c, d);
    tess.CloseShape();
    file.WriteObject(&tess, "shape");
  }
  json document = fixture.manifest;
  for (auto& solid : document["solids"]) {
    if (solid["kind"] == "mesh") {
      solid["kind"] = "placeholder";
      solid.erase("file");
    }
    if (solid["id"] == "0:2") {
      solid["file"] = "shape_tess.root";
    }
  }
  const Scene scene = readScene(fixture.write(document));
  SceneBuildOptions options = freshGeometry("exact-only-stored-mesh");
  options.exactOnly = true;
  BOOST_CHECK_EXCEPTION(buildScene(scene, options), std::runtime_error, [](const std::runtime_error& error) {
    const std::string what = error.what();
    BOOST_TEST_MESSAGE("got: " << what);
    return what.find("exact only") != std::string::npos && what.find("'tube' [0:2]") != std::string::npos &&
           what.find("TGeoTessellated") != std::string::npos;
  });
  // without exact only the same scene builds
  BOOST_CHECK_NO_THROW(buildScene(scene, freshGeometry("stored-mesh")));
}

// A triangle without area bounds nothing; Geant4's tessellated solid would refuse the whole mesh over it.
namespace
{
/// The rod's shape when the scene of \a fixture is built with \a form.
const TGeoShape* rodShape(const SceneFolder& fixture, SurfaceForm form, BuiltScene* out = nullptr, bool exactOnly = false,
                          bool meshOnly = false)
{
  SceneBuildOptions options = freshGeometry("rod");
  options.surfaceForm = form;
  options.exactOnly = exactOnly;
  options.meshOnly = meshOnly;
  BuiltScene built = buildScene(readScene(fixture.write()), options);
  const TGeoShape* shape = built.volumes.at("0:7")->GetShape();
  if (out != nullptr) {
    *out = built;
  }
  return shape;
}

/// Queries on which two shapes differ: containment and both ray distances, on points around the rod.
long rodDifferences(const TGeoShape& a, const TGeoShape& b)
{
  long differences = 0;
  for (int i = 0; i < 4000; ++i) {
    const double phi = 0.37 * i, z = -4. + 8. * ((i * 7919) % 4000) / 4000., r = 3. * ((i * 104729) % 4000) / 4000.;
    const double p[3] = {r * std::cos(phi), r * std::sin(phi), z};
    const double d[3] = {std::cos(1.3 * i) * 0.6, std::sin(1.3 * i) * 0.6, 0.8 * (i % 2 == 0 ? 1. : -1.)};
    const bool in = a.Contains(p);
    differences += in != b.Contains(p);
    differences += in ? a.DistFromInside(p, d, 3) != b.DistFromInside(p, d, 3) : a.DistFromOutside(p, d, 3) != b.DistFromOutside(p, d, 3);
  }
  return differences;
}
} // namespace

BOOST_AUTO_TEST_CASE(AValidHybridSidecarMakesTheSurfaceSolidAHybrid)
{
  SceneFolder fixture("hybrid_valid");
  fixture.addSurfaceRod();
  BuiltScene built;
  BOOST_REQUIRE(dynamic_cast<const hepcad::HEPCadHybridSolid*>(rodShape(fixture, SurfaceForm::Auto, &built)) != nullptr);
  BOOST_CHECK_EQUAL(built.hybridSolids, 1);
  BOOST_CHECK_EQUAL(built.exactSurfaceSolids, 0);
  BOOST_CHECK(built.hybridFallbacks.empty());
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadHybridSolid*>(rodShape(fixture, SurfaceForm::Hybrid)) != nullptr);

  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(rodShape(fixture, SurfaceForm::Exact, &built)) != nullptr);
  BOOST_CHECK_EQUAL(built.hybridSolids, 0);
  BOOST_CHECK_EQUAL(built.exactSurfaceSolids, 1);

  // the hybrid answers as the exact solid of the same surfaces; both in one geometry, which a new one would delete
  SceneBuildOptions options = freshGeometry("rod_both");
  const Scene scene = readScene(fixture.write());
  options.surfaceForm = SurfaceForm::Exact;
  const TGeoShape* exact = buildScene(scene, options).volumes.at("0:7")->GetShape();
  options.surfaceForm = SurfaceForm::Hybrid;
  const TGeoShape* again = buildScene(scene, options).volumes.at("0:7")->GetShape();
  BOOST_REQUIRE(dynamic_cast<const hepcad::HEPCadHybridSolid*>(again) != nullptr);
  BOOST_CHECK_EQUAL(rodDifferences(*exact, *again), 0);
  // the comparison sees a 48-sided mesh of the same rod
  options.meshOnly = true;
  BOOST_CHECK_GT(rodDifferences(*exact, *buildScene(scene, options).volumes.at("0:7")->GetShape()), 0);

  // mesh_only stays the mesh
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(rodShape(fixture, SurfaceForm::Auto, nullptr, false, true)) != nullptr);
}

// A mesh with holes that the converter could not close misleads navigation: the mesh variants take the exact solid.
BOOST_AUTO_TEST_CASE(AnOpenMeshGivesTheMeshVariantsTheExactSolidAndIsNamed)
{
  SceneFolder fixture("open_rod");
  fixture.addSurfaceRod();
  fixture.manifest["solids"].back()["mesh_open"] = true;
  BuiltScene built;
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(
                rodShape(fixture, SurfaceForm::Exact, &built, false, true)) != nullptr);
  BOOST_REQUIRE_EQUAL(built.openMeshes.size(), 1u);
  BOOST_CHECK_EQUAL(built.openMeshes[0], "'rod' [0:7] is built as the exact solid");
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadHybridSolid*>(
                rodShape(fixture, SurfaceForm::Auto, &built, false, true)) != nullptr);
  BOOST_REQUIRE_EQUAL(built.openMeshes.size(), 1u);
  BOOST_CHECK_EQUAL(built.openMeshes[0], "'rod' [0:7] is built as the hybrid");
  // outside the mesh variants the mark changes nothing and is not reported
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadHybridSolid*>(rodShape(fixture, SurfaceForm::Auto, &built)) != nullptr);
  BOOST_CHECK(built.openMeshes.empty());
  // without the mark the mesh variant stays the mesh
  fixture.manifest["solids"].back().erase("mesh_open");
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(
                rodShape(fixture, SurfaceForm::Auto, &built, false, true)) != nullptr);
  BOOST_CHECK(built.openMeshes.empty());
}

BOOST_AUTO_TEST_CASE(AStoredShapeWithAnOpenMeshAvoidsItUnderMeshOnlyAndIsNamed)
{
  SceneFolder fixture("open_stored");
  fixture.manifest["solids"][1]["mesh_open"] = true;
  SceneBuildOptions options = freshGeometry("open_stored");
  options.meshOnly = true;
  const BuiltScene built = buildScene(readScene(fixture.write()), options);
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(built.volumes.at("0:2")->GetShape()) == nullptr);
  BOOST_REQUIRE_EQUAL(built.openMeshes.size(), 1u);
  BOOST_CHECK_EQUAL(built.openMeshes[0], "'tube' [0:2] is built as its exact shape");
}

BOOST_AUTO_TEST_CASE(ASolidThatHasOnlyAnOpenMeshKeepsItAndIsNamed)
{
  SceneFolder fixture("open_mesh_only");
  fixture.writeBoxFacets("facets_box.bin", 1., 2., 3., 0, true);
  fixture.manifest["solids"][0]["mesh_open"] = true;
  const BuiltScene built = buildScene(readScene(fixture.write()), freshGeometry("open_mesh_only"));
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(built.volumes.at("0:1")->GetShape()) != nullptr);
  BOOST_REQUIRE_EQUAL(built.openMeshes.size(), 1u);
  BOOST_CHECK_EQUAL(built.openMeshes[0], "'box' [0:1] is built as its open mesh");
}

/// The rod as a flat-CSG solid: its flat-CSG file is never read under the fallback, so it need not exist; with
/// \a surfaces its exact surfaces are named as the alternative.
const TGeoShape* flatRodShape(SceneFolder& fixture, bool surfaces, SurfaceForm form, BuiltScene* out = nullptr,
                              bool fallback = true, bool exactOnly = false, bool meshOnly = false)
{
  json& rod = fixture.manifest["solids"].back();
  rod["kind"] = "flatcsg";
  rod["file"] = "flatcsg_rod.bin";
  if (surfaces) {
    rod["surfaces"] = "surfaces_rod.bin";
  } else {
    rod.erase("surfaces");
  }
  SceneBuildOptions options = freshGeometry("flat_rod");
  options.surfaceForm = form;
  options.flatCSGFallback = fallback;
  options.exactOnly = exactOnly;
  options.meshOnly = meshOnly;
  BuiltScene built = buildScene(readScene(fixture.write()), options);
  if (out != nullptr) {
    *out = built;
  }
  return built.volumes.at("0:7")->GetShape();
}

BOOST_AUTO_TEST_CASE(AFlatCSGSolidFallsBackToItsSurfacesOrItsMeshAndIsNamed)
{
  SceneFolder fixture("flat_fallback");
  fixture.addSurfaceRod();
  BuiltScene built;
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadHybridSolid*>(flatRodShape(fixture, true, SurfaceForm::Auto, &built)) != nullptr);
  BOOST_REQUIRE_EQUAL(built.flatCSGFallbacks.size(), 1u);
  BOOST_CHECK_EQUAL(built.flatCSGFallbacks[0], "'rod' [0:7] is built as the hybrid");
  BOOST_CHECK_EQUAL(built.hybridSolids, 1);
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(flatRodShape(fixture, true, SurfaceForm::Exact, &built)) != nullptr);
  BOOST_CHECK_EQUAL(built.flatCSGFallbacks[0], "'rod' [0:7] is built as the exact solid");
  BOOST_CHECK_EQUAL(built.exactSurfaceSolids, 1);
  // mesh_only stays the mesh, with no fallback to name
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(
                flatRodShape(fixture, true, SurfaceForm::Auto, &built, true, false, true)) != nullptr);
  BOOST_CHECK(built.flatCSGFallbacks.empty());

  // without surfaces: the mesh
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(flatRodShape(fixture, false, SurfaceForm::Auto, &built)) != nullptr);
  BOOST_REQUIRE_EQUAL(built.flatCSGFallbacks.size(), 1u);
  BOOST_CHECK_EQUAL(built.flatCSGFallbacks[0], "'rod' [0:7] is built as the mesh");

  // exact only, without the meshed box: it accepts the surfaces and refuses the mesh, naming the solid
  fixture.manifest["solids"][0] = {{"id", "0:1"}, {"name", "box"}, {"kind", "placeholder"}, {"material", "ALUMINIUM"}};
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(
                flatRodShape(fixture, true, SurfaceForm::Exact, nullptr, true, true)) != nullptr);
  BOOST_CHECK_EXCEPTION(flatRodShape(fixture, false, SurfaceForm::Auto, nullptr, true, true), std::runtime_error,
                        [](const std::runtime_error& error) {
                          const std::string what = error.what();
                          return what.find("1 flat-CSG solid(s) have no exact surfaces") != std::string::npos &&
                                 what.find("'rod' [0:7]") != std::string::npos && what.find("gave") == std::string::npos;
                        });

  // the surfaces are checked against the manifest, and a flat-CSG file that is not read is not checked
  json& rod = fixture.manifest["solids"].back();
  rod["files"] = {{"flatcsg_rod.bin", {{"bytes", 1}}}, {"surfaces_rod.bin", {{"bytes", 1}}}};
  BOOST_CHECK_EXCEPTION(flatRodShape(fixture, true, SurfaceForm::Auto), std::runtime_error, [](const std::runtime_error& error) {
    return std::string(error.what()).find("surfaces_rod.bin has") != std::string::npos;
  });
  rod["files"].erase("surfaces_rod.bin");
  BOOST_CHECK(flatRodShape(fixture, true, SurfaceForm::Auto) != nullptr);

  // with neither surfaces nor mesh there is nothing to fall back to
  rod.erase("mesh");
  BOOST_CHECK_THROW(flatRodShape(fixture, false, SurfaceForm::Auto), std::runtime_error);

  // without the fallback the flat-CSG file itself is loaded, and here there is none
  BOOST_CHECK_THROW(flatRodShape(fixture, true, SurfaceForm::Auto, nullptr, false), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(AFlatCSGSolidWithAnOpenMeshIsNamedAndAvoidsItUnderMeshOnly)
{
  SceneFolder fixture("open_flat_rod");
  fixture.addSurfaceRod();
  fixture.manifest["solids"].back()["mesh_open"] = true;
  BuiltScene built;
  // under the fallback, without surfaces, it is built from its open mesh and named
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(flatRodShape(fixture, false, SurfaceForm::Exact, &built)) !=
              nullptr);
  BOOST_REQUIRE_EQUAL(built.openMeshes.size(), 1u);
  BOOST_CHECK_EQUAL(built.openMeshes[0], "'rod' [0:7] is built as its open mesh");
  // under meshOnly it takes its surfaces instead
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(
                flatRodShape(fixture, true, SurfaceForm::Exact, &built, true, false, true)) != nullptr);
  BOOST_REQUIRE_EQUAL(built.openMeshes.size(), 1u);
  BOOST_CHECK_EQUAL(built.openMeshes[0], "'rod' [0:7] is built as the exact solid");
}

BOOST_AUTO_TEST_CASE(TheSurfacesOfAFlatCSGSolidMustBeRelative)
{
  SceneFolder fixture("flat_relative");
  json document = fixture.manifest;
  document["solids"][0]["surfaces"] = "../surfaces_rod.bin";
  expectRejected(fixture, document, "is not relative to the manifest");
}

BOOST_AUTO_TEST_CASE(AMissingHybridSidecarLeavesTheExactSolid)
{
  SceneFolder fixture("hybrid_missing");
  fixture.addSurfaceRod(SceneFolder::RodHybrid::None);
  BuiltScene built;
  // asked for: the exact solid, and the fallback is named
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(rodShape(fixture, SurfaceForm::Hybrid, &built)) != nullptr);
  BOOST_CHECK_EQUAL(built.hybridSolids, 0);
  BOOST_CHECK_EQUAL(built.exactSurfaceSolids, 1);
  BOOST_REQUIRE_EQUAL(built.hybridFallbacks.size(), 1u);
  BOOST_TEST_MESSAGE(built.hybridFallbacks.front());
  BOOST_CHECK(built.hybridFallbacks.front().find("'rod' [0:7]") != std::string::npos);
  BOOST_CHECK(built.hybridFallbacks.front().find("no ") != std::string::npos);
  BOOST_CHECK(built.hybridFallbacks.front().find("hybrid_rod.bin") != std::string::npos);
  // by default: the exact solid, without a message, since no sidecar was made
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(rodShape(fixture, SurfaceForm::Auto, &built)) != nullptr);
  BOOST_CHECK(built.hybridFallbacks.empty());
}

BOOST_AUTO_TEST_CASE(AStaleHybridSidecarLeavesTheExactSolidAndSaysWhy)
{
  SceneFolder fixture("hybrid_stale");
  fixture.addSurfaceRod(SceneFolder::RodHybrid::Stale);
  for (const SurfaceForm form : {SurfaceForm::Auto, SurfaceForm::Hybrid}) {
    BuiltScene built;
    BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(rodShape(fixture, form, &built)) != nullptr);
    BOOST_REQUIRE_EQUAL(built.hybridFallbacks.size(), 1u);
    BOOST_TEST_MESSAGE(built.hybridFallbacks.front());
    BOOST_CHECK(built.hybridFallbacks.front().find("'rod' [0:7]") != std::string::npos);
    BOOST_CHECK(built.hybridFallbacks.front().find("was made for other surfaces") != std::string::npos);
  }
}

BOOST_AUTO_TEST_CASE(AHybridSidecarWhoseMeshFailsTheVolumeGuardLeavesTheExactSolid)
{
  SceneFolder fixture("hybrid_inflated");
  fixture.addSurfaceRod(SceneFolder::RodHybrid::Inflated);
  for (const SurfaceForm form : {SurfaceForm::Auto, SurfaceForm::Hybrid}) {
    BuiltScene built;
    BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(rodShape(fixture, form, &built)) != nullptr);
    BOOST_CHECK_EQUAL(built.hybridSolids, 0);
    BOOST_REQUIRE_EQUAL(built.hybridFallbacks.size(), 1u);
    BOOST_TEST_MESSAGE(built.hybridFallbacks.front());
    BOOST_CHECK(built.hybridFallbacks.front().find("'rod' [0:7]") != std::string::npos);
    BOOST_CHECK(built.hybridFallbacks.front().find("its mesh encloses") != std::string::npos);
  }
}

BOOST_AUTO_TEST_CASE(AutoFollowsASidecarThatPrefersTheExactSolidAndTheFormsOverrideIt)
{
  SceneFolder fixture("hybrid_prefer_exact");
  fixture.addSurfaceRod(SceneFolder::RodHybrid::PreferExact);
  BuiltScene built;
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(rodShape(fixture, SurfaceForm::Auto, &built)) != nullptr);
  BOOST_CHECK_EQUAL(built.hybridSolids, 0);
  BOOST_CHECK_EQUAL(built.exactSurfaceSolids, 1);
  BOOST_CHECK(built.hybridFallbacks.empty());
  BOOST_REQUIRE_EQUAL(built.exactByPreference.size(), 1u);
  BOOST_CHECK_EQUAL(built.exactByPreference.front(), "'rod' [0:7]");
  // hybrid overrides the preference, exact needs none
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadHybridSolid*>(rodShape(fixture, SurfaceForm::Hybrid, &built)) != nullptr);
  BOOST_CHECK_EQUAL(built.hybridSolids, 1);
  BOOST_CHECK(built.exactByPreference.empty());
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(rodShape(fixture, SurfaceForm::Exact, &built)) != nullptr);
  BOOST_CHECK(built.exactByPreference.empty());
  // a sidecar without a preference, as every older one, still makes auto take the hybrid
  SceneFolder old("hybrid_no_preference");
  old.addSurfaceRod(SceneFolder::RodHybrid::Valid);
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadHybridSolid*>(rodShape(old, SurfaceForm::Auto, &built)) != nullptr);
  BOOST_CHECK(built.exactByPreference.empty());
}

BOOST_AUTO_TEST_CASE(ExactOnlyAcceptsAHybrid)
{
  SceneFolder fixture("hybrid_exact_only");
  fixture.addSurfaceRod();
  // without the meshed box, which exact only refuses
  fixture.manifest["solids"][0] = {{"id", "0:1"}, {"name", "box"}, {"kind", "placeholder"}, {"material", "ALUMINIUM"}};
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadHybridSolid*>(rodShape(fixture, SurfaceForm::Auto, nullptr, true)) != nullptr);
}

namespace
{
/// The scene with the composite, the stored exact tube, the meshed box and the rod as \a form makes it, closed.
TGeoManager* closedRodScene(const SceneFolder& fixture, SurfaceForm form)
{
  SceneBuildOptions options = freshGeometry("rod_write");
  options.surfaceForm = form;
  const BuiltScene built = buildScene(readScene(fixture.write()), options);
  gGeoManager->SetTopVolume(built.top);
  gGeoManager->CloseGeometry();
  return gGeoManager;
}
} // namespace

namespace
{
/// Whether \a work aborts in a child process, its standard error in \a log.
bool abortsInChild(const std::function<void()>& work, const fs::path& log)
{
  std::fflush(nullptr);
  const pid_t child = ::fork();
  if (child == 0) {
    std::signal(SIGABRT, SIG_DFL);
    gEnv->SetValue("Root.Stacktrace", "no");
    const int fd = ::open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    ::dup2(fd, 2);
    work();
    std::_Exit(0);
  }
  int status = 0;
  ::waitpid(child, &status, 0);
  return WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
}

/// Whether the log of a write names the rod as an unwritable hybrid.
bool logNamesTheRod(const fs::path& log)
{
  std::ifstream in(log);
  const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  BOOST_TEST_MESSAGE(text);
  return text.find("the hybrid solid 'rod' cannot be written to a ROOT file") != std::string::npos;
}
} // namespace

BOOST_AUTO_TEST_CASE(WritingAHybridToAROOTFileFailsAndNamesTheSolid)
{
  SceneFolder fixture("hybrid_write", true);
  fixture.addSurfaceRod();
  TGeoManager* geometry = closedRodScene(fixture, SurfaceForm::Hybrid);
  const auto* rod = dynamic_cast<const hepcad::HEPCadHybridSolid*>(geometry->GetVolume("rod")->GetShape());
  BOOST_REQUIRE(rod != nullptr);
  const fs::path exportLog = fixture.folder / "export.log";
  BOOST_CHECK(abortsInChild([&] { geometry->Export((fixture.folder / "hybrid_geometry.root").c_str()); }, exportLog));
  BOOST_CHECK(logNamesTheRod(exportLog));
  const fs::path shapeLog = fixture.folder / "shape.log";
  BOOST_CHECK(abortsInChild(
    [&] {
      TFile file((fixture.folder / "hybrid_shape.root").c_str(), "RECREATE");
      file.WriteObject(rod, "shape");
    },
    shapeLog));
  BOOST_CHECK(logNamesTheRod(shapeLog));
  // navigation is unaffected
  geometry->SetCurrentPoint(30., 30., 100.);
  BOOST_CHECK_EQUAL(std::string(geometry->FindNode()->GetVolume()->GetName()), "rod");
}

BOOST_AUTO_TEST_CASE(WritingExactMeshAndCSGSolidsToAROOTFileStillWorks)
{
  SceneFolder fixture("exact_write", true);
  fixture.addSurfaceRod();
  const fs::path path = fixture.folder / "exact_geometry.root";
  TGeoManager* geometry = closedRodScene(fixture, SurfaceForm::Exact);
  BOOST_REQUIRE(geometry->Export(path.c_str()) > 0);
  TGeoManager* back = TGeoManager::Import(path.c_str());
  BOOST_REQUIRE(back != nullptr);
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(back->GetVolume("rod")->GetShape()) != nullptr);
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(back->GetVolume("box")->GetShape()) != nullptr);
  BOOST_CHECK(dynamic_cast<const TGeoCompositeShape*>(back->GetVolume("bracket")->GetShape()) != nullptr);
  back->SetCurrentPoint(30., 30., 100.);
  BOOST_CHECK_EQUAL(std::string(back->FindNode()->GetVolume()->GetName()), "rod");
}

BOOST_AUTO_TEST_CASE(TrianglesWithoutAreaAreLeftOutOfATGeoMesh)
{
  const SceneFolder fixture("slivers");
  fixture.writeBoxFacets("facets_box.bin", 1., 2., 3., 2);
  SceneBuildOptions options = freshGeometry("slivers");
  options.mesh = MeshBackend::TGeo;
  const BuiltScene built = buildScene(readScene(fixture.write()), options);
  auto* mesh = static_cast<TGeoTessellated*>(built.volumes.at("0:1")->GetShape());
  BOOST_CHECK_EQUAL(mesh->GetNfacets(), 12);
  BOOST_CHECK_CLOSE(mesh->Capacity(), 2. * 4. * 6., 1.e-6);
  // DDG4 closes the Geant4 solid only if TGeo found the mesh closed; an open one has no extent and stops the run.
  BOOST_CHECK(mesh->IsClosedBody());
}

// An open TGeo mesh would reach Geant4 as a tessellated solid without voxels or extent: our mesh takes its place,
// and a checked build refuses it (review B6).
BOOST_AUTO_TEST_CASE(AnOpenTGeoMeshFallsBackToOurMesh)
{
  const SceneFolder fixture("openmesh");
  fixture.writeBoxFacets("facets_box.bin", 1., 2., 3., 0, true);
  SceneBuildOptions options = freshGeometry("openmesh");
  options.mesh = MeshBackend::TGeo;
  const BuiltScene built = buildScene(readScene(fixture.write()), options);
  BOOST_CHECK(dynamic_cast<const hepcad::HEPCadTessellated*>(built.volumes.at("0:1")->GetShape()) != nullptr);
  BOOST_REQUIRE_EQUAL(built.meshFallbacks.size(), 1u);
  BOOST_CHECK_EQUAL(built.meshFallbacks[0], "'box' [0:1]");
  BOOST_CHECK(gGeoManager->GetListOfShapes()->FindObject("box") == built.volumes.at("0:1")->GetShape());

  options = freshGeometry("openmesh-checked");
  options.mesh = MeshBackend::TGeo;
  options.check = true;
  BOOST_CHECK_EXCEPTION(buildScene(readScene(fixture.write()), options), std::runtime_error,
                        [](const std::runtime_error& error) {
                          return std::string(error.what()).find("not a closed body") != std::string::npos;
                        });
}

BOOST_AUTO_TEST_CASE(Sha256OfAFile)
{
  const SceneFolder fixture("sha");
  std::ofstream(fixture.folder / "abc.txt") << "abc";
  BOOST_CHECK_EQUAL(hepcad::detail::sha256OfFile((fixture.folder / "abc.txt").string()),
                    "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  // longer than one block, and a length that puts the padding into a block of its own
  std::ofstream(fixture.folder / "long.txt") << std::string(119, 'a');
  BOOST_CHECK_EQUAL(hepcad::detail::sha256OfFile((fixture.folder / "long.txt").string()),
                    "31eba51c313a5c08226adf18d4a359cfdfd8d2e816b13f4af952f7ea6584dcfb");
  BOOST_CHECK_EQUAL(hepcad::detail::sha256OfFile((fixture.folder / "nothing").string()), "");
}

// The manifest may state the size and checksum of each sidecar; a file that does not match is not loaded.
BOOST_AUTO_TEST_CASE(SidecarsAreCheckedAgainstTheManifest)
{
  const SceneFolder fixture("integrity");
  json document = fixture.manifest;
  const std::string box = (fixture.folder / "facets_box.bin").string();
  document["solids"][0]["files"] = {{"facets_box.bin", {{"bytes", 4 + 12 * 36}, {"sha256", hepcad::detail::sha256OfFile(box)}}}};

  SceneBuildOptions options = freshGeometry("integrity-ok");
  options.verifyChecksums = true;
  try {
    buildScene(readScene(fixture.write(document)), options);
  } catch (const std::exception& error) {
    BOOST_ERROR(std::string("a matching sidecar was refused: ") + error.what());
  }

  document["solids"][0]["files"]["facets_box.bin"]["bytes"] = 999;
  BOOST_CHECK_EXCEPTION(buildScene(readScene(fixture.write(document)), freshGeometry("integrity-size")), std::runtime_error,
                        [](const std::runtime_error& error) {
                          return std::string(error.what()).find("has 436 bytes, the manifest says 999") != std::string::npos;
                        });

  document["solids"][0]["files"]["facets_box.bin"]["bytes"] = 4 + 12 * 36;
  document["solids"][0]["files"]["facets_box.bin"]["sha256"] = std::string(64, '0');
  // without the option only the size is checked
  BOOST_CHECK_NO_THROW(buildScene(readScene(fixture.write(document)), freshGeometry("integrity-nocheck")));
  options = freshGeometry("integrity-sum");
  options.verifyChecksums = true;
  BOOST_CHECK_EXCEPTION(buildScene(readScene(fixture.write(document)), options), std::runtime_error,
                        [](const std::runtime_error& error) {
                          return std::string(error.what()).find("does not have the checksum the manifest states") != std::string::npos;
                        });

  document = fixture.manifest;
  document["byte_order"] = "big";
  expectRejected(fixture, document, "byte order");
}

BOOST_AUTO_TEST_CASE(SeveralTopsShareOneWorldAssembly)
{
  const SceneFolder fixture("tops");
  json document = fixture.manifest;
  document["tops"] = {"0:8", "0:2"};
  const BuiltScene built = buildScene(readScene(fixture.write(document)), freshGeometry("tops"));
  BOOST_CHECK_EQUAL(std::string(built.top->GetName()), "WORLD");
  BOOST_REQUIRE_EQUAL(built.top->GetNdaughters(), 2);
  // The tube as a top still carries its own shape placement.
  const TGeoNode* tube = built.top->GetNode(1);
  BOOST_CHECK_EQUAL(tube->GetVolume(), built.volumes.at("0:2"));
  BOOST_CHECK_CLOSE(tube->GetMatrix()->GetTranslation()[2], 7., 1.e-12);
}

// The caller names what is built and numbers the media made from the manifest; the shapes keep the solids' names.
BOOST_AUTO_TEST_CASE(APrefixAnIdBaseAndTheTopAssemblyNameAreTheCallers)
{
  const SceneFolder fixture("names");
  json document = fixture.manifest;
  document["tops"] = {"0:8", "0:2"};
  document["materials"][0] = document["materials"][2];
  document["materials"][0]["name"] = "Default";
  fixture.write(document);
  new TGeoManager("names", "scene test");
  SceneBuildOptions options;
  options.namePrefix = "cad_";
  options.firstMediumId = 50;
  options.topAssemblyName = "model";
  const LoadedScene loaded = loadScene(fixture.folder.string(), options);
  const BuiltScene& built = loaded.built;
  BOOST_CHECK_EQUAL(std::string(built.top->GetName()), "cad_model");
  BOOST_CHECK_EQUAL(std::string(built.volumes.at("0:8")->GetName()), "cad_inner");
  const TGeoVolume* box = built.volumes.at("0:1");
  BOOST_CHECK_EQUAL(std::string(box->GetName()), "cad_box");
  BOOST_CHECK_EQUAL(std::string(box->GetShape()->GetName()), "box");
  BOOST_CHECK_EQUAL(std::string(box->GetMedium()->GetName()), "cad_ALUMINIUM");
  BOOST_CHECK_EQUAL(std::string(box->GetMaterial()->GetName()), "cad_ALUMINIUM");
  // in the order the solids first use them: box, tube, ghost
  BOOST_CHECK_EQUAL(box->GetMedium()->GetId(), 50);
  BOOST_CHECK_EQUAL(built.volumes.at("0:2")->GetMedium()->GetId(), 51);
  BOOST_CHECK_EQUAL(built.volumes.at("0:3")->GetMedium()->GetId(), 52);
  // without them, today's names and the process's counter
  const LoadedScene again = loadScene(fixture.folder.string());
  BOOST_CHECK_EQUAL(std::string(again.built.top->GetName()), "WORLD");
  BOOST_CHECK_EQUAL(std::string(again.built.volumes.at("0:1")->GetName()), "box");
  BOOST_CHECK_GE(again.built.volumes.at("0:1")->GetMedium()->GetId(), 1000);
}

// A stored mesh whose normals do not match its facets answers as empty, so the scene refuses it.
BOOST_AUTO_TEST_CASE(AStoredMeshThatIsNotUsableIsRefused)
{
  const SceneFolder fixture("unusable-stored-mesh");
  {
    HEPCadTessellated tess("stored");
    using V = HEPCadTessellated::Vertex_t;
    const V a{0., 0., 0.}, b{1., 0., 0.}, c{0., 1., 0.}, d{0., 0., 1.};
    tess.AddFacet(a, c, b);
    tess.AddFacet(a, b, d);
    tess.AddFacet(a, d, c);
    tess.AddFacet(b, c, d);
    tess.CloseShape(false, true, false);
    BOOST_REQUIRE(tess.IsUsable());
    // as a file with one normal for four facets would give
    const Long_t offset = HEPCadTessellated::Class()->GetDataMemberOffset("fOutwardNormals");
    BOOST_REQUIRE(offset > 0);
    reinterpret_cast<std::vector<V>*>(reinterpret_cast<char*>(&tess) + offset)->assign(1, V(1, 0, 0));
    TFile file((fixture.folder / "shape_tess.root").c_str(), "RECREATE");
    file.WriteObject(&tess, "shape");
  }
  json document = fixture.manifest;
  for (auto& solid : document["solids"]) {
    if (solid["id"] == "0:2") {
      solid["file"] = "shape_tess.root";
    }
  }
  const Scene scene = readScene(fixture.write(document));
  BOOST_CHECK_EXCEPTION(buildScene(scene, freshGeometry("unusable-stored-mesh")), std::runtime_error,
                        [](const std::runtime_error& error) {
                          const std::string what = error.what();
                          BOOST_TEST_MESSAGE("got: " << what);
                          return what.find("'tube' [0:2]") != std::string::npos && what.find("not usable") != std::string::npos;
                        });
}

BOOST_AUTO_TEST_CASE(BuildFailuresNameTheSolid)
{
  const SceneFolder fixture("fail");
  const Scene scene = readScene(fixture.write());

  SceneBuildOptions options = freshGeometry("fail-medium");
  options.medium = [](const SceneMaterial& material) { return makeMedium(material); }; // nullptr for Default
  BOOST_CHECK_EXCEPTION(buildScene(scene, options), std::runtime_error, [](const std::runtime_error& error) {
    return std::string(error.what()).find("no medium for material 'Default'") != std::string::npos;
  });

  options = freshGeometry("fail-no-resolver");
  options.medium = nullptr;
  BOOST_CHECK_THROW(buildScene(scene, options), std::runtime_error);

  fs::remove(fixture.folder / "facets_box.bin");
  BOOST_CHECK_EXCEPTION(buildScene(scene, freshGeometry("fail-file")), std::runtime_error, [](const std::runtime_error& error) {
    return std::string(error.what()).find("'box' [0:1]") != std::string::npos;
  });
}

// The converter's own output for the example bracket assembly (examples/models), when HEPCAD_TEST_DATA points at the
// converted folders.
BOOST_AUTO_TEST_CASE(ConvertedBracketsBuild, *boost::unit_test::precondition([](boost::unit_test::test_unit_id) {
                       const char* data = std::getenv("HEPCAD_TEST_DATA");
                       return data != nullptr && fs::exists(fs::path(data) / "brackets" / "scene.json");
                     }))
{
  const Scene scene = readScene((fs::path(std::getenv("HEPCAD_TEST_DATA")) / "brackets" / "scene.json").string());
  BOOST_CHECK(scene.complete);
  SceneBuildOptions options = freshGeometry("brackets");
  options.check = true;
  const BuiltScene built = buildScene(scene, options);
  BOOST_CHECK_EQUAL(std::string(built.top->GetName()), "brackets");
  int surfaces = 0;
  for (const auto& [id, volume] : built.volumes) {
    surfaces += !volume->IsAssembly() && std::string(volume->GetShape()->ClassName()) == "hepcad::HEPCadSurfaceSolid";
  }
  BOOST_CHECK_GE(surfaces, 1);
  gGeoManager->SetTopVolume(built.top);
  gGeoManager->CloseGeometry();
  BOOST_CHECK_EQUAL(gGeoManager->GetNNodes(), countNodes(scene, scene.tops.front()));

  // The skew-placed angle bracket (copy 10) is copy 8 turned by 0.9 rad about (1, 2, 2)/3 and moved to (10, 7, 23.2) cm.
  auto worldOfAngle = [&](int copy, const double local[3], double world[3]) {
    const TGeoNode* unit = nullptr;
    for (int i = 0; i < built.top->GetNdaughters(); ++i) {
      if (built.top->GetNode(i)->GetNumber() == copy) {
        unit = built.top->GetNode(i);
      }
    }
    BOOST_REQUIRE(unit != nullptr);
    const TGeoNode* angle = nullptr;
    for (int i = 0; i < unit->GetVolume()->GetNdaughters(); ++i) {
      if (unit->GetVolume()->GetNode(i)->GetVolume() == built.volumes.at("0:1:1:4")) {
        angle = unit->GetVolume()->GetNode(i);
      }
    }
    BOOST_REQUIRE(angle != nullptr);
    TGeoHMatrix path(*unit->GetMatrix());
    path.Multiply(angle->GetMatrix());
    path.LocalToMaster(local, world);
  };
  const double local[3] = {1., 2., 3.};
  double level[3];
  double skew[3];
  worldOfAngle(8, local, level);
  worldOfAngle(10, local, skew);
  // the point in the unit's frame: copy 8 is only moved, by (3, 5, 1.2) cm in scene.json
  const double inUnit[3] = {level[0] - 3., level[1] - 5., level[2] - 1.2};
  const double n[3] = {1. / 3., 2. / 3., 2. / 3.};
  const double c = std::cos(0.9);
  const double s = std::sin(0.9);
  const double dot = n[0] * inUnit[0] + n[1] * inUnit[1] + n[2] * inUnit[2];
  const double cross[3] = {n[1] * inUnit[2] - n[2] * inUnit[1], n[2] * inUnit[0] - n[0] * inUnit[2],
                           n[0] * inUnit[1] - n[1] * inUnit[0]};
  const double shift[3] = {10., 7., 23.2};
  for (int k = 0; k < 3; ++k) {
    const double expected = c * inUnit[k] + s * cross[k] + (1. - c) * dot * n[k] + shift[k];
    BOOST_CHECK_SMALL(skew[k] - expected, 1.e-9);
  }
}
