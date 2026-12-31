// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The HEPCAD_Import detector element: what it builds in DD4hep and what it refuses.

#define BOOST_TEST_MODULE Test HEPCAD_Import
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/dd4hep/Import.h"
#include "hepcad/dd4hep/VolumeIDs.h"

#include "CompactFixture.h"

#include "hepcad/tgeo/HEPCadHybridSolid.h"

#include <DD4hep/DetFactoryHelper.h>
#include <DD4hep/Detector.h>
#include <DD4hep/IDDescriptor.h>
#include <DD4hep/VolumeManager.h>
#include <DD4hep/Volumes.h>

#include <TGeoBBox.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMedium.h>
#include <TObjArray.h>

#include <functional>
#include <map>
#include <string>
#include <utility>

using namespace hepcad::test;

namespace
{

/// Load a compact file into a description of its own and hand it to \a use; the description is destroyed afterwards.
void withDescription(const std::string& name, const std::string& compact, const std::function<void(dd4hep::Detector&)>& use)
{
  dd4hep::Detector& description = dd4hep::Detector::getInstance(name);
  try {
    description.fromXML(compact);
    use(description);
  } catch (...) {
    dd4hep::Detector::destroyInstance(name);
    throw;
  }
  dd4hep::Detector::destroyInstance(name);
}

std::map<std::string, int> idsOf(const TGeoNode* node)
{
  std::map<std::string, int> ids;
  for (const auto& [name, value] : dd4hep::PlacedVolume(node).volIDs()) {
    ids[name] = value;
  }
  return ids;
}

/// A builder of a test's own: the scene of its folder in an air box of half length halfZ cm, which it places.
dd4hep::Ref_t placeInMother(dd4hep::Detector& description, xml_h e, dd4hep::SensitiveDetector)
{
  xml_det_t x_det = e;
  dd4hep::DetElement detector(x_det.nameStr(), x_det.id());
  const double halfZ = x_det.attr<double>(_Unicode(halfZ));
  dd4hep::Volume mother("mother", dd4hep::Box(50. * dd4hep::cm, 50. * dd4hep::cm, halfZ * dd4hep::cm), description.air());
  hepcad::DD4hepImportOptions options;
  options.materials = {{"Default", "Vacuum"}};
  options.unmapped = hepcad::UnmappedMaterial::Manifest;
  const hepcad::DD4hepImport imported = hepcad::importScene(description, x_det.attr<std::string>(_Unicode(scene)), options);
  mother.placeVolume(imported.volume);
  detector.setPlacement(description.pickMotherVolume(detector).placeVolume(mother));
  return detector;
}

/// A compact with one detector of the builder above, around the fixture's folder.
std::string writeBuilderCompact(const SceneFolder& fixture, double halfZ)
{
  const std::string path = (fixture.folder / "builder.xml").string();
  fixture.write();
  const std::string compact = std::string(std::getenv("DD4hepINSTALL")) + "/DDDetectors/compact";
  std::ofstream(path) << R"(<lccdd>
  <includes>
    <gdmlFile ref=")" << compact << R"(/elements.xml"/>
    <gdmlFile ref=")" << compact << R"(/materials.xml"/>
  </includes>
  <define>
    <constant name="world_side" value="6*m"/>
    <constant name="world_x" value="world_side"/>
    <constant name="world_y" value="world_side"/>
    <constant name="world_z" value="world_side"/>
  </define>
  <detectors>
    <detector id="3" name="Builder" type="HEPCadTest_PlaceInMother" halfZ=")" << halfZ << R"(" scene=")"
                      << fixture.folder.string() << R"("/>
  </detectors>
</lccdd>
)";
  return path;
}

} // namespace

DECLARE_DETELEMENT(HEPCadTest_PlaceInMother, placeInMother)

// A builder of its own places the scene in its mother volume through importScene, and TGeo checks it for overlaps.
BOOST_AUTO_TEST_CASE(ABuilderPlacesTheSceneInItsOwnMother)
{
  const SceneFolder fixture("dd4hep_builder");
  // the scene reaches z = +-110 cm: a mother of half length 150 cm holds it, one of 50 cm does not
  for (const auto& [halfZ, overlaps] : {std::pair{150., false}, std::pair{50., true}}) {
    withDescription("builder", writeBuilderCompact(fixture, halfZ), [&](dd4hep::Detector& description) {
      const dd4hep::DetElement detector = description.detector("Builder");
      BOOST_REQUIRE(detector.isValid());
      BOOST_CHECK_EQUAL(std::string(detector.placement().volume().name()), "mother");
      description.manager().CheckOverlaps(1.e-4);
      BOOST_CHECK_EQUAL(description.manager().GetListOfOverlaps()->GetEntries() > 0, overlaps);
      if (overlaps) {
        return;
      }
      // a CAD material without a mapping is refused under UnmappedMaterial::Error, by name
      hepcad::DD4hepImportOptions strict;
      BOOST_CHECK_EXCEPTION(hepcad::importScene(description, fixture.folder.string(), strict), std::runtime_error,
                            [](const std::runtime_error& error) {
                              return std::string(error.what()).find("has no <material cad=") != std::string::npos;
                            });
    });
  }
}

BOOST_AUTO_TEST_CASE(ImportsTheSceneAsADetector)
{
  const SceneFolder fixture("dd4hep_import");
  withDescription("import", writeCompact(fixture), [](dd4hep::Detector& description) {
    const dd4hep::DetElement detector = description.detector("CAD");
    BOOST_REQUIRE(detector.isValid());
    BOOST_CHECK_EQUAL(detector.id(), 7);
    const dd4hep::PlacedVolume placed = detector.placement();
    BOOST_REQUIRE(placed.isValid());
    BOOST_CHECK_EQUAL(std::string(placed.volume().name()), "outer");
    BOOST_CHECK_CLOSE(placed->GetMatrix()->GetTranslation()[2], 100., 1.e-12);
    BOOST_CHECK_EQUAL(idsOf(placed.ptr()).at("system"), 7);

    // outer holds inner twice and the placeholder; only the two inner nodes lead to the sensitive box.
    const TGeoVolume* outer = placed.volume().ptr();
    BOOST_REQUIRE_EQUAL(outer->GetNdaughters(), 3);
    BOOST_CHECK_EQUAL(idsOf(outer->GetNode(0)).at("l1"), 0);
    BOOST_CHECK_EQUAL(idsOf(outer->GetNode(1)).at("l1"), 1);
    BOOST_CHECK(idsOf(outer->GetNode(2)).empty());

    const TGeoVolume* inner = outer->GetNode(0)->GetVolume();
    const dd4hep::Volume box(inner->GetNode(0)->GetVolume());
    const dd4hep::Volume tube(inner->GetNode(1)->GetVolume());
    BOOST_CHECK(box.isSensitive());
    BOOST_CHECK(!tube.isSensitive());
    BOOST_CHECK_EQUAL(idsOf(inner->GetNode(0)).at("l2"), 0);
    BOOST_CHECK(idsOf(inner->GetNode(1)).empty());
    BOOST_CHECK_EQUAL(description.sensitiveDetector("CAD").type(), "tracker");

    // Materials: the manifest's composition where it has one, the mapped compact material for "Default".
    BOOST_CHECK_EQUAL(std::string(box.material().name()), "ALUMINIUM");
    BOOST_CHECK_CLOSE(box.material().density(), 2.699, 1.e-9);
    BOOST_CHECK_EQUAL(std::string(dd4hep::Volume(outer->GetNode(2)->GetVolume()).material().name()), "Vacuum");
  });
}

BOOST_AUTO_TEST_CASE(EverySensitivePlacementHasItsOwnIdentifier)
{
  const SceneFolder fixture("dd4hep_volman");
  withDescription("volman", writeCompact(fixture), [](dd4hep::Detector& description) {
    description.apply("DD4hep_VolumeManager", 0, nullptr);
    const dd4hep::VolumeManager manager = description.volumeManager();
    BOOST_REQUIRE(manager.isValid());
    const dd4hep::IDDescriptor ids = description.readout("CADHits").idSpec();
    // The detector sits at z = 100 cm; inner is at +100 and -100 inside it, the box at x = 10 inside inner.
    const std::pair<int, double> expected[] = {{0, 200.}, {1, 0.}};
    for (const auto& [l1, z] : expected) {
      const dd4hep::VolumeID id = ids.encode({{"system", 7}, {"l1", l1}, {"l2", 0}});
      const dd4hep::PlacedVolume found = manager.lookupVolumePlacement(id);
      BOOST_REQUIRE(found.isValid());
      BOOST_CHECK_EQUAL(std::string(found.volume().name()), "box");
      const dd4hep::VolumeManagerContext* context = manager.lookupContext(id);
      BOOST_REQUIRE(context != nullptr);
      const dd4hep::Position world = context->localToWorld(dd4hep::Position(0., 0., 0.));
      BOOST_CHECK_SMALL(world.x() - 10., 1.e-9);
      BOOST_CHECK_SMALL(world.z() - z, 1.e-9);
    }
  });
}

BOOST_AUTO_TEST_CASE(AnAbsoluteManifestPathIsTakenAsIs)
{
  const SceneFolder fixture("dd4hep_absolute");
  CompactOptions options;
  options.sceneFile = (fixture.folder / "scene.json").string();
  withDescription("absolute", writeCompact(fixture, options), [](dd4hep::Detector& description) {
    BOOST_CHECK(description.detector("CAD").isValid());
  });
}

BOOST_AUTO_TEST_CASE(CompactMaterialsAreFoundByTheirPrefixedNames)
{
  const SceneFolder fixture("dd4hep_compact_materials");
  writeCompactMaterials(fixture);
  CompactOptions options;
  options.sceneAttributes = "materials=\"compact\"";
  options.includes = "<gdmlFile ref=\"materials.gdml\"/>";
  withDescription("compact_materials", writeCompact(fixture, options), [](dd4hep::Detector& description) {
    const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
    const dd4hep::Volume box(inner->GetNode(0)->GetVolume());
    const dd4hep::Volume tube(inner->GetNode(1)->GetVolume());
    BOOST_CHECK_EQUAL(std::string(box.material().name()), "CAD_ALUMINIUM");
    BOOST_CHECK_EQUAL(std::string(tube.material().name()), "CAD_WATER");
    // The manifest's radiation length replaces ROOT's own on the compact material, so a TGeo scan agrees with Geant4.
    BOOST_CHECK_EQUAL(box.material()->GetMaterial()->GetRadLen(), 8.9);
    BOOST_CHECK_EQUAL(box.material()->GetMaterial()->GetIntLen(), 38.9);
  });
}

BOOST_AUTO_TEST_CASE(ACompactMaterialTakesOnlyTheLengthsFromTheManifest)
{
  SceneFolder fixture("dd4hep_compact_lengths");
  fixture.manifest["materials"][2]["state"] = "gas";
  fixture.manifest["materials"][2]["temperature_K"] = 300.;
  fixture.manifest["materials"][2]["mee_eV"] = 78.;
  writeCompactMaterials(fixture);
  CompactOptions options;
  options.sceneAttributes = "materials=\"compact\"";
  options.includes = "<gdmlFile ref=\"materials.gdml\"/>";
  withDescription("compact_lengths", writeCompact(fixture, options), [](dd4hep::Detector& description) {
    const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
    TGeoMaterial* water = dd4hep::Volume(inner->GetNode(1)->GetVolume()).material()->GetMaterial();
    BOOST_CHECK(water->GetState() != TGeoMaterial::kMatStateGas);
    BOOST_CHECK(water->GetTemperature() != 300.);
    Bool_t missing = kFALSE;
    water->GetConstProperty("MeanExcitationEnergy", &missing);
    BOOST_CHECK(missing);
  });
}

BOOST_AUTO_TEST_CASE(ACADMaterialNamedLikeDD4hepsOwnIsNotCaptured)
{
  SceneFolder fixture("dd4hep_compact_air");
  // The fixture's aluminium, named Air: DD4hep's materials.xml has an Air of density 0.0012.
  fixture.manifest["materials"][1]["name"] = "Air";
  fixture.manifest["materials"][1]["compact_name"] = "CAD_Air";
  fixture.manifest["solids"][0]["material"] = "Air";
  writeCompactMaterials(fixture, 2.699, 0.112, "CAD_Air");
  CompactOptions options;
  options.sceneAttributes = "materials=\"compact\"";
  options.includes = "<gdmlFile ref=\"materials.gdml\"/>";
  withDescription("compact_air", writeCompact(fixture, options), [](dd4hep::Detector& description) {
    const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
    const dd4hep::Volume box(inner->GetNode(0)->GetVolume());
    BOOST_CHECK_EQUAL(std::string(box.material().name()), "CAD_Air");
    BOOST_CHECK_CLOSE(box.material().density(), 2.699, 1.e-9);
    BOOST_CHECK_CLOSE(description.material("Air").density(), 0.0012, 5.);
  });
}

BOOST_AUTO_TEST_CASE(CompactMaterialsFallBackToTheManifestOnlyWhenAsked)
{
  const SceneFolder fixture("dd4hep_compact_fallback");
  CompactOptions options;
  options.sceneAttributes = "materials=\"compact\" unmapped=\"manifest\"";
  withDescription("compact_fallback", writeCompact(fixture, options), [](dd4hep::Detector& description) {
    const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
    BOOST_CHECK_EQUAL(std::string(dd4hep::Volume(inner->GetNode(0)->GetVolume()).material().name()), "ALUMINIUM");
  });
}

BOOST_AUTO_TEST_CASE(AStepMaterialNameIsMappedLikeAnyCADName)
{
  SceneFolder fixture("dd4hep_step_name");
  stateStepMaterial(fixture);
  CompactOptions options;
  options.materials += "<material cad=\"Stainless Steel, 440C\" name=\"Steel235\"/>";
  withDescription("step_name", writeCompact(fixture, options), [](dd4hep::Detector& description) {
    const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
    const dd4hep::Volume box(inner->GetNode(0)->GetVolume());
    BOOST_CHECK_EQUAL(std::string(box.material().name()), "Steel235");
    BOOST_CHECK_CLOSE(box.material().density(), 7.85, 1.e-9);
  });
}

BOOST_AUTO_TEST_CASE(MeshChoicesReachTheShapes)
{
  const SceneFolder fixture("dd4hep_mesh");
  CompactOptions options;
  options.sceneAttributes = "unmapped=\"manifest\" mesh=\"tgeo\" mesh_only=\"true\"";
  withDescription("mesh", writeCompact(fixture, options), [](dd4hep::Detector& description) {
    const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
    BOOST_CHECK_EQUAL(std::string(inner->GetNode(0)->GetVolume()->GetShape()->ClassName()), "TGeoTessellated");
    BOOST_CHECK_EQUAL(std::string(inner->GetNode(1)->GetVolume()->GetShape()->ClassName()), "TGeoTessellated");
  });
}

BOOST_AUTO_TEST_CASE(TheSolidAttributeChoosesTheFormOfAnExactSolid)
{
  const std::pair<std::string, std::string> cases[] = {{"", "HEPCadHybridSolid"},
                                                       {"solid=\"auto\"", "HEPCadHybridSolid"},
                                                       {"solid=\"hybrid\"", "HEPCadHybridSolid"},
                                                       {"solid=\"hybrid\" exact_only=\"true\" mesh_only=\"false\"", "HEPCadHybridSolid"},
                                                       {"solid=\"exact\"", "hepcad::HEPCadSurfaceSolid"}};
  int index = 0;
  for (const auto& [attributes, expected] : cases) {
    SceneFolder fixture("dd4hep_solid_" + std::to_string(index));
    fixture.addSurfaceRod();
    if (attributes.find("exact_only") != std::string::npos) {
      fixture.manifest["solids"][0] = {{"id", "0:1"}, {"name", "box"}, {"kind", "placeholder"}, {"material", "ALUMINIUM"}};
    }
    CompactOptions options;
    options.sceneAttributes = "unmapped=\"manifest\" " + attributes;
    options.sensitive = "<sensitive type=\"tracker\"/><sensitive_volume name=\"rod\"/>";
    withDescription("solid" + std::to_string(index++), writeCompact(fixture, options), [&](dd4hep::Detector& description) {
      const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
      const TGeoVolume* rod = nullptr;
      for (int k = 0; k < inner->GetNdaughters(); ++k) {
        if (std::string(inner->GetNode(k)->GetVolume()->GetName()) == "rod") {
          rod = inner->GetNode(k)->GetVolume();
        }
      }
      BOOST_REQUIRE(rod != nullptr);
      const TGeoShape* shape = rod->GetShape();
      const std::string form = dynamic_cast<const hepcad::HEPCadHybridSolid*>(shape) != nullptr ? "HEPCadHybridSolid"
                                                                                                         : shape->ClassName();
      BOOST_TEST_INFO("attributes " << attributes);
      BOOST_CHECK_EQUAL(form, expected);
      BOOST_CHECK(dd4hep::Volume(rod).isSensitive());
    });
  }
}

BOOST_AUTO_TEST_CASE(AFlatCSGSolidIsBuiltFromItsSurfacesOrItsMesh)
{
  // the rod as flat CSG, with and without its exact surfaces; its flat-CSG file is not read, so it need not exist
  const std::pair<bool, std::string> cases[] = {{true, "HEPCadHybridSolid"}, {false, "hepcad::HEPCadTessellated"}};
  int index = 0;
  for (const auto& [surfaces, expected] : cases) {
    SceneFolder fixture("dd4hep_flat_" + std::to_string(index));
    fixture.addSurfaceRod();
    json& rod = fixture.manifest["solids"].back();
    rod["kind"] = "flatcsg";
    rod["file"] = "flatcsg_rod.bin";
    if (surfaces) {
      rod["surfaces"] = "surfaces_rod.bin";
    }
    CompactOptions options;
    options.sceneAttributes = "unmapped=\"manifest\"";
    withDescription("flat" + std::to_string(index++), writeCompact(fixture, options), [&](dd4hep::Detector& description) {
      const TGeoVolume* inner = description.detector("CAD").placement().volume()->GetNode(0)->GetVolume();
      const TGeoShape* shape = nullptr;
      for (int k = 0; k < inner->GetNdaughters(); ++k) {
        if (std::string(inner->GetNode(k)->GetVolume()->GetName()) == "rod") {
          shape = inner->GetNode(k)->GetVolume()->GetShape();
        }
      }
      BOOST_REQUIRE(shape != nullptr);
      const std::string form = dynamic_cast<const hepcad::HEPCadHybridSolid*>(shape) != nullptr ? "HEPCadHybridSolid"
                                                                                                         : shape->ClassName();
      BOOST_TEST_INFO("with surfaces " << surfaces);
      BOOST_CHECK_EQUAL(form, expected);
    });
  }
}

BOOST_AUTO_TEST_CASE(NumberingRules)
{
  dd4hep::Detector& description = dd4hep::Detector::getInstance("numbering");
  auto* medium = new TGeoMedium("m", 1, new TGeoMaterial("m", 0., 0., 0.));
  const dd4hep::SensitiveDetector sensitive("S", "tracker");
  auto leaf = [&](const char* name) {
    dd4hep::Volume volume(new TGeoVolume(name, new TGeoBBox(name, 1., 1., 1.), medium));
    volume.import();
    return volume;
  };
  auto assembly = [](const char* name) {
    dd4hep::Volume volume(new TGeoVolumeAssembly(name));
    return volume;
  };

  // top -> { a -> { s, s, plain }, b -> { a } }: a sits at depth 1 and at depth 2.
  dd4hep::Volume s = leaf("s");
  s.setSensitiveDetector(sensitive);
  dd4hep::Volume plain = leaf("plain");
  dd4hep::Volume a = assembly("a");
  a->AddNode(s.ptr(), 1);
  a->AddNode(plain.ptr(), 2);
  a->AddNode(s.ptr(), 3);
  dd4hep::Volume top = assembly("top");
  top->AddNode(a.ptr(), 1);
  top.import();

  const std::vector<hepcad::IDField> fields = {{"l1", 4}, {"l2", 2}};
  const hepcad::VolumeIDReport report = hepcad::assignVolumeIDs(top.ptr(), fields);
  BOOST_CHECK_EQUAL(report.levels, 2);
  BOOST_CHECK_EQUAL(report.sensitivePlacements, 2);
  BOOST_REQUIRE_EQUAL(report.largestIndex.size(), 2u);
  BOOST_CHECK_EQUAL(report.largestIndex[1], 1);
  BOOST_CHECK_EQUAL(idsOf(a->GetNode(0)).at("l2"), 0);
  BOOST_CHECK(idsOf(a->GetNode(1)).empty());
  BOOST_CHECK_EQUAL(idsOf(a->GetNode(2)).at("l2"), 1);

  // A sensitive leaf at two depths is fine: it has no daughters to number.
  dd4hep::Volume top2 = assembly("top2");
  dd4hep::Volume a2 = assembly("a2");
  a2->AddNode(s.ptr(), 1);
  top2->AddNode(a2.ptr(), 1);
  top2->AddNode(s.ptr(), 2);
  top2.import();
  BOOST_CHECK_EQUAL(hepcad::assignVolumeIDs(top2.ptr(), fields).sensitivePlacements, 2);

  // An assembly used at two depths numbers its daughters in the field of the deeper use, so no path uses a field twice.
  dd4hep::Volume top3 = assembly("top3");
  dd4hep::Volume a3 = assembly("a3");
  a3->AddNode(s.ptr(), 1);
  dd4hep::Volume b3 = assembly("b3");
  b3->AddNode(a3.ptr(), 1);
  top3->AddNode(a3.ptr(), 1);
  top3->AddNode(b3.ptr(), 2);
  top3.import();
  const hepcad::VolumeIDReport twoDepths = hepcad::assignVolumeIDs(top3.ptr(), {{"l1", 4}, {"l2", 4}, {"l3", 4}});
  BOOST_CHECK_EQUAL(twoDepths.levels, 3);
  BOOST_CHECK_EQUAL(twoDepths.sensitivePlacements, 2);
  BOOST_CHECK_EQUAL(idsOf(top3->GetNode(0)).at("l1"), 0); // a3, the short way
  BOOST_CHECK_EQUAL(idsOf(top3->GetNode(1)).at("l1"), 1); // b3
  BOOST_CHECK_EQUAL(idsOf(b3->GetNode(0)).at("l2"), 0);   // a3 inside b3
  BOOST_CHECK_EQUAL(idsOf(a3->GetNode(0)).at("l3"), 0);   // s inside a3, whichever way a3 was reached
  BOOST_CHECK_THROW(hepcad::assignVolumeIDs(top3.ptr(), {{"l1", 4}, {"l2", 4}}), std::runtime_error);

  // Three daughters do not fit a field of two values.
  dd4hep::Volume top4 = assembly("top4");
  for (int copy = 1; copy <= 3; ++copy) {
    top4->AddNode(s.ptr(), copy);
  }
  top4.import();
  BOOST_CHECK_THROW(hepcad::assignVolumeIDs(top4.ptr(), {{"l1", 2}}), std::runtime_error);
  dd4hep::Detector::destroyInstance("numbering");
}
