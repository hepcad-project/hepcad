// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The scan API: path lengths per volume and per material along a ray, against analytic values, on boxes of TGeo and on
// the converted pipe and bracket assembly ($HEPCAD_TEST_DATA; the cases labelled "converted").

#define BOOST_TEST_MODULE Test the TGeo scan
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/Scan.h"
#include "hepcad/tgeo/SceneBuilder.h"

#include "TGeoBBox.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMatrix.h"
#include "TGeoMedium.h"
#include "TGeoNode.h"
#include "TGeoVolume.h"

#include <cstdlib>
#include <map>
#include <stdexcept>
#include <string>

namespace utf = boost::unit_test;

namespace
{

/// The length in the volumes or materials of \a lengths that are named \a name.
template <typename Key>
double lengthIn(const std::map<Key, double>& lengths, const std::string& name)
{
  double sum = 0.;
  for (const auto& [key, length] : lengths) {
    sum += name == key->GetName() ? length : 0.;
  }
  return sum;
}

/// A world of vacuum (half size 300 cm) holding the converted folder \a name of $HEPCAD_TEST_DATA at its centre.
void loadConverted(const std::string& name)
{
  new TGeoManager(name.c_str(), "scan test");
  auto* vacuum = new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0., 0., 0.));
  TGeoVolume* world = gGeoManager->MakeBox("world", vacuum, 300., 300., 300.);
  gGeoManager->SetTopVolume(world);
  hepcad::SceneBuildOptions options;
  options.medium = [vacuum](const hepcad::SceneMaterial& material) {
    TGeoMedium* medium = hepcad::makeMedium(material);
    return medium != nullptr ? medium : vacuum;
  };
  const char* data = std::getenv("HEPCAD_TEST_DATA");
  BOOST_REQUIRE_MESSAGE(data != nullptr, "the converted cases need HEPCAD_TEST_DATA");
  const hepcad::LoadedScene loaded = hepcad::loadScene(std::string(data) + "/" + name, options);
  world->AddNode(loaded.built.top, 1);
  gGeoManager->CloseGeometry();
}

/// A box that a ray reaches at once from anywhere outside but never enters: a boundary the walk cannot cross.
class StuckBox : public TGeoBBox
{
 public:
  using TGeoBBox::TGeoBBox;
  Bool_t Contains(const Double_t*) const override { return kFALSE; }
  Double_t DistFromOutside(const Double_t*, const Double_t*, Int_t = 1, Double_t = TGeoShape::Big(),
                           Double_t* = nullptr) const override
  {
    return 0.;
  }
};

} // namespace

// Boxes of TGeo: a lead slab, and an aluminium box with an iron box at its centre, on the x axis.
BOOST_AUTO_TEST_CASE(boxes_give_their_thicknesses)
{
  new TGeoManager("boxes", "scan test");
  auto* vacuum = new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0., 0., 0.));
  auto* lead = new TGeoMedium("lead", 2, new TGeoMaterial("lead", 207.2, 82., 11.35));
  auto* aluminium = new TGeoMedium("aluminium", 3, new TGeoMaterial("aluminium", 26.98, 13., 2.699));
  auto* iron = new TGeoMedium("iron", 4, new TGeoMaterial("iron", 55.85, 26., 7.874));
  TGeoVolume* world = gGeoManager->MakeBox("world", vacuum, 100., 100., 100.);
  gGeoManager->SetTopVolume(world);
  world->AddNode(gGeoManager->MakeBox("slab", lead, 1., 5., 5.), 1, new TGeoTranslation(10., 0., 0.));
  TGeoVolume* outer = gGeoManager->MakeBox("outer", aluminium, 5., 5., 5.);
  outer->AddNode(gGeoManager->MakeBox("core", iron, 1., 1., 1.), 1);
  world->AddNode(outer, 1, new TGeoTranslation(30., 0., 0.));
  gGeoManager->CloseGeometry();

  const double origin[3] = {-50., 0., 0.}, along[3] = {2., 0., 0.}; // normalised by the scan
  const hepcad::ScanResult result = hepcad::scanRay(*gGeoManager, origin, along);
  BOOST_CHECK(!result.stuck);
  BOOST_CHECK_CLOSE(result.length, 150., 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(result.lengthByVolume, "slab"), 2., 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(result.lengthByVolume, "outer"), 8., 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(result.lengthByVolume, "core"), 2., 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(result.lengthByMaterial, "lead"), 2., 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(result.lengthByVolume, "world"), 138., 1.e-6);
  // world, slab, world, outer, core, outer, world
  BOOST_REQUIRE_EQUAL(result.steps.size(), 7u);
  BOOST_CHECK_EQUAL(result.steps[4].path, "/world_1/outer_1/core_1");
  const double x0 = 2. / lead->GetMaterial()->GetRadLen() + 8. / aluminium->GetMaterial()->GetRadLen() +
                    2. / iron->GetMaterial()->GetRadLen();
  BOOST_CHECK_CLOSE(result.radiationLengths, x0, 1.e-6);

  // an origin outside the world, as one in mm would be
  const double far[3] = {500., 0., 0.};
  BOOST_CHECK_THROW(hepcad::scanRay(*gGeoManager, far, along), std::runtime_error);

  // a ray that stops inside the outer box
  const hepcad::ScanResult shortRay = hepcad::scanRay(*gGeoManager, origin, along, 77.);
  BOOST_CHECK_CLOSE(shortRay.length, 77., 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(shortRay.lengthByVolume, "outer"), 2., 1.e-6);
  delete gGeoManager;
}

// The pipe: from z = -30 to 30 cm, a bore of radius 2 cm to z = 0, a cone to radius 4 cm at z = 10, a wall of 0.2 cm, and
// at z = 29..30 cm a flange of radius 7 cm with eight bolt holes of radius 0.3 cm on a circle of 5.8 cm, one on +x.
BOOST_AUTO_TEST_CASE(the_pipe_gives_its_wall_bore_and_flange, *utf::label("converted"))
{
  loadConverted("pipe/closed");
  const double along[3] = {1., 0., 0.}, up[3] = {0., 0., 1.};
  const double narrow[3] = {-20., 0., -15.};
  const hepcad::ScanResult across = hepcad::scanRay(*gGeoManager, narrow, along, 40.);
  BOOST_CHECK_CLOSE(lengthIn(across.lengthByVolume, "BeamPipe"), 2. * 0.2, 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(across.lengthByVolume, "BeamPipe_interior"), 4., 1.e-6);
  // the wall is the manifest's Aluminium, whose X0 and lambda the scene builder takes; the bore's vacuum adds nothing
  BOOST_CHECK_CLOSE(lengthIn(across.lengthByMaterial, "Aluminium"), 0.4, 1.e-6);
  BOOST_CHECK_CLOSE(across.radiationLengths, 0.4 / 8.8963176127, 1.e-6);
  BOOST_CHECK_CLOSE(across.interactionLengths, 0.4 / 38.8944132871, 1.e-6);
  const double axis[3] = {0., 0., -40.};
  const hepcad::ScanResult along_axis = hepcad::scanRay(*gGeoManager, axis, up, 80.);
  BOOST_CHECK_CLOSE(lengthIn(along_axis.lengthByVolume, "BeamPipe_interior"), 60., 1.e-6);
  BOOST_CHECK_EQUAL(lengthIn(along_axis.lengthByVolume, "BeamPipe"), 0.);
  // through the flange: from the bore (radius 4) to its rim (7), less the bolt hole from 5.5 to 6.1, on both sides
  const double flange[3] = {-10., 0., 29.5};
  const hepcad::ScanResult through = hepcad::scanRay(*gGeoManager, flange, along, 20.);
  BOOST_CHECK_CLOSE(lengthIn(through.lengthByVolume, "BeamPipe"), 2. * (3. - 0.6), 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(through.lengthByVolume, "BeamPipe_interior"), 8., 1.e-6);
  BOOST_CHECK(!across.stuck && !along_axis.stuck && !through.stuck);
  delete gGeoManager;
}

// The bracket assembly: up through the middle of the first baseplate (20 x 14 x 1.2 cm), whose ray then crosses the
// shaft of radius 0.4 cm across its axis.
BOOST_AUTO_TEST_CASE(the_brackets_give_the_baseplate_and_the_shaft, *utf::label("converted"))
{
  loadConverted("brackets");
  TGeoIterator next(gGeoManager->GetTopVolume());
  TGeoHMatrix frame;
  bool found = false;
  for (TGeoNode* node = next(); node != nullptr && !found; node = next()) {
    if (std::string(node->GetVolume()->GetName()) == "baseplate") {
      frame = *next.GetCurrentMatrix();
      found = true;
    }
  }
  BOOST_REQUIRE(found);
  const double localOrigin[3] = {10., 7., -1.}, localUp[3] = {0., 0., 1.};
  double origin[3], up[3];
  frame.LocalToMaster(localOrigin, origin);
  frame.LocalToMasterVect(localUp, up);
  const hepcad::ScanResult result = hepcad::scanRay(*gGeoManager, origin, up, 10.);
  for (const auto& [volume, length] : result.lengthByVolume) {
    BOOST_TEST_MESSAGE(volume->GetName() << ": " << length << " cm");
  }
  BOOST_CHECK(!result.stuck);
  BOOST_CHECK_CLOSE(lengthIn(result.lengthByVolume, "baseplate"), 1.2, 1.e-6);
  BOOST_CHECK_CLOSE(lengthIn(result.lengthByVolume, "shaft"), 0.8, 1.e-6);
  delete gGeoManager;
}

// A ray stuck at a boundary it cannot cross reports what is left of it inside the world, also with the default length.
BOOST_AUTO_TEST_CASE(stuck_ray_reports_the_length_left_in_the_world)
{
  new TGeoManager("stuck", "scan test");
  auto* vacuum = new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0., 0., 0.));
  TGeoVolume* world = gGeoManager->MakeBox("world", vacuum, 100., 100., 100.);
  gGeoManager->SetTopVolume(world);
  world->AddNode(new TGeoVolume("trap", new StuckBox("trap", 5., 5., 5.), vacuum), 1);
  gGeoManager->CloseGeometry();

  const double origin[3] = {0., 0., 0.}, along[3] = {1., 0., 0.};
  const hepcad::ScanResult result = hepcad::scanRay(*gGeoManager, origin, along);
  BOOST_REQUIRE(result.stuck);
  BOOST_CHECK_CLOSE(result.length + result.lengthLeft, 100., 1.e-6);
  const hepcad::ScanResult shorter = hepcad::scanRay(*gGeoManager, origin, along, 40.);
  BOOST_REQUIRE(shorter.stuck);
  BOOST_CHECK_CLOSE(shorter.length + shorter.lengthLeft, 40., 1.e-6);
}

// Under a top volume that is an assembly, as loadScene() gives for several tops, the length left ends at its box.
BOOST_AUTO_TEST_CASE(stuck_ray_under_an_assembly_ends_at_its_box)
{
  new TGeoManager("stuck-assembly", "scan test");
  auto* vacuum = new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0., 0., 0.));
  auto* top = new TGeoVolumeAssembly("WORLD");
  TGeoVolume* big = gGeoManager->MakeBox("big", vacuum, 100., 100., 100.);
  big->AddNode(new TGeoVolume("trap", new StuckBox("trap", 5., 5., 5.), vacuum), 1, new TGeoTranslation(20., 0., 0.));
  top->AddNode(big, 1);
  gGeoManager->SetTopVolume(top);
  gGeoManager->CloseGeometry();

  const double origin[3] = {0., 0., 0.}, along[3] = {1., 0., 0.};
  const hepcad::ScanResult result = hepcad::scanRay(*gGeoManager, origin, along);
  BOOST_REQUIRE(result.stuck);
  BOOST_CHECK_CLOSE(result.length + result.lengthLeft, 100., 1.e-6);
}
