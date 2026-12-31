// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Uses an installed HEPCad: the kernels (and so our bvh, with ROOT's on the include path too), the TGeo scene
// builder, and HEPCAD_Import through DD4hep's plugin manager: downstream <converted pipe> <pipe.xml>.
#include "hepcad/core/MeshData.h"
#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/tgeo/Scene.h"
#include "hepcad/tgeo/SceneBuilder.h"

#include <DD4hep/Detector.h>

#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMedium.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>

#include <cstdio>
#include <string>

namespace
{
int failures = 0;
void check(bool ok, const char* what)
{
  std::printf("downstream: %s: %s\n", what, ok ? "ok" : "FAILED");
  failures += ok ? 0 : 1;
}
} // namespace

int main(int argc, char** argv)
{
  if (argc != 3) {
    std::printf("usage: downstream <converted pipe> <pipe.xml>\n");
    return 2;
  }
  const std::string pipe = argv[1], compact = argv[2];

  // TGeo: the pipe's scene inside a world of our own
  auto* geometry = new TGeoManager("downstream", "an installed HEPCad");
  auto* vacuum = new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0., 0., 0.));
  TGeoVolume* world = geometry->MakeBox("world", vacuum, 100., 100., 100.);
  geometry->SetTopVolume(world);
  hepcad::SceneBuildOptions options;
  options.medium = [vacuum](const hepcad::SceneMaterial& material) {
    TGeoMedium* medium = hepcad::makeMedium(material);
    return medium != nullptr ? medium : vacuum;
  };
  const hepcad::Scene scene = hepcad::readScene(pipe + "/scene.json");
  const hepcad::BuiltScene built = hepcad::buildScene(scene, options);
  world->AddNode(built.top, 1);
  geometry->CloseGeometry();
  check(built.volumes.size() == 2, "the pipe has two solids");
  const TGeoNode* inside = geometry->FindNode(0., 0., 15.);
  check(inside != nullptr && std::string(inside->GetVolume()->GetName()) == "BeamPipe_interior", "the axis is inside the pipe");
  const TGeoNode* outside = geometry->FindNode(50., 50., 15.);
  check(outside != nullptr && outside->GetVolume() == world, "far away is the world");

  // a mesh of our own, closed through the installed dictionary; the TGeoManager owns it, as every shape
  auto& box = *new hepcad::HEPCadTessellated("box");
  using V = hepcad::HEPCadTessellated::Vertex_t;
  const V c[8] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, 1}, {1, 1, 1}, {-1, 1, 1}};
  const int q[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
  for (const auto& f : q) {
    box.AddFacet(c[f[0]], c[f[1]], c[f[2]]);
    box.AddFacet(c[f[0]], c[f[2]], c[f[3]]);
  }
  box.CloseShape(true, true, false);
  const double origin[3] = {0., 0., 0.};
  check(box.GetMeshData() != nullptr && box.Contains(origin), "a mesh box closes and contains its centre");

  // DD4hep: the same pipe through HEPCAD_Import, found by the plugin manager
  dd4hep::Detector& description = dd4hep::Detector::getInstance("downstream");
  description.fromXML(compact);
  const dd4hep::DetElement detector = description.detector("Pipe");
  check(detector.isValid() && detector.placement().isValid(), "HEPCAD_Import placed the pipe");

  std::printf(failures == 0 ? "downstream: all checks passed\n" : "downstream: %d checks failed\n", failures);
  return failures == 0 ? 0 : 1;
}
