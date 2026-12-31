// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The front-end's choice of the mesh acceleration: setter, environment and fallback.

#define BOOST_TEST_MODULE Test mesh acceleration choice
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/core/MeshData.h"

#include "../../geant4/test/Fixtures.h"

#include <cstdlib>

using namespace hepcad::test;

BOOST_AUTO_TEST_CASE(SetterChoosesTheBackend)
{
  unsetenv("HEPCAD_MESH_ACCEL");
  auto plain = makeMeshBox("plain", 10., 20., 30.);
  BOOST_CHECK(plain->GetMeshData()->embree == nullptr);
  auto mesh = std::make_unique<hepcad::HEPCadTessellated>("embreeBox");
  mesh->SetMeshAccel("embree");
  fillMeshBox(*mesh, 10., 20., 30.);
  mesh->CloseShape(true, true, false);
  BOOST_CHECK_EQUAL(mesh->GetMeshData()->embree != nullptr, hepcad::mesh::embreeAvailable());
}

BOOST_AUTO_TEST_CASE(EnvironmentChoosesTheBackend)
{
  setenv("HEPCAD_MESH_ACCEL", "embree", 1);
  auto mesh = makeMeshBox("envBox", 10., 20., 30.);
  BOOST_CHECK_EQUAL(mesh->GetMeshData()->embree != nullptr, hepcad::mesh::embreeAvailable());
  // the setter wins over the environment
  auto forced = std::make_unique<hepcad::HEPCadTessellated>("forcedBox");
  forced->SetMeshAccel("bvh2");
  fillMeshBox(*forced, 10., 20., 30.);
  forced->CloseShape(true, true, false);
  BOOST_CHECK(forced->GetMeshData()->embree == nullptr);
  unsetenv("HEPCAD_MESH_ACCEL");
}

BOOST_AUTO_TEST_CASE(UnknownOrMissingAccelFallsBackToBvh2)
{
  auto mesh = std::make_unique<hepcad::HEPCadTessellated>("oddBox");
  mesh->SetMeshAccel("nonsense");
  fillMeshBox(*mesh, 10., 20., 30.);
  mesh->CloseShape(true, true, false);
  BOOST_CHECK(mesh->GetMeshData()->embree == nullptr);
  const double centre[3] = {0., 0., 0.};
  BOOST_CHECK(mesh->Contains(centre));
}
