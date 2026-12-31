// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Far rays: a distance from 10 m to 10 km must equal the same line's distance started just outside the part.

#define BOOST_TEST_MODULE Test far rays
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/MeshKernels.h"
#include "hepcad/core/SurfaceKernels.h"

#include "FarRays.h"

#include <array>
#include <cmath>
#include <functional>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace hepcad;
namespace hs = hepcad::surface;
namespace hm = hepcad::mesh;

using namespace hepcad::test::far;

namespace
{
/// The exact solid over \a surfaces as a part, aiming at its display triangles.
Part exactPart(const std::string& name, hs::SurfaceList surfaces, Accel accel)
{
  hs::SurfaceBuildOptions options;
  options.accel = accel;
  std::shared_ptr<const hs::SurfaceData> data = hs::buildSurfaceData(std::move(surfaces), 1.e-7, options);
  Part part;
  part.name = name;
  part.distanceToIn = [data](const double* p, const double* d) { return hs::distanceToIn(*data, p, d, hs::kBig); };
  part.centre = {data->origin[0], data->origin[1], data->origin[2]};
  part.half = {data->half[0], data->half[1], data->half[2]};
  part.aimAt(data->displayVertices, data->displayTriangles);
  return part;
}

/// A mesh part over the display mesh of \a surfaces, which winds outward.
Part meshPart(const std::string& name, const hs::SurfaceList& surfaces, Accel accel)
{
  const auto exact = hs::buildSurfaceData(surfaces, 1.e-7);
  std::vector<hepcad::Vec3<double>> vertices;
  for (const auto& v : exact->displayVertices) {
    vertices.push_back({v.xCoord, v.yCoord, v.zCoord});
  }
  hm::MeshBuildOptions options;
  options.accel = accel;
  std::shared_ptr<const hm::MeshData> mesh = hm::buildMesh(std::move(vertices), exact->displayTriangles, {}, options);
  Part part;
  part.name = name;
  part.distanceToIn = [mesh](const double* p, const double* d) { return hm::distanceToIn(*mesh, p, d, hm::kBig); };
  part.centre = {mesh->origin[0], mesh->origin[1], mesh->origin[2]};
  part.half = {mesh->half[0], mesh->half[1], mesh->half[2]};
  part.aimAt(exact->displayVertices, exact->displayTriangles);
  return part;
}

} // namespace

BOOST_AUTO_TEST_CASE(ExactFarRaysEqualTheRayFromNearby)
{
  for (const Accel accel : backends()) {
    BOOST_TEST_MESSAGE("exact solid on " << (accel == Accel::Embree ? "Embree" : "bvh2"));
    checkFarRays([accel](const std::string& name, const hs::SurfaceList& s) { return exactPart(name, s, accel); },
                 2000);
  }
}

BOOST_AUTO_TEST_CASE(MeshFarRaysEqualTheRayFromNearby)
{
  for (const Accel accel : backends()) {
    BOOST_TEST_MESSAGE("mesh on " << (accel == Accel::Embree ? "Embree" : "bvh2"));
    checkFarRays([accel](const std::string& name, const hs::SurfaceList& s) { return meshPart(name, s, accel); }, 2000);
  }
}
