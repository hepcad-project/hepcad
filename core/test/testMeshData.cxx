// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// MeshData: box, normals, BVH and anchors of a built mesh.

#define BOOST_TEST_MODULE Test mesh data
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/MeshData.h"

#include <cmath>

using namespace hepcad;
using namespace hepcad::mesh;

namespace
{
/// The twelve triangles of an axis-aligned box centred at \a c, wound outward.
std::shared_ptr<const MeshData> box(Vec3<double> c, double hx, double hy, double hz)
{
  std::vector<Vec3<double>> v{{c.x - hx, c.y - hy, c.z - hz}, {c.x + hx, c.y - hy, c.z - hz}, {c.x + hx, c.y + hy, c.z - hz},
                              {c.x - hx, c.y + hy, c.z - hz}, {c.x - hx, c.y - hy, c.z + hz}, {c.x + hx, c.y - hy, c.z + hz},
                              {c.x + hx, c.y + hy, c.z + hz}, {c.x - hx, c.y + hy, c.z + hz}};
  const int quads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
  std::vector<std::array<int, 3>> t;
  for (const auto& q : quads) {
    t.push_back({q[0], q[1], q[2]});
    t.push_back({q[0], q[2], q[3]});
  }
  return buildMesh(std::move(v), std::move(t));
}
} // namespace

BOOST_AUTO_TEST_CASE(BoxIsCentreAndHalfLengths)
{
  const auto m = box({1., 2., 3.}, 10., 20., 30.);
  BOOST_CHECK_EQUAL(m->origin[0], 1.);
  BOOST_CHECK_EQUAL(m->origin[2], 3.);
  BOOST_CHECK_EQUAL(m->half[1], 20.);
}

BOOST_AUTO_TEST_CASE(NormalsPointOutward)
{
  const auto m = box({0., 0., 0.}, 1., 1., 1.);
  BOOST_REQUIRE_EQUAL(m->normals.size(), 12u);
  for (size_t i = 0; i < m->triangles.size(); ++i) {
    const auto& a = m->vertices[m->triangles[i][0]];
    BOOST_CHECK_GT(dot(m->normals[i], a), 0.); // the centre is inside, so a vertex lies on the outward side
    BOOST_CHECK_CLOSE(normSq(m->normals[i]), 1., 1.e-12);
  }
}

BOOST_AUTO_TEST_CASE(GivenNormalsAreKept)
{
  std::vector<Vec3<double>> v{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  const auto m = buildMesh(v, {{0, 1, 2}}, {{0., 0., -1.}});
  BOOST_CHECK_EQUAL(m->normals[0].z, -1.);
}

BOOST_AUTO_TEST_CASE(SmallMeshesSkipTheAnchors)
{
  BOOST_CHECK(!box({0., 0., 0.}, 1., 1., 1.)->useAnchors);
}

BOOST_AUTO_TEST_CASE(EmptyMeshBuilds)
{
  const auto m = buildMesh({}, {});
  BOOST_CHECK(m->triangles.empty());
  BOOST_CHECK(!m->useAnchors);
}
