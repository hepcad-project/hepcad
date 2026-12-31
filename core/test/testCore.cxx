// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The core builds and runs without ROOT or Geant4.

#define BOOST_TEST_MODULE Test core basics
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/Bvh2.h"
#include "hepcad/core/PointClass.h"
#include "hepcad/core/Vec3.h"

using hepcad::Vec3;

BOOST_AUTO_TEST_CASE(VectorAlgebraMatchesRootsFormulas)
{
  const Vec3<double> a{1., 2., 3.}, b{-4., 5., 0.5};
  const auto c = cross(a, b);
  BOOST_CHECK_EQUAL(c.x, 2. * 0.5 - 3. * 5.);
  BOOST_CHECK_EQUAL(c.y, 3. * -4. - 1. * 0.5);
  BOOST_CHECK_EQUAL(c.z, 1. * 5. - 2. * -4.);
  BOOST_CHECK_EQUAL(dot(a, b), 1. * -4. + 2. * 5. + 3. * 0.5);
  BOOST_CHECK_EQUAL(normSq(a), 14.);
}

BOOST_AUTO_TEST_CASE(PointClassHasThreeStates)
{
  BOOST_CHECK(hepcad::PointClass::Surface != hepcad::PointClass::Inside);
}

BOOST_AUTO_TEST_CASE(VendoredBvhBuilds)
{
  using namespace hepcad::bvh2;
  std::vector<BBox> boxes{BBox(Vec3f(0.f), Vec3f(1.f)), BBox(Vec3f(2.f), Vec3f(3.f))};
  std::vector<Vec3f> centers{boxes[0].get_center(), boxes[1].get_center()};
  const Bvh tree = bvh::v2::DefaultBuilder<Node>::build(boxes, centers, {});
  BOOST_CHECK_GE(tree.nodes.size(), 1u);
}
