// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The surface data builder: BVH, anchors, bounds and the closure verdict.

#define BOOST_TEST_MODULE Test surface data
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/SurfaceData.h"

#include "SurfaceFixtures.h"

using namespace hepcad::surface;

BOOST_AUTO_TEST_CASE(BoxDataIsFinishedAndReliable)
{
  const auto data = buildSurfaceData(test::makeCoreBox(10., 20., 30.), 0.);
  BOOST_CHECK(data->finished);
  BOOST_CHECK(data->reliability == Reliability::Reliable);
  BOOST_CHECK(data->reliable);
  BOOST_REQUIRE(!data->accel.empty());
  BOOST_CHECK_EQUAL(data->primitiveSurface.size(), data->accel.bvh().prim_ids.size());
  BOOST_CHECK(!data->safetyAnchors.empty() && data->safetyAnchors.size() <= 24);
  BOOST_CHECK_EQUAL(data->displayTriangleSurface.size(), data->displayTriangles.size());
  const double expected[3] = {10., 20., 30.};
  for (int k = 0; k < 3; ++k) {
    BOOST_CHECK_SMALL(data->origin[k], 1.e-12);
    BOOST_CHECK_CLOSE(data->half[k], expected[k] + kTolerance, 1.e-12);
  }
}

BOOST_AUTO_TEST_CASE(MissingFaceGivesAnOpenSurfaceSet)
{
  const auto data = buildSurfaceData(test::makeCoreBox(10., 20., 30., 0), 0.);
  BOOST_CHECK(data->reliability == Reliability::OpenSurfaceSet);
  BOOST_CHECK(!data->reliable);
}

BOOST_AUTO_TEST_CASE(NoSurfacesGiveUnfinishedData)
{
  const auto data = buildSurfaceData({}, 0.);
  BOOST_CHECK(!data->finished);
  BOOST_CHECK(data->accel.empty());
  BOOST_CHECK(data->reliability == Reliability::Undetermined);
}

BOOST_AUTO_TEST_CASE(BuildingAgainSharesTheSurfaces)
{
  const auto surfaces = test::makeCoreBox(1., 2., 3.);
  const auto first = buildSurfaceData(surfaces, 0.);
  const auto second = buildSurfaceData(surfaces, 0.);
  BOOST_CHECK(first != second);
  BOOST_CHECK(first->surfaces[0] == second->surfaces[0]);
}
