// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Embree starts, builds a scene of user geometry and reports no error.

#define BOOST_TEST_MODULE Test Embree smoke
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include <embree4/rtcore.h>

BOOST_AUTO_TEST_CASE(DeviceAndUserSceneCommit)
{
  RTCDevice device = rtcNewDevice(nullptr);
  BOOST_REQUIRE(device != nullptr);
  RTCScene scene = rtcNewScene(device);
  RTCGeometry geometry = rtcNewGeometry(device, RTC_GEOMETRY_TYPE_USER);
  rtcSetGeometryUserPrimitiveCount(geometry, 1);
  rtcSetGeometryBoundsFunction(
    geometry,
    [](const RTCBoundsFunctionArguments* args) {
      *args->bounds_o = RTCBounds{0.f, 0.f, 0.f, 0.f, 1.f, 1.f, 1.f, 0.f};
    },
    nullptr);
  rtcCommitGeometry(geometry);
  rtcAttachGeometry(scene, geometry);
  rtcReleaseGeometry(geometry);
  rtcCommitScene(scene);
  BOOST_CHECK(rtcGetDeviceError(device) == RTC_ERROR_NONE);
  RTCBounds bounds;
  rtcGetSceneBounds(scene, &bounds);
  BOOST_CHECK_EQUAL(bounds.upper_x, 1.f);
  rtcReleaseScene(scene);
  rtcReleaseDevice(device);
}
