// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Our bvh, built with ROOT's include directory, which holds ROOT's bvh, first on the include path.

#define BOOST_TEST_MODULE Test the bvh include order
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/Bvh2.h"

#include <vector>

BOOST_AUTO_TEST_CASE(vendored_bvh_before_root_include_dir)
{
#if !__has_include(<bvh/v2/bvh.h>)
  BOOST_TEST_MESSAGE("this ROOT ships no bvh, so the include order is not put to the test");
#endif
  using namespace hepcad::bvh2;
  std::vector<BBox> boxes{BBox(Vec3f(0, 0, 0), Vec3f(1, 1, 1)), BBox(Vec3f(2, 0, 0), Vec3f(3, 1, 1))};
  std::vector<Vec3f> centers{boxes[0].get_center(), boxes[1].get_center()};
  bvh::v2::DefaultBuilder<Node>::Config config;
  // the alias names the inline namespace: with ROOT's copy this would not compile
  Bvh bvh = bvh::v2::DefaultBuilder<Node>::build(boxes, centers, config);
  BOOST_CHECK_EQUAL(bvh.nodes.size(), 3u);
}
