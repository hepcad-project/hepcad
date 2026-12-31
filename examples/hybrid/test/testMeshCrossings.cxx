// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The triangle crossing detector: single pairs with known answers, and the BVH walk against all pairs.

#define BOOST_TEST_MODULE Test mesh crossings
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/MeshCrossings.h"

#include <random>
#include <set>

namespace mc = hepcad::meshcheck;

namespace
{
bool intersect(std::array<mc::Point, 3> a, std::array<mc::Point, 3> b)
{
  return mc::trianglesIntersect(a.data(), b.data());
}
} // namespace

BOOST_AUTO_TEST_CASE(SinglePairs)
{
  const std::array<mc::Point, 3> floor = {{{0., 0., 0.}, {4., 0., 0.}, {0., 4., 0.}}};
  // piercing the floor, and just missing it beside its hypotenuse
  BOOST_CHECK(intersect(floor, {{{1., 1., -1.}, {1., 1., 1.}, {2., 1., 1.}}}));
  BOOST_CHECK(!intersect(floor, {{{3., 3., -1.}, {3., 3., 1.}, {4., 3., 1.}}}));
  // above it, parallel
  BOOST_CHECK(!intersect(floor, {{{0., 0., 1.}, {4., 0., 1.}, {0., 4., 1.}}}));
  // touching it with one corner, and lying on it overlapping or beside it
  BOOST_CHECK(intersect(floor, {{{1., 1., 0.}, {1., 1., 1.}, {2., 1., 1.}}}));
  BOOST_CHECK(intersect(floor, {{{1., 1., 0.}, {5., 1., 0.}, {1., 5., 0.}}}));
  BOOST_CHECK(!intersect(floor, {{{5., 5., 0.}, {9., 5., 0.}, {5., 9., 0.}}}));
  // one triangle lying inside the other in the same plane
  BOOST_CHECK(intersect(floor, {{{0.5, 0.5, 0.}, {1., 0.5, 0.}, {0.5, 1., 0.}}}));
}

BOOST_AUTO_TEST_CASE(SharedVerticesAreNotCrossings)
{
  // a closed tetrahedron: every pair shares a vertex, none crosses
  const std::vector<mc::Point> vertices = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  const std::vector<mc::Triangle> triangles = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}};
  BOOST_CHECK(mc::findCrossings(vertices, triangles).empty());
  // a second, unwelded copy shifted into it crosses
  std::vector<mc::Point> both = vertices;
  for (const auto& v : vertices) {
    both.push_back({v[0] + 0.3, v[1] + 0.2, v[2] + 0.1});
  }
  std::vector<mc::Triangle> pairs = triangles;
  for (const auto& t : triangles) {
    pairs.push_back({t[0] + 4, t[1] + 4, t[2] + 4});
  }
  BOOST_CHECK(!mc::findCrossings(both, pairs).empty());
}

BOOST_AUTO_TEST_CASE(SharedPositionsOfASoupAreNotCrossings)
{
  // the tetrahedron as a soup, three vertices per triangle: its pairs touch only where they share a position
  const std::vector<mc::Point> corners = {{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  const std::vector<mc::Triangle> welded = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}};
  std::vector<mc::Point> vertices;
  std::vector<mc::Triangle> triangles;
  for (const auto& t : welded) {
    const int first = int(vertices.size());
    for (int c : t) {
      vertices.push_back(corners[c]);
    }
    triangles.push_back({first, first + 1, first + 2});
  }
  BOOST_CHECK(!mc::findCrossings(vertices, triangles).empty());
  BOOST_CHECK(mc::findCrossings(vertices, triangles, {.samePositionShares = true}).empty());
}

BOOST_AUTO_TEST_CASE(SliversApartAreNotCrossingsWhenTheirBoxesMustOverlap)
{
  // two slivers along one line, 0.26 cm apart in z
  const std::vector<mc::Point> vertices = {{0., 0., 0.}, {0.06, 0.09, -1.05}, {0.02, 0.005, -0.26},
                                           {-0.04, -0.01, 0.52}, {-0.09, 0.09, 1.05}, {-0.02, -0.005, 0.26}};
  const std::vector<mc::Triangle> triangles = {{0, 1, 2}, {3, 4, 5}};
  BOOST_TEST_MESSAGE("every pair of the leaf: " << mc::findCrossings(vertices, triangles).size());
  BOOST_CHECK(mc::findCrossings(vertices, triangles, {.boxesOverlap = true}).empty());
}

BOOST_AUTO_TEST_CASE(BvhFindsWhatAllPairsFind)
{
  // a soup of small random triangles: the BVH walk must report exactly the crossing pairs of the brute force
  std::mt19937_64 engine(11);
  std::uniform_real_distribution<double> unit(0., 1.);
  std::vector<mc::Point> vertices;
  std::vector<mc::Triangle> triangles;
  for (int t = 0; t < 600; ++t) {
    const mc::Point c = {10. * unit(engine), 10. * unit(engine), 10. * unit(engine)};
    for (int k = 0; k < 3; ++k) {
      vertices.push_back({c[0] + unit(engine) - 0.5, c[1] + unit(engine) - 0.5, c[2] + unit(engine) - 0.5});
    }
    triangles.push_back({3 * t, 3 * t + 1, 3 * t + 2});
  }
  std::set<std::pair<int, int>> brute;
  for (size_t i = 0; i < triangles.size(); ++i) {
    for (size_t j = i + 1; j < triangles.size(); ++j) {
      const mc::Point a[3] = {vertices[triangles[i][0]], vertices[triangles[i][1]], vertices[triangles[i][2]]};
      const mc::Point b[3] = {vertices[triangles[j][0]], vertices[triangles[j][1]], vertices[triangles[j][2]]};
      if (mc::trianglesIntersect(a, b)) {
        brute.emplace(int(i), int(j));
      }
    }
  }
  const auto found = mc::findCrossings(vertices, triangles);
  const std::set<std::pair<int, int>> walked(found.begin(), found.end());
  BOOST_CHECK_GT(brute.size(), 10u);
  BOOST_CHECK(walked == brute);
  BOOST_CHECK_EQUAL(found.size(), walked.size()); // each pair once
}
