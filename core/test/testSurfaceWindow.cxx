// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The window distance and window cover boxes of tori and spheres, against dense sampling of the window.

#define BOOST_TEST_MODULE Test surface windows
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/BoundedSurface.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <random>
#include <vector>

using namespace hepcad::surface;

namespace
{
constexpr int kGrid = 240;

/// A patch under test: the surface, its window points on a kGrid x kGrid grid, and the grid's largest step.
struct Sampled {
  const BoundedSurface* surface;
  std::vector<Vec3> points;
  double spacing;
  Vec3 centre;
  double reach;
};

/// The window of \a at(u, v) over [u0, u0 + du] x [v0, v0 + dv], keeping the points \a keep accepts.
std::vector<Vec3> sampleWindow(const std::function<Vec3(double, double)>& at, double u0, double du, double v0,
                               double dv, const std::function<bool(double, double)>& keep = {})
{
  std::vector<Vec3> points;
  for (int i = 0; i <= kGrid; ++i) {
    for (int j = 0; j <= kGrid; ++j) {
      const double u = u0 + du * i / kGrid;
      const double v = v0 + dv * j / kGrid;
      if (!keep || keep(u, v)) {
        points.push_back(at(u, v));
      }
    }
  }
  return points;
}

double sampledMinimumSq(const std::vector<Vec3>& points, const Vec3& query)
{
  double best = std::numeric_limits<double>::infinity();
  for (const auto& point : points) {
    best = std::min(best, distanceSq(point, query));
  }
  return best;
}

/// Query points around the patch: near, far, on the axis through the centre and at the centre.
std::vector<Vec3> queryPoints(const Vec3& centre, const Vec3& axis, double reach, unsigned seed)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  std::vector<Vec3> points{centre};
  for (int i = 0; i < 120; ++i) {
    const double scale = i % 6 == 5 ? 30. * reach : 1.6 * reach;
    points.push_back(centre + Vec3{scale * unit(engine), scale * unit(engine), scale * unit(engine)});
  }
  for (double t : {-2., -0.7, 0., 0.4, 1.5}) {
    points.push_back(centre + axis * (t * reach));
    points.push_back(centre + axis * (t * reach) + Vec3{1.e-13, -1.e-13, 0.});
  }
  return points;
}

/// The window distance never exceeds the sampled minimum and, for an untrimmed window, lies within the grid step of it.
void checkAgainstSampling(const Sampled& patch, const Vec3& axis, bool exact, unsigned seed)
{
  for (const auto& query : queryPoints(patch.centre, axis, patch.reach, seed)) {
    const double computed = std::sqrt(patch.surface->distanceSqToPatch(query));
    const double sampled = std::sqrt(sampledMinimumSq(patch.points, query));
    BOOST_TEST_CONTEXT("query " << query.xCoord << " " << query.yCoord << " " << query.zCoord)
    {
      BOOST_CHECK_LE(computed, sampled + 1.e-9 * (1. + sampled));
      if (exact) {
        BOOST_CHECK_LE(sampled - computed, patch.spacing);
      }
    }
  }
}

/// Every window point lies in a cover box, and no cover box is farther from a query than the patch distance.
void checkCoverBoxes(const Sampled& patch, const Vec3& axis, size_t expectedCount, unsigned seed)
{
  std::vector<BoundedSurface::CoverBox> boxes;
  patch.surface->appendCoverBoxes(boxes);
  BOOST_CHECK_EQUAL(boxes.size(), expectedCount);
  auto boxDistanceSq = [](const BoundedSurface::CoverBox& box, const Vec3& point) {
    const double gaps[3] = {std::max({box.first.xCoord - point.xCoord, 0., point.xCoord - box.second.xCoord}),
                            std::max({box.first.yCoord - point.yCoord, 0., point.yCoord - box.second.yCoord}),
                            std::max({box.first.zCoord - point.zCoord, 0., point.zCoord - box.second.zCoord})};
    return gaps[0] * gaps[0] + gaps[1] * gaps[1] + gaps[2] * gaps[2];
  };
  long outside = 0;
  for (const auto& point : patch.points) {
    double nearest = std::numeric_limits<double>::infinity();
    for (const auto& box : boxes) {
      nearest = std::min(nearest, boxDistanceSq(box, point));
    }
    outside += nearest > 1.e-20;
  }
  BOOST_CHECK_EQUAL(outside, 0);
  for (const auto& query : queryPoints(patch.centre, axis, patch.reach, seed)) {
    double nearest = std::numeric_limits<double>::infinity();
    for (const auto& box : boxes) {
      nearest = std::min(nearest, boxDistanceSq(box, query));
    }
    BOOST_CHECK_LE(nearest * (1. - 1.e-12), patch.surface->distanceSqToPatch(query) + 1.e-20);
  }
}

const Vec3 kSkewAxis = normalized({0.3, 0.5, 0.81});

struct TorusCase {
  Vec3 centre, axis;
  double major, minor, ringStart, ringSweep, tubeStart, tubeSweep;
};

const std::vector<TorusCase>& torusCases()
{
  static const std::vector<TorusCase> cases{
    {{0.3, -0.2, 0.1}, {0., 0., 1.}, 3., 0.8, 0.4, 1.3, -kHalfPi, kHalfPi}, // a quarter-tube fillet
    {{1., 2., -1.}, kSkewAxis, 5., 1., 0., kTwoPi, 0.5, kHalfPi},           // a full ring, a quarter tube
    {{0., 0., 0.}, {0., 1., 0.}, 4., 1.5, -0.7, 2.5, 0., kTwoPi},           // a full tube, part of the ring
    {{0., 0., 0.}, {0., 0., 1.}, 2., 1.9, 2.0, 3.5, 2.5, 3.0},              // a fat torus over the inner side
    {{0., 0., 0.}, {0., 0., 1.}, 3., 1., 5.5, 1.5, -kHalfPi, kHalfPi},      // a ring window wrapping past 2pi
    {{0., 0., 0.5}, {0., 0., 1.}, 2., 0.6, -4., kPi, 2.5, 1.7},              // a negative start, a sweep of pi
    {{0.5, 0., 0.}, {0., 1., 0.}, 1.0001, 1., 7., 2., 0.5, kTwoPi - 1.e-6}, // near-horn, start past 2pi, near-full tube
  };
  return cases;
}

Sampled sampleTorus(const TorusBoundedSurface& torus, const TorusCase& c,
                    const std::function<bool(double, double)>& keep = {})
{
  return {&torus,
          sampleWindow([&](double u, double v) { return torus.pointAt(u, v); }, c.ringStart, c.ringSweep, c.tubeStart,
                       c.tubeSweep, keep),
          ((c.major + c.minor) * c.ringSweep + c.minor * c.tubeSweep) / kGrid, c.centre, c.major + c.minor};
}

struct SphereCase {
  Vec3 centre, axis;
  double radius, thetaMin, thetaMax, phiStart, phiSweep;
};

const std::vector<SphereCase>& sphereCases()
{
  static const std::vector<SphereCase> cases{
    {{0.2, 0.1, -0.3}, {0., 0., 1.}, 2., 0., 0.6, 0., kTwoPi}, // a polar cap
    {{1., -1., 2.}, kSkewAxis, 3., 0.5, 2.0, 0.2, 1.1},       // a band of part of the azimuth
    {{0., 0., 0.}, {0., -1., 0.}, 1.5, 2.2, kPi, 1.0, 4.0},   // a lower cap of most of the azimuth
    {{0., 0., 0.}, {0., 0., 1.}, 2., 0.4, 1.9, 5.8, 1.2},      // a phi window wrapping past 2pi
    {{0.3, 0., 0.}, {0., 1., 0.}, 1.5, 0., 1.0, -2., kPi},     // a negative start, a sweep of pi
    {{0., 0., 0.}, {0., 0., -1.}, 3., 1.5, 1.6, 0.2, 1.e-3},   // a narrow band of a phi sliver
  };
  return cases;
}

Sampled sampleSphere(const SphericalBoundedSurface& sphere, const SphereCase& c)
{
  return {&sphere,
          sampleWindow([&](double phi, double theta) { return sphere.pointAt(theta, phi); }, c.phiStart, c.phiSweep,
                       c.thetaMin, c.thetaMax - c.thetaMin),
          c.radius * (c.phiSweep + c.thetaMax - c.thetaMin) / kGrid, c.centre, c.radius};
}
} // namespace

BOOST_AUTO_TEST_CASE(TorusWindowDistanceIsExact)
{
  unsigned seed = 1;
  for (const auto& c : torusCases()) {
    TorusBoundedSurface torus;
    std::string error;
    BOOST_REQUIRE(torus.initialize(c.centre, c.axis, {1., 0., 0.}, c.major, c.minor, c.ringStart, c.ringSweep,
                                   c.tubeStart, c.tubeSweep, false, error));
    checkAgainstSampling(sampleTorus(torus, c), c.axis, true, ++seed);
  }
}

BOOST_AUTO_TEST_CASE(SphereWindowDistanceIsExact)
{
  unsigned seed = 11;
  for (const auto& c : sphereCases()) {
    SphericalBoundedSurface sphere;
    std::string error;
    BOOST_REQUIRE(sphere.initialize(c.centre, c.axis, {1., 0., 0.}, c.radius, c.thetaMin, c.thetaMax, c.phiStart,
                                    c.phiSweep, false, error));
    checkAgainstSampling(sampleSphere(sphere, c), c.axis, true, ++seed);
  }
}

BOOST_AUTO_TEST_CASE(WireTrimmedTorusDistanceIsALowerBound)
{
  // a triangle in (ring, tube) inside the window of the first case
  const TorusCase& c = torusCases().front();
  const Vec2 a{0.5, -1.4}, b{1.6, -1.4}, d{0.5, -0.1};
  TorusBoundedSurface torus;
  std::string error;
  BOOST_REQUIRE(torus.initialize(c.centre, c.axis, {1., 0., 0.}, c.major, c.minor, c.ringStart, c.ringSweep,
                                 c.tubeStart, c.tubeSweep, false,
                                 {Curve2D::makeLine(a, b), Curve2D::makeLine(b, d), Curve2D::makeLine(d, a)}, {},
                                 error));
  const TorusCase window{c.centre, c.axis, c.major, c.minor, 0.5, 1.1, -1.4, 1.3};
  const auto patch = sampleTorus(torus, window, [&](double u, double v) { return torus.pointInTrim(u, v); });
  BOOST_REQUIRE_GT(patch.points.size(), 1000u);
  checkAgainstSampling(patch, c.axis, false, 21);
}

BOOST_AUTO_TEST_CASE(FullTorusAndSphereKeepTheClosedForm)
{
  TorusBoundedSurface torus;
  SphericalBoundedSurface sphere;
  std::string error;
  BOOST_REQUIRE(torus.initialize({1., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 3., 1., 0., kTwoPi, 0., kTwoPi, false, error));
  BOOST_REQUIRE(sphere.initialize({1., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., 0., kPi, 0., kTwoPi, false, error));
  for (const auto& query : queryPoints({1., 0., 0.}, {0., 0., 1.}, 4., 31)) {
    const Vec3 local = query - Vec3{1., 0., 0.};
    const double meridian = std::hypot(std::hypot(local.xCoord, local.yCoord) - 3., local.zCoord) - 1.;
    BOOST_CHECK_EQUAL(torus.distanceSqToPatch(query), meridian * meridian);
    const double radial = norm(local) - 2.;
    BOOST_CHECK_EQUAL(sphere.distanceSqToPatch(query), radial * radial);
  }
}

BOOST_AUTO_TEST_CASE(TorusCoverBoxesHoldOnlyTheWindow)
{
  unsigned seed = 41;
  for (const auto& c : torusCases()) {
    TorusBoundedSurface torus;
    std::string error;
    BOOST_REQUIRE(torus.initialize(c.centre, c.axis, {1., 0., 0.}, c.major, c.minor, c.ringStart, c.ringSweep,
                                   c.tubeStart, c.tubeSweep, false, error));
    const size_t chunks = static_cast<size_t>(coverChunkCount(c.ringSweep) * coverChunkCount(c.tubeSweep));
    checkCoverBoxes(sampleTorus(torus, c), c.axis, chunks, ++seed);
  }
}

BOOST_AUTO_TEST_CASE(SphereCoverBoxesHoldOnlyTheWindow)
{
  unsigned seed = 51;
  for (const auto& c : sphereCases()) {
    SphericalBoundedSurface sphere;
    std::string error;
    BOOST_REQUIRE(sphere.initialize(c.centre, c.axis, {1., 0., 0.}, c.radius, c.thetaMin, c.thetaMax, c.phiStart,
                                    c.phiSweep, false, error));
    const size_t chunks = static_cast<size_t>(coverChunkCount(c.thetaMax - c.thetaMin) * coverChunkCount(c.phiSweep));
    checkCoverBoxes(sampleSphere(sphere, c), c.axis, chunks, ++seed);
  }
}
