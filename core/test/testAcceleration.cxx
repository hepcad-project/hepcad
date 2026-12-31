// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The three traversals of the bvh v2 backend against brute force over random boxes.

#define BOOST_TEST_MODULE Test acceleration
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/Acceleration.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <set>

using namespace hepcad;

namespace
{
struct Boxes {
  std::vector<bvh2::BBox> boxes;
  std::vector<bvh2::Vec3f> centers;
};

Boxes randomBoxes(int count, unsigned seed)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<float> position(-50.f, 50.f);
  std::uniform_real_distribution<float> size(0.1f, 3.f);
  Boxes result;
  for (int i = 0; i < count; ++i) {
    bvh2::BBox box;
    for (int k = 0; k < 3; ++k) {
      const float centre = position(engine);
      const float half = size(engine);
      box.min[k] = centre - half;
      box.max[k] = centre + half;
    }
    result.boxes.push_back(box);
    result.centers.push_back(box.get_center());
  }
  return result;
}

/// Whether the ray meets the box grown by \a margin (shrunk if negative) at t >= 0, and where it enters.
bool rayMeetsBox(const bvh2::BBox& box, const double* o, const double* d, double margin, double& entry)
{
  double lower = 0.;
  double upper = 1.e30;
  for (int k = 0; k < 3; ++k) {
    const double low = box.min[k] - margin;
    const double high = box.max[k] + margin;
    if (d[k] == 0.) {
      if (o[k] < low || o[k] > high) {
        return false;
      }
      continue;
    }
    double t0 = (low - o[k]) / d[k];
    double t1 = (high - o[k]) / d[k];
    if (t0 > t1) {
      std::swap(t0, t1);
    }
    lower = std::max(lower, t0);
    upper = std::min(upper, t1);
  }
  entry = lower;
  return lower <= upper;
}

double boxDistanceSq(const bvh2::BBox& box, const double* p)
{
  double sum = 0.;
  for (int k = 0; k < 3; ++k) {
    const double gap = std::max({double(box.min[k]) - p[k], 0., p[k] - double(box.max[k])});
    sum += gap * gap;
  }
  return sum;
}

void randomRay(std::mt19937& engine, double* o, double* d)
{
  std::uniform_real_distribution<double> unit(-1., 1.);
  for (int k = 0; k < 3; ++k) {
    o[k] = 60. * unit(engine);
    d[k] = unit(engine);
  }
  const double norm = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  for (int k = 0; k < 3; ++k) {
    d[k] /= norm;
  }
}

/// Nearest box by box distance, exact or, with \a threshold, folding boxes beyond it.
struct NearestBox {
  const Boxes& scene;
  const double* p;
  double thresholdSq;
  double bestSq = std::numeric_limits<double>::infinity();
  double lowerBoundSq(const bvh2::BBox& box) const { return boxDistanceSq(box, p); }
  bool prunedAtPop(double lowerBound) const { return lowerBound >= bestSq; }
  bool prunedAtPush(double lowerBound) const { return lowerBound >= bestSq; }
  bool folds(double lowerBound)
  {
    if (lowerBound > thresholdSq) {
      bestSq = std::min(bestSq, lowerBound);
      return true;
    }
    return false;
  }
  void leaf(size_t primitive) { bestSq = std::min(bestSq, boxDistanceSq(scene.boxes[primitive], p)); }
};
} // namespace

BOOST_AUTO_TEST_CASE(RayVisitsEveryBoxItMeets)
{
  const Boxes scene = randomBoxes(500, 1);
  // with one box per leaf the visited boxes are exactly those met; larger leaves add their neighbours
  for (const size_t leafSize : {size_t(1), size_t(0)}) {
    const accel::Bvh2Backend backend(scene.boxes, scene.centers, {leafSize});
    std::mt19937 engine(2);
    for (int r = 0; r < 500; ++r) {
      double o[3], d[3];
      randomRay(engine, o, d);
      std::set<size_t> visited;
      float tmax = std::numeric_limits<float>::max();
      accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float&) { visited.insert(primitive); });
      for (size_t i = 0; i < scene.boxes.size(); ++i) {
        double entry = 0.;
        if (rayMeetsBox(scene.boxes[i], o, d, -1.e-3, entry)) {
          BOOST_CHECK(visited.count(i) == 1);
        }
        if (leafSize == 1 && visited.count(i) == 1) {
          BOOST_CHECK(rayMeetsBox(scene.boxes[i], o, d, 1.e-3, entry));
        }
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(LoweringTmaxKeepsTheNearestBox)
{
  const Boxes scene = randomBoxes(500, 3);
  const accel::Bvh2Backend backend(scene.boxes, scene.centers);
  std::mt19937 engine(4);
  int checked = 0;
  for (int r = 0; r < 500; ++r) {
    double o[3], d[3];
    randomRay(engine, o, d);
    double bruteEntry = 1.e30;
    size_t bruteNearest = scene.boxes.size();
    for (size_t i = 0; i < scene.boxes.size(); ++i) {
      double entry = 0.;
      if (rayMeetsBox(scene.boxes[i], o, d, -1.e-3, entry) && entry < bruteEntry) {
        bruteEntry = entry;
        bruteNearest = i;
      }
    }
    if (bruteNearest == scene.boxes.size()) {
      continue;
    }
    std::set<size_t> visited;
    double bestEntry = 1.e30;
    float tmax = std::numeric_limits<float>::max();
    accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float& rayTmax) {
      visited.insert(primitive);
      double entry = 0.;
      if (rayMeetsBox(scene.boxes[primitive], o, d, 0., entry) && entry < bestEntry) {
        bestEntry = entry;
        rayTmax = std::min(rayTmax, float(entry) + 1.e-2f);
      }
    });
    BOOST_CHECK(visited.count(bruteNearest) == 1);
    BOOST_CHECK_LE(tmax, float(bestEntry) + 1.e-2f);
    ++checked;
  }
  BOOST_CHECK_GT(checked, 100);
}

BOOST_AUTO_TEST_CASE(ContainingVisitsExactlyTheHoldingBoxes)
{
  const Boxes scene = randomBoxes(2000, 5);
  // with one box per leaf the visited boxes are exactly the holding ones; larger leaves add their neighbours
  for (const size_t leafSize : {size_t(1), size_t(0)}) {
    const accel::Bvh2Backend backend(scene.boxes, scene.centers, {leafSize});
    std::mt19937 engine(6);
    std::uniform_real_distribution<double> unit(-1., 1.);
    for (int r = 0; r < 2000; ++r) {
      const double p[3] = {50. * unit(engine), 50. * unit(engine), 50. * unit(engine)};
      std::set<size_t> visited;
      BOOST_CHECK(!accel::visitContaining(backend, p, [&](size_t primitive) {
        visited.insert(primitive);
        return false;
      }));
      std::set<size_t> holding;
      const bvh2::Vec3f fp(p[0], p[1], p[2]);
      for (size_t i = 0; i < scene.boxes.size(); ++i) {
        if (bvh::v2::extra::contains(scene.boxes[i], fp)) {
          holding.insert(i);
        }
      }
      if (leafSize == 1) {
        BOOST_CHECK(visited == holding);
      } else {
        BOOST_CHECK(std::includes(visited.begin(), visited.end(), holding.begin(), holding.end()));
      }
      if (!holding.empty()) {
        int calls = 0;
        BOOST_CHECK(accel::visitContaining(backend, p, [&](size_t) { return ++calls == 1; }));
        BOOST_CHECK_EQUAL(calls, 1);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(PointSafetyFindsTheNearestBox)
{
  const Boxes scene = randomBoxes(1000, 7);
  const accel::Bvh2Backend backend(scene.boxes, scene.centers);
  std::mt19937 engine(8);
  std::uniform_real_distribution<double> unit(-1., 1.);
  for (int r = 0; r < 1000; ++r) {
    const double p[3] = {70. * unit(engine), 70. * unit(engine), 70. * unit(engine)};
    double bruteSq = std::numeric_limits<double>::infinity();
    for (const auto& box : scene.boxes) {
      bruteSq = std::min(bruteSq, boxDistanceSq(box, p));
    }
    NearestBox exact{scene, p, std::numeric_limits<double>::infinity()};
    accel::visitPointSafety(backend, exact.lowerBoundSq(backend.rootBox()), exact);
    BOOST_CHECK_EQUAL(exact.bestSq, bruteSq);
    NearestBox approximate{scene, p, 1.};
    accel::visitPointSafety(backend, approximate.lowerBoundSq(backend.rootBox()), approximate);
    BOOST_CHECK_LE(approximate.bestSq, bruteSq);
    if (bruteSq <= 1.) {
      BOOST_CHECK_EQUAL(approximate.bestSq, bruteSq);
    }
  }
}

BOOST_AUTO_TEST_CASE(EmptyBackendVisitsNothing)
{
  const accel::Bvh2Backend backend;
  BOOST_CHECK(backend.empty());
  const double p[3] = {0., 0., 0.}, d[3] = {1., 0., 0.};
  int calls = 0;
  float tmax = 1.f;
  accel::visitRay(backend, p, d, 0.f, tmax, [&](size_t, float&) { ++calls; });
  BOOST_CHECK(!accel::visitContaining(backend, p, [&](size_t) { return ++calls > 0; }));
  BOOST_CHECK_EQUAL(calls, 0);
}

BOOST_AUTO_TEST_CASE(TraversalsOfDifferentKindsNest)
{
  const Boxes scene = randomBoxes(300, 9);
  const accel::Bvh2Backend backend(scene.boxes, scene.centers);
  std::mt19937 engine(10);
  for (int r = 0; r < 100; ++r) {
    double o[3], d[3];
    randomRay(engine, o, d);
    std::set<size_t> plain;
    float tmax = std::numeric_limits<float>::max();
    accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float&) { plain.insert(primitive); });
    std::set<size_t> nested;
    tmax = std::numeric_limits<float>::max();
    accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float&) {
      nested.insert(primitive);
      accel::visitContaining(backend, o, [](size_t) { return false; });
      NearestBox inner{scene, o, std::numeric_limits<double>::infinity()};
      accel::visitPointSafety(backend, inner.lowerBoundSq(backend.rootBox()), inner);
    });
    BOOST_CHECK(plain == nested);
  }
}
