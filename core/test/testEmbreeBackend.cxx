// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The Embree backend's traversals against brute force and against bvh v2, over random boxes.

#define BOOST_TEST_MODULE Test Embree backend
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/Acceleration.h"
#include "hepcad/core/EmbreeBackend.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <set>
#include <thread>
#include <vector>

using namespace hepcad;

namespace
{
std::vector<bvh2::BBox> randomBoxes(int count, unsigned seed)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<float> position(-50.f, 50.f);
  std::uniform_real_distribution<float> size(0.1f, 3.f);
  std::vector<bvh2::BBox> boxes;
  for (int i = 0; i < count; ++i) {
    bvh2::BBox box;
    for (int k = 0; k < 3; ++k) {
      const float centre = position(engine);
      const float half = size(engine);
      box.min[k] = centre - half;
      box.max[k] = centre + half;
    }
    boxes.push_back(box);
  }
  return boxes;
}

std::vector<bvh2::Vec3f> centersOf(const std::vector<bvh2::BBox>& boxes)
{
  std::vector<bvh2::Vec3f> centers;
  for (const auto& box : boxes) {
    centers.push_back(box.get_center());
  }
  return centers;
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

double boxDistanceSq(const bvh2::BBox& box, const double* p)
{
  double sum = 0.;
  for (int k = 0; k < 3; ++k) {
    const double gap = std::max({double(box.min[k]) - p[k], 0., p[k] - double(box.max[k])});
    sum += gap * gap;
  }
  return sum;
}

/// Nearest box by box distance, for a bvh v2 safety descent around an Embree query.
struct NearestBox {
  const std::vector<bvh2::BBox>& boxes;
  const double* p;
  double bestSq = std::numeric_limits<double>::infinity();
  double lowerBoundSq(const bvh2::BBox& box) const { return boxDistanceSq(box, p); }
  bool prunedAtPop(double lowerBound) const { return lowerBound >= bestSq; }
  bool prunedAtPush(double lowerBound) const { return lowerBound >= bestSq; }
  bool folds(double) { return false; }
  void leaf(size_t primitive) { bestSq = std::min(bestSq, boxDistanceSq(boxes[primitive], p)); }
};
} // namespace

BOOST_AUTO_TEST_CASE(RayOffersEveryBoxItMeets)
{
  const auto boxes = randomBoxes(500, 1);
  const accel::EmbreeBackend backend(boxes);
  BOOST_REQUIRE(!backend.empty());
  std::mt19937 engine(2);
  for (int r = 0; r < 500; ++r) {
    double o[3], d[3];
    randomRay(engine, o, d);
    std::set<size_t> offered;
    float tmax = std::numeric_limits<float>::max();
    accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float&) { offered.insert(primitive); });
    for (size_t i = 0; i < boxes.size(); ++i) {
      double entry = 0.;
      if (rayMeetsBox(boxes[i], o, d, -1.e-3, entry)) {
        BOOST_CHECK(offered.count(i) == 1);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(FarRaysOfferTheBoxesTheyGraze)
{
  // rays from 10^4 away aimed just inside a box corner, where float slab tests round by more than the box pad
  const auto boxes = randomBoxes(300, 21);
  const accel::EmbreeBackend backend(boxes);
  const accel::Bvh2Backend bvh2(boxes, centersOf(boxes));
  std::mt19937 engine(22);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long missed = 0;
  long missedByBvh2 = 0;
  for (size_t i = 0; i < boxes.size(); ++i) {
    for (int r = 0; r < 20; ++r) {
      double target[3], o[3], d[3];
      double norm = 0.;
      for (int k = 0; k < 3; ++k) {
        target[k] = (r & (1 << k) ? boxes[i].max[k] - 5.e-4 : boxes[i].min[k] + 5.e-4);
        d[k] = unit(engine);
        norm += d[k] * d[k];
      }
      for (int k = 0; k < 3; ++k) {
        d[k] /= std::sqrt(norm);
        o[k] = target[k] - 1.e4 * d[k];
      }
      bool offered = false;
      float tmax = std::numeric_limits<float>::max();
      accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float&) { offered |= primitive == i; });
      missed += !offered;
      offered = false;
      tmax = std::numeric_limits<float>::max();
      accel::visitRay(bvh2, o, d, 0.f, tmax, [&](size_t primitive, float&) { offered |= primitive == i; });
      missedByBvh2 += !offered;
    }
  }
  BOOST_CHECK_EQUAL(missedByBvh2, 0);
  BOOST_CHECK_EQUAL(missed, 0);
}

BOOST_AUTO_TEST_CASE(LoweringTfarKeepsTheNearestBox)
{
  const auto boxes = randomBoxes(500, 3);
  const accel::EmbreeBackend backend(boxes);
  std::mt19937 engine(4);
  int checked = 0;
  for (int r = 0; r < 500; ++r) {
    double o[3], d[3];
    randomRay(engine, o, d);
    double bruteEntry = 1.e30;
    size_t bruteNearest = boxes.size();
    for (size_t i = 0; i < boxes.size(); ++i) {
      double entry = 0.;
      if (rayMeetsBox(boxes[i], o, d, -1.e-3, entry) && entry < bruteEntry) {
        bruteEntry = entry;
        bruteNearest = i;
      }
    }
    if (bruteNearest == boxes.size()) {
      continue;
    }
    std::set<size_t> offered;
    double bestEntry = 1.e30;
    float tmax = std::numeric_limits<float>::max();
    accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float& rayTmax) {
      offered.insert(primitive);
      double entry = 0.;
      if (rayMeetsBox(boxes[primitive], o, d, 0., entry) && entry < bestEntry) {
        bestEntry = entry;
        rayTmax = std::min(rayTmax, float(entry) + 1.e-2f);
      }
    });
    BOOST_CHECK(offered.count(bruteNearest) == 1);
    BOOST_CHECK_LE(tmax, float(bestEntry) + 1.e-2f);
    ++checked;
  }
  BOOST_CHECK_GT(checked, 100);
}

BOOST_AUTO_TEST_CASE(ContainingOffersExactlyTheHoldingBoxes)
{
  const auto boxes = randomBoxes(2000, 5);
  const accel::EmbreeBackend backend(boxes);
  std::mt19937 engine(6);
  std::uniform_real_distribution<double> unit(-1., 1.);
  for (int r = 0; r < 2000; ++r) {
    const double p[3] = {50. * unit(engine), 50. * unit(engine), 50. * unit(engine)};
    std::set<size_t> offered;
    BOOST_CHECK(!accel::visitContaining(backend, p, [&](size_t primitive) {
      offered.insert(primitive);
      return false;
    }));
    std::set<size_t> holding;
    const bvh2::Vec3f fp(p[0], p[1], p[2]);
    for (size_t i = 0; i < boxes.size(); ++i) {
      if (bvh::v2::extra::contains(boxes[i], fp)) {
        holding.insert(i);
      }
    }
    BOOST_CHECK(offered == holding);
  }
}

BOOST_AUTO_TEST_CASE(ContainingStopsWhenTheVisitorSaysSo)
{
  // many nested boxes around the origin, so that every query has several to offer
  std::vector<bvh2::BBox> boxes;
  for (int i = 1; i <= 50; ++i) {
    bvh2::BBox box;
    for (int k = 0; k < 3; ++k) {
      box.min[k] = -float(i);
      box.max[k] = float(i);
    }
    boxes.push_back(box);
  }
  const accel::EmbreeBackend backend(boxes);
  const double origin[3] = {0., 0., 0.};
  int calls = 0;
  accel::detail::gPointCallsAfterStop = 0;
  BOOST_CHECK(accel::visitContaining(backend, origin, [&](size_t) { return ++calls == 1; }));
  BOOST_CHECK_EQUAL(calls, 1);
  // the probe: how many primitives Embree still offered after the stop (0 if shrinking the radius ends the query)
  BOOST_TEST_MESSAGE("point-query calls after the stop: " << accel::detail::gPointCallsAfterStop);
}

BOOST_AUTO_TEST_CASE(EmptyBackendOffersNothing)
{
  const accel::EmbreeBackend backend(std::vector<bvh2::BBox>{});
  BOOST_CHECK(backend.empty());
  const double p[3] = {0., 0., 0.}, d[3] = {1., 0., 0.};
  int calls = 0;
  float tmax = 1.f;
  accel::visitRay(backend, p, d, 0.f, tmax, [&](size_t, float&) { ++calls; });
  BOOST_CHECK(!accel::visitContaining(backend, p, [&](size_t) { return ++calls > 0; }));
  BOOST_CHECK_EQUAL(calls, 0);
}

BOOST_AUTO_TEST_CASE(EmbreeAndBvh2TraversalsNest)
{
  const auto boxes = randomBoxes(300, 9);
  const accel::EmbreeBackend embree(boxes);
  const accel::Bvh2Backend bvh2(boxes, centersOf(boxes));
  std::mt19937 engine(10);
  for (int r = 0; r < 100; ++r) {
    double o[3], d[3];
    randomRay(engine, o, d);
    std::set<size_t> plain;
    float tmax = std::numeric_limits<float>::max();
    accel::visitRay(embree, o, d, 0.f, tmax, [&](size_t primitive, float&) { plain.insert(primitive); });
    std::set<size_t> nested;
    tmax = std::numeric_limits<float>::max();
    accel::visitRay(embree, o, d, 0.f, tmax, [&](size_t primitive, float&) {
      nested.insert(primitive);
      NearestBox inner{boxes, o};
      accel::visitPointSafety(bvh2, inner.lowerBoundSq(bvh2.rootBox()), inner);
      accel::visitContaining(embree, o, [](size_t) { return false; });
    });
    BOOST_CHECK(plain == nested);
    // and an Embree ray query inside a bvh v2 ray query
    std::set<size_t> inside;
    tmax = std::numeric_limits<float>::max();
    accel::visitRay(bvh2, o, d, 0.f, tmax, [&](size_t, float&) {
      float innerTmax = std::numeric_limits<float>::max();
      accel::visitRay(embree, o, d, 0.f, innerTmax, [&](size_t primitive, float&) { inside.insert(primitive); });
    });
    if (!inside.empty()) {
      BOOST_CHECK(inside == plain);
    }
  }
}

BOOST_AUTO_TEST_CASE(ThreadsShareOneScene)
{
  const auto boxes = randomBoxes(1000, 11);
  const accel::EmbreeBackend backend(boxes);
  std::vector<std::vector<size_t>> perThread(8);
  auto work = [&](int thread) {
    std::mt19937 engine(12);
    for (int r = 0; r < 300; ++r) {
      double o[3], d[3];
      randomRay(engine, o, d);
      std::set<size_t> offered;
      float tmax = std::numeric_limits<float>::max();
      accel::visitRay(backend, o, d, 0.f, tmax, [&](size_t primitive, float&) { offered.insert(primitive); });
      perThread[thread].push_back(offered.size());
    }
  };
  std::vector<std::thread> threads;
  for (int t = 0; t < 8; ++t) {
    threads.emplace_back(work, t);
  }
  for (auto& t : threads) {
    t.join();
  }
  for (int t = 1; t < 8; ++t) {
    BOOST_CHECK(perThread[t] == perThread[0]);
  }
}
