// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The solids are shared between threads in a multithreaded simulation; their queries must not interfere.

#define BOOST_TEST_MODULE Test solids under threads
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#include "../../geant4/test/Fixtures.h"

#include <atomic>
#include <random>
#include <thread>
#include <vector>

using namespace hepcad::test;

namespace
{
constexpr int kThreads = 8;
constexpr int kSteps = 200000;

/// Each thread walks its own path inside the solid in small steps, as a track does, and asks for the safety.
/// The answer may be below the true distance to the boundary, never above it. With \a in set to false the
/// kernel answers without any memory of earlier calls, which is the reference.
template <typename Solid>
long overestimatesUnderThreads(const Solid& solid, double innerRadius, double outerRadius, double halfLength)
{
  std::atomic<long> overestimates{0};
  auto walk = [&](unsigned seed) {
    std::mt19937 engine(seed);
    std::uniform_real_distribution<double> unit(-1., 1.);
    double point[3] = {0.5 * (innerRadius + outerRadius), 0., 0.};
    long bad = 0;
    for (int step = 0; step < kSteps; ++step) {
      double next[3] = {point[0] + 0.02 * unit(engine), point[1] + 0.02 * unit(engine), point[2] + 0.02 * unit(engine)};
      const double r = std::hypot(next[0], next[1]);
      if (r > innerRadius + 0.2 && r < outerRadius - 0.6 && std::abs(next[2]) < halfLength - 0.2) {
        point[0] = next[0];
        point[1] = next[1];
        point[2] = next[2];
      }
      const double safety = solid.Safety(point, true);
      const double reference = solid.Safety(point, false);
      bad += safety < 0. || safety > reference + 1.e-5;
    }
    overestimates += bad;
  };
  std::vector<std::thread> threads;
  for (int index = 0; index < kThreads; ++index) {
    threads.emplace_back(walk, 100 + index);
  }
  for (auto& thread : threads) {
    thread.join();
  }
  return overestimates;
}
} // namespace

BOOST_AUTO_TEST_CASE(MeshSafetyIsNeverAnOverestimate)
{
  const auto prism = makeMeshPrismTube("threadPrism", 64, 5., 10., 20.);
  BOOST_CHECK_EQUAL(overestimatesUnderThreads(*prism, 5., 10., 20.), 0);
}

BOOST_AUTO_TEST_CASE(SurfaceSafetyIsNeverAnOverestimate)
{
  const auto tube = makeSurfaceTube("threadTube", 5., 10., 20.);
  BOOST_CHECK_EQUAL(overestimatesUnderThreads(*tube, 5., 10., 20.), 0);
}

// A fresh mesh has no earlier call to remember, so its first inside safety is the kernel's own answer.
BOOST_AUTO_TEST_CASE(FirstMeshSafetyDoesNotReadAnUnsetCache)
{
  for (int repeat = 0; repeat < 200; ++repeat) {
    const auto box = makeMeshBox("freshBox", 10., 20., 30.);
    const double point[3] = {1., 2., 3.};
    BOOST_REQUIRE_CLOSE(box->Safety(point, true), 9., 1.e-4);
  }
}
