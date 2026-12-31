// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The far-ray check shared by the core and hybrid tests: a distance from 10 m to 10 km against the same line started
// just outside the part, on a torus, a thin torus, a sphere, a cylinder, a cone and a thin plate.
#ifndef HEPCAD_CORE_TEST_FARRAYS_H
#define HEPCAD_CORE_TEST_FARRAYS_H

#include "hepcad/core/AccelChoice.h"
#include "hepcad/core/SurfaceData.h"

#include "SurfaceFixtures.h"

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace hepcad::test::far
{
namespace hs = hepcad::surface;
using V = hs::Vec3;


/// A part as the test sees it: a distanceToIn, its box and points on its surface to aim at.
struct Part {
  std::string name;
  std::function<double(const double*, const double*)> distanceToIn;
  V centre;
  V half;
  std::vector<std::array<V, 3>> targets; ///< triangles on or near the surface; rays aim at random points in them

  /// Aim at the triangles of a display mesh that are not degenerate.
  void aimAt(const std::vector<V>& vertices, const std::vector<std::array<int, 3>>& triangles)
  {
    for (const auto& tri : triangles) {
      const V& a = vertices[tri[0]];
      const V& b = vertices[tri[1]];
      const V& c = vertices[tri[2]];
      if (hs::norm(hs::cross(b - a, c - a)) > 1.e-6 * hs::normSq(b - a)) {
        targets.push_back({a, b, c});
      }
    }
  }
};

/// How many far rays disagree with the reference, and how many were too ill-conditioned to judge.
struct FarCount {
  long wrong = 0;
  long skipped = 0;
  long tried = 0;
};

/// The parameter at which the line o + t d enters the box, or a negative value when it misses.
inline double boxEntry(const Part& part, const V& o, const V& d)
{
  double enter = -1.e300;
  double leave = 1.e300;
  for (int k = 0; k < 3; ++k) {
    const double lower = hs::component(part.centre, k) - hs::component(part.half, k);
    const double upper = hs::component(part.centre, k) + hs::component(part.half, k);
    const double ta = (lower - hs::component(o, k)) / hs::component(d, k);
    const double tb = (upper - hs::component(o, k)) / hs::component(d, k);
    enter = std::max(enter, std::min(ta, tb));
    leave = std::min(leave, std::max(ta, tb));
  }
  return enter <= leave ? enter : -1.;
}

/// The answer from \a back before the box entry, as a distance from \a o; kBig when there is no hit.
inline double fromNear(const Part& part, const V& o, const V& d, double entry, double back)
{
  const double start = entry - back;
  const V near = o + d * start;
  const double p[3] = {near.xCoord, near.yCoord, near.zCoord};
  const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
  const double answer = part.distanceToIn(p, dir);
  return answer >= hs::kBig ? hs::kBig : start + answer;
}

/// Far rays at \a far aimed at random target points; each against the same line started a quarter of the box
/// diagonal before the box. A ray whose two near starts (a quarter and three quarters back) disagree is skipped.
inline FarCount farRays(const Part& part, double far, int count, unsigned seed)
{
  const double diagonal = hs::norm(part.half);
  const double tolerance = 1.e-8 + 1.e-14 * far;
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> unit(0., 1.);
  std::uniform_real_distribution<double> symmetric(-1., 1.);
  std::uniform_int_distribution<size_t> pick(0, part.targets.size() - 1);
  FarCount result;
  for (int i = 0; i < count; ++i) {
    const auto& t = part.targets[pick(engine)];
    // inside the triangle, away from its edges, which a mesh shares with its neighbours
    double u = 0.;
    double v = 0.;
    do {
      u = unit(engine);
      v = unit(engine);
    } while (std::min({u, v, 1. - u - v}) < 0.02);
    const V target = t[0] * (1. - u - v) + t[1] * u + t[2] * v;
    V d;
    do {
      d = {symmetric(engine), symmetric(engine), symmetric(engine)};
    } while (hs::norm(d) < 1.e-3 || hs::norm(d) > 1.);
    d = hs::normalized(d);
    const V o = target - d * far;
    const double entry = boxEntry(part, o, d);
    if (entry < 0.) {
      continue;
    }
    ++result.tried;
    const double reference = fromNear(part, o, d, entry, 0.25 * diagonal);
    const double check = fromNear(part, o, d, entry, 0.75 * diagonal);
    if ((reference >= hs::kBig) != (check >= hs::kBig) ||
        (reference < hs::kBig && std::abs(reference - check) > 0.125 * tolerance)) {
      ++result.skipped;
      continue;
    }
    const double p[3] = {o.xCoord, o.yCoord, o.zCoord};
    const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
    const double answer = part.distanceToIn(p, dir);
    if ((answer >= hs::kBig) != (reference >= hs::kBig) ||
        (answer < hs::kBig && std::abs(answer - reference) > tolerance)) {
      ++result.wrong;
    }
  }
  return result;
}

template <typename Surface, typename... Args>
std::shared_ptr<hs::BoundedSurface> surface(Args&&... args)
{
  auto s = std::make_shared<Surface>();
  std::string error;
  if (!s->initialize(std::forward<Args>(args)..., error)) {
    throw std::runtime_error(error);
  }
  return s;
}

/// The test shapes, around \a c: two tori, a sphere, a cylinder, a cone and a 0.008 cm plate.
inline std::vector<std::pair<std::string, hs::SurfaceList>> shapes(const V& c)
{
  const V z{0., 0., 1.};
  const V x{1., 0., 0.};
  return {
    {"torus", {surface<hs::TorusBoundedSurface>(c, z, x, 5., 1., 0., hs::kTwoPi, 0., hs::kTwoPi, false)}},
    {"thin torus", {surface<hs::TorusBoundedSurface>(c, z, x, 10., 0.2, 0., hs::kPi, 0., hs::kTwoPi, false)}},
    {"sphere", {surface<hs::SphericalBoundedSurface>(c, z, x, 2., 0., hs::kPi, 0., hs::kTwoPi, false)}},
    {"cylinder", {surface<hs::CylindricalBoundedSurface>(c, z, x, 1.5, -3., 3., 0., hs::kTwoPi, false)}},
    {"cone", {surface<hs::ConicalBoundedSurface>(c, z, x, 1., 2., -2., 2., 0., hs::kTwoPi, false)}},
    {"plate", hs::test::makeCoreBox(3., 4., 0.004, -1, c)}};
}

inline const std::vector<V>& centres()
{
  static const std::vector<V> list = {{0., 0., 0.}, {3000., -2000., 1000.}};
  return list;
}

inline const std::vector<double>& distances()
{
  static const std::vector<double> list = {1.e3, 3.e3, 1.e4, 1.e5, 1.e6};
  return list;
}

/// Every part at every distance and centre; the message names each case that has wrong answers.
inline void checkFarRays(const std::function<Part(const std::string&, const hs::SurfaceList&)>& make, int count)
{
  for (const V& c : centres()) {
    for (const auto& [name, surfaces] : shapes(c)) {
      const Part part = make(name, surfaces);
      for (const double far : distances()) {
        const FarCount n = farRays(part, far, count, 17);
        std::ostringstream what;
        what << part.name << " at x " << c.xCoord << " from " << far << " cm: " << n.wrong << " wrong, " << n.skipped
             << " skipped of " << n.tried;
        BOOST_TEST_MESSAGE(what.str());
        BOOST_CHECK_MESSAGE(n.wrong == 0, what.str());
        BOOST_CHECK_MESSAGE(n.skipped * 100 <= n.tried, what.str());
      }
    }
  }
}

inline std::vector<Accel> backends()
{
  std::vector<Accel> list = {Accel::Bvh2};
  if (embreeAvailable()) {
    list.push_back(Accel::Embree);
  }
  return list;
}
} // namespace hepcad::test::far

#endif
