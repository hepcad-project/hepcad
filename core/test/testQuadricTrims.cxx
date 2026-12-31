// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Quadric faces trimmed by general B-spline wires in their own (u, v): rays against exact truth.

#define BOOST_TEST_MODULE Test quadric trims
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/BoundedSurface.h"
#include "hepcad/core/SurfaceData.h"
#include "hepcad/core/SurfaceKernels.h"

#include <array>
#include <functional>
#include <memory>
#include <random>
#include <string>

using namespace hepcad::surface;

namespace
{
/// A cubic Bezier in (u, v) whose u runs linearly from u0 to u1, so that v is an exact cubic in u.
struct CubicEdge {
  double u0, u1;
  std::array<double, 4> v;

  double at(double u) const
  {
    const double t = (u - u0) / (u1 - u0);
    const double s = 1. - t;
    return s * s * s * v[0] + 3. * s * s * t * v[1] + 3. * s * t * t * v[2] + t * t * t * v[3];
  }

  /// The curve as a clamped B-spline, from u0 to u1 or reversed.
  Curve2D curve(bool reversed = false) const
  {
    std::vector<Vec2> poles;
    for (int i = 0; i < 4; ++i) {
      poles.push_back({u0 + (u1 - u0) * i / 3., v[i]});
    }
    if (reversed) {
      std::reverse(poles.begin(), poles.end());
    }
    return Curve2D::makeBSpline(3, poles, {}, {0., 0., 0., 0., 1., 1., 1., 1.});
  }
};

/// The region between two cubics over [u0, u1], as the outer wire: bottom, right side, top reversed, left side.
struct Region {
  CubicEdge bottom, top;
  bool lineBottom = false; ///< the bottom as a line, as the converter writes the apex of a cone

  std::vector<Curve2D> wire() const
  {
    const double u0 = bottom.u0, u1 = bottom.u1;
    return {lineBottom ? Curve2D::makeLine({u0, bottom.at(u0)}, {u1, bottom.at(u1)}) : bottom.curve(),
            Curve2D::makeLine({u1, bottom.at(u1)}, {u1, top.at(u1)}), top.curve(true),
            Curve2D::makeLine({u0, top.at(u0)}, {u0, bottom.at(u0)})};
  }

  /// Signed parameter distance to the nearest edge, in u to the sides and in v to the curves, positive inside.
  double depth(double u, double v) const
  {
    const double side = std::min(u - bottom.u0, bottom.u1 - u);
    if (side <= 0.) {
      return side;
    }
    return std::min({side, v - bottom.at(u), top.at(u) - v});
  }
};

/// One trimmed quadric: the surface and its (u, v) -> point map.
struct Case {
  const char* name;
  std::shared_ptr<BoundedSurface> surface;
  std::function<Vec3(double, double)> at;
  Region region;
};

/// The hits within 1e-6 of distance 0.5 of a ray that meets the surface along its normal at (u, v).
std::vector<RayHit> hitsAt(const Case& c, double u, double v)
{
  const Vec3 target = c.at(u, v);
  const Vec3 normal = c.surface->normalAt(target);
  std::vector<RayHit> hits, near;
  c.surface->appendIntersections(target + normal * 0.5, normal * -1., 0., 1.e30, hits);
  for (const auto& hit : hits) {
    if (std::abs(hit.distance - 0.5) < 1.e-6) {
      near.push_back(hit);
    }
  }
  return near;
}

template <typename Surface, typename Init>
std::shared_ptr<BoundedSurface> built(Init&& init)
{
  auto surface = std::make_shared<Surface>();
  std::string error;
  BOOST_REQUIRE_MESSAGE(init(*surface, error), error);
  return surface;
}

/// The quadrics, each trimmed by a region whose u window crosses the angle seam at pi.
std::vector<Case> cases()
{
  std::vector<Case> out;
  const Vec3 centre{0.3, -0.2, 0.1}, axis{0., 0., 1.}, ref{1., 0., 0.};
  {
    // a cylinder cut by two wavy curves, phi from 2.6 to 3.9 across the seam
    Region r{{2.6, 3.9, {-1., -0.6, -1.3, -0.9}}, {2.6, 3.9, {1., 1.4, 0.5, 1.2}}};
    auto s = built<CylindricalBoundedSurface>([&](auto& x, std::string& e) {
      return x.initialize(centre, axis, ref, 2., -2., 2., 0., kTwoPi, false, r.wire(), {}, e);
    });
    auto* p = static_cast<CylindricalBoundedSurface*>(s.get());
    out.push_back({"cylinder", s, [p](double u, double v) { return p->pointAt(u, v); }, r});
  }
  {
    Region r{{2.5, 4.1, {0.5, 0.2, 0.9, 0.4}}, {2.5, 4.1, {2.5, 2.9, 2.1, 2.7}}};
    auto s = built<ConicalBoundedSurface>([&](auto& x, std::string& e) {
      return x.initialize(centre, axis, ref, 1., 3., 0., 3., 0., kTwoPi, false, r.wire(), {}, e);
    });
    auto* p = static_cast<ConicalBoundedSurface*>(s.get());
    out.push_back({"cone", s, [p](double u, double v) { return p->pointAt(u, v); }, r});
  }
  {
    // an apex cone (r = 0 at h = 0) whose trim starts at the apex: below it lies the mirror nappe, never a hit;
    // 45 degrees, so the probe ray along the normal runs parallel to the opposite generator
    Region r{{2.5, 4.1, {0., 0., 0., 0.}}, {2.5, 4.1, {1.5, 1.9, 1.2, 1.7}}, true};
    auto s = built<ConicalBoundedSurface>([&](auto& x, std::string& e) {
      return x.initialize(centre, axis, ref, 0., 3., 0., 3., 0., kTwoPi, false, r.wire(), {}, e);
    });
    auto* p = static_cast<ConicalBoundedSurface*>(s.get());
    out.push_back({"apex cone", s, [p](double u, double v) { return p->pointAt(u, v); }, r});
  }
  {
    // (phi, theta), away from the poles
    Region r{{2.7, 3.8, {0.6, 0.8, 0.5, 0.7}}, {2.7, 3.8, {2.2, 1.9, 2.5, 2.3}}};
    auto s = built<SphericalBoundedSurface>([&](auto& x, std::string& e) {
      return x.initialize(centre, axis, ref, 2., 0., kPi, 0., kTwoPi, false, r.wire(), {}, e);
    });
    auto* p = static_cast<SphericalBoundedSurface*>(s.get());
    out.push_back({"sphere", s, [p](double u, double v) { return p->pointAt(v, u); }, r});
  }
  {
    // (phiRing, phiTube), both windows across their seams
    Region r{{2.8, 3.7, {2.4, 2.1, 2.6, 2.3}}, {2.8, 3.7, {3.9, 4.3, 3.8, 4.1}}};
    auto s = built<TorusBoundedSurface>([&](auto& x, std::string& e) {
      return x.initialize(centre, axis, ref, 5., 1., 0., kTwoPi, 0., kTwoPi, false, r.wire(), {}, e);
    });
    auto* p = static_cast<TorusBoundedSurface*>(s.get());
    out.push_back({"torus", s, [p](double u, double v) { return p->pointAt(u, v); }, r});
  }
  return out;
}

/// The u and v ranges a test samples: the region's box widened by a margin.
void sampleBox(const Region& r, double& u0, double& u1, double& v0, double& v1)
{
  u0 = r.bottom.u0 - 0.2;
  u1 = r.bottom.u1 + 0.2;
  v0 = std::min({r.bottom.v[0], r.bottom.v[1], r.bottom.v[2], r.bottom.v[3]}) - 0.3;
  v1 = std::max({r.top.v[0], r.top.v[1], r.top.v[2], r.top.v[3]}) + 0.3;
}
} // namespace

BOOST_AUTO_TEST_CASE(RaysAgreeWithTheTrimInsideAndOutside)
{
  for (const auto& c : cases()) {
    BOOST_TEST_CONTEXT(c.name)
    {
      std::mt19937_64 random(7);
      double u0, u1, v0, v1;
      sampleBox(c.region, u0, u1, v0, v1);
      std::uniform_real_distribution<double> du(u0, u1), dv(v0, v1);
      int inside = 0, outside = 0;
      for (int i = 0; i < 4000; ++i) {
        const double u = du(random), v = dv(random);
        const double depth = c.region.depth(u, v);
        if (std::abs(depth) < 1.e-3) {
          continue; // the band, tested below
        }
        const auto hits = hitsAt(c, u, v);
        const bool expected = depth > 0.;
        BOOST_TEST_CONTEXT("u=" << u << " v=" << v)
        {
          BOOST_CHECK_EQUAL(hits.size(), expected ? 1u : 0u);
          BOOST_CHECK_EQUAL(c.surface->containsPointOnSurface(c.at(u, v)), expected);
        }
        (expected ? inside : outside) += 1;
      }
      BOOST_CHECK_GT(inside, 500);
      BOOST_CHECK_GT(outside, 500);
    }
  }
}

BOOST_AUTO_TEST_CASE(RaysGrazingTheTrimEdge)
{
  // a few B-spline bands (1e-5 in parameter units) off the edge a ray's side is exact; on the wrong side within the
  // band a hit is flagged
  for (const auto& c : cases()) {
    BOOST_TEST_CONTEXT(c.name)
    {
      for (int i = 1; i < 40; ++i) {
        const double u = c.region.bottom.u0 + (c.region.bottom.u1 - c.region.bottom.u0) * i / 40.;
        for (const CubicEdge* edge : {&c.region.top, &c.region.bottom}) {
          const double out = edge == &c.region.top ? 1. : -1.;
          const double v = edge->at(u);
          BOOST_TEST_CONTEXT("u=" << u << (out > 0 ? " top" : " bottom"))
          {
            for (double offset : {1.e-4, 3.e-5}) {
              BOOST_CHECK_EQUAL(hitsAt(c, u, v + offset * out).size(), 0u);
              const auto in = hitsAt(c, u, v - offset * out);
              BOOST_REQUIRE_EQUAL(in.size(), 1u);
              BOOST_CHECK(!in.front().onTrimBoundary);
            }
            for (double offset : {0., 2.e-6}) {
              for (const auto& hit : hitsAt(c, u, v + offset * out)) {
                BOOST_CHECK(hit.onTrimBoundary);
              }
            }
          }
        }
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(RaysAcrossTheAngleSeam)
{
  // the same trim point reached as u and as u - 2 pi; the u window holds pi
  for (const auto& c : cases()) {
    BOOST_TEST_CONTEXT(c.name)
    {
      BOOST_REQUIRE(c.region.bottom.u0 < kPi && c.region.bottom.u1 > kPi);
      for (double u : {kPi - 0.05, kPi - 1.e-9, kPi, kPi + 1.e-9, kPi + 0.05}) {
        const double v = 0.5 * (c.region.bottom.at(u) + c.region.top.at(u));
        BOOST_TEST_CONTEXT("u=" << u)
        {
          BOOST_CHECK_EQUAL(hitsAt(c, u, v).size(), 1u);
          BOOST_CHECK_EQUAL(hitsAt(c, u - kTwoPi, v).size(), 1u);
          BOOST_CHECK(c.surface->containsPointOnSurface(c.at(u - kTwoPi, v)));
          // just outside the curved edges at the seam
          BOOST_CHECK_EQUAL(hitsAt(c, u - kTwoPi, c.region.top.at(u) + 1.e-3).size(), 0u);
          BOOST_CHECK_EQUAL(hitsAt(c, u, c.region.bottom.at(u) - 1.e-3).size(), 0u);
        }
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(AFullTurnTrimClosesAtTheSeam)
{
  // a cylinder band over a whole turn, cut by a sinusoid h = 1 + 0.5 cos(phi) sampled as a B-spline
  const double phi0 = -kPi + 0.4;
  std::vector<Vec2> poles;
  const int n = 64;
  for (int i = 0; i <= n; ++i) {
    const double phi = phi0 + kTwoPi * i / n;
    poles.push_back({phi, 1. + 0.5 * std::cos(phi)});
  }
  std::vector<double> knots{0., 0.};
  for (int i = 1; i < n; ++i) {
    knots.push_back(static_cast<double>(i) / n);
  }
  knots.insert(knots.end(), {1., 1.});
  std::reverse(poles.begin(), poles.end());
  const Curve2D top = Curve2D::makeBSpline(1, poles, {}, knots);
  const std::vector<Curve2D> wire{Curve2D::makeLine({phi0, -1.}, {phi0 + kTwoPi, -1.}),
                                  Curve2D::makeLine({phi0 + kTwoPi, -1.}, top.startPoint()), top,
                                  Curve2D::makeLine(top.endPoint(), {phi0, -1.})};
  CylindricalBoundedSurface cylinder;
  std::string error;
  BOOST_REQUIRE_MESSAGE(cylinder.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., -2., 2., 0., kTwoPi, false,
                                            wire, {}, error),
                        error);
  for (double phi : {phi0 - 1.e-3, phi0 + 1.e-3, phi0 + kTwoPi - 1.e-3, 0., kPi, -kPi + 1.e-3}) {
    // the linear B-spline's chord error is below 1e-3 at 64 poles, so 0.05 decides
    const double h = 1. + 0.5 * std::cos(phi);
    BOOST_TEST_CONTEXT("phi=" << phi)
    {
      BOOST_CHECK(cylinder.containsPointOnSurface(cylinder.pointAt(phi, h - 0.05)));
      BOOST_CHECK(!cylinder.containsPointOnSurface(cylinder.pointAt(phi, h + 0.05)));
      BOOST_CHECK(!cylinder.containsPointOnSurface(cylinder.pointAt(phi, -1.05)));
    }
  }
}

BOOST_AUTO_TEST_CASE(AFullTurnSplineRimKeepsItsBandInTheModelTolerance)
{
  // the cylinder band of AFullTurnTrimClosesAtTheSeam, its rim a cubic B-spline, with a band of 1e-6 cm
  constexpr double kBand = 1.e-6;
  const double phi0 = -kPi + 0.4;
  std::vector<Vec2> poles;
  const int n = 64;
  for (int i = 0; i <= n; ++i) {
    const double phi = phi0 + kTwoPi * i / n;
    poles.push_back({phi, 1. + 0.5 * std::cos(phi)});
  }
  std::vector<double> knots{0., 0., 0., 0.};
  for (int i = 1; i < n - 2; ++i) {
    knots.push_back(static_cast<double>(i) / (n - 2));
  }
  knots.insert(knots.end(), {1., 1., 1., 1.});
  std::reverse(poles.begin(), poles.end());
  const Curve2D top = Curve2D::makeBSpline(3, poles, {}, knots);
  const std::vector<Curve2D> wire{Curve2D::makeLine({phi0, -1.}, {phi0 + kTwoPi, -1.}),
                                  Curve2D::makeLine({phi0 + kTwoPi, -1.}, top.startPoint()), top,
                                  Curve2D::makeLine(top.endPoint(), {phi0, -1.})};
  auto cylinder = std::make_shared<CylindricalBoundedSurface>();
  std::string error;
  BOOST_REQUIRE_MESSAGE(cylinder->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., -2., 2., 0., kTwoPi, false,
                                             wire, {}, error),
                        error);
  BOOST_CHECK_CLOSE(cylinder->trimRepresentationLength(), 2. * kBSplineFlatness, 1.e-6);
  const auto data = buildSurfaceData({cylinder}, kBand);
  BOOST_CHECK_LE(cylinder->trimRepresentationLength(), 0.5 * kBand * (1. + 1.e-12));
  for (int k = 1; k < 40; ++k) {
    const double t = k / 40.;
    Vec2 rim, unused;
    top.bsplineEval(top.bsplineT0() + t * (top.bsplineT1() - top.bsplineT0()), rim, unused);
    BOOST_TEST_CONTEXT("t=" << t)
    {
      // five bands past the rim, which the old flatness of 1e-5 still called boundary
      BOOST_CHECK(cylinder->containsPointOnSurface(cylinder->pointAt(rim.uCoord, rim.vCoord - 0.2 * kBand)));
      BOOST_CHECK(!cylinder->containsPointOnSurface(cylinder->pointAt(rim.uCoord, rim.vCoord + 5. * kBand)));
      // a ray onto the wall just below the rim finds it through the cover boxes
      const Vec3 at = cylinder->pointAt(rim.uCoord, rim.vCoord - 2. * kBand);
      const double p[3] = {2. * at.xCoord, 2. * at.yCoord, at.zCoord};
      const double d[3] = {-at.xCoord / 2., -at.yCoord / 2., 0.};
      const double toIn = distanceToIn(*data, p, d, kBig);
      BOOST_CHECK_LT(toIn, kBig);
      BOOST_CHECK_EQUAL(toIn, distanceToInLoop(*data, p, d, kBig));
    }
  }
}
