// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The bounded surfaces build, answer rays and check closure without ROOT.

#define BOOST_TEST_MODULE Test core surfaces
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "SurfaceFixtures.h"

#include <functional>
#include <random>

using namespace hepcad::surface;

BOOST_AUTO_TEST_CASE(CylinderWallAnswersARay)
{
  CylindricalBoundedSurface wall;
  std::string error;
  BOOST_REQUIRE(wall.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., -1., 1., 0., kTwoPi, false, error));
  std::vector<RayHit> hits;
  wall.appendIntersections({0., 0., 0.}, {1., 0., 0.}, 0., 1.e30, hits);
  BOOST_REQUIRE_EQUAL(hits.size(), 1u);
  BOOST_CHECK_CLOSE(hits.front().distance, 2., 1.e-12);
}

BOOST_AUTO_TEST_CASE(SharedSurfacesCloseIntoABox)
{
  BOOST_CHECK(validateClosure(test::makeCoreBox(1., 2., 3.)).closed);
  BOOST_CHECK_GT(validateClosure(test::makeCoreBox(1., 2., 3., 0)).boundaryRims, 0);
}

namespace
{
/// The hits near t = 1 of a ray that meets \a surface along its normal at \a target, from one unit outside.
std::vector<RayHit> hitsAlongNormal(const BoundedSurface& surface, const Vec3& target)
{
  const Vec3 normal = surface.normalAt(target);
  std::vector<RayHit> hits, near;
  surface.appendIntersections(target + normal, normal * -1., 0., 1.e30, hits);
  for (const auto& hit : hits) {
    if (std::abs(hit.distance - 1.) < 1.e-2) {
      near.push_back(hit);
    }
  }
  return near;
}

/// Within a boundary tolerance of 5e-4, a crossing 3e-4 past a window edge marks the ray without being a crossing,
/// one 3e-4 before it is a crossing in the band, and one far from the edges is a plain crossing.
void checkWindowBand(BoundedSurface& surface, const Vec3& pastEdge, const Vec3& beforeEdge, const Vec3& inside)
{
  BOOST_CHECK(hitsAlongNormal(surface, pastEdge).empty());
  surface.setBoundaryTolerance(5.e-4);
  const auto past = hitsAlongNormal(surface, pastEdge);
  BOOST_REQUIRE_EQUAL(past.size(), 1u);
  BOOST_CHECK(past.front().onTrimBoundary && past.front().outsideTrim);
  const auto before = hitsAlongNormal(surface, beforeEdge);
  BOOST_REQUIRE_EQUAL(before.size(), 1u);
  BOOST_CHECK(before.front().onTrimBoundary && !before.front().outsideTrim);
  const auto clear = hitsAlongNormal(surface, inside);
  BOOST_REQUIRE_EQUAL(clear.size(), 1u);
  BOOST_CHECK(!clear.front().onTrimBoundary && !clear.front().outsideTrim);
}
} // namespace

BOOST_AUTO_TEST_CASE(WindowEdgesHaveABoundaryBand)
{
  std::string error;
  CylindricalBoundedSurface cylinder;
  BOOST_REQUIRE(cylinder.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., -1., 1., 0., kTwoPi, false, error));
  checkWindowBand(cylinder, cylinder.pointAt(0.3, 1. + 3.e-4), cylinder.pointAt(0.3, 1. - 3.e-4), cylinder.pointAt(0.3, 0.));
  ConicalBoundedSurface cone;
  BOOST_REQUIRE(cone.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., 3., -1., 1., 0., kTwoPi, false, error));
  checkWindowBand(cone, cone.pointAt(0.3, 1. + 3.e-4), cone.pointAt(0.3, 1. - 3.e-4), cone.pointAt(0.3, 0.));
  SphericalBoundedSurface sphere;
  BOOST_REQUIRE(sphere.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., 0.5, 1., 0., kTwoPi, false, error));
  checkWindowBand(sphere, sphere.pointAt(1. + 1.5e-4, 0.3), sphere.pointAt(1. - 1.5e-4, 0.3), sphere.pointAt(0.75, 0.3));
  TorusBoundedSurface torus;
  BOOST_REQUIRE(torus.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 5., 1., 0., kTwoPi, 0., 1., false, error));
  checkWindowBand(torus, torus.pointAt(0.3, 1. + 3.e-4), torus.pointAt(0.3, 1. - 3.e-4), torus.pointAt(0.3, 0.5));
}

namespace
{
/// A surface type for the acceptance check: how to build it, a point at parameters (u, v), and the parameter box.
struct AcceptanceCase {
  const char* name;
  std::function<std::shared_ptr<BoundedSurface>()> build;
  std::function<Vec3(const BoundedSurface&, double, double)> at;
  double u0, u1, v0, v1, uScale, vScale; ///< parameter ranges and cm per parameter unit
};

/// The hits of one ray, out of line, so that every surface runs the same compiled code.
[[gnu::noinline]] std::vector<RayHit> hitsOf(const BoundedSurface& surface, const Vec3& origin, const Vec3& direction)
{
  std::vector<RayHit> hits;
  surface.appendIntersections(origin, direction, 0., 1.e30, hits);
  return hits;
}

/// One built surface or fail the test.
template <typename Surface, typename Init>
std::shared_ptr<BoundedSurface> built(Init&& init)
{
  auto surface = std::make_shared<Surface>();
  std::string error;
  if (!init(*surface, error)) {
    BOOST_FAIL(error);
  }
  return surface;
}
} // namespace

BOOST_AUTO_TEST_CASE(BoundaryBandLeavesAcceptanceUnchanged)
{
  const std::vector<Curve2D> cylinderTrim = {Curve2D::makeLine({-0.5, -1.}, {1.5, -1.}), Curve2D::makeLine({1.5, -1.}, {1.5, 1.}),
                                             Curve2D::makeLine({1.5, 1.}, {-0.5, 1.}), Curve2D::makeLine({-0.5, 1.}, {-0.5, -1.})};
  const std::vector<Curve2D> sphereTrim = {Curve2D::makeLine({0., 0.4}, {1.5, 0.4}), Curve2D::makeLine({1.5, 0.4}, {1.5, 1.4}),
                                           Curve2D::makeLine({1.5, 1.4}, {0., 1.4}), Curve2D::makeLine({0., 1.4}, {0., 0.4})};
  const auto polar = [](const BoundedSurface&, double radius, double angle) { return Vec3{radius * std::cos(angle), radius * std::sin(angle), 0.}; };
  const std::vector<AcceptanceCase> cases = {
    {"planar with a hole",
     [] { return built<PlanarBoundedSurface>([](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {{0., 0.}, {4., 0.}, {4., 4.}, {0., 4.}},
                                {{{1., 1.}, {1., 3.}, {3., 3.}, {3., 1.}}}, e); }); },
     [](const BoundedSurface&, double u, double v) { return Vec3{u, v, 0.}; }, 0., 4., 1., 3., 1., 1.},
    {"curved planar with a hole",
     [] { return built<CurvedPlanarBoundedSurface>([](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.},
                                {Curve2D::makeArc({0., 0.}, 3., 0., kPi),
                                 Curve2D::makeBSpline(2, {{-3., 0.}, {0., -1.}, {3., 0.}}, {}, {0., 0., 0., 1., 1., 1.})},
                                {{Curve2D::makeCircle({0., 1.}, 0.5, true)}}, e); }); },
     polar, 0., 3., -0.5, kPi + 0.5, 1., 3.},
    {"cylinder window across the seam",
     [] { return built<CylindricalBoundedSurface>([](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., -1., 1., 2.5, 1.5, false, e); }); },
     [](const BoundedSurface& s, double a, double h) { return static_cast<const CylindricalBoundedSurface&>(s).pointAt(a, h); },
     2.5, 4., -1., 1., 2., 1.},
    {"cylinder wire trim with a hole",
     [&] { return built<CylindricalBoundedSurface>([&](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., -1., 1., -0.5, 2., false, cylinderTrim,
                                {{Curve2D::makeCircle({0.5, 0.}, 0.3, true)}}, e); }); },
     [](const BoundedSurface& s, double a, double h) { return static_cast<const CylindricalBoundedSurface&>(s).pointAt(a, h); },
     -0.5, 1.5, -1., 1., 2., 1.},
    {"cone window",
     [] { return built<ConicalBoundedSurface>([](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 1., 3., -1., 1., 5.5, 2., false, e); }); },
     [](const BoundedSurface& s, double a, double h) { return static_cast<const ConicalBoundedSurface&>(s).pointAt(a, h); },
     5.5, 7.5, -1., 1., 2., 1.},
    {"sphere window",
     [] { return built<SphericalBoundedSurface>([](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., 0.5, 1.2, -1., 2.5, false, e); }); },
     [](const BoundedSurface& s, double t, double a) { return static_cast<const SphericalBoundedSurface&>(s).pointAt(t, a); },
     0.5, 1.2, -1., 1.5, 2., 2.},
    {"sphere wire trim",
     [&] { return built<SphericalBoundedSurface>([&](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., 0.4, 1.4, 0., 1.5, false, sphereTrim, {}, e); }); },
     [](const BoundedSurface& s, double t, double a) { return static_cast<const SphericalBoundedSurface&>(s).pointAt(t, a); },
     0.4, 1.4, 0., 1.5, 2., 2.},
    {"torus window across the seam",
     [] { return built<TorusBoundedSurface>([](auto& s, auto& e) {
            return s.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 5., 1., 2.8, 1., -0.5, 1.5, false, e); }); },
     [](const BoundedSurface& s, double a, double b) { return static_cast<const TorusBoundedSurface&>(s).pointAt(a, b); },
     2.8, 3.8, -0.5, 1., 5., 1.}};
  std::mt19937_64 engine(5);
  std::uniform_real_distribution<double> unit(0., 1.);
  // a parameter anywhere in its range, or within 1e-3 cm of one of its ends
  const auto parameter = [&](double low, double high, double scale) {
    const double pick = unit(engine);
    const double offset = (2. * unit(engine) - 1.) * 1.e-3 / scale;
    return pick < 0.4 ? low + (high - low) * (1.02 * unit(engine) - 0.01) : (pick < 0.7 ? low : high) + offset;
  };
  for (const auto& c : cases) {
    const auto plain = c.build();
    const auto banded = c.build();
    banded->setBoundaryTolerance(5.e-4);
    long differ = 0, outsideTrim = 0;
    for (int ray = 0; ray < 20000; ++ray) {
      const Vec3 target = c.at(*plain, parameter(c.u0, c.u1, c.uScale), parameter(c.v0, c.v1, c.vScale));
      const Vec3 direction = normalized({unit(engine) - 0.5, unit(engine) - 0.5, unit(engine) - 0.5});
      const Vec3 origin = target - direction * 7.;
      const auto plainHits = hitsOf(*plain, origin, direction);
      const auto bandedHits = hitsOf(*banded, origin, direction);
      std::vector<RayHit> accepted;
      for (const auto& hit : bandedHits) {
        outsideTrim += hit.outsideTrim;
        if (!hit.outsideTrim) {
          accepted.push_back(hit);
        }
      }
      bool same = accepted.size() == plainHits.size() &&
                  plain->containsPointOnSurface(target) == banded->containsPointOnSurface(target);
      for (size_t k = 0; same && k < accepted.size(); ++k) {
        same = accepted[k].distance == plainHits[k].distance && accepted[k].normal.xCoord == plainHits[k].normal.xCoord &&
               accepted[k].normal.yCoord == plainHits[k].normal.yCoord && accepted[k].normal.zCoord == plainHits[k].normal.zCoord;
      }
      differ += !same;
    }
    BOOST_TEST_INFO(c.name);
    BOOST_CHECK_EQUAL(differ, 0);
    BOOST_TEST_INFO(c.name);
    BOOST_CHECK_GT(outsideTrim, 0);
  }
}

BOOST_AUTO_TEST_CASE(ConeRaysNearlyParallelToAGeneratorKeepTheirRoots)
{
  // a ray parallel to a generator makes the cone's quadratic linear; each ray meets the cone at a known point
  struct ConeCase {
    const char* name;
    Vec3 centre, axis;
    double radiusAtMin, radiusAtMax, heightMin, heightMax;
  };
  const std::vector<ConeCase> cones = {
    {"slope 0.05", {0., 0., 0.}, {0., 0., 1.}, 1., 1.1, 0., 2.},
    {"slope 2/3", {0., 0., 0.}, {0., 0., 1.}, 1., 7. / 3., 0., 2.},
    {"slope 1", {0., 0., 0.}, {0., 0., 1.}, 1., 3., 0., 2.},
    {"slope 1 apex", {0., 0., 0.}, {0., 0., 1.}, 0., 3., 0., 3.},
    {"slope -1", {0., 0., 0.}, {0., 0., 1.}, 3., 1., 0., 2.},
    {"slope 3", {0., 0., 0.}, {0., 0., 1.}, 1., 4., 0., 1.},
    {"slope 20", {0., 0., 0.}, {0., 0., 1.}, 1., 3., 0., 0.1},
    {"slope 1 oblique", {0.3, -0.2, 0.1}, {1., 2., 2.}, 1., 3., -0.5, 1.5}};
  for (const auto& cone : cones) {
    ConicalBoundedSurface surface;
    std::string error;
    BOOST_REQUIRE_MESSAGE(surface.initialize(cone.centre, cone.axis, {1., 0., 0.}, cone.radiusAtMin, cone.radiusAtMax,
                                             cone.heightMin, cone.heightMax, 0., kTwoPi, false, error),
                          error);
    const double slope = (cone.radiusAtMax - cone.radiusAtMin) / (cone.heightMax - cone.heightMin);
    const double height = cone.heightMax - cone.heightMin;
    // the truth: the cone's quadratic in long double, solved stably, with roots inside the height window
    const auto truth = [&](const Vec3& origin, const Vec3& direction) {
      using L = long double;
      const L wNorm = std::sqrt(L(cone.axis.xCoord) * cone.axis.xCoord + L(cone.axis.yCoord) * cone.axis.yCoord +
                                L(cone.axis.zCoord) * cone.axis.zCoord);
      const L w[3] = {cone.axis.xCoord / wNorm, cone.axis.yCoord / wNorm, cone.axis.zCoord / wNorm};
      const L o[3] = {L(origin.xCoord) - cone.centre.xCoord, L(origin.yCoord) - cone.centre.yCoord,
                      L(origin.zCoord) - cone.centre.zCoord};
      const L d[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
      const auto dotL = [](const L* x, const L* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; };
      const L oh = dotL(o, w), dh = dotL(d, w), r0 = L(cone.radiusAtMin) - L(slope) * cone.heightMin;
      const L ro = r0 + L(slope) * oh;
      const L a = dotL(d, d) - dh * dh - L(slope) * slope * dh * dh;
      const L b = 2 * (dotL(o, d) - oh * dh - L(slope) * dh * ro);
      const L c = dotL(o, o) - oh * oh - ro * ro;
      std::vector<L> roots;
      const L disc = b * b - 4 * a * c;
      if (disc > 0) {
        const L q = -0.5L * (b + (b >= 0 ? 1 : -1) * std::sqrt(disc));
        roots = {c / q};
        if (a != 0) {
          roots.push_back(q / a);
        }
      }
      std::vector<double> inWindow;
      bool ambiguous = false;
      for (const L t : roots) {
        const L h = oh + t * dh;
        if (t < 0 || r0 + L(slope) * h < 0) {
          continue;
        }
        if (std::abs(double(h) - cone.heightMin) < 1.e-6 || std::abs(double(h) - cone.heightMax) < 1.e-6) {
          ambiguous = true;
        } else if (h > cone.heightMin && h < cone.heightMax) {
          inWindow.push_back(double(t));
        }
      }
      return std::make_pair(inWindow, ambiguous);
    };
    long rays = 0, inside = 0, missed = 0, spurious = 0;
    double worst = 0.;
    for (const double fraction : {0.25, 0.5, 0.75}) {
      for (const double phi : {0.3, 2.1, 4.4}) {
        const Vec3 target = surface.pointAt(phi, cone.heightMin + fraction * height);
        for (const double generatorOffset : {kPi, 0.5 * kPi, 2., 4.}) {
          // the direction of the apex line at phi + generatorOffset, either way along it
          const double psi = phi + generatorOffset;
          const Vec3 generator = normalized(surface.pointAt(psi, cone.heightMax) - surface.pointAt(psi, cone.heightMin));
          const Vec3 sideA = normalized(cross(generator, normalized(cone.axis)));
          const Vec3 sideB = cross(generator, sideA);
          for (const double sense : {1., -1.}) {
            for (const double tilt : {0., 1.e-9, 1.e-6, 1.e-3}) {
              for (const Vec3& side : {sideA, sideB, sideA * -1., sideB * -1.}) {
                if (tilt == 0. && (side.xCoord != sideA.xCoord || side.yCoord != sideA.yCoord)) {
                  continue;
                }
                const Vec3 direction = normalized(generator * sense + side * tilt);
                for (const double distance : {0.7, 3.}) {
                  const Vec3 origin = target - direction * distance;
                  const auto [expected, ambiguous] = truth(origin, direction);
                  if (ambiguous) {
                    continue;
                  }
                  ++rays;
                  const Vec3 axis = normalized(cone.axis);
                  const double originHeight = dot(origin - cone.centre, axis);
                  inside += norm(cross(origin - cone.centre, axis)) <
                            cone.radiusAtMin + slope * (originHeight - cone.heightMin);
                  std::vector<RayHit> hits;
                  surface.appendIntersections(origin, direction, 0., 1.e30, hits);
                  for (const double t : expected) {
                    bool found = false;
                    for (const auto& hit : hits) {
                      const double error = std::abs(hit.distance - t) / std::max(1., t);
                      if (error < 1.e-9) {
                        found = true;
                        worst = std::max(worst, error);
                      }
                    }
                    missed += !found;
                  }
                  for (const auto& hit : hits) {
                    bool matched = false;
                    for (const double t : expected) {
                      matched = matched || std::abs(hit.distance - t) / std::max(1., t) < 1.e-9;
                    }
                    spurious += !matched;
                  }
                }
              }
            }
          }
        }
      }
    }
    BOOST_TEST_MESSAGE(cone.name << ": " << rays << " rays, " << inside << " from inside, " << missed << " missed, "
                                 << spurious << " spurious, worst relative error " << worst);
    BOOST_TEST_INFO(cone.name);
    BOOST_CHECK_EQUAL(missed, 0);
    BOOST_TEST_INFO(cone.name);
    BOOST_CHECK_EQUAL(spurious, 0);
    BOOST_TEST_INFO(cone.name);
    BOOST_CHECK_GT(inside, 0);
    BOOST_TEST_INFO(cone.name);
    BOOST_CHECK_GT(rays - inside, 0);
  }
}
