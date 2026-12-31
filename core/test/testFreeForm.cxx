// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Unit tests of the free-form cell: evaluation, extraction, bounds and the ray projection.
#define BOOST_TEST_MODULE FreeForm
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "FreeFormFixtures.h"
#include "hepcad/core/freeform/RayProjection.h"

#include <cmath>

using namespace hepcad::freeform;
using namespace hepcad::freeform::testing;

namespace
{
double bernstein3(int i, double t)
{
  const double c[4] = {1., 3., 3., 1.};
  return c[i] * std::pow(t, i) * std::pow(1. - t, 3 - i);
}
double norm(const Vec& a) { return std::sqrt(hepcad::dot(a, a)); }
} // namespace

BOOST_AUTO_TEST_CASE(GraphPatchEvaluatesAsItsPolynomial)
{
  const auto z = domeHeights();
  const BezierCell cell = graphPatch(z);
  for (double u : {0., 0.17, 0.5, 0.93, 1.}) {
    for (double v : {0., 0.31, 0.77, 1.}) {
      double expected = 0.;
      for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
          expected += z[i][j] * bernstein3(i, u) * bernstein3(j, v);
        }
      }
      const SurfacePoint s = evaluate(cell, u, v);
      BOOST_CHECK_SMALL(s.point.x - u, 1e-14);
      BOOST_CHECK_SMALL(s.point.y - v, 1e-14);
      BOOST_CHECK_SMALL(s.point.z - expected, 1e-14);
      BOOST_CHECK_SMALL(s.du.x - 1., 1e-13); // x = u, so dx/du = 1
      BOOST_CHECK_SMALL(s.dv.y - 1., 1e-13);
    }
  }
}

BOOST_AUTO_TEST_CASE(SphereOctantLiesOnTheSphereWithTangentDerivatives)
{
  for (double rho : {1., 10., 1000.}) {
    const BezierCell cell = sphereOctant(2., rho, rho);
    for (double u : {0.05, 0.4, 0.99}) {
      for (double v : {0., 0.3, 0.8, 1.}) {
        const SurfacePoint s = evaluate(cell, u, v);
        BOOST_CHECK_SMALL(norm(s.point) - 2., 1e-12);
        BOOST_CHECK_SMALL(hepcad::dot(s.point, s.du) / norm(s.du), 1e-9);
        BOOST_CHECK_SMALL(hepcad::dot(s.point, s.dv) / (norm(s.dv) + 1e-300), 1e-9);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(DerivativesMatchFiniteDifferences)
{
  const BezierCell cell = sphereOctant(1., 3., 0.5);
  const double h = 1e-6;
  const SurfacePoint s = evaluate(cell, 0.4, 0.6);
  const Vec du = (evaluate(cell, 0.4 + h, 0.6).point - evaluate(cell, 0.4 - h, 0.6).point) * (0.5 / h);
  const Vec dv = (evaluate(cell, 0.4, 0.6 + h).point - evaluate(cell, 0.4, 0.6 - h).point) * (0.5 / h);
  BOOST_CHECK_SMALL(norm(du - s.du), 1e-7);
  BOOST_CHECK_SMALL(norm(dv - s.dv), 1e-7);
}

BOOST_AUTO_TEST_CASE(ExtractedCellMatchesTheParentOnItsBox)
{
  const BezierCell cell = sphereOctant(1., 4., 0.25);
  const BezierCell sub = extract(cell, 0.2, 0.7, 0.35, 0.6);
  for (double s : {0., 0.3, 1.}) {
    for (double t : {0., 0.6, 1.}) {
      const Vec a = evaluate(sub, s, t).point;
      const Vec b = evaluate(cell, 0.2 + 0.5 * s, 0.35 + 0.25 * t).point;
      BOOST_CHECK_SMALL(norm(a - b), 1e-13);
    }
  }
}

BOOST_AUTO_TEST_CASE(ControlBoundsContainTheSurface)
{
  for (const BezierCell& cell : cylinderQuarters()) {
    const Box3 box = controlBounds(cell);
    for (double u = 0.; u <= 1.; u += 0.125) {
      for (double v = 0.; v <= 1.; v += 0.25) {
        const Vec p = evaluate(cell, u, v).point;
        BOOST_CHECK(p.x >= box.lower.x && p.x <= box.upper.x);
        BOOST_CHECK(p.y >= box.lower.y && p.y <= box.upper.y);
        BOOST_CHECK(p.z >= box.lower.z && p.z <= box.upper.z);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(RayFrameIsOrthonormal)
{
  for (Vec d : {Vec{1., 0., 0.}, Vec{0., 0., -1.}, Vec{0.6, 0.48, 0.64}}) {
    const RayFrame f = makeRayFrame(d);
    BOOST_CHECK_SMALL(hepcad::dot(f.n1, d), 1e-15);
    BOOST_CHECK_SMALL(hepcad::dot(f.n2, d), 1e-15);
    BOOST_CHECK_SMALL(hepcad::dot(f.n1, f.n2), 1e-15);
    BOOST_CHECK_SMALL(norm(f.n1) - 1., 1e-15);
    BOOST_CHECK_SMALL(norm(f.n2) - 1., 1e-15);
  }
}

BOOST_AUTO_TEST_CASE(ProjectionVanishesAtAHitAndGivesItsDistance)
{
  const BezierCell cell = sphereOctant(1., 5., 1.);
  const Vec hit = evaluate(cell, 0.37, 0.61).point;
  const Vec d{0.3, -0.5, -0.81};
  const double len = norm(d);
  const Vec dir = d * (1. / len);
  const Vec origin = hit - dir * 3.25;
  const ProjectedCell g = project(cell, origin, makeRayFrame(dir));
  const auto value = evaluateProjected(g, 0.37, 0.61);
  BOOST_CHECK_SMALL(value[0], 1e-13);
  BOOST_CHECK_SMALL(value[1], 1e-13);
  BOOST_CHECK_SMALL(rayT(cell, origin, dir, 0.37, 0.61) - 3.25, 1e-13);
  const auto miss = evaluateProjected(g, 0.1, 0.1);
  BOOST_CHECK(std::abs(miss[0]) + std::abs(miss[1]) > 1e-3);
}

BOOST_AUTO_TEST_CASE(CellsUpToDegreeFiveKeepTheirSize)
{
  // the narrow storage is that of before degrees 6 and 7, so solids without them use no more memory or stack
  BOOST_TEST(sizeof(BezierCell) == 2 * sizeof(int) + 6 * 6 * 4 * sizeof(double));
  BOOST_TEST(sizeof(WideBezierCell) == 2 * sizeof(int) + 8 * 8 * 4 * sizeof(double));
}

BOOST_AUTO_TEST_CASE(WideCellsEvaluateExtractAndHalveLikeTheSurface)
{
  for (const auto& [n, m] : {std::pair{2, 6}, std::pair{7, 7}, std::pair{6, 3}}) {
    const WideBezierCell cell = elevatedSphereOctant(n, m, 2.);
    BOOST_TEST(isValid(cell));
    const BezierCell base = sphereOctant(2.);
    for (double u : {0.05, 0.4, 0.99}) {
      for (double v : {0., 0.3, 1.}) {
        // degree elevation keeps the parametrisation: the same point and derivatives as the biquadratic octant
        const SurfacePoint a = evaluate(cell, u, v), b = evaluate(base, u, v);
        BOOST_CHECK_SMALL(norm(a.point - b.point), 1e-13);
        BOOST_CHECK_SMALL(norm(a.du - b.du), 1e-12);
        BOOST_CHECK_SMALL(norm(a.dv - b.dv), 1e-12);
      }
    }
    const WideBezierCell sub = extract(cell, 0.2, 0.7, 0.35, 0.6);
    WideBezierCell lower = cell, upper;
    halveInPlace(lower, 1, upper);
    for (double s : {0., 0.3, 1.}) {
      for (double t : {0., 0.6, 1.}) {
        BOOST_CHECK_SMALL(norm(evaluate(sub, s, t).point - evaluate(cell, 0.2 + 0.5 * s, 0.35 + 0.25 * t).point),
                          1e-13);
        BOOST_CHECK_SMALL(norm(evaluate(lower, s, t).point - evaluate(cell, s, 0.5 * t).point), 1e-13);
        BOOST_CHECK_SMALL(norm(evaluate(upper, s, t).point - evaluate(cell, s, 0.5 + 0.5 * t).point), 1e-13);
      }
    }
    const Box3 box = controlBounds(cell);
    for (double u = 0.; u <= 1.; u += 0.125) {
      for (double v = 0.; v <= 1.; v += 0.25) {
        const Vec p = evaluate(cell, u, v).point;
        BOOST_CHECK(p.x >= box.lower.x - 1e-15 && p.x <= box.upper.x + 1e-15);
        BOOST_CHECK(p.z >= box.lower.z - 1e-15 && p.z <= box.upper.z + 1e-15);
      }
    }
  }
}
