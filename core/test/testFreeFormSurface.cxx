// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The free-form patch: B-spline to Bézier cells, and a sphere of NURBS octants through the surface kernels.
#define BOOST_TEST_MODULE FreeFormSurface
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/SurfaceData.h"
#include "hepcad/core/SurfaceKernels.h"
#include "FreeFormFixtures.h"
#include "SurfaceFixtures.h"
#include "hepcad/core/freeform/FreeFormBoundedSurface.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>

using namespace hepcad::surface;
using hepcad::freeform::BSplineSurfaceData;

namespace
{
/// The rational biquadratic octant of the unit sphere, mirrored by the signs (sx, sy, sz).
BSplineSurfaceData octant(double sx, double sy, double sz)
{
  const double r2 = std::sqrt(0.5);
  const double meridian[3][3] = {{0., 1., 1.}, {1., 1., r2}, {1., 0., 1.}};
  const double arc[3][3] = {{1., 0., 1.}, {1., 1., r2}, {0., 1., 1.}};
  BSplineSurfaceData d;
  d.degreeU = d.degreeV = 2;
  d.countU = d.countV = 3;
  d.knotsU = d.knotsV = {0., 0., 0., 1., 1., 1.};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      d.poles.push_back({sx * meridian[i][0] * arc[j][0], sy * meridian[i][0] * arc[j][1], sz * meridian[i][1]});
      d.weights.push_back(meridian[i][2] * arc[j][2]);
    }
  }
  return d;
}

/// The unit square in (u, v), counter-clockwise.
std::vector<Curve2D> unitSquare()
{
  return {Curve2D::makeLine({0., 0.}, {1., 0.}), Curve2D::makeLine({1., 0.}, {1., 1.}),
          Curve2D::makeLine({1., 1.}, {0., 1.}), Curve2D::makeLine({0., 1.}, {0., 0.})};
}

/// A face of the octant, oriented outward, with the given holes.
std::shared_ptr<FreeFormBoundedSurface> octantFace(double sx, double sy, double sz,
                                                   const std::vector<std::vector<Curve2D>>& holes = {})
{
  for (bool reversed : {false, true}) {
    auto face = std::make_shared<FreeFormBoundedSurface>();
    std::string error;
    BOOST_REQUIRE_MESSAGE(face->initialize(octant(sx, sy, sz), unitSquare(), holes, reversed, std::acos(-1.) / 6., error),
                          error);
    const Vec3 c{sx * 0.5, sy * 0.5, sz * 0.7};
    if (dot(face->normalAt(normalized(c)), c) > 0.) {
      return face;
    }
  }
  BOOST_FAIL("no outward orientation");
  return nullptr;
}

/// de Boor evaluation of a rational B-spline surface, the reference for the cells.
Vec3 deBoor(const BSplineSurfaceData& d, double u, double v)
{
  const auto basis = [](const std::vector<double>& knots, int degree, int count, double t, std::vector<double>& n) {
    n.assign(count, 0.);
    int span = degree;
    while (span < count - 1 && t >= knots[span + 1]) {
      ++span;
    }
    std::vector<double> left(degree + 1), right(degree + 1), local(degree + 1, 0.);
    local[0] = 1.;
    for (int j = 1; j <= degree; ++j) {
      left[j] = t - knots[span + 1 - j];
      right[j] = knots[span + j] - t;
      double saved = 0.;
      for (int r = 0; r < j; ++r) {
        const double temp = local[r] / (right[r + 1] + left[j - r]);
        local[r] = saved + right[r + 1] * temp;
        saved = left[j - r] * temp;
      }
      local[j] = saved;
    }
    for (int j = 0; j <= degree; ++j) {
      n[span - degree + j] = local[j];
    }
  };
  std::vector<double> nu, nv;
  basis(d.knotsU, d.degreeU, d.countU, u, nu);
  basis(d.knotsV, d.degreeV, d.countV, v, nv);
  double s[4] = {};
  for (int i = 0; i < d.countU; ++i) {
    for (int j = 0; j < d.countV; ++j) {
      const int k = i * d.countV + j;
      const double w = d.weights[k] * nu[i] * nv[j];
      s[0] += w * d.poles[k].x;
      s[1] += w * d.poles[k].y;
      s[2] += w * d.poles[k].z;
      s[3] += w;
    }
  }
  return {s[0] / s[3], s[1] / s[3], s[2] / s[3]};
}
} // namespace

BOOST_AUTO_TEST_CASE(KnotInsertionGivesCellsThatMatchDeBoor)
{
  BSplineSurfaceData d;
  d.degreeU = 3;
  d.degreeV = 2;
  d.countU = 5;
  d.countV = 5;
  d.knotsU = {0., 0., 0., 0., 0.4, 1., 1., 1., 1.};
  d.knotsV = {0., 0., 0., 0.5, 0.7, 1., 1., 1.};
  std::mt19937_64 rng(3);
  std::uniform_real_distribution<double> uni(-1., 1.), weight(0.5, 2.);
  for (int k = 0; k < 25; ++k) {
    d.poles.push_back({uni(rng), uni(rng), uni(rng)});
    d.weights.push_back(weight(rng));
  }
  std::vector<hepcad::freeform::BezierCell> cells;
  std::vector<hepcad::freeform::ParamRect> rects;
  std::string error;
  BOOST_REQUIRE_MESSAGE(hepcad::freeform::bsplineToCells(d, cells, rects, error), error);
  BOOST_TEST(cells.size() == 6u); // 2 spans in u times 3 in v
  for (size_t c = 0; c < cells.size(); ++c) {
    for (double s : {0., 0.37, 1.}) {
      for (double t : {0., 0.61, 1.}) {
        const double u = rects[c].u0 + s * (rects[c].u1 - rects[c].u0), v = rects[c].v0 + t * (rects[c].v1 - rects[c].v0);
        const auto p = hepcad::freeform::evaluate(cells[c], s, t).point;
        const Vec3 q = deBoor(d, u, v);
        BOOST_TEST(std::abs(p.x - q.xCoord) + std::abs(p.y - q.yCoord) + std::abs(p.z - q.zCoord) < 1e-13);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(SphereOfNurbsOctantsMatchesTheSphere)
{
  SurfaceList faces;
  for (double sx : {-1., 1.}) {
    for (double sy : {-1., 1.}) {
      for (double sz : {-1., 1.}) {
        faces.push_back(octantFace(sx, sy, sz));
      }
    }
  }
  const auto data = buildSurfaceData(faces, 1e-9);
  std::mt19937_64 rng(17);
  std::uniform_real_distribution<double> uni(-1.5, 1.5), unit(-1., 1.);
  int checked = 0;
  for (int k = 0; k < 400; ++k) {
    const double p[3] = {uni(rng), uni(rng), uni(rng)};
    const double r = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    if (std::abs(r - 1.) < 1e-6) {
      continue;
    }
    ++checked;
    BOOST_TEST((classify(*data, p) == hepcad::PointClass::Inside) == (r < 1.));
    double d[3] = {unit(rng), unit(rng), unit(rng)};
    const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& x : d) {
      x /= len;
    }
    const double b = p[0] * d[0] + p[1] * d[1] + p[2] * d[2], disc = b * b - (r * r - 1.);
    if (r < 1.) {
      BOOST_TEST(std::abs(distanceToOut(*data, p, d, 1e30) - (-b + std::sqrt(disc))) < 1e-9);
      BOOST_TEST(safety(*data, p, false) <= 1. - r + 1e-12);
    } else {
      const double expected = disc > 0. && -b - std::sqrt(disc) > 0. ? -b - std::sqrt(disc) : 1e30;
      const double got = distanceToIn(*data, p, d, 1e30);
      BOOST_TEST((expected >= 1e30 ? got >= 1e29 : std::abs(got - expected) < 1e-9));
      BOOST_TEST(safety(*data, p, false) <= r - 1. + 1e-12);
    }
  }
  BOOST_TEST(checked > 350);
}

BOOST_AUTO_TEST_CASE(RaysPassThroughATrimmedHole)
{
  const auto face = octantFace(1., 1., 1., {{Curve2D::makeCircle({0.5, 0.5}, 0.2, true)}});
  const auto at = [&](double u, double v) { return face->pointAt(u, v); };
  for (const auto& [u, v, expectHit] : {std::tuple{0.5, 0.5, false}, std::tuple{0.55, 0.45, false},
                                         std::tuple{0.9, 0.85, true}, std::tuple{0.2, 0.3, true}}) {
    const Vec3 target = at(u, v);
    std::vector<RayHit> hits;
    face->appendIntersections(target * 3., normalized(target) * -1., 0., 10., hits);
    int crossings = 0;
    for (const RayHit& h : hits) {
      crossings += !h.outsideTrim;
    }
    BOOST_TEST((crossings == 1) == expectHit, "u " << u << " v " << v);
  }
}

BOOST_AUTO_TEST_CASE(RecordLayoutRoundTrips)
{
  hepcad::freeform::BSplineFaceRecord record;
  record.surface = octant(1., -1., 1.);
  record.reversed = true;
  record.capacity = 0.25;
  record.conversionTolerance = 1e-7;
  const std::vector<double> flat = hepcad::freeform::packBSplineRecord(record);
  // header, two knot vectors of 6, 9 poles of 3 and 9 weights
  BOOST_TEST(flat.size() == hepcad::freeform::kBSplineRecordHeader + 12u + 27u + 9u);
  hepcad::freeform::BSplineFaceRecord back;
  std::string error;
  BOOST_REQUIRE_MESSAGE(hepcad::freeform::unpackBSplineRecord(flat.data(), flat.size(), back, error), error);
  BOOST_TEST(back.reversed);
  BOOST_TEST(back.capacity == 0.25);
  BOOST_TEST(back.conversionTolerance == 1e-7);
  BOOST_TEST(back.surface.knotsU == record.surface.knotsU);
  BOOST_TEST(back.surface.weights == record.surface.weights);
  for (size_t k = 0; k < record.surface.poles.size(); ++k) {
    BOOST_TEST(back.surface.poles[k].x == record.surface.poles[k].x);
    BOOST_TEST(back.surface.poles[k].z == record.surface.poles[k].z);
  }
  // a truncated or inconsistent record is refused with a reason
  BOOST_TEST(!hepcad::freeform::unpackBSplineRecord(flat.data(), flat.size() - 1, back, error));
  BOOST_TEST(!error.empty());
  std::vector<double> badDegree = flat;
  badDegree[0] = 9.;
  BOOST_TEST(!hepcad::freeform::unpackBSplineRecord(badDegree.data(), badDegree.size(), back, error));
  BOOST_TEST(!hepcad::freeform::unpackBSplineRecord(flat.data(), 3, back, error));
}

BOOST_AUTO_TEST_CASE(PatchEvaluatesInFaceParameters)
{
  // knots on [2, 5] x [-1, 0]: the patch maps face parameters onto its cells
  BSplineSurfaceData d = octant(1., 1., 1.);
  d.knotsU = {2., 2., 2., 5., 5., 5.};
  d.knotsV = {-1., -1., -1., 0., 0., 0.};
  hepcad::freeform::BSplinePatch patch;
  std::string error;
  BOOST_REQUIRE_MESSAGE(patch.build(d, error), error);
  for (double u : {2., 3.1, 5.}) {
    for (double v : {-1., -0.3, 0.}) {
      const auto s = patch.at(u, v);
      const Vec3 q = deBoor(d, u, v);
      BOOST_TEST(std::abs(s.point.x - q.xCoord) + std::abs(s.point.y - q.yCoord) + std::abs(s.point.z - q.zCoord) <
                 1e-13);
      // the derivative per unit of face parameter against a central difference
      const double h = 1e-6;
      const Vec3 a = deBoor(d, std::clamp(u + h, 2., 5.), v), b = deBoor(d, std::clamp(u - h, 2., 5.), v);
      const double span = std::clamp(u + h, 2., 5.) - std::clamp(u - h, 2., 5.);
      BOOST_TEST(std::abs(s.du.x - (a.xCoord - b.xCoord) / span) < 1e-5);
      double gUU, gUV, gVV;
      patch.metric({u, v}, gUU, gUV, gVV);
      BOOST_TEST(gUU == dot(Vec3{s.du.x, s.du.y, s.du.z}, Vec3{s.du.x, s.du.y, s.du.z}));
    }
  }
}

BOOST_AUTO_TEST_CASE(FaceParametersMaySpanMoreThanATurn)
{
  // STEP B-spline knots are arbitrary: u on [0, 50] is no angle, so the trim may be wider than 2 pi
  BSplineSurfaceData d = octant(1., 1., 1.);
  d.knotsU = {0., 0., 0., 50., 50., 50.};
  const std::vector<Curve2D> trim{Curve2D::makeLine({0., 0.}, {50., 0.}), Curve2D::makeLine({50., 0.}, {50., 1.}),
                                  Curve2D::makeLine({50., 1.}, {0., 1.}), Curve2D::makeLine({0., 1.}, {0., 0.})};
  FreeFormBoundedSurface face;
  std::string error;
  BOOST_TEST_REQUIRE(face.initialize(d, trim, {}, false, 0., error), error);
  std::vector<RayHit> hits;
  face.appendIntersections({0.4, 0.4, 3.}, {0., 0., -1.}, 0., 10., hits);
  BOOST_TEST(hits.size() == 1u);
}

namespace
{
/// A bicubic B-spline face of 2 x 3 cells with random poles near the plane z = 0, trimmed to its whole domain.
std::shared_ptr<FreeFormBoundedSurface> wavyFace()
{
  BSplineSurfaceData d;
  d.degreeU = 3;
  d.degreeV = 3;
  d.countU = 5;
  d.countV = 6;
  d.knotsU = {0., 0., 0., 0., 0.4, 1., 1., 1., 1.};
  d.knotsV = {0., 0., 0., 0., 0.3, 0.7, 1., 1., 1., 1.};
  std::mt19937_64 rng(23);
  std::uniform_real_distribution<double> bump(-0.15, 0.15), weight(0.7, 1.4);
  for (int i = 0; i < d.countU; ++i) {
    for (int j = 0; j < d.countV; ++j) {
      d.poles.push_back({i / 4., j / 5., bump(rng)});
      d.weights.push_back(weight(rng));
    }
  }
  auto face = std::make_shared<FreeFormBoundedSurface>();
  std::string error;
  BOOST_REQUIRE_MESSAGE(face->initialize(d, unitSquare(), {}, false, 0., error), error);
  return face;
}
} // namespace

BOOST_AUTO_TEST_CASE(CellSolvesAndTheFinishGiveTheFaceAnswerBitForBit)
{
  const auto face = wavyFace();
  BOOST_TEST(face->cellCount() == 6u);
  std::mt19937_64 rng(29);
  std::uniform_real_distribution<double> unit(0., 1.), tilt(-0.6, 0.6);
  int hitRays = 0;
  for (int k = 0; k < 2000; ++k) {
    const Vec3 target{unit(rng), unit(rng), 0.};
    const Vec3 direction = normalized(Vec3{tilt(rng), tilt(rng), -1.});
    const Vec3 origin = target - direction * 2.;
    std::vector<RayHit> expected;
    face->appendIntersections(origin, direction, 0., 10., expected);
    // every cell solved on its own, then finished once
    hepcad::freeform::RayResult found;
    for (size_t c = 0; c < face->cellCount(); ++c) {
      face->solveCellInto(c, origin, direction, 0., 10., found);
    }
    std::vector<RayHit> got;
    face->appendFound(found, direction, 0., 10., got);
    BOOST_TEST_REQUIRE(got.size() == expected.size());
    for (size_t h = 0; h < got.size(); ++h) {
      BOOST_TEST(got[h].distance == expected[h].distance);
      BOOST_TEST(got[h].outsideTrim == expected[h].outsideTrim);
      BOOST_TEST(got[h].onTrimBoundary == expected[h].onTrimBoundary);
    }
    // a narrow interval around each hit finds it with the same bits
    for (const RayHit& hit : expected) {
      if (hit.outsideTrim) {
        continue;
      }
      ++hitRays;
      hepcad::freeform::RayResult narrow;
      for (size_t c = 0; c < face->cellCount(); ++c) {
        face->solveCellInto(c, origin, direction, hit.distance - 1e-3, hit.distance + 1e-3, narrow);
      }
      std::vector<RayHit> again;
      face->appendFound(narrow, direction, 0., 10., again);
      BOOST_TEST_REQUIRE(again.size() >= 1u);
      bool same = false;
      for (const RayHit& a : again) {
        same = same || a.distance == hit.distance;
      }
      BOOST_TEST(same);
    }
  }
  BOOST_TEST(hitRays > 1500);
}

BOOST_AUTO_TEST_CASE(RectanglesBeyondTheTrimHoldNoCountedHit)
{
  // the octant face trimmed to u in [0, 0.5], with a boundary band of 1e-3
  const std::vector<Curve2D> half{Curve2D::makeLine({0., 0.}, {0.5, 0.}), Curve2D::makeLine({0.5, 0.}, {0.5, 1.}),
                                  Curve2D::makeLine({0.5, 1.}, {0., 1.}), Curve2D::makeLine({0., 1.}, {0., 0.})};
  FreeFormBoundedSurface face;
  std::string error;
  BOOST_TEST_REQUIRE(face.initialize(octant(1., 1., 1.), half, {}, false, 0., error), error);
  face.setBoundaryTolerance(1e-3);
  std::mt19937_64 rng(31);
  std::uniform_real_distribution<double> unit(0., 1.);
  int beyond = 0, beyondFar = 0;
  for (int n : {4, 16, 64}) {
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        const double u0 = double(i) / n, u1 = double(i + 1) / n, v0 = double(j) / n, v1 = double(j + 1) / n;
        if (!face.rectBeyondTrim(u0, u1, v0, v1)) {
          continue;
        }
        ++beyond;
        beyondFar += u0 >= 0.6;
        BOOST_TEST(u0 > 0.5);
        // no hit of the rectangle counts, neither inside nor in the band
        for (int k = 0; k < 20; ++k) {
          const Vec3 p = face.pointAt(u0 + (u1 - u0) * unit(rng), v0 + (v1 - v0) * unit(rng));
          std::vector<RayHit> hits;
          face.appendIntersections(p * 2., normalized(p) * -1., 0., 3., hits);
          for (const RayHit& h : hits) {
            BOOST_TEST(std::abs(h.distance - norm(p)) > 1e-6, "u " << u0 << " v " << v0);
          }
        }
      }
    }
  }
  BOOST_TEST(beyond > 0);
  BOOST_TEST(beyondFar >= 4 * 4 / 4 + 16 * 16 / 4 + 64 * 64 / 4 - 64);
}

BOOST_AUTO_TEST_CASE(SupportDistanceIsAnUpperBoundNearTheTrueOne)
{
  const auto face = octantFace(1., 1., 1.);
  std::mt19937_64 rng(37);
  std::uniform_real_distribution<double> unit(0.05, 1.), radius(0.7, 1.3);
  for (int k = 0; k < 2000; ++k) {
    const Vec3 p = normalized(Vec3{unit(rng), unit(rng), unit(rng)}) * radius(rng);
    const double truth = std::abs(norm(p) - 1.);
    const double upper = std::sqrt(face->distanceSqToSupport(p));
    BOOST_TEST(upper >= truth - 1e-12);
    BOOST_TEST(upper <= truth + 1e-9);
  }
}

namespace
{
/// The octant of octant() with its meridian raised to degree \a degreeU and its arc to \a degreeV, and the knot 0.5
/// inserted in u, so that it has two cells.
BSplineSurfaceData elevatedOctant(double sx, double sy, double sz, int degreeU, int degreeV)
{
  using H = std::array<double, 4>;
  const BSplineSurfaceData base = octant(sx, sy, sz);
  std::vector<std::vector<H>> rows(3);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const auto& p = base.poles[i * 3 + j];
      const double w = base.weights[i * 3 + j];
      rows[i].push_back({w * p.x, w * p.y, w * p.z, w});
    }
    while (int(rows[i].size()) - 1 < degreeV) {
      rows[i] = hepcad::freeform::testing::elevate(rows[i]);
    }
  }
  BSplineSurfaceData d;
  d.degreeU = degreeU;
  d.degreeV = degreeV;
  d.countV = degreeV + 1;
  d.knotsV.assign(degreeV + 1, 0.);
  d.knotsV.insert(d.knotsV.end(), degreeV + 1, 1.);
  std::vector<std::vector<H>> columns(d.countV);
  for (int j = 0; j < d.countV; ++j) {
    columns[j] = {rows[0][j], rows[1][j], rows[2][j]};
    while (int(columns[j].size()) - 1 < degreeU) {
      columns[j] = hepcad::freeform::testing::elevate(columns[j]);
    }
    std::vector<double> knots(degreeU + 1, 0.);
    knots.insert(knots.end(), degreeU + 1, 1.);
    hepcad::freeform::detail::insertKnot(columns[j], knots, degreeU, 0.5);
    d.knotsU = knots;
  }
  d.countU = int(columns[0].size());
  for (int i = 0; i < d.countU; ++i) {
    for (int j = 0; j < d.countV; ++j) {
      const H& h = columns[j][i];
      d.poles.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]});
      d.weights.push_back(h[3]);
    }
  }
  return d;
}
} // namespace

BOOST_AUTO_TEST_CASE(KnotInsertionGivesWideCellsThatMatchDeBoor)
{
  // a random rational B-spline of degree 7 x 6 with interior knots: the wide cells match de Boor
  BSplineSurfaceData d;
  d.degreeU = 7;
  d.degreeV = 6;
  d.countU = 11;
  d.countV = 8;
  d.knotsU = {0., 0., 0., 0., 0., 0., 0., 0., 0.3, 0.5, 0.8, 1., 1., 1., 1., 1., 1., 1., 1.};
  d.knotsV = {0., 0., 0., 0., 0., 0., 0., 0.6, 1., 1., 1., 1., 1., 1., 1.};
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> uni(-1., 1.), weight(0.5, 2.);
  for (int k = 0; k < d.countU * d.countV; ++k) {
    d.poles.push_back({uni(rng), uni(rng), uni(rng)});
    d.weights.push_back(weight(rng));
  }
  std::vector<hepcad::freeform::WideBezierCell> cells;
  std::vector<hepcad::freeform::ParamRect> rects;
  std::string error;
  BOOST_REQUIRE_MESSAGE(hepcad::freeform::bsplineToCells(d, cells, rects, error), error);
  BOOST_TEST(cells.size() == 8u); // 4 spans in u times 2 in v
  for (size_t c = 0; c < cells.size(); ++c) {
    for (double s : {0., 0.37, 1.}) {
      for (double t : {0., 0.61, 1.}) {
        const double u = rects[c].u0 + s * (rects[c].u1 - rects[c].u0), v = rects[c].v0 + t * (rects[c].v1 - rects[c].v0);
        const auto p = hepcad::freeform::evaluate(cells[c], s, t).point;
        const Vec3 q = deBoor(d, u, v);
        BOOST_TEST(std::abs(p.x - q.xCoord) + std::abs(p.y - q.yCoord) + std::abs(p.z - q.zCoord) < 1e-12);
      }
    }
  }
  // the narrow storage refuses the degree, and so does the patch beyond 7
  std::vector<hepcad::freeform::BezierCell> narrow;
  BOOST_TEST(!hepcad::freeform::bsplineToCells(d, narrow, rects, error));
  BOOST_TEST(error.find("7x6") != std::string::npos, error);
  hepcad::freeform::BSplinePatch patch;
  BOOST_TEST(patch.build(d, error));
  BOOST_TEST(patch.wide());
  BOOST_TEST(patch.build(octant(1., 1., 1.), error));
  BOOST_TEST(!patch.wide());
  BSplineSurfaceData eight = elevatedOctant(1., 1., 1., 8, 2);
  BOOST_TEST(!patch.build(eight, error));
  BOOST_TEST(error.find("8x2") != std::string::npos, error);
}

BOOST_AUTO_TEST_CASE(SphereOfDegreeSixAndSevenOctantsMatchesTheSphere)
{
  // the octants with the meridian or the arc raised to 6 or 7, as the converter's revolution faces of 2 x 6
  for (const auto& [n, m] : {std::pair{6, 2}, std::pair{2, 6}, std::pair{7, 2}, std::pair{2, 7}, std::pair{6, 7}}) {
    SurfaceList faces;
    for (double sx : {-1., 1.}) {
      for (double sy : {-1., 1.}) {
        for (double sz : {-1., 1.}) {
          bool made = false;
          for (bool reversed : {false, true}) {
            auto face = std::make_shared<FreeFormBoundedSurface>();
            std::string error;
            BOOST_REQUIRE_MESSAGE(face->initialize(elevatedOctant(sx, sy, sz, n, m), unitSquare(), {}, reversed,
                                                   std::acos(-1.) / 6., error),
                                  error);
            const Vec3 c{sx * 0.5, sy * 0.5, sz * 0.7};
            if (dot(face->normalAt(normalized(c)), c) > 0.) {
              BOOST_TEST(face->cellCount() == 2u);
              faces.push_back(face);
              made = true;
              break;
            }
          }
          BOOST_REQUIRE(made);
        }
      }
    }
    const auto data = buildSurfaceData(faces, 1e-9);
    std::mt19937_64 rng(41);
    std::uniform_real_distribution<double> uni(-1.5, 1.5), unit(-1., 1.);
    int checked = 0, wrong = 0;
    for (int k = 0; k < 400; ++k) {
      const double p[3] = {uni(rng), uni(rng), uni(rng)};
      const double r = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
      if (std::abs(r - 1.) < 1e-6) {
        continue;
      }
      ++checked;
      wrong += (classify(*data, p) == hepcad::PointClass::Inside) != (r < 1.);
      double d[3] = {unit(rng), unit(rng), unit(rng)};
      const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
      for (double& x : d) {
        x /= len;
      }
      const double b = p[0] * d[0] + p[1] * d[1] + p[2] * d[2], disc = b * b - (r * r - 1.);
      if (r < 1.) {
        wrong += std::abs(distanceToOut(*data, p, d, 1e30) - (-b + std::sqrt(disc))) >= 1e-9;
      } else {
        const double expected = disc > 0. && -b - std::sqrt(disc) > 0. ? -b - std::sqrt(disc) : 1e30;
        const double got = distanceToIn(*data, p, d, 1e30);
        wrong += !(expected >= 1e30 ? got >= 1e29 : std::abs(got - expected) < 1e-9);
      }
    }
    BOOST_TEST(checked > 350);
    BOOST_TEST(wrong == 0, n << "x" << m);
  }
}

// A ray through a pole of the NURBS sphere ends in a graze site of the cell solver, not a certified root. A far box
// in the same solid puts the poles inside its bounding box, so first-hit containment is used. The graze must make
// containment re-shoot, and the distances must still find the crossing at the pole (review B2).
BOOST_AUTO_TEST_CASE(GrazeAtAPoleNeitherFlipsContainmentNorLosesTheCrossing)
{
  SurfaceList faces = test::makeCoreBox(0.5, 0.5, 0.5, -1, {0., 0., -6.});
  for (double sx : {1., -1.}) {
    for (double sy : {1., -1.}) {
      for (double sz : {1., -1.}) {
        faces.push_back(octantFace(sx, sy, sz));
      }
    }
  }
  const auto data = buildSurfaceData(faces, 1e-6);
  BOOST_REQUIRE(data->reliable && data->outwardOriented);
  const Vec3 dir = detail::containsTestDirection();
  const Vec3 side = normalized(cross(dir, {0., 0., 1.}));
  const double d[3] = {dir.xCoord, dir.yCoord, dir.zCoord};
  const bool saved = gFirstHitContainment;
  for (double rho : {0., 1e-11, 1e-10, 1e-9, 1e-4}) {
    // outside, entering at the south pole after 0.5
    const Vec3 below = Vec3{0., 0., -1.} + side * rho - dir * 0.5;
    const double out[3] = {below.xCoord, below.yCoord, below.zCoord};
    // inside, leaving at the north pole after 0.5
    const Vec3 above = Vec3{0., 0., 1.} + side * rho - dir * 0.5;
    const double in[3] = {above.xCoord, above.yCoord, above.zCoord};
    for (bool firstHit : {true, false}) {
      gFirstHitContainment = firstHit;
      BOOST_TEST((classify(*data, out) == hepcad::PointClass::Outside), "rho " << rho << " firstHit " << firstHit);
      BOOST_TEST((classify(*data, in) == hepcad::PointClass::Inside), "rho " << rho << " firstHit " << firstHit);
    }
    gFirstHitContainment = saved;
    BOOST_TEST(std::abs(distanceToIn(*data, out, d, 1e30) - 0.5) < 1e-8, "rho " << rho);
    BOOST_TEST(std::abs(distanceToOut(*data, in, d, 1e30) - 0.5) < 1e-8, "rho " << rho);
    BOOST_TEST(std::abs(distanceToInLoop(*data, out, d, 1e30) - 0.5) < 1e-8, "rho " << rho);
    BOOST_TEST(std::abs(distanceToOutLoop(*data, in, d, 1e30) - 0.5) < 1e-8, "rho " << rho);
  }
  gFirstHitContainment = saved;
  // a ray that passes just outside the sphere, within the surface band, touches it without entering
  for (double delta : {1e-7, 1e-8, 1e-9, 1e-10}) {
    const double from[3] = {1. + delta, -2., 0.};
    const double along[3] = {0., 1., 0.};
    BOOST_TEST(distanceToIn(*data, from, along, 1e30) == kBig, "delta " << delta);
    BOOST_TEST(distanceToInLoop(*data, from, along, 1e30) == kBig, "delta " << delta);
    // the same just below the south pole, where the cell solver ends in a graze site
    const double below[3] = {-2., 0., -1. - delta};
    const double across[3] = {1., 0., 0.};
    BOOST_TEST(distanceToIn(*data, below, across, 1e30) == kBig, "pole delta " << delta);
    BOOST_TEST(distanceToInLoop(*data, below, across, 1e30) == kBig, "pole delta " << delta);
  }
}

/// The octant face of the sphere of radius \a r, its normal pointing away from the centre or, with \a inward, to it.
std::shared_ptr<FreeFormBoundedSurface> scaledOctantFace(double sx, double sy, double sz, double r, bool inward)
{
  BSplineSurfaceData d = octant(sx, sy, sz);
  for (auto& pole : d.poles) {
    pole = {r * pole.x, r * pole.y, r * pole.z};
  }
  for (bool reversed : {false, true}) {
    auto face = std::make_shared<FreeFormBoundedSurface>();
    std::string error;
    BOOST_REQUIRE_MESSAGE(face->initialize(d, unitSquare(), {}, reversed, std::acos(-1.) / 6., error), error);
    const Vec3 c = normalized({sx * 0.5, sy * 0.5, sz * 0.7});
    if ((dot(face->normalAt(c * r), c) > 0.) != inward) {
      return face;
    }
  }
  BOOST_FAIL("no orientation");
  return nullptr;
}

// A free-form face's surface band is the model tolerance wide, so the sign probe of the normal must step out of it,
// and a probe that crosses a thin wall must not decide (review 2, exit normals of the X9 checker).
BOOST_AUTO_TEST_CASE(OutwardNormalStepsOutOfTheModelToleranceBand)
{
  constexpr double kWall = 5e-4, kModelTolerance = 1e-4;
  SurfaceList sphere, shell;
  for (double sx : {-1., 1.}) {
    for (double sy : {-1., 1.}) {
      for (double sz : {-1., 1.}) {
        sphere.push_back(octantFace(sx, sy, sz));
        shell.push_back(scaledOctantFace(sx, sy, sz, 1. + kWall, false));
        shell.push_back(scaledOctantFace(sx, sy, sz, 1., true));
      }
    }
  }
  std::mt19937_64 rng(29);
  std::normal_distribution<double> gauss;
  for (const auto& faces : {sphere, shell}) {
    const auto data = buildSurfaceData(faces, kModelTolerance);
    const auto classifyAt = [&](const double* q) { return classify(*data, q); };
    const bool thin = faces.size() == shell.size();
    int firstProbeInBand = 0;
    for (int k = 0; k < 200; ++k) {
      const Vec3 u = normalized({gauss(rng), gauss(rng), gauss(rng)});
      // on the sphere, or on the thin shell's outer or inner face, whose outward normals point away and to the centre
      const double r = thin && k % 2 ? 1. : thin ? 1. + kWall : 1.;
      const double expected = thin && k % 2 ? -1. : 1.;
      const double p[3] = {r * u.xCoord, r * u.yCoord, r * u.zCoord};
      double n[3];
      outwardNormal(*data, p, n, classifyAt);
      BOOST_TEST(expected * (n[0] * u.xCoord + n[1] * u.yCoord + n[2] * u.zCoord) > 0.99, "point " << k << " thin " << thin);
      // the same normal turned towards +z, as the Geant4 front-ends had it
      const double z = n[2] < 0. ? -1. : 1.;
      const double turned[3] = {z * n[0], z * n[1], z * n[2]};
      BOOST_TEST(outwardSign(p, turned, classifyAt, kModelTolerance) * z > 0., "point " << k << " thin " << thin);
      const double ahead[3] = {p[0] + 1e-6 * n[0], p[1] + 1e-6 * n[1], p[2] + 1e-6 * n[2]};
      firstProbeInBand += classify(*data, ahead) == hepcad::PointClass::Surface;
    }
    // a single probe at 1e-6, as before, would have read the band nearly everywhere
    BOOST_TEST(firstProbeInBand > 150);
  }
}

// A graze site becomes a mark at the start of its stretch, clipped to the query's range, so that first hit and the
// distance queries order it by its start (review 2, X6).
BOOST_AUTO_TEST_CASE(GrazeMarkStartsWhereItsStretchStarts)
{
  const auto face = octantFace(1., 1., 1.);
  const Vec3 direction{0., 0., 1.};
  for (const auto& [minDistance, maxDistance, start, width] :
       {std::array<double, 4>{0., 10., 1., 2.}, std::array<double, 4>{0., 2., 1., 1.}, std::array<double, 4>{1.5, 10., 1.5, 1.5}}) {
    hepcad::freeform::RayResult found;
    found.grazes.push_back({1., 3.});
    std::vector<RayHit> hits;
    face->appendFound(found, direction, minDistance, maxDistance, hits);
    BOOST_REQUIRE_EQUAL(hits.size(), 1u);
    BOOST_TEST(hits[0].distance == start);
    BOOST_TEST(hits[0].grazeWidth == static_cast<float>(width));
    BOOST_TEST(hits[0].outsideTrim);
  }
}

namespace
{
/// The box 10 x 20 x 30 whose side x = 10 is a bilinear B-spline face stopping \a gap short of the top face, and whose
/// top face reaches \a overhang past that side.
std::shared_ptr<SurfaceData> boxWithShortFreeFormSide(double gap, double modelTolerance, double overhang = 0.)
{
  SurfaceList surfaces = test::makeCoreBox(10., 20., 30.);
  BSplineSurfaceData d;
  d.degreeU = d.degreeV = 1;
  d.countU = d.countV = 2;
  d.knotsU = d.knotsV = {0., 0., 1., 1.};
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      d.poles.push_back({10., -20. + 40. * i, -30. + (60. - gap) * j});
      d.weights.push_back(1.);
    }
  }
  auto side = std::make_shared<FreeFormBoundedSurface>();
  std::string error;
  BOOST_REQUIRE_MESSAGE(side->initialize(d, unitSquare(), {}, false, 10. * 40. * (60. - gap) / 3., error), error);
  surfaces[0] = side;
  if (overhang != 0.) {
    auto top = std::make_shared<PlanarBoundedSurface>();
    BOOST_REQUIRE(top->initialize({-10., -20., 30.}, {1., 0., 0.}, {0., 1., 0.},
                                  {{0., 0.}, {20. + overhang, 0.}, {20. + overhang, 40.}, {0., 40.}}, {}, error));
    surfaces[4] = top;
  }
  return buildSurfaceData(surfaces, modelTolerance);
}
} // namespace

BOOST_AUTO_TEST_CASE(ExitThroughASeamGapPastTheFreeFormDomainIsFound)
{
  // A crossing on a free-form face's support surface just past its parameter domain, in the band, where no face covers
  // it.
  const auto data = boxWithShortFreeFormSide(3.e-4, 5.e-4);
  BOOST_REQUIRE(data->reliable && data->outwardOriented);
  // a slope of 0.1 up to the side's plane at z = 30 - 1.5e-4, half way up the gap, and past the top face's band
  const Vec3 direction = normalized({1., 0., 0.1});
  const Vec3 start{0., 0., 30. - 1.5e-4 - 1.};
  const double expected = 10. / direction.xCoord;
  BOOST_CHECK_CLOSE(detail::nearestCrossing<false>(*data, start, direction, kBig), expected, 1.e-3);
  BOOST_CHECK_CLOSE(detail::nearestCrossingLoop<false>(*data, start, direction, kBig), expected, 1.e-3);
  // the same exit along directions with no zero component and either sign of y, which take the inverse box test
  for (const double y : {0.03, -0.03}) {
    const Vec3 skew = normalized({1., y, 0.1});
    BOOST_CHECK_CLOSE(detail::nearestCrossing<false>(*data, start, skew, kBig), 10. / skew.xCoord, 1.e-3);
    BOOST_CHECK_CLOSE(detail::nearestCrossingLoop<false>(*data, start, skew, kBig), 10. / skew.xCoord, 1.e-3);
  }
}

BOOST_AUTO_TEST_CASE(ExitThroughACrackWiderThanTheBandIsFound)
{
  // a crack ten times the model tolerance: no face is crossed, so the exit is where classify finds the outside
  const auto data = boxWithShortFreeFormSide(5.e-3, 5.e-4);
  const double start[3] = {0., 0., 30. - 2.5e-3};
  const double direction[3] = {1., 0., 0.};
  BOOST_CHECK_CLOSE(distanceToOut(*data, start, direction, kBig), 10., 0.1);
}

BOOST_AUTO_TEST_CASE(BandEntryOfAGrazingRayIsCheckedPastItsBand)
{
  // A grazing ray enters only the band of an overhanging edge, and the next
  // crossing comes before the probes, stepped by ten, leave the free-form side's band
  const auto data = boxWithShortFreeFormSide(0., 5.e-4, 3.e-4);
  const Vec3 direction = normalized({0.01, 0., -1.});
  const double at = 1.;
  const Vec3 origin = Vec3{10. + 1.e-4, 0., 30.} - direction * at;
  const auto check = detail::bandCrossingCheck<true>(*data, origin, direction, kBig, true);
  BOOST_CHECK(check(at, at + 0.09, [] { return false; }) == detail::BandVerdict::Drop);
}

BOOST_AUTO_TEST_CASE(ARayFromTheSurfaceThatStaysInItsBandLeavesWhereTheBandEnds)
{
  // A grazing ray from a point of a free-form face never runs inside, so it exits past the band
  const auto data = boxWithShortFreeFormSide(0., 5.e-4);
  BOOST_REQUIRE(data->reliable && data->outwardOriented);
  for (const double dip : {0., 1.e-5}) {
    const Vec3 direction = normalized({-dip, 0., 1.});
    const Vec3 start{10., 0., 0.};
    const double point[3] = {start.xCoord, start.yCoord, start.zCoord};
    BOOST_REQUIRE(classify(*data, point) == hepcad::PointClass::Surface);
    const double exit = detail::exitThroughCrack(*data, start, direction, kBig);
    BOOST_TEST_INFO("dip " << dip << " exit " << exit);
    BOOST_CHECK(exit > 30. && exit < 30.01);
    const Vec3 end = start + direction * exit;
    const double at[3] = {end.xCoord, end.yCoord, end.zCoord};
    BOOST_CHECK(classify(*data, at) == hepcad::PointClass::Outside);
    BOOST_CHECK_EQUAL(detail::exitThroughCrack(*data, start, direction, 10.), kBig);
  }
  // an inside stretch shorter than the first probe: the exit is still where the band ends
  const Vec3 inner{10. - 5.e-4 - 1.e-9, 0., 0.};
  const double from[3] = {inner.xCoord, inner.yCoord, inner.zCoord};
  BOOST_REQUIRE(classify(*data, from) == hepcad::PointClass::Inside);
  const double leave = detail::exitThroughCrack(*data, inner, normalized({0.01, 0., 1.}), kBig);
  BOOST_CHECK(leave > 0.05 && leave < 0.0501);
}

BOOST_AUTO_TEST_CASE(ACellHitWinsTheMergeOverAStripHit)
{
  // a strip continues the surface past its domain, so its duplicate of a cell's hit must not replace it
  for (const bool stripFirst : {true, false}) {
    hepcad::freeform::RayResult found;
    const hepcad::freeform::CellHit cell{1., 0.5, 0.5, false}, strip{1. + (stripFirst ? -1.e-10 : 1.e-10), 0.5, -1.e-4, true};
    found.hits = {strip, cell};
    found.finish(1.e-6);
    BOOST_TEST_INFO("strip first " << stripFirst);
    BOOST_REQUIRE_EQUAL(found.hits.size(), 1u);
    BOOST_CHECK(!found.hits[0].strip);
  }
}

BOOST_AUTO_TEST_CASE(NoCrackIsSoughtBeyondTheStep)
{
  // the exit through the crack lies 10 ahead: a step of 5 ends inside, so the answer stays beyond the step
  const auto data = boxWithShortFreeFormSide(5.e-3, 5.e-4);
  const double start[3] = {0., 0., 30. - 2.5e-3};
  const double direction[3] = {1., 0., 0.};
  BOOST_CHECK_EQUAL(distanceToOut(*data, start, direction, 5.), kBig);
  BOOST_CHECK_EQUAL(distanceToOutLoop(*data, start, direction, 5.), kBig);
}

BOOST_AUTO_TEST_CASE(ExitThroughACrackSoonAfterTheEntryIsFound)
{
  // Geant4 starts the query 1e-8 behind the entry face, outside, and the crack is
  // reached sooner than one step of the march
  const auto data = boxWithShortFreeFormSide(5.e-3, 5.e-4);
  const Vec3 direction = normalized({1., 0., -0.25});
  const double start[3] = {9.99, 0., 30. + 1.e-8};
  const double d[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
  const double exit = distanceToOut(*data, start, d, kBig);
  BOOST_TEST_INFO("exit " << exit);
  BOOST_CHECK(exit > 0.005 && exit < 0.0104);
}

BOOST_AUTO_TEST_CASE(EveryEdgeStripPointIsNearItsCapsuleTree)
{
  // the capsule trees skip strip solves, so every line through a point of a strip must pass within its tree: on a
  // rational bicubic face, on a sphere octant, whose edge at the pole gets no strip, and on one of wide cells
  std::mt19937_64 rng(7);
  std::uniform_real_distribution<double> unit(-1., 1.);
  auto wide = std::make_shared<FreeFormBoundedSurface>();
  std::string error;
  BOOST_REQUIRE_MESSAGE(
    wide->initialize(elevatedOctant(1., 1., 1., 7, 2), unitSquare(), {}, false, std::acos(-1.) / 6., error), error);
  for (const auto& face : {wavyFace(), octantFace(1., 1., 1.), wide}) {
    face->setBoundaryTolerance(1.e-3);
    BOOST_REQUIRE(face->edgeStripCount() > 0);
    size_t misses = 0, lines = 0;
    for (size_t k = 0; k < face->edgeStripCount(); ++k) {
      for (int i = 0; i <= 8; ++i) {
        for (int j = 0; j <= 8; ++j) {
          const Vec3 point = face->edgeStripPoint(k, i / 8., j / 8.);
          for (int n = 0; n < 6; ++n) {
            // three axial directions, then random ones
            Vec3 direction = n < 3 ? Vec3{n == 0 ? 1. : 0., n == 1 ? 1. : 0., n == 2 ? 1. : 0.}
                                   : normalized({unit(rng), unit(rng), unit(rng)});
            for (const double back : {0., 1., 1.e3}) {
              misses += !face->rayMayMeetEdgeStrip(k, point - direction * back, direction);
              ++lines;
            }
          }
        }
      }
    }
    BOOST_TEST_INFO("strips " << face->edgeStripCount() << " lines " << lines);
    BOOST_CHECK_EQUAL(misses, 0u);
  }
}

BOOST_AUTO_TEST_CASE(ARayThroughTheMiddleOfAFaceNearsNoEdgeStrip)
{
  // the strips lie past the face's domain, so a ray across the middle of the face must not reach the strip solver
  const auto face = wavyFace();
  face->setBoundaryTolerance(1.e-3);
  BOOST_REQUIRE(face->edgeStripCount() > 0);
  for (size_t k = 0; k < face->edgeStripCount(); ++k) {
    BOOST_CHECK(!face->rayMayMeetEdgeStrip(k, {0.5, 0.5, 1.}, {0., 0., -1.}));
  }
}

namespace
{
/// A bicubic ribbon of 40 cells along u, 0.3 wide and 10 long, twisted by two turns about its axis.
BSplineSurfaceData twistedRibbon()
{
  BSplineSurfaceData d;
  d.degreeU = 3;
  d.degreeV = 3;
  const int spans = 40;
  d.countU = spans + 3;
  d.countV = 4;
  d.knotsU.assign(4, 0.);
  for (int k = 1; k < spans; ++k) {
    d.knotsU.push_back(double(k) / spans);
  }
  d.knotsU.insert(d.knotsU.end(), 4, 1.);
  d.knotsV = {0., 0., 0., 0., 1., 1., 1., 1.};
  for (int i = 0; i < d.countU; ++i) {
    const double x = 10. * i / (d.countU - 1), angle = 4. * std::acos(-1.) * i / (d.countU - 1);
    for (int j = 0; j < d.countV; ++j) {
      const double w = 0.3 * (double(j) / (d.countV - 1) - 0.5);
      d.poles.push_back({x, w * std::cos(angle), w * std::sin(angle)});
      d.weights.push_back(1.);
    }
  }
  return d;
}

/// A bicubic face in the plane z = 0.1 over a wavy grid of 4 x 4 cells, so that many cell boxes are equally far from a
/// point above it.
BSplineSurfaceData flatWavyFace()
{
  BSplineSurfaceData d;
  d.degreeU = 3;
  d.degreeV = 3;
  d.countU = 7;
  d.countV = 7;
  d.knotsU = {0., 0., 0., 0., 0.25, 0.5, 0.75, 1., 1., 1., 1.};
  d.knotsV = d.knotsU;
  for (int i = 0; i < d.countU; ++i) {
    for (int j = 0; j < d.countV; ++j) {
      const double a = i / 6., b = j / 6.;
      d.poles.push_back({3. * a + 0.4 * std::sin(5. * b), 2. * b + 0.3 * std::sin(7. * a), 0.1});
      d.weights.push_back(1.);
    }
  }
  return d;
}

/// The projection as it was before the piece boxes: cells by control-box distance, ties to the lowest index, until a
/// box is farther than the best; Gauss-Newton from each cell's centre. Returns the distance and sets the parameters.
double projectionAsBefore(const FreeFormBoundedSurface& face, const Vec3& point, double& u, double& v)
{
  const hepcad::freeform::Vec p{point.xCoord, point.yCoord, point.zCoord};
  return face.visitCells([&](const auto& cells) {
    std::vector<std::pair<double, size_t>> order;
    for (size_t c = 0; c < cells.size(); ++c) {
      const auto b = hepcad::freeform::controlBounds(cells[c]);
      const double dx = std::max({b.lower.x - p.x, 0., p.x - b.upper.x});
      const double dy = std::max({b.lower.y - p.y, 0., p.y - b.upper.y});
      const double dz = std::max({b.lower.z - p.z, 0., p.z - b.upper.z});
      order.push_back({dx * dx + dy * dy + dz * dz, c});
    }
    std::sort(order.begin(), order.end());
    double best = std::numeric_limits<double>::max();
    size_t bestCell = cells.size();
    for (const auto& [boxDistSq, c] : order) {
      if (boxDistSq > best) {
        break;
      }
      double s = 0.5, t = 0.5;
      for (int k = 0; k < 12; ++k) {
        const auto e = hepcad::freeform::evaluate(cells[c], s, t);
        const auto r = p - e.point;
        const double a = hepcad::dot(e.du, e.du), bb = hepcad::dot(e.du, e.dv), cc = hepcad::dot(e.dv, e.dv);
        const double fu = hepcad::dot(e.du, r), fv = hepcad::dot(e.dv, r);
        const double det = a * cc - bb * bb;
        if (!(std::abs(det) > 0.)) {
          break;
        }
        s = std::clamp(s + (cc * fu - bb * fv) / det, 0., 1.);
        t = std::clamp(t + (a * fv - bb * fu) / det, 0., 1.);
      }
      const auto r = p - hepcad::freeform::evaluate(cells[c], s, t).point;
      const double distSq = hepcad::dot(r, r);
      if (distSq < best || (distSq == best && c < bestCell)) {
        best = distSq;
        bestCell = c;
        const auto& rect = face.cellRect(c);
        u = rect.u0 + s * (rect.u1 - rect.u0);
        v = rect.v0 + t * (rect.v1 - rect.v0);
      }
    }
    return best;
  });
}
} // namespace

BOOST_AUTO_TEST_CASE(ProjectionSkipsOnlyCellsThatCannotHoldTheNearestPoint)
{
  auto face = std::make_shared<FreeFormBoundedSurface>();
  std::string error;
  BOOST_REQUIRE_MESSAGE(face->initialize(twistedRibbon(), unitSquare(), {}, false, std::acos(-1.) / 6., error), error);
  BOOST_REQUIRE_EQUAL(face->cellCount(), 40u);
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> along(-0.5, 10.5), across(-0.4, 0.4), unit(0., 1.);
  int nearSurface = 0;
  auto check = [&](const Vec3& p, int k) {
    double u = -1., v = -1., uBefore = -2., vBefore = -2.;
    const double pruned = face->distanceSqToSupport(p, u, v);
    const double before = projectionAsBefore(*face, p, uBefore, vBefore);
    BOOST_TEST_INFO("point " << k);
    BOOST_CHECK_EQUAL(std::bit_cast<std::uint64_t>(pruned), std::bit_cast<std::uint64_t>(before));
    BOOST_CHECK_EQUAL(std::bit_cast<std::uint64_t>(u), std::bit_cast<std::uint64_t>(uBefore));
    BOOST_CHECK_EQUAL(std::bit_cast<std::uint64_t>(v), std::bit_cast<std::uint64_t>(vBefore));
    nearSurface += pruned < 1e-4;
  };
  for (int k = 0; k < 3000; ++k) {
    // points near the ribbon, as a mesh's samples are, and some farther off, where a skipped cell can come before the
    // nearest one
    const double x = along(rng), angle = 4. * std::acos(-1.) * x / 10., w = across(rng);
    const double off = (k % 3 == 0 ? 0.3 : 0.003) * across(rng);
    check({x, w * std::cos(angle) - off * std::sin(angle), w * std::sin(angle) + off * std::cos(angle)}, k);
  }
  // points on and just off the walls the cells share, where two boxes tie
  const auto knots = twistedRibbon().knotsU;
  for (int k = 0; k < 2000; ++k) {
    const double knot = knots[4 + size_t(k) % 39];
    const Vec3 on = face->pointAt(knot, unit(rng));
    const double tiny = std::ldexp(across(rng), -40 - k % 12);
    check({on.xCoord + tiny, on.yCoord - tiny, on.zCoord + tiny}, 3000 + k);
  }
  // points anywhere in the ribbon's twisted box, where boxes that hold a point can come before the nearest cell
  for (int k = 0; k < 3000; ++k) {
    check({along(rng), across(rng), across(rng)}, 5000 + k);
  }
  BOOST_CHECK_GT(nearSurface, 500);
  // above a flat face, cells whose boxes tie on the same distance
  auto flat = std::make_shared<FreeFormBoundedSurface>();
  BOOST_REQUIRE_MESSAGE(flat->initialize(flatWavyFace(), unitSquare(), {}, false, std::acos(-1.) / 6., error), error);
  face = flat;
  const std::vector<double> corners = {0., 0.25, 0.5, 0.75, 1.};
  for (int k = 0; k < 200000; ++k) {
    const double height = std::ldexp(across(rng), -(k % 20));
    // half of them above the corners where four cells meet
    const Vec3 corner = flat->pointAt(corners[size_t(k / 2) % 5], corners[size_t(k / 10) % 5]);
    const Vec3 at = k % 2 == 0 ? Vec3{corner.xCoord + std::ldexp(across(rng), -30), corner.yCoord, 0.}
                               : Vec3{3.4 * unit(rng) - 0.2, 2.4 * unit(rng) - 0.1, 0.};
    check({at.xCoord, at.yCoord, 0.1 + height}, 8000 + k);
  }
}

// A face 400 cm long per unit of parameter, its trim a B-spline, must not stretch the band past it.
BOOST_AUTO_TEST_CASE(ABSplineTrimOnALongFaceKeepsItsBandInTheModelTolerance)
{
  constexpr double kScale = 400.;
  constexpr double kBand = 1.e-4;
  BSplineSurfaceData d;
  d.degreeU = d.degreeV = 1;
  d.countU = d.countV = 2;
  d.knotsU = d.knotsV = {0., 0., 1., 1.};
  d.poles = {{0., 0., 0.}, {0., kScale, 0.}, {kScale, 0., 0.}, {kScale, kScale, 0.}};
  d.weights = {1., 1., 1., 1.};
  // the top side bulges to v = 0.85 at u = 0.5
  const std::vector<Curve2D> trim = {Curve2D::makeLine({0., 0.}, {1., 0.}), Curve2D::makeLine({1., 0.}, {1., 0.8}),
                                     Curve2D::makeBSpline(2, {{1., 0.8}, {0.5, 0.9}, {0., 0.8}}, {}, {0., 0., 0., 1., 1., 1.}),
                                     Curve2D::makeLine({0., 0.8}, {0., 0.})};
  FreeFormBoundedSurface face;
  std::string error;
  BOOST_REQUIRE_MESSAGE(face.initialize(d, trim, {}, false, 0., error), error);
  BOOST_CHECK_CLOSE(face.trimRepresentationLength(), kBSplineFlatness * kScale * std::sqrt(2.), 1.e-6);
  face.setBoundaryTolerance(kBand);
  BOOST_CHECK_LE(face.trimRepresentationLength(), 0.5 * kBand * (1. + 1.e-12));
  const auto at = [&](double beyond, double above = 0.) { return Vec3{0.5 * kScale, 0.85 * kScale + beyond, above}; };
  // past the trim only the representation tolerance is accepted, off the surface the band
  BOOST_CHECK(face.containsPointOnSurface(at(0.)));
  BOOST_CHECK(face.containsPointOnSurface(at(0.2 * kBand)));
  BOOST_CHECK(face.containsPointOnSurface(at(-0.5 * kBand, 0.5 * kBand)));
  // five bands past the curve, which the old fixed flatness of 1e-5 (40 bands here) still called boundary
  BOOST_CHECK(!face.containsPointOnSurface(at(5. * kBand)));
  BOOST_CHECK(!face.containsPointOnSurface(at(30. * kBand)));
  BOOST_CHECK(face.containsPointOnSurface(at(-30. * kBand)));
}

// A face of 400 cm per unit in u but 10 in v, so past the trim the band is a 3D distance, not one in parameters.
BOOST_AUTO_TEST_CASE(PastTheTrimOfAnAnisotropicFaceTheBandIsA3DDistance)
{
  constexpr double kBand = 1.e-4;
  BSplineSurfaceData d;
  d.degreeU = d.degreeV = 1;
  d.countU = d.countV = 2;
  d.knotsU = d.knotsV = {0., 0., 1., 1.};
  d.poles = {{0., 0., 0.}, {0., 10., 0.}, {400., 0., 0.}, {400., 10., 0.}};
  d.weights = {1., 1., 1., 1.};
  const std::vector<Curve2D> trim = {Curve2D::makeLine({0., 0.}, {1., 0.}), Curve2D::makeLine({1., 0.}, {1., 0.8}),
                                     Curve2D::makeBSpline(2, {{1., 0.8}, {0.5, 0.9}, {0., 0.8}}, {}, {0., 0., 0., 1., 1., 1.}),
                                     Curve2D::makeLine({0., 0.8}, {0., 0.})};
  FreeFormBoundedSurface face;
  std::string error;
  BOOST_REQUIRE_MESSAGE(face.initialize(d, trim, {}, false, 0., error), error);
  face.setBoundaryTolerance(kBand);
  // the top side's tangent is along u at u = 0.5, so a step in v leaves it straight
  const auto at = [&](double beyond, double above) { return Vec3{200., 8.5 + beyond, above}; };
  BOOST_CHECK(face.containsPointOnSurface(at(0.5 * kBand, 0.)));
  BOOST_CHECK(face.containsPointOnSurface(at(0.9 * kBand, 0.)));
  BOOST_CHECK(face.containsPointOnSurface(at(0.6 * kBand, 0.6 * kBand)));
  BOOST_CHECK(!face.containsPointOnSurface(at(0.8 * kBand, 0.8 * kBand)));
  BOOST_CHECK(!face.containsPointOnSurface(at(1.2 * kBand, 0.)));
  BOOST_CHECK(!face.containsPointOnSurface(at(30. * kBand, 0.)));
}
