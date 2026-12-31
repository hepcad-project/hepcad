// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The mesh kernels against brute-force loops over all triangles, without ROOT.

#define BOOST_TEST_MODULE Test mesh kernels
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/MeshKernels.h"

#include "CrossedWall.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <random>

using namespace hepcad;
using namespace hepcad::mesh;

namespace
{
using P = Vec3<double>;

/// A hollow prism along z, as Fixtures.h's makeMeshPrismTube, without ROOT.
std::shared_ptr<const MeshData> prism(int sides, double rmin, double rmax, double hz, Accel accel = Accel::Bvh2)
{
  std::vector<P> v;
  std::vector<std::array<int, 3>> t;
  auto add = [&](P a, P b, P c) {
    const int i = int(v.size());
    v.push_back(a);
    v.push_back(b);
    v.push_back(c);
    t.push_back({i, i + 1, i + 2});
  };
  auto corner = [&](double r, int i, double z) {
    const double phi = 2. * M_PI * i / sides;
    return P{r * std::cos(phi), r * std::sin(phi), z};
  };
  for (int i = 0; i < sides; ++i) {
    const int j = (i + 1) % sides;
    const P oLo0 = corner(rmax, i, -hz), oLo1 = corner(rmax, j, -hz), oHi0 = corner(rmax, i, hz), oHi1 = corner(rmax, j, hz);
    const P iLo0 = corner(rmin, i, -hz), iLo1 = corner(rmin, j, -hz), iHi0 = corner(rmin, i, hz), iHi1 = corner(rmin, j, hz);
    add(oLo0, oLo1, oHi1);
    add(oLo0, oHi1, oHi0);
    add(iLo0, iHi1, iLo1);
    add(iLo0, iHi0, iHi1);
    add(oHi0, oHi1, iHi1);
    add(oHi0, iHi1, iHi0);
    add(oLo0, iLo1, oLo1);
    add(oLo0, iLo0, iLo1);
  }
  MeshBuildOptions options;
  options.accel = accel;
  return buildMesh(std::move(v), std::move(t), {}, options);
}

/// Axis-aligned cubes of half-length h around \a centres, with shared corners and outward winding.
std::shared_ptr<const MeshData> cubes(const std::vector<P>& centres, double h, Accel accel = Accel::Bvh2,
                                      float boxPad = MeshBuildOptions{}.boxPad)
{
  // corner i is at the centre plus h times (bit 0, bit 1, bit 2) mapped to -1 / +1
  static const int faces[12][3] = {{0, 4, 6}, {0, 6, 2}, {1, 3, 7}, {1, 7, 5}, {0, 1, 5}, {0, 5, 4},
                                   {2, 6, 7}, {2, 7, 3}, {0, 2, 3}, {0, 3, 1}, {4, 5, 7}, {4, 7, 6}};
  std::vector<P> v;
  std::vector<std::array<int, 3>> t;
  for (const P& c : centres) {
    const int first = int(v.size());
    for (int i = 0; i < 8; ++i) {
      v.push_back(P{c.x + ((i & 1) ? h : -h), c.y + ((i & 2) ? h : -h), c.z + ((i & 4) ? h : -h)});
    }
    for (const auto& f : faces) {
      t.push_back({first + f[0], first + f[1], first + f[2]});
    }
  }
  MeshBuildOptions options;
  options.accel = accel;
  options.boxPad = boxPad;
  return buildMesh(std::move(v), std::move(t), {}, options);
}

/// \a q moved back by \a s along the first test direction, so that its ray passes through q.
std::array<double, 3> before(const P& q, double s)
{
  const auto& d = detail::firstHitDirections()[0];
  return {q.x - s * d[0], q.y - s * d[1], q.z - s * d[2]};
}

double triangleDistance(const P& p, const P& a, const P& b, const P& c)
{
  const P ab = b - a, ac = c - a, ap = p - a;
  const double d1 = dot(ab, ap), d2 = dot(ac, ap);
  auto dist = [&](const P& q) { return std::sqrt(normSq(p - q)); };
  if (d1 <= 0 && d2 <= 0) {
    return dist(a);
  }
  const P bp = p - b;
  const double d3 = dot(ab, bp), d4 = dot(ac, bp);
  if (d3 >= 0 && d4 <= d3) {
    return dist(b);
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0 && d1 >= 0 && d3 <= 0) {
    return dist(a + ab * (d1 / (d1 - d3)));
  }
  const P cp = p - c;
  const double d5 = dot(ab, cp), d6 = dot(ac, cp);
  if (d6 >= 0 && d5 <= d6) {
    return dist(c);
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0 && d2 >= 0 && d6 <= 0) {
    return dist(a + ac * (d2 / (d2 - d6)));
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
    return dist(b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6))));
  }
  const double denom = 1. / (va + vb + vc);
  return dist(a + ab * (vb * denom) + ac * (vc * denom));
}

double bruteSafety(const MeshData& m, const P& p)
{
  double best = std::numeric_limits<double>::max();
  for (const auto& t : m.triangles) {
    best = std::min(best, triangleDistance(p, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]));
  }
  return best;
}

double bruteRay(const MeshData& m, const P& p, const P& d, bool fromInside)
{
  double best = kBig;
  for (size_t i = 0; i < m.triangles.size(); ++i) {
    const double side = dot(m.normals[i], d);
    if (fromInside ? side <= 0. : side > 0.) {
      continue;
    }
    const auto& t = m.triangles[i];
    best = std::min(best, rayTriangle(p, d, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], 0.));
  }
  return best;
}

bool bruteContains(const MeshData& m, const P& p)
{
  const P dir{1.0, 1.41421356237, 1.73205080757};
  int crossings = 0;
  for (const auto& t : m.triangles) {
    crossings += rayTriangle(p, dir, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], 0.) != std::numeric_limits<double>::infinity();
  }
  return crossings & 1;
}

void checkKernels(const MeshData& m)
{
  std::mt19937 engine(7);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long wrongContains = 0, wrongRay = 0, wrongExact = 0, overestimate = 0, wrongClass = 0;
  for (int i = 0; i < 20000; ++i) {
    const double p[3] = {m.origin[0] + 1.3 * m.half[0] * unit(engine), m.origin[1] + 1.3 * m.half[1] * unit(engine),
                         m.origin[2] + 1.3 * m.half[2] * unit(engine)};
    P d{unit(engine), unit(engine), unit(engine)};
    d = d * (1. / std::sqrt(normSq(d)));
    const double dir[3] = {d.x, d.y, d.z};
    const P pv{p[0], p[1], p[2]};
    const bool in = contains(m, p);
    wrongContains += in != (boxContains(m, p) && bruteContains(m, pv));
    const double ray = in ? distanceToOut(m, p, dir) : distanceToIn(m, p, dir, kBig);
    const double ref = bruteRay(m, pv, d, in);
    wrongRay += !(ray == ref || std::abs(ray - ref) < 1.e-9);
    const double s = bruteSafety(m, pv);
    wrongExact += std::abs(safety<false>(m, p, false) - s) > 1.e-5;
    overestimate += safety<true>(m, p, true) > s + 1.e-6;
    const PointClass c = classify(m, p, 1.e-9);
    wrongClass += c != (s <= 1.e-9 ? PointClass::Surface : in ? PointClass::Inside : PointClass::Outside);
  }
  BOOST_CHECK_EQUAL(wrongContains, 0);
  BOOST_CHECK_EQUAL(wrongRay, 0);
  BOOST_CHECK_EQUAL(wrongExact, 0);
  BOOST_CHECK_EQUAL(overestimate, 0);
  BOOST_CHECK_EQUAL(wrongClass, 0);
}

/// The answers of two meshes at the same random points and directions, compared bit for bit.
long differingAnswers(const MeshData& a, const MeshData& b)
{
  std::mt19937 engine(13);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long differ = 0;
  for (int i = 0; i < 20000; ++i) {
    const double p[3] = {a.origin[0] + 1.3 * a.half[0] * unit(engine), a.origin[1] + 1.3 * a.half[1] * unit(engine),
                         a.origin[2] + 1.3 * a.half[2] * unit(engine)};
    P d{unit(engine), unit(engine), unit(engine)};
    d = d * (1. / std::sqrt(normSq(d)));
    const double dir[3] = {d.x, d.y, d.z};
    const bool in = contains(a, p);
    differ += in != contains(b, p);
    differ += classify(a, p, 1.e-9) != classify(b, p, 1.e-9);
    differ += distanceToIn(a, p, dir, kBig) != distanceToIn(b, p, dir, kBig);
    differ += distanceToOut(a, p, dir) != distanceToOut(b, p, dir);
    differ += containsByParity(a, p) != containsByParity(b, p);
  }
  return differ;
}

/// Exits less entries of the ray from p along d over all triangles: the winding number of a closed oriented mesh.
int bruteWinding(const MeshData& m, const P& p, const P& d)
{
  int winding = 0;
  for (size_t i = 0; i < m.triangles.size(); ++i) {
    const auto& t = m.triangles[i];
    if (rayTriangle(p, d, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], 0.) !=
        std::numeric_limits<double>::infinity()) {
      winding += dot(m.normals[i], d) > 0. ? 1 : -1;
    }
  }
  return winding;
}

/// Points of the box of \a m whose contains disagrees with a positive winding number on five random rays.
long windingDisagreements(const MeshData& m, int count)
{
  std::mt19937 engine(17);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long wrong = 0;
  for (int i = 0; i < count; ++i) {
    const double p[3] = {m.origin[0] + m.half[0] * unit(engine), m.origin[1] + m.half[1] * unit(engine),
                         m.origin[2] + m.half[2] * unit(engine)};
    int votes = 0;
    for (int k = 0; k < 5; ++k) {
      P d{unit(engine), unit(engine), unit(engine)};
      d = d * (1. / std::sqrt(normSq(d)));
      votes += bruteWinding(m, P{p[0], p[1], p[2]}, d) > 0;
    }
    wrong += contains(m, p) != (votes >= 3);
  }
  return wrong;
}

std::shared_ptr<const MeshData> welded(test::WeldedMesh mesh, MeshBuildOptions options = {})
{
  return buildMesh(std::move(mesh.vertices), std::move(mesh.triangles), {}, options);
}
} // namespace

BOOST_AUTO_TEST_CASE(PrismKernelsMatchBruteForce)
{
  checkKernels(*prism(96, 5., 10., 20.));
}

BOOST_AUTO_TEST_CASE(SmallPrismKernelsMatchBruteForce)
{
  checkKernels(*prism(6, 5., 10., 20.));
}

BOOST_AUTO_TEST_CASE(ClassifyHonoursATolerancePastTheBoxPad)
{
  // a point half a tolerance above the top face of a unit cube 1 m from the origin is on the surface for any tolerance
  for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
    const auto mesh = cubes({P{100., 0., 0.}}, 0.5, accel);
    for (const double tolerance : {1.e-9, 1.e-5, 1.e-4, 1.e-2}) {
      const double above[3] = {100.1, 0.2, 0.5 + 0.5 * tolerance};
      const double below[3] = {100.1, 0.2, 0.5 - 0.5 * tolerance};
      const double clear[3] = {100.1, 0.2, 0.5 + 2. * tolerance};
      BOOST_CHECK(classify(*mesh, above, tolerance) == PointClass::Surface);
      BOOST_CHECK(classify(*mesh, below, tolerance) == PointClass::Surface);
      BOOST_CHECK(classify(*mesh, clear, tolerance) == PointClass::Outside);
    }
  }
}

BOOST_AUTO_TEST_CASE(TinyMeshKeepsItsCrossingsFromAfar)
{
  // a cube 2e-4 cm wide without a physical pad, seen from 10^10 to 10^11 of its size: the double error of the framed
  // origin exceeds the rounding pad of so small a frame, so the walk's start must keep a margin for it
  for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
    for (const P centre : {P{0., 0., 0.}, P{3000., -2000., 1000.}}) {
      const double h = 1.e-4;
      const auto mesh = cubes({centre}, h, accel, 0.f);
      std::mt19937_64 engine(29);
      std::uniform_real_distribution<double> unit(-1., 1.);
      for (const double far : {1.e6, 3.e6, 1.e7}) {
        long differ = 0;
        long hits = 0;
        for (int i = 0; i < 20000; ++i) {
          P d{unit(engine), unit(engine), unit(engine)};
          if (normSq(d) < 0.01 || normSq(d) > 1.) {
            continue;
          }
          d = d * (1. / std::sqrt(normSq(d)));
          const P target{centre.x + 0.8 * h * unit(engine), centre.y + 0.8 * h * unit(engine),
                         centre.z + 0.8 * h * unit(engine)};
          const double dir[3] = {d.x, d.y, d.z};
          const double nearStart[3] = {target.x - 4. * h * d.x, target.y - 4. * h * d.y, target.z - 4. * h * d.z};
          const double farStart[3] = {target.x - far * d.x, target.y - far * d.y, target.z - far * d.z};
          const bool nearHit = distanceToIn(*mesh, nearStart, dir, kBig) < kBig;
          hits += nearHit;
          differ += (distanceToIn(*mesh, farStart, dir, kBig) < kBig) != nearHit;
        }
        BOOST_CHECK_GT(hits, 0);
        BOOST_CHECK_MESSAGE(differ == 0, "x " << centre.x << " from " << far << " cm: " << differ << " differ");
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(StepLimitedDistancesOfAnOffsetMesh)
{
  // a cube 30 m from the origin: the step limit rejects by the box, and a reachable face is still found
  for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
    const auto mesh = cubes({P{3000., -2000., 1000.}}, 1., accel);
    const double p[3] = {2990., -2000., 1000.};
    const double d[3] = {1., 0., 0.};
    BOOST_CHECK_CLOSE(distanceToIn(*mesh, p, d, 20.), 9., 1.e-10);
    BOOST_CHECK_EQUAL(distanceToIn(*mesh, p, d, 5.), kBig);
  }
}

BOOST_AUTO_TEST_CASE(PrismVolume)
{
  const int sides = 96;
  const double area = 0.5 * sides * std::sin(2. * M_PI / sides) * (100. - 25.);
  BOOST_CHECK_CLOSE(capacity(*prism(sides, 5., 10., 20.)), area * 40., 1.e-9);
}

BOOST_AUTO_TEST_CASE(EmptyMeshAnswersWithoutCrashing)
{
  const auto m = buildMesh({}, {});
  const double p[3] = {0., 0., 0.}, d[3] = {1., 0., 0.};
  BOOST_CHECK(!contains(*m, p));
  BOOST_CHECK(classify(*m, p, 1.e-9) == PointClass::Outside);
  BOOST_CHECK_EQUAL(distanceToIn(*m, p, d, kBig), kBig);
  BOOST_CHECK_EQUAL(distanceToOut(*m, p, d), kBig);
  BOOST_CHECK_GE(safety<true>(*m, p, true), 0.);
}

BOOST_AUTO_TEST_CASE(FirstHitDirectionsAreUnitAndTheFirstPointsUp)
{
  for (const auto& d : detail::firstHitDirections()) {
    BOOST_CHECK_CLOSE(d[0] * d[0] + d[1] * d[1] + d[2] * d[2], 1., 1.e-12);
  }
  for (double c : detail::firstHitDirections()[0]) {
    BOOST_CHECK_GT(c, 0.);
  }
}

BOOST_AUTO_TEST_CASE(RaysThroughCornersAndEdgesAnswerRight)
{
  // the far cube widens the box, so that the box test does not answer the outside points
  const auto m = cubes({P{0., 0., 0.}, P{-3., -3., -3.}}, 1.);
  // leaving through a corner and through an edge: inside
  BOOST_CHECK(contains(*m, before(P{1., 1., 1.}, 0.5).data()));
  BOOST_CHECK(contains(*m, before(P{1., 1., 0.}, 0.5).data()));
  // entering through a corner and through an edge: outside
  BOOST_CHECK(!contains(*m, before(P{-1., -1., -1.}, 0.5).data()));
  BOOST_CHECK(!contains(*m, before(P{-1., -1., 0.}, 0.5).data()));
}

BOOST_AUTO_TEST_CASE(GrazingASilhouetteEdgeIsOutside)
{
  // the far cube widens the box, so that the box test does not answer
  const auto m = cubes({P{0., 0., 0.}, P{0., -3., 0.}}, 1.);
  // from below the face y = -1 the ray touches the edge x = 1, y = -1 and goes on outside
  const auto p = before(P{1., -1., 0.}, 0.5);
  BOOST_CHECK(detail::firstHitAlong(*m, p.data(), detail::firstHitDirections()[0].data()) != detail::FirstHit::Inside);
  BOOST_CHECK(!contains(*m, p.data()));
}

BOOST_AUTO_TEST_CASE(PointsNearAFaceAnswerBySide)
{
  // the far cube widens the box, so that the box test does not answer the outside point
  const auto m = cubes({P{0., 0., 0.}, P{3., 0., 0.}}, 1.);
  const double inside[3] = {1. - 1.e-9, 0.1, 0.2};
  const double insideLow[3] = {-1. + 1.e-9, 0.1, 0.2};
  const double outside[3] = {1. + 1.e-9, 0.1, 0.2};
  BOOST_CHECK(contains(*m, inside));
  BOOST_CHECK(contains(*m, insideLow));
  BOOST_CHECK(!contains(*m, outside));
}

BOOST_AUTO_TEST_CASE(OverlappingShellsAreInsideTheirOverlap)
{
  // two unit cubes overlapping in 0 <= x <= 1: every ray leaves a shell first, parity counts two crossings
  const auto m = cubes({P{0., 0., 0.}, P{1., 0., 0.}}, 1.);
  const double overlap[3] = {0.5, 0.1, 0.2};
  BOOST_CHECK(contains(*m, overlap));
  BOOST_CHECK(!containsByParity(*m, overlap));
}

BOOST_AUTO_TEST_CASE(CleanMeshNeverFallsBackToParity)
{
  const auto m = prism(96, 5., 10., 20.);
  std::mt19937 engine(11);
  std::uniform_real_distribution<double> unit(-1., 1.);
  gContainsFallbackCount = 0;
  long wrong = 0;
  for (int i = 0; i < 20000; ++i) {
    const double p[3] = {m->origin[0] + m->half[0] * unit(engine), m->origin[1] + m->half[1] * unit(engine),
                         m->origin[2] + m->half[2] * unit(engine)};
    wrong += contains(*m, p) != containsByParity(*m, p);
  }
  BOOST_CHECK_EQUAL(wrong, 0);
  BOOST_CHECK_EQUAL(gContainsFallbackCount, 0);
}

BOOST_AUTO_TEST_CASE(EmbreeIsUsedOnlyWhenAvailableAndAsked)
{
  BOOST_CHECK(prism(6, 5., 10., 20.)->embree == nullptr);
  BOOST_CHECK_EQUAL(prism(6, 5., 10., 20., Accel::Embree)->embree != nullptr, embreeAvailable());
  BOOST_CHECK(buildMesh({}, {}, {}, MeshBuildOptions{.accel = Accel::Embree})->embree == nullptr);
}

BOOST_AUTO_TEST_CASE(EmbreeAnswersEqualBvh2BitForBit)
{
  for (int sides : {6, 96}) {
    const auto bvh2 = prism(sides, 5., 10., 20.);
    const auto embree = prism(sides, 5., 10., 20., Accel::Embree);
    BOOST_CHECK_EQUAL(differingAnswers(*bvh2, *embree), 0);
  }
  const auto bvh2 = cubes({P{0., 0., 0.}, P{1., 0., 0.}, P{-3., -3., -3.}}, 1.);
  const auto embree = cubes({P{0., 0., 0.}, P{1., 0., 0.}, P{-3., -3., -3.}}, 1., Accel::Embree);
  BOOST_CHECK_EQUAL(differingAnswers(*bvh2, *embree), 0);
}

BOOST_AUTO_TEST_CASE(EmbreeKernelsMatchBruteForce)
{
  checkKernels(*prism(96, 5., 10., 20., Accel::Embree));
  checkKernels(*prism(6, 5., 10., 20., Accel::Embree));
}

BOOST_AUTO_TEST_CASE(EmbreeContainingAnswersAlike)
{
  MeshBuildOptions options;
  options.accel = Accel::Embree;
  options.embreeContaining = true;
  const auto bvh2 = prism(96, 5., 10., 20.);
  auto v = bvh2->vertices;
  auto t = bvh2->triangles;
  const auto embree = buildMesh(std::move(v), std::move(t), {}, options);
  BOOST_CHECK_EQUAL(differingAnswers(*bvh2, *embree), 0);
}

BOOST_AUTO_TEST_CASE(EmptyMeshWithEmbreeAnswersWithoutCrashing)
{
  MeshBuildOptions options;
  options.accel = Accel::Embree;
  const auto m = buildMesh({}, {}, {}, options);
  const double p[3] = {0., 0., 0.}, d[3] = {1., 0., 0.};
  BOOST_CHECK(!contains(*m, p));
  BOOST_CHECK(classify(*m, p, 1.e-9) == PointClass::Outside);
  BOOST_CHECK_EQUAL(distanceToIn(*m, p, d, kBig), kBig);
  BOOST_CHECK_EQUAL(distanceToOut(*m, p, d), kBig);
}

BOOST_AUTO_TEST_CASE(AccelNamesAndTheEnvironment)
{
  BOOST_CHECK(accelFromName("embree") == Accel::Embree);
  BOOST_CHECK(accelFromName("bvh2") == Accel::Bvh2);
  BOOST_CHECK(accelFromName("") == Accel::Bvh2);
  BOOST_CHECK(accelFromName("nonsense") == Accel::Bvh2);
  setenv("HEPCAD_MESH_ACCEL", "embree", 1);
  BOOST_CHECK(accelFromEnvironment() == Accel::Embree);
  unsetenv("HEPCAD_MESH_ACCEL");
  BOOST_CHECK(accelFromEnvironment() == Accel::Bvh2);
}

BOOST_AUTO_TEST_CASE(FarRaysAnswerAlikeOnEmbree)
{
  // origins 10^4 away aimed into the mesh, where float slabs round by more than the facet box pad
  for (int sides : {6, 96}) {
    const auto bvh2 = prism(sides, 5., 10., 20.);
    const auto embree = prism(sides, 5., 10., 20., Accel::Embree);
    std::mt19937 engine(31);
    std::uniform_real_distribution<double> unit(-1., 1.);
    long differ = 0;
    for (int i = 0; i < 20000; ++i) {
      P d{unit(engine), unit(engine), unit(engine)};
      d = d * (1. / std::sqrt(normSq(d)));
      const double target[3] = {bvh2->half[0] * unit(engine), bvh2->half[1] * unit(engine), bvh2->half[2] * unit(engine)};
      const double p[3] = {bvh2->origin[0] + target[0] - 1.e4 * d.x, bvh2->origin[1] + target[1] - 1.e4 * d.y,
                           bvh2->origin[2] + target[2] - 1.e4 * d.z};
      const double dir[3] = {d.x, d.y, d.z};
      differ += distanceToIn(*bvh2, p, dir, kBig) != distanceToIn(*embree, p, dir, kBig);
    }
    BOOST_CHECK_EQUAL(differ, 0);
  }
}

BOOST_AUTO_TEST_CASE(CrossingMeshesAreFoundAtBuild)
{
  BOOST_CHECK_GT(welded(test::crossedWall())->crossingPairs, 0);
  BOOST_CHECK_EQUAL(prism(96, 5., 10., 20.)->crossingPairs, 0);
  BOOST_CHECK_EQUAL(welded(test::crossedWall(), MeshBuildOptions{.findCrossings = false})->crossingPairs, -1);
}

BOOST_AUTO_TEST_CASE(AKnownCrossingCountReplacesTheSearch)
{
  // the converter's count is taken as given: 0 on a crossing mesh keeps the first hit, a count on a clean one the winding
  BOOST_CHECK_EQUAL(welded(test::crossedWall(), MeshBuildOptions{.knownCrossingPairs = 0})->crossingPairs, 0);
  const auto flagged = welded(test::crossedWall(), MeshBuildOptions{.knownCrossingPairs = 7});
  BOOST_CHECK_EQUAL(flagged->crossingPairs, 7);
  for (const auto& point : test::crossedWallPoints()) {
    BOOST_CHECK_MESSAGE(contains(*flagged, point.p.data()) == point.inside, point.what);
  }
  BOOST_CHECK_EQUAL(welded(test::crossedWall(), MeshBuildOptions{.findCrossings = false, .knownCrossingPairs = 3})
                      ->crossingPairs,
                    3);
}

BOOST_AUTO_TEST_CASE(CrossedWallAnswersByWinding)
{
  for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
    const auto m = welded(test::crossedWall(), MeshBuildOptions{.accel = accel});
    for (const auto& point : test::crossedWallPoints()) {
      BOOST_CHECK_MESSAGE(contains(*m, point.p.data()) == point.inside, point.what);
      const PointClass expected = point.inside ? PointClass::Inside : PointClass::Outside;
      BOOST_CHECK_MESSAGE(classify(*m, point.p.data(), 1.e-9) == expected, point.what);
    }
    BOOST_CHECK_EQUAL(windingDisagreements(*m, 20000), 0);
  }
}

BOOST_AUTO_TEST_CASE(InsidePointsOfACrossedWallHaveAnExitOnEveryRay)
{
  // a point called inside must leave along any ray, and an outside point inside the box must not be left first
  const auto m = welded(test::crossedWall());
  std::mt19937 engine(23);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long noExit = 0, inside = 0;
  for (int i = 0; i < 20000; ++i) {
    const double p[3] = {m->origin[0] + m->half[0] * unit(engine), m->origin[1] + m->half[1] * unit(engine),
                         m->origin[2] + m->half[2] * unit(engine)};
    if (!contains(*m, p)) {
      continue;
    }
    ++inside;
    P d{unit(engine), unit(engine), unit(engine)};
    d = d * (1. / std::sqrt(normSq(d)));
    const double dir[3] = {d.x, d.y, d.z};
    noExit += distanceToOut(*m, p, dir) >= kBig;
  }
  BOOST_CHECK_GT(inside, 100);
  BOOST_CHECK_EQUAL(noExit, 0);
}

BOOST_AUTO_TEST_CASE(OverlappingShellsCrossAndStayInsideTheirOverlap)
{
  const auto m = cubes({P{0., 0., 0.}, P{1., 0., 0.}}, 1.);
  BOOST_CHECK_GT(m->crossingPairs, 0);
  BOOST_CHECK_EQUAL(windingDisagreements(*m, 20000), 0);
}

BOOST_AUTO_TEST_CASE(ThinWallMeshAnswersByWinding, *boost::unit_test::label("model"))
{
  // A thin-walled part of model-01 at 0.25 mm deflection: the two faces of its 0.2 mm wall cross, e.g. triangles
  // 1111 and 2514
  auto mesh = test::readFacetsWelded(test::testModel(HEPCAD_THIN_WALL_FACETS));
  BOOST_REQUIRE_EQUAL(mesh.triangles.size(), 3936u);
  const auto probes = test::readProbes(test::testModel(HEPCAD_THIN_WALL_PROBES));
  BOOST_REQUIRE(probes.ok && probes.points.size() == 5u);
  for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
    const auto m = welded(mesh, MeshBuildOptions{.accel = accel});
    BOOST_CHECK_GT(m->crossingPairs, 0);
    for (const auto& point : probes.points) {
      BOOST_CHECK_MESSAGE(contains(*m, point.p.data()) == point.inside, point.what);
    }
    BOOST_CHECK_EQUAL(windingDisagreements(*m, 5000), 0);
  }
}

namespace
{
/// Rays from random points of the box of \a m: after DistanceToIn the point just past the hit must be inside, after
/// DistanceToOut just past the hit outside, and an entered mesh must have an exit ahead. Hits closer than 1e-6 to
/// another facet along the ray are not judged.
long rayDisagreements(const MeshData& m, int count)
{
  std::mt19937 engine(41);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long wrong = 0;
  for (int i = 0; i < count; ++i) {
    const double p[3] = {m.origin[0] + m.half[0] * unit(engine), m.origin[1] + m.half[1] * unit(engine),
                         m.origin[2] + m.half[2] * unit(engine)};
    P d{unit(engine), unit(engine), unit(engine)};
    d = d * (1. / std::sqrt(normSq(d)));
    const double dir[3] = {d.x, d.y, d.z};
    const bool in = contains(m, p);
    const double s = in ? distanceToOut(m, p, dir) : distanceToIn(m, p, dir, kBig);
    if (s >= kBig) {
      continue;
    }
    const double past[3] = {p[0] + (s + 1.e-7) * d.x, p[1] + (s + 1.e-7) * d.y, p[2] + (s + 1.e-7) * d.z};
    const double ahead = bruteRay(m, P{past[0], past[1], past[2]}, d, false);
    const double behind = bruteRay(m, P{past[0], past[1], past[2]}, d, true);
    if (std::min(ahead, behind) < 1.e-6) {
      continue;
    }
    wrong += contains(m, past) == in;
    if (!in) {
      wrong += distanceToOut(m, past, dir) >= kBig;
    }
  }
  return wrong;
}
} // namespace

BOOST_AUTO_TEST_CASE(RaysThroughACrossedWallAgreeWithContainment)
{
  for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
    BOOST_CHECK_EQUAL(rayDisagreements(*welded(test::crossedWall(), MeshBuildOptions{.accel = accel}), 20000), 0);
  }
  BOOST_CHECK_EQUAL(rayDisagreements(*prism(96, 5., 10., 20.), 20000), 0);
}

BOOST_AUTO_TEST_CASE(ThinWallMeshRaysLeaveWhatTheyEnter, *boost::unit_test::label("model"))
{
  const auto mesh = test::readFacetsWelded(test::testModel(HEPCAD_THIN_WALL_FACETS));
  BOOST_REQUIRE_EQUAL(mesh.triangles.size(), 3936u);
  const auto m = welded(mesh);
  const auto probes = test::readProbes(test::testModel(HEPCAD_THIN_WALL_PROBES));
  BOOST_REQUIRE(probes.ok && probes.rays.size() == 2u);
  for (const auto& ray : probes.rays) {
    const double in = distanceToIn(*m, ray.start.data(), ray.direction.data(), kBig);
    if (in >= kBig) {
      continue;
    }
    const double past[3] = {ray.start[0] + (in + 1.e-7) * ray.direction[0],
                            ray.start[1] + (in + 1.e-7) * ray.direction[1],
                            ray.start[2] + (in + 1.e-7) * ray.direction[2]};
    BOOST_CHECK_MESSAGE(contains(*m, past), ray.what);
    BOOST_CHECK_MESSAGE(distanceToOut(*m, past, ray.direction.data()) < kBig, ray.what);
  }
  BOOST_CHECK_EQUAL(rayDisagreements(*m, 5000), 0);
}

BOOST_AUTO_TEST_CASE(SliverFacetsCountInTheWinding)
{
  // a ray from the bore through the inner wall and out through an outer strip 5e-10 cm wide
  const double sliver = 1.e-9;
  const auto m = welded(test::crossedWall(sliver));
  BOOST_REQUIRE_GT(m->crossingPairs, 0);
  const double phi0 = M_PI, phi1 = M_PI + M_PI / 6.;
  const double f = 0.5 + 0.5 * sliver, z = 0.3;
  const P corner0{std::cos(phi0), std::sin(phi0), z}, corner1{std::cos(phi1), std::sin(phi1), z};
  const P target = corner0 + (corner1 - corner0) * f;
  const double start[3] = {0., 0., z};
  P d = target - P{start[0], start[1], start[2]};
  const double length = std::sqrt(normSq(d));
  d = d * (1. / length);
  const double dir[3] = {d.x, d.y, d.z};
  BOOST_REQUIRE(!contains(*m, start));
  const double in = distanceToIn(*m, start, dir, kBig);
  BOOST_REQUIRE_LT(in, kBig);
  const double wall[3] = {start[0] + (in + 0.005) * d.x, start[1] + (in + 0.005) * d.y, start[2] + (in + 0.005) * d.z};
  BOOST_CHECK(contains(*m, wall));
  BOOST_CHECK_CLOSE(in + 0.005 + distanceToOut(*m, wall, dir), length, 1.e-6);
}
