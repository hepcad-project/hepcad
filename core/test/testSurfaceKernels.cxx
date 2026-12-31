// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The surface kernels on a box: closed-form answers, BVH equal to loop, and the empty data.

#define BOOST_TEST_MODULE Test surface kernels
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/SurfaceKernels.h"

#include "SurfaceFixtures.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <vector>

using namespace hepcad;
using namespace hepcad::surface;

namespace
{
/// The answers of two data objects at the same points and directions, compared bit for bit.
long differingAnswers(const SurfaceData& a, const SurfaceData& b, const std::vector<std::array<double, 6>>& rays)
{
  long differ = 0;
  for (const auto& ray : rays) {
    const double* p = ray.data();
    const double* d = ray.data() + 3;
    const PointClass where = classify(a, p);
    differ += where != classify(b, p);
    differ += distanceToIn(a, p, d, kBig) != distanceToIn(b, p, d, kBig);
    differ += distanceToOut(a, p, d, kBig) != distanceToOut(b, p, d, kBig);
    differ += containsAlongDirection(a, p, d) != containsAlongDirection(b, p, d);
  }
  return differ;
}

/// Random points within \a reach of the origin with random unit directions.
std::vector<std::array<double, 6>> randomRays(double reach, unsigned seed, int count)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  std::vector<std::array<double, 6>> rays;
  for (int i = 0; i < count; ++i) {
    std::array<double, 6> ray{reach * unit(engine), reach * unit(engine), reach * unit(engine),
                              unit(engine),         unit(engine),         unit(engine)};
    const double len = std::sqrt(ray[3] * ray[3] + ray[4] * ray[4] + ray[5] * ray[5]);
    for (int k = 3; k < 6; ++k) {
      ray[k] /= len;
    }
    rays.push_back(ray);
  }
  return rays;
}

std::shared_ptr<SurfaceData> boxData(Accel accel, bool containing = false)
{
  SurfaceBuildOptions options;
  options.accel = accel;
  options.embreeContaining = containing;
  return buildSurfaceData(test::makeCoreBox(10., 20., 30.), 0., options);
}
} // namespace

BOOST_AUTO_TEST_CASE(BoxAnswersInClosedForm)
{
  const auto data = buildSurfaceData(test::makeCoreBox(10., 20., 30.), 0.);
  const double centre[3] = {0., 0., 0.}, far[3] = {100., 0., 0.}, onFace[3] = {10., 0., 0.};
  const double start[3] = {-50., 1., 2.}, x[3] = {1., 0., 0.}, y[3] = {0., 1., 0.};
  BOOST_CHECK(classify(*data, centre) == PointClass::Inside);
  BOOST_CHECK(classify(*data, far) == PointClass::Outside);
  BOOST_CHECK(classify(*data, onFace) == PointClass::Surface);
  BOOST_CHECK_CLOSE(distanceToIn(*data, start, x, kBig), 40., 1.e-12);
  BOOST_CHECK_CLOSE(distanceToOut(*data, centre, y, kBig), 20., 1.e-12);
  BOOST_CHECK_CLOSE(safety(*data, centre, false), 10., 1.e-12);
  BOOST_CHECK_LE(safety(*data, far, true), safety(*data, far, false));
  BOOST_CHECK_GT(safety(*data, far, true), 0.);
  double n[3];
  normal(*data, onFace, x, n);
  BOOST_CHECK_CLOSE(n[0], 1., 1.e-12);
  BOOST_CHECK_CLOSE(capacity(*data), 48000., 1.e-9);
}

BOOST_AUTO_TEST_CASE(BvhEqualsLoopBitForBit)
{
  const auto data = buildSurfaceData(test::makeCoreBox(10., 20., 30.), 0.);
  std::mt19937 engine(7);
  std::uniform_real_distribution<double> unit(-1., 1.);
  for (int i = 0; i < 5000; ++i) {
    double p[3] = {40. * unit(engine), 40. * unit(engine), 40. * unit(engine)};
    double d[3] = {unit(engine), unit(engine), unit(engine)};
    const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& c : d) {
      c /= len;
    }
    BOOST_CHECK_EQUAL(classify(*data, p) != PointClass::Outside, containsLoop(*data, p));
    BOOST_CHECK_EQUAL(safety(*data, p, false), safetyLoop(*data, p));
    BOOST_CHECK_EQUAL(distanceToIn(*data, p, d, kBig), distanceToInLoop(*data, p, d, kBig));
  }
}

BOOST_AUTO_TEST_CASE(EmptyDataAnswersWithoutCrashing)
{
  const auto data = buildSurfaceData({}, 0.);
  const double p[3] = {1., 2., 3.}, d[3] = {1., 0., 0.};
  BOOST_CHECK(classify(*data, p) == PointClass::Outside);
  BOOST_CHECK_EQUAL(distanceToIn(*data, p, d, kBig), kBig);
  BOOST_CHECK_EQUAL(distanceToOut(*data, p, d, kBig), kBig);
  BOOST_CHECK_EQUAL(safety(*data, p, true), kBig);
  BOOST_CHECK_EQUAL(capacity(*data), 0.);
  double n[3];
  normal(*data, p, d, n);
  BOOST_CHECK_EQUAL(n[0], 1.);
  BOOST_CHECK_EQUAL(countRayCandidates(*data, p, d), -1);
}

BOOST_AUTO_TEST_CASE(EmbreeIsUsedOnlyWhenAvailableAndAsked)
{
  BOOST_CHECK(boxData(Accel::Bvh2)->embree == nullptr);
  BOOST_CHECK_EQUAL(boxData(Accel::Embree)->embree != nullptr, embreeAvailable());
  SurfaceBuildOptions options;
  options.accel = Accel::Embree;
  BOOST_CHECK(buildSurfaceData({}, 0., options)->embree == nullptr);
}

BOOST_AUTO_TEST_CASE(EmbreeAnswersEqualBvh2BitForBit)
{
  BOOST_CHECK_EQUAL(differingAnswers(*boxData(Accel::Bvh2), *boxData(Accel::Embree), randomRays(40., 17, 20000)), 0);
}

BOOST_AUTO_TEST_CASE(EmbreeContainingAnswersAlike)
{
  BOOST_CHECK_EQUAL(differingAnswers(*boxData(Accel::Bvh2), *boxData(Accel::Embree, true), randomRays(40., 18, 20000)),
                    0);
}

BOOST_AUTO_TEST_CASE(FarRaysAnswerAlikeOnEmbree)
{
  // origins 10^4 cm away aimed into the box, where float slabs round by more than the box tolerance
  auto rays = randomRays(30., 19, 20000);
  for (auto& ray : rays) {
    for (int k = 0; k < 3; ++k) {
      ray[k] -= 1.e4 * ray[k + 3];
    }
  }
  BOOST_CHECK_EQUAL(differingAnswers(*boxData(Accel::Bvh2), *boxData(Accel::Embree), rays), 0);
}

BOOST_AUTO_TEST_CASE(GrazingRaysThroughEdgesAnswerAlike)
{
  // rays aimed exactly at points on the box's edges and corners, where two faces' hits form one cluster
  std::mt19937 engine(20);
  std::uniform_real_distribution<double> unit(-1., 1.);
  const double h[3] = {10., 20., 30.};
  std::vector<std::array<double, 6>> rays;
  for (int i = 0; i < 20000; ++i) {
    double target[3];
    const int along = i % 3; // the coordinate that runs along the edge
    for (int k = 0; k < 3; ++k) {
      target[k] = k == along ? h[k] * unit(engine) : (unit(engine) < 0. ? -h[k] : h[k]);
    }
    if (i % 7 == 0) {
      target[along] = unit(engine) < 0. ? -h[along] : h[along]; // a corner
    }
    std::array<double, 6> ray{0., 0., 0., unit(engine), unit(engine), unit(engine)};
    const double len = std::sqrt(ray[3] * ray[3] + ray[4] * ray[4] + ray[5] * ray[5]);
    for (int k = 0; k < 3; ++k) {
      ray[k + 3] /= len;
      ray[k] = target[k] - 50. * ray[k + 3];
    }
    rays.push_back(ray);
  }
  BOOST_CHECK_EQUAL(differingAnswers(*boxData(Accel::Bvh2), *boxData(Accel::Embree), rays), 0);
}

BOOST_AUTO_TEST_CASE(EmptyDataWithEmbreeAnswersWithoutCrashing)
{
  SurfaceBuildOptions options;
  options.accel = Accel::Embree;
  const auto data = buildSurfaceData({}, 0., options);
  const double p[3] = {1., 2., 3.}, d[3] = {1., 0., 0.};
  BOOST_CHECK(classify(*data, p) == PointClass::Outside);
  BOOST_CHECK_EQUAL(distanceToIn(*data, p, d, kBig), kBig);
  BOOST_CHECK_EQUAL(distanceToOut(*data, p, d, kBig), kBig);
}

BOOST_AUTO_TEST_CASE(AccelFromEnvironmentReadsTheNamedVariable)
{
  unsetenv("HEPCAD_MESH_ACCEL");
  setenv("HEPCAD_SURFACE_ACCEL", "embree", 1);
  BOOST_CHECK(accelFromEnvironment("HEPCAD_SURFACE_ACCEL") == Accel::Embree);
  BOOST_CHECK(accelFromEnvironment() == Accel::Bvh2);
  unsetenv("HEPCAD_SURFACE_ACCEL");
  BOOST_CHECK(accelFromEnvironment("HEPCAD_SURFACE_ACCEL") == Accel::Bvh2);
}

BOOST_AUTO_TEST_CASE(PrunedSearchKeepsFarClusterPartners)
{
  // a 50 um slab seen from 0.5-2 10^5 cm: from the advanced origin its faces are two clusters, as the loop sees them
  for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
    SurfaceBuildOptions options;
    options.accel = accel;
    const auto data = buildSurfaceData(test::makeCoreBox(10., 10., 2.5e-3), 0., options);
    std::mt19937 engine(60);
    std::uniform_real_distribution<double> unit(-1., 1.);
    long differ = 0;
    for (int i = 0; i < 2000; ++i) {
      const double p[3] = {9. * unit(engine), 9. * unit(engine), 1.25e5 + 7.5e4 * unit(engine)};
      const double d[3] = {0., 0., -1.};
      differ += distanceToIn(*data, p, d, kBig) != distanceToInLoop(*data, p, d, kBig);
    }
    BOOST_CHECK_EQUAL(differ, 0);
  }
}

BOOST_AUTO_TEST_CASE(CoverBoxesArePaddedRelativeToTheSolid)
{
  // rays 1e-4 cm outside and inside the top face of a 1 cm box, at the origin and 30 m away: the pad is 16 E 2^-24
  // plus twice the band, so only the faces a ray crosses are candidates
  for (const Vec3 centre : {Vec3{0., 0., 0.}, Vec3{3000., -2000., 1000.}}) {
    for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
      SurfaceBuildOptions options;
      options.accel = accel;
      const auto data = buildSurfaceData(test::makeCoreBox(0.5, 0.5, 0.5, -1, centre), 0., options);
      const double p[3] = {centre.xCoord - 2., centre.yCoord, centre.zCoord + 0.5 + 1.e-4};
      const double d[3] = {1., 0., 0.};
      BOOST_CHECK_EQUAL(countRayCandidates(*data, p, d), 0);
      const double inside[3] = {centre.xCoord - 2., centre.yCoord, centre.zCoord + 0.5 - 1.e-4};
      BOOST_CHECK_EQUAL(countRayCandidates(*data, inside, d), 2);
    }
  }
}

BOOST_AUTO_TEST_CASE(ARebuildWithAnotherToleranceLeavesEarlierDataAlone)
{
  // surfaces are shared: a later build with a wider model tolerance must not widen the bands that an earlier build's
  // boxes were padded for, and must not change its answers; the surfaces keep the first build's band
  const SurfaceList surfaces = test::makeCoreBox(10., 20., 30.);
  const auto first = buildSurfaceData(surfaces, 0.);
  const auto rays = randomRays(31., 37, 20000);
  std::vector<double> before;
  for (const auto& ray : rays) {
    before.push_back(distanceToIn(*first, ray.data(), ray.data() + 3, kBig));
    before.push_back(double(int(classify(*first, ray.data()))));
  }
  const auto second = buildSurfaceData(surfaces, 1.e-3);
  for (size_t i = 0; i < first->surfaces.size(); ++i) {
    BOOST_CHECK_EQUAL(first->surfaces[i]->boundaryTolerance(), kTolerance);
    BOOST_CHECK_EQUAL(second->surfaces[i]->boundaryTolerance(), kTolerance);
  }
  long differ = 0;
  for (size_t i = 0; i < rays.size(); ++i) {
    differ += distanceToIn(*first, rays[i].data(), rays[i].data() + 3, kBig) != before[2 * i];
    differ += double(int(classify(*first, rays[i].data()))) != before[2 * i + 1];
  }
  BOOST_CHECK_EQUAL(differ, 0);
  // both builds share the surfaces
  BOOST_CHECK(second->surfaces[0] == first->surfaces[0]);
}

BOOST_AUTO_TEST_CASE(SplineTrimBandIsInsideTheBoxPad)
{
  // a plane trimmed by an arc and a B-spline, built with a band of 1e-4 cm: hits up to the band past the curve lie
  // past the cover box, so rays there must still visit the patch; the band check may then drop the crossing
  for (const Vec3 centre : {Vec3{0., 0., 0.}, Vec3{3000., -2000., 1000.}}) {
    for (Accel accel : {Accel::Bvh2, Accel::Embree}) {
      auto plane = std::make_shared<CurvedPlanarBoundedSurface>();
      std::string error;
      BOOST_REQUIRE(plane->initialize(
        centre, {1., 0., 0.}, {0., 1., 0.},
        {Curve2D::makeArc({0., 0.}, 3., 0., kPi),
         Curve2D::makeBSpline(2, {{-3., 0.}, {0., -1.}, {3., 0.}}, {}, {0., 0., 0., 1., 1., 1.})},
        {}, error));
      SurfaceBuildOptions options;
      options.accel = accel;
      constexpr double kBand = 1.e-4;
      const auto data = buildSurfaceData({plane}, kBand, options);
      const double reach = 0.9 * kBand;
      std::mt19937 engine(61);
      std::uniform_real_distribution<double> unit(0., 1.);
      long differ = 0;
      long hits = 0;
      long missed = 0;
      for (int i = 0; i < 2000; ++i) {
        const double side = i % 2 == 0 ? 1. : -1.;
        const double p[3] = {centre.xCoord + side * (3. + reach * unit(engine)), centre.yCoord - reach * unit(engine),
                             centre.zCoord + 1.};
        const double d[3] = {0., 0., -1.};
        const double loop = distanceToInLoop(*data, p, d, kBig);
        differ += distanceToIn(*data, p, d, kBig) != loop;
        std::vector<RayHit> patchHits;
        plane->appendIntersections({p[0], p[1], p[2]}, {d[0], d[1], d[2]}, 0., kBig, patchHits);
        if (!patchHits.empty() && !patchHits[0].outsideTrim) {
          ++hits;
          bool visited = false;
          visitRayCandidates(*data, {p[0], p[1], p[2]}, {d[0], d[1], d[2]}, [&](const BoundedSurface&) { visited = true; });
          missed += !visited;
        }
      }
      BOOST_CHECK_GT(hits, 0);
      BOOST_CHECK_EQUAL(missed, 0);
      BOOST_CHECK_EQUAL(differ, 0);
    }
  }
}

BOOST_AUTO_TEST_CASE(FirstHitDecidesClassifyOnAReliableSolid)
{
  const auto data = boxData(Accel::Bvh2);
  BOOST_REQUIRE(data->reliable);
  const long long decided = gContainsFirstHitCount;
  const long long fallbacks = gContainsFallbackCount;
  for (const auto& ray : randomRays(40., 11, 5000)) {
    BOOST_CHECK_EQUAL(classify(*data, ray.data()) != PointClass::Outside, containsLoop(*data, ray.data()));
  }
  BOOST_CHECK_GT(gContainsFirstHitCount - decided, 400); // about 9 % of the points lie in the box
  BOOST_CHECK_EQUAL(gContainsFallbackCount - fallbacks, 0);
}

BOOST_AUTO_TEST_CASE(FirstHitAnswersNearEveryFace)
{
  const auto data = boxData(Accel::Bvh2);
  const double half[3] = {10., 20., 30.};
  std::mt19937 engine(13);
  std::uniform_real_distribution<double> unit(-0.9, 0.9);
  for (int axis = 0; axis < 3; ++axis) {
    for (double side : {-1., 1.}) {
      for (double offset : {-1.e-3, -1.e-7, -1.e-8, -2.e-9, 2.e-9, 1.e-8, 1.e-7, 1.e-3}) {
        for (int i = 0; i < 50; ++i) {
          double p[3] = {half[0] * unit(engine), half[1] * unit(engine), half[2] * unit(engine)};
          p[axis] = side * (half[axis] + offset);
          const PointClass expected = offset < 0. ? PointClass::Inside : PointClass::Outside;
          BOOST_CHECK(classify(*data, p) == expected);
        }
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(FirstHitThroughAnEdgeTriesTheNextDirection)
{
  const auto data = boxData(Accel::Bvh2);
  // a point inside whose first ray leaves through the edge x = 10, y = 20
  const Vec3& d = detail::containsTestDirection();
  const double p[3] = {10. - 5. * d.xCoord, 20. - 5. * d.yCoord, -5. * d.zCoord};
  const long long retries = gContainsRetryCount;
  const long long fallbacks = gContainsFallbackCount;
  BOOST_CHECK(classify(*data, p) == PointClass::Inside);
  BOOST_CHECK_GT(gContainsRetryCount - retries, 0);
  BOOST_CHECK_EQUAL(gContainsFallbackCount - fallbacks, 0);
}

BOOST_AUTO_TEST_CASE(UnreliableSolidOrSwitchKeepsParity)
{
  const auto open = buildSurfaceData(test::makeCoreBox(10., 20., 30., 0), 0.);
  BOOST_REQUIRE(!open->reliable);
  const auto closed = boxData(Accel::Bvh2);
  const double centre[3] = {1., 2., 3.};
  const long long decided = gContainsFirstHitCount;
  classify(*open, centre);
  gFirstHitContainment = false;
  BOOST_CHECK(classify(*closed, centre) == PointClass::Inside);
  gFirstHitContainment = true;
  BOOST_CHECK_EQUAL(gContainsFirstHitCount - decided, 0);
}

BOOST_AUTO_TEST_CASE(FirstHitEqualsParityOnEmbree)
{
  if (!embreeAvailable()) {
    BOOST_TEST_MESSAGE("no Embree in this build: nothing to compare");
    return;
  }
  const auto bvh2 = boxData(Accel::Bvh2);
  const auto embree = boxData(Accel::Embree, true);
  for (const auto& ray : randomRays(40., 17, 3000)) {
    BOOST_CHECK(classify(*bvh2, ray.data()) == classify(*embree, ray.data()));
  }
}

namespace
{
/// A sphere of \a radius at the origin; \a innerWall turns its normals inwards.
std::shared_ptr<BoundedSurface> sphereSurface(double radius, bool innerWall)
{
  auto sphere = std::make_shared<SphericalBoundedSurface>();
  std::string error;
  BOOST_REQUIRE(sphere->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, radius, 0., kPi, 0., kTwoPi, innerWall, error));
  return sphere;
}

/// Points of the shell between radii 5 and 10, in directions skew to the axes.
std::vector<std::array<double, 3>> shellPoints()
{
  std::vector<std::array<double, 3>> points;
  for (const auto& ray : randomRays(1., 23, 40)) {
    for (double r : {6., 7., 8., 9.}) {
      points.push_back({r * ray[3], r * ray[4], r * ray[5]});
    }
  }
  return points;
}
} // namespace

BOOST_AUTO_TEST_CASE(OutwardSolidsAreRecognised)
{
  BOOST_CHECK(boxData(Accel::Bvh2)->outwardOriented);
  const auto shell = buildSurfaceData({sphereSurface(10., false), sphereSurface(5., true)}, 0.);
  BOOST_REQUIRE(shell->reliable);
  BOOST_CHECK(shell->outwardOriented);
  for (const auto& p : shellPoints()) {
    BOOST_CHECK(classify(*shell, p.data()) == PointClass::Inside);
  }
}

BOOST_AUTO_TEST_CASE(ReversedCavityKeepsParity)
{
  // the cavity's normals point into the material; the closure check cannot see it, since a full sphere has no edges
  const auto shell = buildSurfaceData({sphereSurface(10., false), sphereSurface(5., false)}, 0.);
  BOOST_REQUIRE(shell->reliable);
  BOOST_CHECK(!shell->outwardOriented);
  for (const auto& p : shellPoints()) {
    BOOST_CHECK(classify(*shell, p.data()) == PointClass::Inside);
  }
  const double cavity[3] = {1., 2., 3.};
  BOOST_CHECK(classify(*shell, cavity) == PointClass::Outside);
}

BOOST_AUTO_TEST_CASE(InsideOutSolidKeepsParity)
{
  const auto ball = buildSurfaceData({sphereSurface(10., true)}, 0.);
  BOOST_REQUIRE(ball->reliable);
  BOOST_CHECK(!ball->outwardOriented);
  const double centre[3] = {1., 2., 3.};
  BOOST_CHECK(classify(*ball, centre) == PointClass::Inside);
}

BOOST_AUTO_TEST_CASE(ShellsFollowSharedEdges)
{
  // two boxes whose faces share identified edges only within each box, chained face to face
  SurfaceList surfaces = test::makeCoreBox(1., 2., 3.);
  for (const auto& face : test::makeCoreBox(1., 2., 3.)) {
    surfaces.push_back(face);
  }
  for (uint32_t index = 0; index < surfaces.size(); ++index) {
    const uint32_t box = index / 6;
    const uint32_t face = index % 6;
    surfaces[index]->setBoundaryEdges({{100 * box + face, false, false, false}, {100 * box + (face + 1) % 6, true, false, false}});
  }
  const auto data = buildSurfaceData(surfaces, 0.);
  BOOST_REQUIRE(data->closure.edgeIdentityAvailable);
  const auto shell = detail::shellOfSurface(*data);
  for (size_t index = 0; index < 12; ++index) {
    BOOST_CHECK_EQUAL(shell[index], shell[index < 6 ? 0 : 6]);
  }
  BOOST_CHECK_NE(shell[0], shell[6]);
}

namespace
{
/// The box 10 x 20 x 30 whose top face stops \a gap short of the face x = 10, built at \a modelTolerance.
std::shared_ptr<SurfaceData> boxWithSeamGap(double gap, double modelTolerance)
{
  SurfaceList surfaces = test::makeCoreBox(10., 20., 30.);
  auto top = std::make_shared<PlanarBoundedSurface>();
  std::string error;
  BOOST_REQUIRE(top->initialize({-10., -20., 30.}, {1., 0., 0.}, {0., 1., 0.},
                                {{0., 0.}, {20. - gap, 0.}, {20. - gap, 40.}, {0., 40.}}, {}, error));
  surfaces[4] = top;
  return buildSurfaceData(surfaces, modelTolerance);
}

/// An inside point whose test ray leaves through the gap is inside, through the BVH and the loop.
void checkSeamGapIsReaimed(double gap, double modelTolerance)
{
  const auto data = boxWithSeamGap(gap, modelTolerance);
  BOOST_REQUIRE(data->reliable && data->outwardOriented);
  const Vec3& d = detail::containsTestDirection();
  const Vec3 throughGap = Vec3{10. - 0.5 * gap, 0., 30.} - d * 5.;
  const double p[3] = {throughGap.xCoord, throughGap.yCoord, throughGap.zCoord};
  BOOST_CHECK(detail::containsByParity(*data, throughGap, true));
  BOOST_CHECK(detail::containsByParity(*data, throughGap, false));
  BOOST_CHECK(classify(*data, p) == PointClass::Inside);
}
} // namespace

BOOST_AUTO_TEST_CASE(RayThroughASeamGapWithinTheModelToleranceIsReaimed)
{
  checkSeamGapIsReaimed(3.e-4, 5.e-4);
}

BOOST_AUTO_TEST_CASE(SeamGapWiderThanTheBoxPaddingIsReaimedThroughTheBvh)
{
  checkSeamGapIsReaimed(1.e-2, 1.2e-2);
}

BOOST_AUTO_TEST_CASE(ExitThroughASeamGapWithinTheModelToleranceIsFound)
{
  // A ray leaves through the seam gap, crossing both faces' planes just outside their trims
  const auto data = boxWithSeamGap(3.e-4, 5.e-4);
  const Vec3 direction = normalized({1., 0., 0.1});
  const Vec3 start{-1.5e-4, 0., 29.};
  const double p[3] = {start.xCoord, start.yCoord, start.zCoord};
  const double d[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
  const double expected = 1. / direction.zCoord;
  BOOST_CHECK_CLOSE(detail::nearestCrossing<false>(*data, start, direction, kBig), expected, 1.e-6);
  BOOST_CHECK_CLOSE(distanceToOutLoop(*data, p, d, kBig), expected, 1.e-6);
}

BOOST_AUTO_TEST_CASE(SolidWithoutOrientationEvidenceKeepsParity)
{
  // an inside-out box (the faces of makeCoreBox with their axes swapped) with a band so wide that every probe
  // ray crosses a face within it
  struct Face {
    Vec3 origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{10., -20., -30.}, {0., 1., 0.}, {0., 0., 1.}, 40., 60.},
                         {{-10., -20., -30.}, {0., 0., 1.}, {0., 1., 0.}, 60., 40.},
                         {{-10., 20., -30.}, {0., 0., 1.}, {1., 0., 0.}, 60., 20.},
                         {{-10., -20., -30.}, {1., 0., 0.}, {0., 0., 1.}, 20., 60.},
                         {{-10., -20., 30.}, {1., 0., 0.}, {0., 1., 0.}, 20., 40.},
                         {{-10., -20., -30.}, {0., 1., 0.}, {1., 0., 0.}, 40., 20.}};
  SurfaceList surfaces;
  for (const auto& f : faces) {
    auto flipped = std::make_shared<PlanarBoundedSurface>();
    std::string error;
    BOOST_REQUIRE(flipped->initialize(f.origin, f.axisV, f.axisU,
                                      {{0., 0.}, {f.extentV, 0.}, {f.extentV, f.extentU}, {0., f.extentU}}, {}, error));
    surfaces.push_back(flipped);
  }
  const auto data = buildSurfaceData(surfaces, 9.);
  BOOST_REQUIRE(data->reliable);
  BOOST_CHECK(!data->outwardOriented);
}

BOOST_AUTO_TEST_CASE(RayPassingJustOutsideAConvexEdgeDoesNotEnter)
{
  // a ray along y that passes 3e-4 beyond the edge x = 10, z = 30 of the box, inside a model tolerance of 5e-4
  const auto data = buildSurfaceData(test::makeCoreBox(10., 20., 30.), 5.e-4);
  const double start[3] = {10. + 3.e-4, -25., 30. - 1.e-5};
  const double outward[3] = {0., 1., 0.};
  BOOST_CHECK_EQUAL(distanceToIn(*data, start, outward, kBig), kBig);
  BOOST_CHECK_EQUAL(distanceToInLoop(*data, start, outward, kBig), kBig);
}

namespace
{
/// A box of half-size \a half at \a centre with a torus cavity of radii \a major, \a minor around its centre.
std::shared_ptr<SurfaceData> boxWithTorusCavity(double half, double major, double minor, const Vec3& centre = {})
{
  std::string error;
  auto torus = std::make_shared<TorusBoundedSurface>();
  BOOST_REQUIRE_MESSAGE(torus->initialize(centre, {0., 0., 1.}, {1., 0., 0.}, major, minor, 0., kTwoPi, 0., kTwoPi,
                                          true, error),
                        error);
  SurfaceList faces = test::makeCoreBox(half, half, half, -1, centre);
  faces.push_back(torus);
  return buildSurfaceData(faces, 1e-6);
}
} // namespace

// A small torus in a large part: its crossings from far inside the part equal the torus solved alone (review B3).
BOOST_AUTO_TEST_CASE(ATorusInALargePartKeepsItsPrecision)
{
  const double major = 2., minor = 0.5;
  std::string error;
  auto alone = std::make_shared<TorusBoundedSurface>();
  BOOST_REQUIRE(alone->initialize({}, {0., 0., 1.}, {1., 0., 0.}, major, minor, 0., kTwoPi, 0., kTwoPi, false, error));
  SurfaceList single{alone};
  const auto reference = buildSurfaceData(single, 1e-6);
  for (double half : {200., 1000., 2000.}) {
    const auto data = boxWithTorusCavity(half, major, minor);
    std::mt19937_64 rng(5);
    std::uniform_real_distribution<double> unit(-1., 1.);
    long rays = 0, wrong = 0;
    for (int k = 0; k < 3000; ++k) {
      const Vec3 target{(major + 0.3 * minor) * unit(rng), (major + 0.3 * minor) * unit(rng), 0.8 * minor * unit(rng)};
      const Vec3 d = normalized({unit(rng), unit(rng), unit(rng)});
      const Vec3 origin = target - d * (0.9 * half * (0.5 + 0.5 * std::abs(unit(rng))));
      if (std::abs(origin.xCoord) > half || std::abs(origin.yCoord) > half || std::abs(origin.zCoord) > half) {
        continue;
      }
      const double p[3] = {origin.xCoord, origin.yCoord, origin.zCoord}, v[3] = {d.xCoord, d.yCoord, d.zCoord};
      const double torusEntry = distanceToIn(*reference, p, v, kBig);
      if (torusEntry >= kBig) {
        continue;
      }
      ++rays;
      wrong += std::abs(distanceToOut(*data, p, v, kBig) - torusEntry) > 1e-12 * std::max(1., torusEntry);
    }
    BOOST_TEST(rays > 1000);
    BOOST_TEST(wrong == 0, "half " << half << ": " << wrong << " of " << rays);
  }
}

// Rays nearly parallel to the axis close to the apex: the mirror-nappe root must not cancel the real one (review B5).
// From origins at about the cone's own size: the root error grows as L^2 eps / rho, so 2e-9 holds for L <= 1.
BOOST_AUTO_TEST_CASE(ARayNearTheConeApexKeepsItsCrossing)
{
  std::string error;
  ConicalBoundedSurface cone; // apex at the origin, slope 1, height in [0, 1]
  BOOST_REQUIRE(cone.initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 0., 1., 0., 1., 0., kTwoPi, false, error));
  for (double rho : {1e-3, 1e-7, 6e-8, 4e-8, 2e-8}) {
    for (double length : {0.5, 1.}) {
      std::vector<RayHit> hits;
      cone.appendIntersections({rho, 0., -length}, {0., 0., 1.}, 0., 1e30, hits);
      BOOST_TEST_REQUIRE(hits.size() == 1u, "rho " << rho << " length " << length);
      BOOST_TEST(std::abs(hits[0].distance - (length + rho)) < 2e-9, "rho " << rho << " length " << length);
    }
  }
}

// A spindle torus (major radius below minor) is refused; a horn torus (equal radii) is kept (review B4).
BOOST_AUTO_TEST_CASE(ASpindleTorusIsRefusedAndAHornTorusKept)
{
  std::string error;
  TorusBoundedSurface spindle, horn;
  BOOST_TEST(!spindle.initialize({}, {0., 0., 1.}, {1., 0., 0.}, 0.5, 1., 0., kTwoPi, 0., kTwoPi, false, error));
  BOOST_TEST(error.find("spindle") != std::string::npos);
  BOOST_TEST(horn.initialize({}, {0., 0., 1.}, {1., 0., 0.}, 1., 1., 0., kTwoPi, 0., kTwoPi, false, error));
}

namespace
{
/// A ray in a torus's local frame (centre at the origin, axis z), with a unit direction.
struct LocalRay {
  Vec3 origin;
  Vec3 direction;
};

/// The signed distance of the ray's point at \a t from the torus, in long double: |(rho - R, z)| - r.
long double meridianDistance(const LocalRay& ray, long double t, long double major, long double minor)
{
  const long double x = ray.origin.xCoord + t * ray.direction.xCoord;
  const long double y = ray.origin.yCoord + t * ray.direction.yCoord;
  const long double z = ray.origin.zCoord + t * ray.direction.zCoord;
  return std::hypot(std::hypot(x, y) - major, z) - minor;
}

/// The ray's crossings of the torus on [0, length]: sign changes of the meridian distance, stepped by its value (it is
/// 1-Lipschitz) but at least \a step, then bisected. Pairs closer than \a step are grazes and may be missed.
std::vector<long double> torusCrossings(const LocalRay& ray, long double major, long double minor, long double length,
                                        long double step)
{
  std::vector<long double> crossings;
  long double t = 0., value = meridianDistance(ray, t, major, minor);
  while (t < length) {
    const long double next = std::min(length, t + std::max(0.99L * std::abs(value), step));
    const long double nextValue = meridianDistance(ray, next, major, minor);
    if ((value < 0.) != (nextValue < 0.)) {
      long double lower = t, upper = next, atLower = value;
      for (int iteration = 0; iteration < 200 && upper - lower > 0.; ++iteration) {
        const long double middle = 0.5L * (lower + upper), atMiddle = meridianDistance(ray, middle, major, minor);
        if ((atMiddle < 0.) == (atLower < 0.)) {
          lower = middle;
          atLower = atMiddle;
        } else {
          upper = middle;
        }
      }
      crossings.push_back(0.5L * (lower + upper));
    }
    t = next;
    value = nextValue;
  }
  return crossings;
}

/// Ghost hits (off the surface) and missed crossings of a whole torus along one ray, against torusCrossings.
struct TorusRayErrors {
  int ghosts = 0;
  int misses = 0;
};

TorusRayErrors torusRayErrors(const TorusBoundedSurface& torus, const LocalRay& ray, double major, double minor,
                              double length)
{
  std::vector<RayHit> hits;
  torus.appendIntersections(ray.origin, ray.direction, 0., length, hits);
  TorusRayErrors errors;
  const double surfaceTolerance = kTolerance * std::max(1., major + minor);
  for (const auto& hit : hits) {
    errors.ghosts += std::abs(meridianDistance(ray, hit.distance, major, minor)) > surfaceTolerance;
  }
  const auto crossings = torusCrossings(ray, major, minor, length, 1.e-7L * minor);
  const long double grazeGap = 1.e-6L * std::max(1., major + minor);
  for (size_t i = 0; i < crossings.size(); ++i) {
    const bool graze = (i > 0 && crossings[i] - crossings[i - 1] < grazeGap) ||
                       (i + 1 < crossings.size() && crossings[i + 1] - crossings[i] < grazeGap);
    bool found = false;
    for (const auto& hit : hits) {
      found |= std::abs(hit.distance - crossings[i]) <= 1.e-6L * minor + 1.e-9L * crossings[i];
    }
    errors.misses += !found && !graze;
  }
  return errors;
}

/// A whole torus about z through the origin.
TorusBoundedSurface wholeTorus(double major, double minor)
{
  TorusBoundedSurface torus;
  std::string error;
  BOOST_REQUIRE(torus.initialize({}, {0., 0., 1.}, {1., 0., 0.}, major, minor, 0., kTwoPi, 0., kTwoPi, false, error));
  return torus;
}
} // namespace

// Rays almost along the axis of a fillet torus, in the torus's own frame, against the crossings of the true surface:
// without the bracketing of solveQuarticReal the first gives a ghost hit and the second loses its crossing.
BOOST_AUTO_TEST_CASE(ANearAxialRayFindsTheFilletTorusCrossings)
{
  std::string error;
  // the first: R 20, r 0.2, axis -y through (0, 0.2, 0); the ray goes along the tube's centre circle
  TorusBoundedSurface fillet20;
  BOOST_REQUIRE(fillet20.initialize({0., 0.2, 0.}, {0., -1., 0.}, {0., 0., -1.}, 20., 0.2, 0., kTwoPi, 0., kTwoPi, false, error));
  const Vec3 origin20{20. * std::cos(0.5), -0.12, -20. * std::sin(0.5)};
  const Vec3 direction20 = normalized({6.e-7, 1., -3.e-7});
  std::vector<RayHit> hits;
  fillet20.appendIntersections(origin20, direction20, 0., 1., hits);
  // the tube spans y in [0, 0.4] near the ring of radius 20 the ray starts on; the crossings in the torus's local frame
  const LocalRay local20{{-origin20.zCoord, origin20.xCoord, 0.2 - origin20.yCoord},
                         {-direction20.zCoord, direction20.xCoord, -direction20.yCoord}};
  const auto crossings20 = torusCrossings(local20, 20.L, 0.2L, 1.L, 1.e-9L);
  BOOST_TEST_REQUIRE(crossings20.size() == 2u);
  BOOST_TEST(std::abs(crossings20[0] - 0.12L) < 1e-6L);
  BOOST_TEST_REQUIRE(hits.size() == 2u);
  BOOST_TEST(std::abs(hits[0].distance - crossings20[0]) < 1e-9L);
  BOOST_TEST(std::abs(hits[1].distance - crossings20[1]) < 1e-9L);

  // the second: R 30, r 0.25, axis -y through (0, 0.15, 0); the ray leaves y = -0.05 on the ring of radius 30
  // and meets the tube's bottom at y = -0.1
  TorusBoundedSurface fillet30;
  BOOST_REQUIRE(fillet30.initialize({0., 0.15, 0.}, {0., -1., 0.}, {0., 0., -1.}, 30., 0.25, 0., kTwoPi, 0., kTwoPi, false, error));
  const Vec3 origin30{30. * std::cos(0.7), -0.05, 30. * std::sin(0.7)};
  const Vec3 direction30 = normalized({4.5e-7, -1., 3.7e-7});
  hits.clear();
  fillet30.appendIntersections(origin30, direction30, 0., 0.09, hits);
  BOOST_TEST_REQUIRE(hits.size() == 1u);
  BOOST_TEST(std::abs(hits[0].distance - 0.05) < 1e-6);
}

// Rays at 0 to 3.4 degrees to the axis of tori of R/r from 1 (horn) to 200 and r from 0.01 to 100 cm, from below the
// tube, from a few tube radii and from far away: no hit off the surface, and no crossing lost. On a horn torus a ray
// within 1e-5 r of the cusp at the centre is left out: four roots meet there, and the quartic's coefficients in double
// do not separate them.
BOOST_AUTO_TEST_CASE(NearAxialRaysFindEveryTorusCrossing)
{
  std::mt19937_64 engine(15);
  std::uniform_real_distribution<double> unit(0., 1.);
  long rays = 0, ghosts = 0, misses = 0;
  for (const double ratio : {1., 1.5, 3., 10., 30., 120., 200.}) {
    for (const double minor : {0.01, 0.25, 5., 100.}) {
      const double major = ratio * minor;
      const TorusBoundedSurface torus = wholeTorus(major, minor);
      for (const double angle : {0., 1e-12, 1e-9, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 3e-2, 6e-2}) {
        for (int k = 0; k < 12; ++k) {
          const double rho = std::max(0., major - 1.3 * minor + 2.6 * minor * unit(engine));
          const double azimuth = kTwoPi * unit(engine), tilt = kTwoPi * unit(engine);
          const double depth = k % 3 == 0 ? minor * (1. + 0.1 * unit(engine))
                               : k % 3 == 1 ? 3. * minor * (1. + unit(engine))
                                            : 50. * (major + minor);
          const double sign = (k & 4) ? -1. : 1.;
          const LocalRay ray{{rho * std::cos(azimuth), rho * std::sin(azimuth), -sign * depth},
                             {std::sin(angle) * std::cos(tilt), std::sin(angle) * std::sin(tilt), sign * std::cos(angle)}};
          const double along = -dot(ray.origin, ray.direction);
          if (ratio == 1. && norm(ray.origin + ray.direction * along) < 1e-5 * minor) {
            continue;
          }
          const auto errors = torusRayErrors(torus, ray, major, minor, depth + 4. * (major + minor));
          ++rays;
          ghosts += errors.ghosts;
          misses += errors.misses;
          BOOST_TEST(errors.ghosts + errors.misses == 0,
                     "R " << major << " r " << minor << " angle " << angle << " ray " << k);
        }
      }
    }
  }
  BOOST_TEST(rays > 3500);
  BOOST_TEST_MESSAGE("near-axial torus rays " << rays << " ghosts " << ghosts << " misses " << misses);
}

// Rays tangent to a torus's top circle along the ring, dipped 0 to 1e-12 r: the quartic has a near-quadruple root, and
// its exact zeros at several critical points must give an even number of hits, all on the surface (review of WP15).
// Four roots meet there: the root is known to eps^(1/4) of the quartic's scale along the ray, which puts a hit s^4 / (8 R^2 r)
// off the surface, about 1e-9 of the torus's size at R/r 120. A hit is held to 1e-8 of the size; main's were up to cm off.
BOOST_AUTO_TEST_CASE(ARingTangentRayGivesAnEvenNumberOfHitsOnTheTorus)
{
  // the quartic that overflowed the four roots: exact zeros at several critical points
  const QuarticRoots roots = solveQuarticReal(1., 0x1.c2b7441079cep+1, 0x1.29934d679902ep+2, 0x1.5d46a396ac5e4p+1,
                                              0x1.33781adfc5119p-1);
  BOOST_TEST(roots.size() <= 4u);
  BOOST_TEST(roots.size() % 2 == 0u);

  // the ray through the kernel that crashed
  const TorusBoundedSurface fillet = wholeTorus(19.5, 0.2);
  const LocalRay crash{{-27.729192498219383, 11.491291348808266, 0.19999999999999801},
                       {0.45359827951299414, -0.89120626166048211, 0.}};
  std::vector<RayHit> hits;
  fillet.appendIntersections(crash.origin, crash.direction, 0., 100., hits);
  BOOST_TEST(hits.size() % 2 == 0u);
  for (const auto& hit : hits) {
    BOOST_TEST(std::abs(meridianDistance(crash, hit.distance, 19.5L, 0.2L)) < 1e-9L);
  }

  // a ray whose last Newton step left the tube by 2 mm after a certified first step (review 2 of WP15)
  const TorusBoundedSurface ring30 = wholeTorus(30., 0.25);
  const LocalRay ghost{{0x1.685f1ac85577fp+5, 0x1.7e9bec722d8p+2, 0x1p-2}, {-0x1.a9b06d1bc0baep-1, 0x1.1c7c9e6960236p-1, 0.}};
  hits.clear();
  ring30.appendIntersections(ghost.origin, ghost.direction, 0., 100., hits);
  BOOST_TEST(hits.size() % 2 == 0u);
  for (const auto& hit : hits) {
    BOOST_TEST(std::abs(meridianDistance(ghost, hit.distance, 30.L, 0.25L)) < 1e-9L);
  }

  std::mt19937_64 engine(16);
  std::uniform_real_distribution<double> unit(0., 1.);
  long rays = 0, odd = 0, off = 0;
  for (const double ratio : {1., 3., 30., 120.}) {
    for (const double minor : {0.2, 5.}) {
      const double major = ratio * minor;
      const TorusBoundedSurface torus = wholeTorus(major, minor);
      for (const double dip : {0., 1e-14, 1e-12}) {
        for (int k = 0; k < 4000; ++k) {
          const double azimuth = kTwoPi * unit(engine), side = (k & 1) ? 1. : -1.;
          const Vec3 radial{std::cos(azimuth), std::sin(azimuth), 0.}, ring{-std::sin(azimuth), std::cos(azimuth), 0.};
          const Vec3 touch = radial * major + Vec3{0., 0., side * minor * (1. - dip)};
          const LocalRay ray{touch - ring * ((0.5 + 1.5 * unit(engine)) * (major + minor)), ring};
          hits.clear();
          torus.appendIntersections(ray.origin, ray.direction, 0., 4. * (major + minor), hits);
          ++rays;
          odd += hits.size() % 2;
          for (const auto& hit : hits) {
            off += std::abs(meridianDistance(ray, hit.distance, major, minor)) > 1e-8 * std::max(1., major + minor);
          }
        }
      }
    }
  }
  BOOST_TEST(odd == 0, odd << " of " << rays << " ring-tangent rays have an odd number of hits");
  BOOST_TEST(off == 0, off << " hits of " << rays << " ring-tangent rays are off the surface");
}

// No ray from a point crosses the boundary nearer than the point's safety, for ring and horn tori in a box; half the
// points lie near the axis, where the horn torus's two tube circles compete.
BOOST_AUTO_TEST_CASE(NoRayCrossesTheBoundaryWithinTheSafety)
{
  for (const auto& radii : {std::array<double, 2>{2., 0.5}, std::array<double, 2>{1., 1.}}) {
    const auto data = boxWithTorusCavity(5., radii[0], radii[1]);
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> unit(-1., 1.);
    long checked = 0, below = 0;
    for (int k = 0; k < 2000; ++k) {
      const double reach = k % 2 == 0 ? 3.5 : radii[1];
      const double p[3] = {reach * unit(rng), reach * unit(rng), (k % 2 == 0 ? 1.5 : 0.3 * radii[1]) * unit(rng)};
      const PointClass where = classify(*data, p);
      if (where == PointClass::Surface) {
        continue;
      }
      const double s = safety(*data, p, false);
      for (int j = 0; j < 8; ++j) {
        const Vec3 d = normalized({unit(rng), unit(rng), unit(rng)});
        const double v[3] = {d.xCoord, d.yCoord, d.zCoord};
        const double t = where == PointClass::Inside ? distanceToOut(*data, p, v, kBig) : distanceToIn(*data, p, v, kBig);
        ++checked;
        below += t < s - 1e-9;
      }
    }
    BOOST_TEST(checked > 10000);
    BOOST_TEST(below == 0, "R " << radii[0] << " r " << radii[1] << ": " << below << " of " << checked);
  }
}

// Moving the whole solid by kilometres leaves its ray answers unchanged up to rounding: a guard of the frame arithmetic
// (each surface works in its own local frame, so this cannot see a far-origin error like the torus's).
BOOST_AUTO_TEST_CASE(ATranslatedSolidAnswersTheSame)
{
  const Vec3 shift{1e5, -2e5, 3e5};
  const auto here = boxWithTorusCavity(5., 2., 0.5);
  const auto there = boxWithTorusCavity(5., 2., 0.5, shift);
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long wrong = 0;
  for (int k = 0; k < 4000; ++k) {
    const Vec3 p{4. * unit(rng), 4. * unit(rng), 4. * unit(rng)};
    const Vec3 d = normalized({unit(rng), unit(rng), unit(rng)});
    const Vec3 q = p + shift;
    const double a[3] = {p.xCoord, p.yCoord, p.zCoord}, b[3] = {q.xCoord, q.yCoord, q.zCoord};
    const double v[3] = {d.xCoord, d.yCoord, d.zCoord};
    const bool inside = classify(*here, a) == PointClass::Inside;
    BOOST_TEST((classify(*there, b) == classify(*here, a)));
    const double near = inside ? distanceToOut(*here, a, v, kBig) : distanceToIn(*here, a, v, kBig);
    const double far = inside ? distanceToOut(*there, b, v, kBig) : distanceToIn(*there, b, v, kBig);
    wrong += (near >= kBig) != (far >= kBig) || (near < kBig && std::abs(near - far) > 1e-7);
  }
  BOOST_TEST(wrong == 0);
}

namespace
{
/// A face that answers as \a inner and adds, on a ray through \a centre, a free-form graze mark of width \a width
/// centred there, as a cell at the work cap does.
class MarkedFace final : public BoundedSurface
{
 public:
  MarkedFace(std::shared_ptr<BoundedSurface> inner, const Vec3& centre, double width)
    : mInner(std::move(inner)), mCentre(centre), mWidth(width)
  {
  }
  void conservativeBounds(Vec3& lower, Vec3& upper) const override { mInner->conservativeBounds(lower, upper); }
  void appendCoverBoxes(std::vector<CoverBox>& boxes) const override { mInner->appendCoverBoxes(boxes); }
  bool containsPointOnSurface(const Vec3& point) const override { return mInner->containsPointOnSurface(point); }
  void appendIntersections(const Vec3& origin, const Vec3& direction, double minDistance, double maxDistance,
                           std::vector<RayHit>& hits) const override
  {
    mInner->appendIntersections(origin, direction, minDistance, maxDistance, hits);
    const double t = dot(mCentre - origin, direction);
    if (norm(origin + direction * t - mCentre) > 1e-9 || t - 0.5 * mWidth > maxDistance) {
      return;
    }
    // at the start of its stretch, as FreeFormBoundedSurface::appendFound writes it
    RayHit mark;
    mark.distance = std::clamp(t - 0.5 * mWidth, minDistance, maxDistance);
    mark.normal = direction;
    mark.onTrimBoundary = true;
    mark.outsideTrim = true;
    mark.grazeWidth = static_cast<float>(mWidth);
    hits.push_back(mark);
  }
  double distanceSqToPatch(const Vec3& point) const override { return mInner->distanceSqToPatch(point); }
  Vec3 normalAt(const Vec3& point) const override { return mInner->normalAt(point); }
  void parametricMetric(const Vec2& uv, double& gUU, double& gUV, double& gVV) const override
  {
    mInner->parametricMetric(uv, gUU, gUV, gVV);
  }
  double capacityContribution() const override { return mInner->capacityContribution(); }
  bool capacityIsExact() const override { return mInner->capacityIsExact(); }
  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    mInner->appendDisplayMesh(vertices, triangles);
  }
  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    mInner->appendDirectedEdges(edges);
  }

 private:
  std::shared_ptr<BoundedSurface> mInner;
  Vec3 mCentre;
  double mWidth;
};
} // namespace

// A wide graze mark that starts before a certified crossing makes first hit undecided, although its centre lies
// beyond that crossing (review 2, X6). A real work-cap site was not built; the mark is placed as the face writes one.
BOOST_AUTO_TEST_CASE(GrazeMarkCountsFromItsStartInFirstHit)
{
  const Vec3& d = detail::containsTestDirection();
  const double origin[3] = {0., 0., 0.}, dir[3] = {d.xCoord, d.yCoord, d.zCoord};
  const double exit = distanceToOut(*buildSurfaceData(test::makeCoreBox(10., 20., 30.), 0.), origin, dir, kBig);
  // one before the exit, with a mark centred half a unit beyond the exit and two units wide
  const Vec3 point = d * (exit - 1.);
  SurfaceList faces;
  for (const auto& face : test::makeCoreBox(10., 20., 30.)) {
    faces.push_back(std::make_shared<MarkedFace>(face, point + d * 1.5, 2.));
  }
  const auto data = buildSurfaceData(faces, 0.);
  BOOST_REQUIRE(data->reliable);
  BOOST_CHECK(detail::firstHitAlong(*data, point, d) == detail::FirstHit::Undecided);
  // without the mark the exit decides
  const auto plain = buildSurfaceData(test::makeCoreBox(10., 20., 30.), 0.);
  BOOST_CHECK(detail::firstHitAlong(*plain, point, d) == detail::FirstHit::Inside);
  const double p[3] = {point.xCoord, point.yCoord, point.zCoord};
  BOOST_CHECK(classify(*data, p) == PointClass::Inside);
}

namespace
{
/// A tube of radii 1 and 2 cm and height 1 cm whose end caps trim the bore with a rational B-spline circle.
std::shared_ptr<SurfaceData> makeSplineBoreTube()
{
  const double w = std::sqrt(0.5);
  const Curve2D bore = Curve2D::makeBSpline(
    2, {{1., 0.}, {1., -1.}, {0., -1.}, {-1., -1.}, {-1., 0.}, {-1., 1.}, {0., 1.}, {1., 1.}, {1., 0.}},
    {1., w, 1., w, 1., w, 1., w, 1.}, {0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.});
  SurfaceList surfaces;
  std::string error;
  for (const double z : {0., 1.}) {
    auto cap = std::make_shared<CurvedPlanarBoundedSurface>();
    const Vec3 u = z == 0. ? Vec3{0., 1., 0.} : Vec3{1., 0., 0.};
    const Vec3 v = z == 0. ? Vec3{1., 0., 0.} : Vec3{0., 1., 0.};
    BOOST_REQUIRE(cap->initialize({0., 0., z}, u, v, {Curve2D::makeCircle({0., 0.}, 2.)}, {{bore}}, error));
    surfaces.push_back(cap);
  }
  for (const auto& [radius, inner] : {std::pair{2., false}, std::pair{1., true}}) {
    auto wall = std::make_shared<CylindricalBoundedSurface>();
    BOOST_REQUIRE(wall->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, radius, 0., 1., 0., kTwoPi, inner, error));
    surfaces.push_back(wall);
  }
  return buildSurfaceData(std::move(surfaces), 1.e-4);
}
} // namespace

BOOST_AUTO_TEST_CASE(ARayGrazingTheBoreEdgeOfACapDoesNotEnter)
{
  // The polyline of a cap's B-spline bore reaches into the bore, where a ray grazes the edge.
  const auto data = makeSplineBoreTube();
  const BoundedSurface& cap = *data->surfaces[0];
  double phi = -1.;
  for (int k = 0; k < 3600 && phi < 0.; ++k) {
    const double angle = kTwoPi * k / 3600.;
    const Vec3 below{(1. - 1.e-6) * std::cos(angle), (1. - 1.e-6) * std::sin(angle), -1.};
    std::vector<RayHit> hits;
    cap.appendIntersections(below, {0., 0., 1.}, 0., 2., hits);
    if (hits.size() == 1 && !hits[0].outsideTrim) {
      phi = angle;
    }
  }
  BOOST_REQUIRE_GE(phi, 0.);
  for (const auto& [radius, slope, entry] : {std::tuple{1. - 1.e-6, -0.04, kBig}, std::tuple{1. + 1.e-6, 0.04, 0.5}}) {
    const Vec3 direction = normalized({slope * std::cos(phi), slope * std::sin(phi), 1.});
    const Vec3 start = Vec3{radius * std::cos(phi), radius * std::sin(phi), 0.} - direction * 0.5;
    const double p[3] = {start.xCoord, start.yCoord, start.zCoord};
    const double d[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
    BOOST_TEST_INFO("radius " << radius);
    BOOST_CHECK_CLOSE(distanceToIn(*data, p, d, kBig), entry, 1.e-9);
    BOOST_TEST_INFO("radius " << radius);
    BOOST_CHECK_EQUAL(distanceToIn(*data, p, d, kBig), distanceToInLoop(*data, p, d, kBig));
  }
}
