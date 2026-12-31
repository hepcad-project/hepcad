// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid solid on analytic fixtures: patch ids, measured epsilon, and every query against the exact solid.

#define BOOST_TEST_MODULE Test hybrid solid
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/hybrid/HybridSolid.h"
#include "HybridTestOptions.h"

#include "SurfaceFixtures.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <random>
#include <string>
#include <vector>

using namespace hepcad;
namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;

namespace
{
using Triangles = std::vector<std::array<int, 3>>;

/// A solid's exact data from \a surfaces.
std::shared_ptr<const hs::SurfaceData> exactData(hs::SurfaceList surfaces)
{
  return hs::buildSurfaceData(std::move(surfaces), 1.e-7);
}

/// A sphere of radius \a radius at the origin, as one patch or as two hemispheres.
hs::SurfaceList makeSphere(double radius, bool split)
{
  hs::SurfaceList surfaces;
  const std::vector<std::pair<double, double>> bands =
    split ? std::vector<std::pair<double, double>>{{0., 0.5 * hs::kPi}, {0.5 * hs::kPi, hs::kPi}}
          : std::vector<std::pair<double, double>>{{0., hs::kPi}};
  for (const auto& [thetaMin, thetaMax] : bands) {
    auto sphere = std::make_shared<hs::SphericalBoundedSurface>();
    std::string error;
    BOOST_REQUIRE_MESSAGE(sphere->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, radius, thetaMin, thetaMax, 0.,
                                             hs::kTwoPi, false, error),
                          error);
    surfaces.push_back(sphere);
  }
  return surfaces;
}

/// A full torus at the origin around z.
hs::SurfaceList makeTorus(double majorRadius, double minorRadius)
{
  auto torus = std::make_shared<hs::TorusBoundedSurface>();
  std::string error;
  BOOST_REQUIRE_MESSAGE(torus->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, majorRadius, minorRadius, 0.,
                                          hs::kTwoPi, 0., hs::kTwoPi, false, error),
                        error);
  return {torus};
}

/// Turn every triangle so that its normal agrees with the exact outward normal at its centroid.
void orientOutward(const hs::SurfaceData& exact, const std::vector<hs::Vec3>& vertices, Triangles& triangles)
{
  for (auto& t : triangles) {
    const hs::Vec3 centroid = (vertices[t[0]] + vertices[t[1]] + vertices[t[2]]) * (1. / 3.);
    const hs::Vec3 normal = hs::cross(vertices[t[1]] - vertices[t[0]], vertices[t[2]] - vertices[t[0]]);
    double outward[3];
    const double p[3] = {centroid.xCoord, centroid.yCoord, centroid.zCoord};
    hs::normal(exact, p, nullptr, outward);
    if (hs::dot(normal, {outward[0], outward[1], outward[2]}) < 0.) {
      std::swap(t[1], t[2]);
    }
  }
}

/// A closed grid mesh of a surface of revolution: rings in \a u (open at the poles when \a poles), loops in \a v.
template <typename PointAt>
void gridMesh(int rings, int segments, bool poles, PointAt&& pointAt, std::vector<hs::Vec3>& vertices,
              Triangles& triangles)
{
  // without poles the rings close on themselves as well (a torus)
  const int ringCount = poles ? rings + 1 : rings;
  for (int i = 0; i < ringCount; ++i) {
    for (int j = 0; j < segments; ++j) {
      vertices.push_back(pointAt(i, j));
    }
  }
  auto index = [&](int i, int j) { return (i % ringCount) * segments + (j % segments); };
  const int bands = poles ? rings : rings;
  for (int i = 0; i < bands; ++i) {
    for (int j = 0; j < segments; ++j) {
      const int a = index(i, j), b = index(i + 1, j), c = index(i + 1, j + 1), d = index(i, j + 1);
      if (poles && i == 0) {
        triangles.push_back({a, b, c}); // the pole ring is one point repeated
      } else if (poles && i == rings - 1) {
        triangles.push_back({a, b, d});
      } else {
        triangles.push_back({a, b, c});
        triangles.push_back({a, c, d});
      }
    }
  }
}

/// A UV sphere mesh with vertices on the sphere; pole vertices are welded.
void sphereMesh(double radius, int rings, int segments, std::vector<hs::Vec3>& vertices, Triangles& triangles)
{
  gridMesh(rings, segments, true,
           [&](int i, int j) {
             const double theta = hs::kPi * i / rings;
             const double phi = hs::kTwoPi * j / segments;
             return hs::Vec3{radius * std::sin(theta) * std::cos(phi), radius * std::sin(theta) * std::sin(phi),
                             radius * std::cos(theta)};
           },
           vertices, triangles);
  // weld each pole ring into its first vertex, so the mesh is closed
  for (auto& t : triangles) {
    for (int& corner : t) {
      if (corner < segments) {
        corner = 0;
      } else if (corner >= rings * segments) {
        corner = rings * segments;
      }
    }
  }
}

/// A torus mesh with vertices on the torus.
void torusMesh(double majorRadius, double minorRadius, int rings, int segments, std::vector<hs::Vec3>& vertices,
               Triangles& triangles)
{
  gridMesh(rings, segments, false,
           [&](int i, int j) {
             const double tube = hs::kTwoPi * i / rings;
             const double phi = hs::kTwoPi * j / segments;
             const double r = majorRadius + minorRadius * std::cos(tube);
             return hs::Vec3{r * std::cos(phi), r * std::sin(phi), minorRadius * std::sin(tube)};
           },
           vertices, triangles);
}

/// The 12 triangles of an axis-aligned box centred at the origin, outward.
void boxMesh(double hx, double hy, double hz, std::vector<hs::Vec3>& vertices, Triangles& triangles)
{
  for (int k = 0; k < 8; ++k) {
    vertices.push_back({(k & 1) ? hx : -hx, (k & 2) ? hy : -hy, (k & 4) ? hz : -hz});
  }
  // two triangles per face, wound outward
  triangles = {{0, 2, 3}, {0, 3, 1}, {4, 5, 7}, {4, 7, 6}, {0, 1, 5}, {0, 5, 4},
               {2, 6, 7}, {2, 7, 3}, {0, 4, 6}, {0, 6, 2}, {1, 3, 7}, {1, 7, 5}};
}

struct Fixture {
  std::shared_ptr<const hs::SurfaceData> exact;
  std::vector<hs::Vec3> vertices;
  Triangles triangles;
};

Fixture sphereFixture(bool split, int rings = 8, int segments = 16)
{
  Fixture f{exactData(makeSphere(10., split)), {}, {}};
  sphereMesh(10., rings, segments, f.vertices, f.triangles);
  orientOutward(*f.exact, f.vertices, f.triangles);
  return f;
}

Fixture torusFixture()
{
  Fixture f{exactData(makeTorus(10., 3.)), {}, {}};
  torusMesh(10., 3., 12, 32, f.vertices, f.triangles);
  orientOutward(*f.exact, f.vertices, f.triangles);
  return f;
}

Fixture boxFixture()
{
  Fixture f{exactData(hs::test::makeCoreBox(3., 4., 5.)), {}, {}};
  boxMesh(3., 4., 5., f.vertices, f.triangles);
  return f;
}

std::shared_ptr<const hy::HybridData> hybridOf(const Fixture& f, hy::HybridBuildOptions options = hy::testOptions())
{
  return hy::buildHybrid(f.exact, f.vertices, f.triangles, options);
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

/// Rays whose distance answer differs from the exact solid's, bit for bit.
long differingDistances(const hs::SurfaceData& exact, const hy::HybridData& hybrid, double reach, int count)
{
  long differ = 0;
  for (const auto& ray : randomRays(reach, 7, count)) {
    const double* p = ray.data();
    const double* d = ray.data() + 3;
    if (hs::classify(exact, p) == PointClass::Outside) {
      differ += hy::distanceToIn(hybrid, p, d, hs::kBig) != hs::distanceToIn(exact, p, d, hs::kBig);
    } else {
      differ += hy::distanceToOut(hybrid, p, d, hs::kBig) != hs::distanceToOut(exact, p, d, hs::kBig);
    }
  }
  return differ;
}
} // namespace

BOOST_AUTO_TEST_CASE(SlabHoldsTheWidenedTriangle)
{
  const hs::Vec3 a{0., 0., 0.}, b{4., 0., 0.}, c{0., 4., 0.};
  const double pad = 0.1;
  const hy::Slab slab = hy::makeSlab(a, b, c, pad);
  double t0 = 0., t1 = 0.;
  // straight down through the interior, and just inside and outside the pad beyond edge ab
  BOOST_CHECK(hy::raySlab(slab, {1., 1., 5.}, {0., 0., -1.}, -hs::kBig, hs::kBig, t0, t1));
  BOOST_CHECK_CLOSE(t0, 5. - pad, 1.e-9);
  BOOST_CHECK_CLOSE(t1, 5. + pad, 1.e-9);
  BOOST_CHECK(hy::raySlab(slab, {2., -0.99 * pad, 5.}, {0., 0., -1.}, -hs::kBig, hs::kBig, t0, t1));
  BOOST_CHECK(!hy::raySlab(slab, {2., -1.01 * pad, 5.}, {0., 0., -1.}, -hs::kBig, hs::kBig, t0, t1));
  // parallel to the plane, inside and outside the band
  BOOST_CHECK(hy::raySlab(slab, {-5., 1., 0.99 * pad}, {1., 0., 0.}, -hs::kBig, hs::kBig, t0, t1));
  BOOST_CHECK(!hy::raySlab(slab, {-5., 1., 1.01 * pad}, {1., 0., 0.}, -hs::kBig, hs::kBig, t0, t1));
  // the interval is clipped to the ray's own range
  BOOST_CHECK(!hy::raySlab(slab, {1., 1., 5.}, {0., 0., -1.}, 0., 4., t0, t1));
}

BOOST_AUTO_TEST_CASE(ClosureOfMeshes)
{
  Fixture f = boxFixture();
  BOOST_CHECK(hy::checkClosure(f.vertices, f.triangles).closed());
  Triangles open(f.triangles.begin() + 1, f.triangles.end());
  const auto openReport = hy::checkClosure(f.vertices, open);
  BOOST_CHECK(!openReport.closed());
  BOOST_CHECK_EQUAL(openReport.boundaryEdges, 3);
  Triangles flipped = f.triangles;
  std::swap(flipped[0][1], flipped[0][2]);
  BOOST_CHECK_GT(hy::checkClosure(f.vertices, flipped).misorientedEdges, 0);
  Fixture sphere = sphereFixture(true);
  BOOST_CHECK(hy::checkClosure(sphere.vertices, sphere.triangles).closed());
  Fixture torus = torusFixture();
  BOOST_CHECK(hy::checkClosure(torus.vertices, torus.triangles).closed());
}

BOOST_AUTO_TEST_CASE(PatchIdsAndEpsilonOnBox)
{
  Fixture f = boxFixture();
  const auto h = hybridOf(f);
  BOOST_REQUIRE_EQUAL(h->trianglePatch.size(), f.triangles.size());
  for (size_t t = 0; t < f.triangles.size(); ++t) {
    const auto& tri = f.triangles[t];
    const hs::Vec3 centroid = (f.vertices[tri[0]] + f.vertices[tri[1]] + f.vertices[tri[2]]) * (1. / 3.);
    BOOST_REQUIRE_GE(h->trianglePatch[t], 0);
    BOOST_CHECK(f.exact->surfaces[h->trianglePatch[t]]->containsPointOnSurface(centroid));
  }
  // planes are exact: only the floor remains
  for (size_t p = 0; p < f.exact->surfaces.size(); ++p) {
    BOOST_CHECK_LT(h->meshToPatch[p], 1.e-12);
    BOOST_CHECK_LT(h->patchToMesh[p], 1.e-12);
    BOOST_CHECK_GT(h->patchSamples[p], 0);
    BOOST_CHECK_CLOSE(h->patchEpsilon[p], h->options.epsilonFloor, 1.e-3);
  }
  BOOST_CHECK(h->meshContainment);
}

BOOST_AUTO_TEST_CASE(EpsilonOnSphereCoversTheSag)
{
  Fixture f = sphereFixture(true);
  const auto h = hybridOf(f);
  // the midpoint of an equator edge sits this far inside the sphere
  const double edgeSag = 10. * (1. - std::cos(hs::kPi / 16.));
  for (size_t p = 0; p < f.exact->surfaces.size(); ++p) {
    BOOST_CHECK_GE(h->meshToPatch[p], edgeSag * (1. - 1.e-6));
    BOOST_CHECK_GE(h->patchToMesh[p], 0.5 * edgeSag);
    BOOST_CHECK_LT(std::max(h->meshToPatch[p], h->patchToMesh[p]), 1.); // a triangle's sag, not the sphere's size
    const double measured = std::max(h->meshToPatch[p], h->patchToMesh[p]);
    BOOST_CHECK_CLOSE(h->patchEpsilon[p], h->options.safetyFactor * measured + h->options.epsilonFloor, 1.e-9);
  }
}

BOOST_AUTO_TEST_CASE(MeshOutsideTheTrimIsMeasured)
{
  // a triangle reaching beyond its face's trim, as a fan triangulation of a non-convex trim makes
  Fixture f = boxFixture();
  f.vertices.push_back({4., 0., 5.}); // in the plane of the +z face, 1 cm outside its trim
  f.triangles.push_back({4, 5, static_cast<int>(f.vertices.size()) - 1});
  const auto h = hybridOf(f);
  double worst = 0.;
  for (size_t p = 0; p < f.exact->surfaces.size(); ++p) {
    worst = std::max(worst, h->meshToPatch[p]);
  }
  BOOST_CHECK_GT(worst, 0.5);
  BOOST_CHECK(!h->meshContainment); // no longer closed
}

BOOST_AUTO_TEST_CASE(SafetyIsALowerBound)
{
  for (const Fixture& f : {boxFixture(), sphereFixture(true), torusFixture()}) {
    const auto h = hybridOf(f);
    double worstGap = 0.;
    for (const auto& ray : randomRays(16., 3, 3000)) {
      const double exact = hs::safety(*f.exact, ray.data(), false);
      const double bound = hy::safety(*h, ray.data());
      BOOST_REQUIRE_LE(bound, exact);
      BOOST_REQUIRE_GE(bound, 0.);
      worstGap = std::max(worstGap, exact - bound);
    }
    // the bound gives away at most the mesh deviation and its epsilon
    BOOST_CHECK_LE(worstGap, 2. * h->maxEpsilon + 1.e-9);
  }
}

BOOST_AUTO_TEST_CASE(SafetyExceedsTheExactWithoutEpsilon)
{
  // negative control: outside the sphere the inscribed mesh is further away than the sphere itself
  Fixture f = sphereFixture(true);
  hy::HybridBuildOptions options = hy::testOptions();
  options.fixedEpsilon = 0.;
  const auto h = hybridOf(f, options);
  long above = 0;
  for (const auto& ray : randomRays(16., 3, 3000)) {
    above += hy::safety(*h, ray.data()) > hs::safety(*f.exact, ray.data(), false);
  }
  BOOST_CHECK_GT(above, 0);
}

BOOST_AUTO_TEST_CASE(RayDistancesMatchTheExactSolid)
{
  for (const Fixture& f : {boxFixture(), sphereFixture(true), sphereFixture(false), torusFixture()}) {
    const auto h = hybridOf(f);
    BOOST_CHECK_EQUAL(differingDistances(*f.exact, *h, 16., 4000), 0);
  }
}

BOOST_AUTO_TEST_CASE(RayDistancesDifferWithoutEpsilon)
{
  // negative control: slabs of zero thickness drop the hits where the sphere bulges beyond the chords
  Fixture f = sphereFixture(true, 4, 8);
  hy::HybridBuildOptions options = hy::testOptions();
  options.fixedEpsilon = 0.;
  const auto h = hybridOf(f, options);
  BOOST_CHECK_GT(differingDistances(*f.exact, *h, 16., 4000), 0);
}

BOOST_AUTO_TEST_CASE(CullingSkipsPatchesTheRayMisses)
{
  Fixture f = sphereFixture(true);
  const auto h = hybridOf(f);
  // lines along x on a grid: some cross a cover box but miss the sphere, and those must visit no patch
  const double d[3] = {1., 0., 0.};
  long exactCandidates = 0;
  long slabCandidates = 0;
  int culledMisses = 0;
  for (double y = -14.; y <= 14.; y += 0.5) {
    for (double z = -14.; z <= 14.; z += 0.5) {
      const double p[3] = {-20., y, z};
      const int exactCount = hs::countRayCandidates(*f.exact, p, d);
      const int slabCount = hy::countSlabCandidates(*h, p, d);
      exactCandidates += exactCount;
      slabCandidates += slabCount;
      if (exactCount > 0 && slabCount == 0) {
        ++culledMisses;
        hy::gHybridCandidateCount = 0;
        BOOST_CHECK_EQUAL(hy::distanceToIn(*h, p, d, hs::kBig), hs::kBig);
        BOOST_CHECK_EQUAL(hy::gHybridCandidateCount, 0);
        BOOST_CHECK_EQUAL(hs::distanceToIn(*f.exact, p, d, hs::kBig), hs::kBig);
      }
    }
  }
  BOOST_CHECK_GT(culledMisses, 0);
  BOOST_CHECK_LT(slabCandidates, exactCandidates);
  // through the centre: both hemispheres
  const double q[3] = {-20., 0.1, 0.2};
  BOOST_CHECK_EQUAL(hy::countSlabCandidates(*h, q, d), 2);
}

BOOST_AUTO_TEST_CASE(ContainmentMatchesTheExactSolid)
{
  for (const Fixture& f : {boxFixture(), sphereFixture(true), torusFixture()}) {
    const auto h = hybridOf(f);
    BOOST_REQUIRE(h->meshContainment);
    long differ = 0;
    long differCulled = 0;
    auto rays = randomRays(16., 5, 4000);
    // and points on and near the surface, where the epsilon band hands over to the patches
    for (int k = 0; k < 400; ++k) {
      const auto& t = f.triangles[k % f.triangles.size()];
      const hs::Vec3 c = (f.vertices[t[0]] + f.vertices[t[1]] + f.vertices[t[2]]) * (1. / 3.);
      rays.push_back({c.xCoord * (1. + 1.e-3 * (k % 7 - 3)), c.yCoord, c.zCoord, 1., 0., 0.});
    }
    for (const auto& ray : rays) {
      const PointClass exact = hs::classify(*f.exact, ray.data());
      differ += hy::classify(*h, ray.data()) != exact;
      differCulled += hy::classifyCulled(*h, ray.data()) != exact;
    }
    BOOST_CHECK_EQUAL(differ, 0);
    BOOST_CHECK_EQUAL(differCulled, 0);
  }
}

BOOST_AUTO_TEST_CASE(FacetFileIsWelded)
{
  const auto path = std::filesystem::temp_directory_path() / "hepcad_hybrid_facets_test.bin";
  {
    FILE* out = std::fopen(path.c_str(), "wb");
    BOOST_REQUIRE(out != nullptr);
    const uint32_t count = 2;
    const float data[18] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
    std::fwrite(&count, sizeof(count), 1, out);
    std::fwrite(data, sizeof(float), 18, out);
    std::fclose(out);
  }
  std::vector<hs::Vec3> vertices;
  Triangles triangles;
  BOOST_REQUIRE(hy::readFacets(path.string(), vertices, triangles));
  BOOST_CHECK_EQUAL(vertices.size(), 4u);
  BOOST_CHECK_EQUAL(triangles.size(), 2u);
  BOOST_CHECK_EQUAL(hy::checkClosure(vertices, triangles).boundaryEdges, 4);
}

BOOST_AUTO_TEST_CASE(MemoryCountsTheMeshAndTheSlabs)
{
  const Fixture f = sphereFixture(true);
  const auto h = hybridOf(f);
  const size_t bytes = hy::memoryBytes(*h);
  BOOST_CHECK_GE(bytes, f.triangles.size() * (sizeof(hy::Slab) + sizeof(std::array<int, 3>) + sizeof(int)));
  BOOST_CHECK_GE(bytes, h->accel.bvh().nodes.size() * sizeof(h->accel.bvh().nodes[0]));
  BOOST_CHECK_LT(bytes, 100 * f.triangles.size() * sizeof(hy::Slab));
}

BOOST_AUTO_TEST_CASE(SlabEndsAtThePaddedBoxOfItsTriangle)
{
  // an acute corner: the pushed-out edge planes meet pad / sin(theta / 2) beyond it, outside the padded box, where no
  // point lies within the pad of the triangle; the slab stops at the padded box
  const hs::Vec3 a{0., 0., 0.}, b{10., 0.5, 0.}, c{10., -0.5, 0.};
  const double pad = 0.01;
  const hy::Slab slab = hy::makeSlab(a, b, c, pad);
  double t0 = 0., t1 = 0.;
  // straight down through a point 0.05 beyond the corner along the bisector: in the wedge, outside the padded box
  BOOST_CHECK(!hy::raySlab(slab, {-0.05, 0., 1.}, {0., 0., -1.}, -hs::kBig, hs::kBig, t0, t1));
  // and just inside the padded box, within the pad of the corner
  BOOST_CHECK(hy::raySlab(slab, {-0.009, 0., 1.}, {0., 0., -1.}, -hs::kBig, hs::kBig, t0, t1));
  // a degenerate triangle keeps its padded box
  const hy::Slab line = hy::makeSlab(a, b, b, pad);
  BOOST_CHECK(line.degenerate);
  BOOST_CHECK(hy::raySlab(line, {5., 0.25, 1.}, {0., 0., -1.}, -hs::kBig, hs::kBig, t0, t1));
  BOOST_CHECK(!hy::raySlab(line, {5., 2., 1.}, {0., 0., -1.}, -hs::kBig, hs::kBig, t0, t1));
}
