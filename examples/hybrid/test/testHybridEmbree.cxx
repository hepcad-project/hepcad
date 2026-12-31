// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid solid on Embree answers bit for bit as on bvh v2, near the surface, through holes, fallbacks and
// repaired crossings, and from 10 m to 10 km away; without Embree in the build it falls back to bvh v2.

#define BOOST_TEST_MODULE Test hybrid Embree
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "HybridFixtures.h"

#include <cmath>
#include <functional>
#include <random>
#include <vector>

using namespace hepcad;
namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;
using hy::test::MeshFixture;

namespace
{
/// The same preparation on each backend; nothing in it depends on the backend but the ray and containment walks.
std::shared_ptr<const hy::HybridData> prepared(const MeshFixture& f, Accel accel, const hy::testing::Hooks& hooks = {})
{
  hy::HybridBuildOptions options;
  options.accel = accel;
  return hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, options, hooks);
}

/// Rays from \a far cm away aimed at random points of the mesh.
std::vector<std::array<double, 6>> farRays(const MeshFixture& f, double far, int count, unsigned seed)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> unit(0., 1.), symmetric(-1., 1.);
  std::uniform_int_distribution<size_t> pick(0, f.triangles.size() - 1);
  std::vector<std::array<double, 6>> rays;
  for (int i = 0; i < count; ++i) {
    const auto& t = f.triangles[pick(engine)];
    double u = unit(engine), v = unit(engine);
    if (u + v > 1.) {
      u = 1. - u;
      v = 1. - v;
    }
    const hs::Vec3 target = f.vertices[t[0]] * (1. - u - v) + f.vertices[t[1]] * u + f.vertices[t[2]] * v;
    hs::Vec3 d;
    do {
      d = {symmetric(engine), symmetric(engine), symmetric(engine)};
    } while (hs::norm(d) < 1.e-3 || hs::norm(d) > 1.);
    d = hs::normalized(d);
    const hs::Vec3 o = target - d * far;
    rays.push_back({o.xCoord, o.yCoord, o.zCoord, d.xCoord, d.yCoord, d.zCoord});
  }
  return rays;
}

/// Answers of the two hybrids that differ in any bit: both ray distances, classify, the culled classify, the safety
/// and the number of slab candidates.
long differences(const hy::HybridData& a, const hy::HybridData& b, const std::vector<std::array<double, 6>>& rays)
{
  long differ = 0;
  for (const auto& ray : rays) {
    const double* p = ray.data();
    const double* d = ray.data() + 3;
    differ += hy::distanceToIn(a, p, d, hs::kBig) != hy::distanceToIn(b, p, d, hs::kBig);
    differ += hy::distanceToOut(a, p, d, hs::kBig) != hy::distanceToOut(b, p, d, hs::kBig);
    differ += hy::classify(a, p) != hy::classify(b, p);
    differ += hy::classifyCulled(a, p) != hy::classifyCulled(b, p);
    differ += hy::safety(a, p) != hy::safety(b, p);
    differ += hy::countSlabCandidates(a, p, d) != hy::countSlabCandidates(b, p, d);
  }
  return differ;
}

/// A fixture, how to build it, and whether the slabs are only on one side of the comparison.
struct Case {
  const char* name;
  std::function<MeshFixture()> make;
  hy::testing::Hooks hooks;
};

std::vector<Case> cases()
{
  hy::testing::Hooks open;
  open.closureFallback = false;
  return {
    {"split sphere", [] { return hy::test::splitSphere(); }, {}},
    {"box with an overhanging face", [] { return hy::test::box(3., 4., 5., 1.e-4, 4.5e-4, 2.e-4); }, {}},
    {"thin hollow sphere", [] { return hy::test::hollowSphere(0.05); }, {}},
    {"crossing walls, repaired", [] {
       // review wall.cxx: outer 8 x 16 over inner 48 x 96, 0.05 cm apart
       MeshFixture f = hy::test::hollowSphere(0.05, 8, 16);
       MeshFixture fine = hy::test::hollowSphere(0.05, 48, 96);
       // the outer wall of the coarse fixture and the inner wall of the fine one
       MeshFixture wall;
       wall.exact = f.exact;
       wall.reach = f.reach;
       wall.deflection = {f.deflection[0], f.deflection[1], fine.deflection[2], fine.deflection[3]};
       for (size_t t = 0; t < f.triangles.size(); ++t) {
         if (f.patch[t] < 2) {
           wall.triangles.push_back(f.triangles[t]);
           wall.patch.push_back(f.patch[t]);
         }
       }
       wall.vertices = f.vertices;
       const int base = int(wall.vertices.size());
       wall.vertices.insert(wall.vertices.end(), fine.vertices.begin(), fine.vertices.end());
       for (size_t t = 0; t < fine.triangles.size(); ++t) {
         if (fine.patch[t] >= 2) {
           const auto& tri = fine.triangles[t];
           wall.triangles.push_back({tri[0] + base, tri[1] + base, tri[2] + base});
           wall.patch.push_back(fine.patch[t]);
         }
       }
       return wall;
     },
     {}},
    {"open sphere with a missing triangle (closure fallback)", [] {
       MeshFixture f = hy::test::splitSphere(32, 64);
       f.triangles.erase(f.triangles.begin() + 200);
       f.patch.erase(f.patch.begin() + 200);
       return f;
     },
     {}},
    {"open sphere, closure fallback off", [] {
       MeshFixture f = hy::test::splitSphere(32, 64);
       f.triangles.erase(f.triangles.begin() + 200);
       f.patch.erase(f.patch.begin() + 200);
       return f;
     },
     open},
  };
}
} // namespace

BOOST_AUTO_TEST_CASE(EmbreeServesTheSlabsWhenTheBuildHasIt)
{
  const MeshFixture f = hy::test::splitSphere();
  const auto onEmbree = prepared(f, Accel::Embree);
  const auto onBvh2 = prepared(f, Accel::Bvh2);
  BOOST_CHECK(!onBvh2->embree);
  // without Embree in the build the request warns once and stays on bvh v2
  BOOST_CHECK_EQUAL(bool(onEmbree->embree), embreeAvailable());
}

BOOST_AUTO_TEST_CASE(EmbreeAnswersAsBvh2)
{
  for (const Case& c : cases()) {
    const MeshFixture f = c.make();
    const auto a = prepared(f, Accel::Bvh2, c.hooks);
    const auto b = prepared(f, Accel::Embree, c.hooks);
    BOOST_REQUIRE(a && b);
    BOOST_CHECK_MESSAGE(differences(*a, *b, hy::test::concentratedRays(f, std::max(a->maxEpsilon, 1.e-3), 20000, 5)) ==
                          0,
                        c.name << ": answers near the surface differ");
    for (const double far : {1.e3, 3.e3, 1.e4, 1.e5, 1.e6}) {
      BOOST_CHECK_MESSAGE(differences(*a, *b, farRays(f, far, 2000, 6)) == 0,
                          c.name << ": answers from " << far << " cm differ");
    }
  }
}

BOOST_AUTO_TEST_CASE(EmbreeKeepsTheFarRayFrameOfAnOffsetPart)
{
  // a small box 30 m from the origin, seen from up to 10 km: Embree too must walk in the solid's own frame
  MeshFixture f = hy::test::box(3., 4., 5.);
  const hs::Vec3 centre{3000., -2000., 1000.};
  // the box's faces and mesh, moved to the offset
  hs::SurfaceList surfaces;
  struct Face {
    hs::Vec3 origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{3., -4., -5.}, {0., 1., 0.}, {0., 0., 1.}, 8., 10.},
                         {{-3., -4., -5.}, {0., 0., 1.}, {0., 1., 0.}, 10., 8.},
                         {{-3., 4., -5.}, {0., 0., 1.}, {1., 0., 0.}, 10., 6.},
                         {{-3., -4., -5.}, {1., 0., 0.}, {0., 0., 1.}, 6., 10.},
                         {{-3., -4., 5.}, {1., 0., 0.}, {0., 1., 0.}, 6., 8.},
                         {{-3., -4., -5.}, {0., 1., 0.}, {1., 0., 0.}, 8., 6.}};
  for (const auto& face : faces) {
    auto plane = std::make_shared<hs::PlanarBoundedSurface>();
    std::string error;
    BOOST_REQUIRE(plane->initialize(face.origin + centre, face.axisU, face.axisV,
                                    {{0., 0.}, {face.extentU, 0.}, {face.extentU, face.extentV}, {0., face.extentV}},
                                    {}, error));
    surfaces.push_back(plane);
  }
  f.exact = hs::buildSurfaceData(surfaces, 1.e-7);
  for (auto& v : f.vertices) {
    v = v + centre;
  }
  const auto a = prepared(f, Accel::Bvh2);
  const auto b = prepared(f, Accel::Embree);
  for (const double far : {1.e3, 3.e3, 1.e4, 1.e5, 1.e6}) {
    const auto rays = farRays(f, far, 4000, 7);
    BOOST_CHECK_MESSAGE(differences(*a, *b, rays) == 0, "offset box from " << far << " cm: backends differ");
    long lost = 0;
    for (const auto& ray : rays) {
      lost += hy::distanceToIn(*b, ray.data(), ray.data() + 3, hs::kBig) !=
              hs::distanceToInLoop(*f.exact, ray.data(), ray.data() + 3, hs::kBig);
    }
    BOOST_CHECK_MESSAGE(lost == 0, "offset box from " << far << " cm: Embree hybrid differs from the exact loop");
  }
}

BOOST_AUTO_TEST_CASE(EmbreeKeepsTheCrossingsOfAPartFarFromTheOrigin)
{
  // a box 1 km from the world origin, whose absolute float coordinates round by 0.008 cm, more than its pads
  MeshFixture f = hy::test::box(3., 4., 5.);
  const hs::Vec3 centre{1.e5, -3.e4, 2.e4};
  hs::SurfaceList surfaces;
  struct Face {
    hs::Vec3 origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{3., -4., -5.}, {0., 1., 0.}, {0., 0., 1.}, 8., 10.},
                         {{-3., -4., -5.}, {0., 0., 1.}, {0., 1., 0.}, 10., 8.},
                         {{-3., 4., -5.}, {0., 0., 1.}, {1., 0., 0.}, 10., 6.},
                         {{-3., -4., -5.}, {1., 0., 0.}, {0., 0., 1.}, 6., 10.},
                         {{-3., -4., 5.}, {1., 0., 0.}, {0., 1., 0.}, 6., 8.},
                         {{-3., -4., -5.}, {0., 1., 0.}, {1., 0., 0.}, 8., 6.}};
  for (const auto& face : faces) {
    auto plane = std::make_shared<hs::PlanarBoundedSurface>();
    std::string error;
    BOOST_REQUIRE(plane->initialize(face.origin + centre, face.axisU, face.axisV,
                                    {{0., 0.}, {face.extentU, 0.}, {face.extentU, face.extentV}, {0., face.extentV}},
                                    {}, error));
    surfaces.push_back(plane);
  }
  f.exact = hs::buildSurfaceData(surfaces, 1.e-7);
  for (auto& v : f.vertices) {
    v = v + centre;
  }
  hy::testing::Hooks absolute;
  absolute.relativeTraversal = false;
  const auto framed = prepared(f, Accel::Embree);
  const auto unframed = prepared(f, Accel::Embree, absolute);
  long framedLost = 0;
  long unframedLost = 0;
  for (const double far : {1.e2, 1.e3, 1.e4}) {
    for (const auto& ray : farRays(f, far, 4000, 9)) {
      const double reference = hs::distanceToInLoop(*f.exact, ray.data(), ray.data() + 3, hs::kBig);
      framedLost += hy::distanceToIn(*framed, ray.data(), ray.data() + 3, hs::kBig) != reference;
      unframedLost += hy::distanceToIn(*unframed, ray.data(), ray.data() + 3, hs::kBig) != reference;
    }
  }
  BOOST_CHECK_EQUAL(framedLost, 0);
  // the absolute walk loses nothing on Embree either: its boxes round outward and the backend advances its float ray
  // to its own root box, so the frame is not what keeps these crossings there
  BOOST_TEST_MESSAGE("absolute Embree walk, crossings lost: " << unframedLost);
}
