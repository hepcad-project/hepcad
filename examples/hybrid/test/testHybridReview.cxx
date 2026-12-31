// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The review's counterexamples: crossing meshes, far rays, a small hole, sliver triangles and damaged sidecars.

#define BOOST_TEST_MODULE Test hybrid review counterexamples
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/hybrid/HybridSidecar.h"
#include "HybridTestOptions.h"

#include "FarRays.h"
#include "HybridFixtures.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

using namespace hepcad;
namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;
namespace fs = std::filesystem;
using hy::test::MeshFixture;

namespace
{
/// Nested spheres, each in two hemispheres and meshed at its own resolution: {radius, rings, inner wall}.
struct Shell {
  double radius;
  int rings;
  bool innerWall;
};

MeshFixture nestedSpheres(const std::vector<Shell>& shells)
{
  MeshFixture f;
  hs::SurfaceList surfaces;
  for (const Shell& shell : shells) {
    surfaces.push_back(hy::test::sphereBand(shell.radius, 0., 0.5 * hs::kPi, shell.innerWall));
    surfaces.push_back(hy::test::sphereBand(shell.radius, 0.5 * hs::kPi, hs::kPi, shell.innerWall));
  }
  f.exact = hs::buildSurfaceData(surfaces, 1.e-7);
  for (size_t k = 0; k < shells.size(); ++k) {
    const size_t first = f.triangles.size();
    hy::test::appendSphereMesh(f, shells[k].radius, shells[k].rings, 2 * shells[k].rings, int(2 * k), int(2 * k + 1),
                               shells[k].innerWall);
    const double sag = hy::test::sphereMeshSag(f, shells[k].radius, first, f.triangles.size());
    f.deflection.push_back(sag);
    f.deflection.push_back(sag);
  }
  f.reach = 1.2 * shells.front().radius;
  return f;
}

/// Points of the ball of \a radius at which the hybrid classifies differently from the exact solid.
long wrongInside(const MeshFixture& f, const hy::HybridData& h, double radius, int count, unsigned seed)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long wrong = 0;
  for (int i = 0; i < count; ++i) {
    const double p[3] = {radius * unit(engine), radius * unit(engine), radius * unit(engine)};
    if (std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) > radius) {
      continue;
    }
    wrong += hy::classify(h, p) != hs::classify(*f.exact, p);
  }
  return wrong;
}

/// An axis-aligned box of half sizes \a half centred at \a centre, two triangles per face, ids as the faces.
MeshFixture offsetBox(const hs::Vec3& half, const hs::Vec3& centre)
{
  MeshFixture f = hy::test::box(half.xCoord, half.yCoord, half.zCoord);
  hs::SurfaceList surfaces;
  const double hx = half.xCoord, hy = half.yCoord, hz = half.zCoord;
  struct Face {
    hs::Vec3 origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{hx, -hy, -hz}, {0., 1., 0.}, {0., 0., 1.}, 2. * hy, 2. * hz},
                         {{-hx, -hy, -hz}, {0., 0., 1.}, {0., 1., 0.}, 2. * hz, 2. * hy},
                         {{-hx, hy, -hz}, {0., 0., 1.}, {1., 0., 0.}, 2. * hz, 2. * hx},
                         {{-hx, -hy, -hz}, {1., 0., 0.}, {0., 0., 1.}, 2. * hx, 2. * hz},
                         {{-hx, -hy, hz}, {1., 0., 0.}, {0., 1., 0.}, 2. * hx, 2. * hy},
                         {{-hx, -hy, -hz}, {0., 1., 0.}, {1., 0., 0.}, 2. * hy, 2. * hx}};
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
  return f;
}

/// A unique scratch path for this process, so that parallel ctest runs do not share files.
fs::path scratch(const std::string& name)
{
  return fs::temp_directory_path() / ("hepcad_review_" + std::to_string(::getpid()) + "_" + name);
}

std::string readAll(const fs::path& path)
{
  std::ifstream in(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

void writeAll(const fs::path& path, const std::string& bytes)
{
  std::ofstream(path, std::ios::binary) << bytes;
}

/// A prepared split sphere with its surfaces file and a valid sidecar for it.
struct SidecarCase {
  MeshFixture f;
  std::shared_ptr<const hy::HybridData> h;
  fs::path surfaces = scratch("surfaces.bin");
  fs::path sidecar = scratch("sidecar.bin");
  explicit SidecarCase(int rings = 8) : f(hy::test::splitSphere(rings, 2 * rings))
  {
    h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
    writeAll(surfaces, "the exact surfaces");
    BOOST_REQUIRE(hy::writeHybridSidecar(sidecar.string(), *h, hy::sha256Hex(surfaces.string())));
  }
  bool loads() const { return bool(hy::loadHybrid(sidecar.string(), surfaces.string(), f.exact, hy::testOptions())); }
};
} // namespace

BOOST_AUTO_TEST_CASE(CrossingWallMeshesAreRepaired)
{
  // review wall.cxx: a 0.05 cm wall, the outer wall meshed 8 x 16, the inner one 48 x 96; the meshes cross
  const MeshFixture f = nestedSpheres({{10., 8, false}, {9.95, 48, true}});
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
  BOOST_CHECK_EQUAL(wrongInside(f, *h, 8., 20000, 3), 0);
  BOOST_CHECK_EQUAL(hy::test::differences(*f.exact, *h, hy::test::concentratedRays(f, h->maxEpsilon, 20000, 4)).total(),
                    0);
}

BOOST_AUTO_TEST_CASE(CrossingGapMeshesAreRepaired)
{
  // review gap.cxx: a ball in a cavity 0.01 cm wider, the cavity meshed 8 x 16 inside a fine ball and a fine shell
  const MeshFixture f = nestedSpheres({{10., 32, false}, {5.01, 8, true}, {5., 64, false}});
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
  BOOST_CHECK_EQUAL(wrongInside(f, *h, 4., 20000, 3), 0);
  BOOST_CHECK_EQUAL(hy::test::differences(*f.exact, *h, hy::test::concentratedRays(f, h->maxEpsilon, 20000, 4)).total(),
                    0);
}

BOOST_AUTO_TEST_CASE(FarRaysKeepTheirCrossings)
{
  // review far2.cxx, on boxes of two sizes, at the origin and 30 m away from it, from 10 m to 10 km
  for (const double size : {1., 50.}) {
    for (const hs::Vec3 centre : {hs::Vec3{0., 0., 0.}, hs::Vec3{3000., -2000., 1000.}}) {
      const MeshFixture f = offsetBox({3. * size, 4. * size, 5. * size}, centre);
      const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection,
                                                hy::testOptions());
      for (const double far : {1.e3, 3.e3, 1.e4, 1.e5, 1.e6}) {
        std::mt19937_64 engine(7);
        std::uniform_real_distribution<double> unit(-1., 1.);
        long differ = 0;
        long tried = 0;
        while (tried < 20000) {
          hs::Vec3 d{unit(engine), unit(engine), unit(engine)};
          if (hs::norm(d) < 0.1 || hs::norm(d) > 1. || d.zCoord > -0.05 * hs::norm(d)) {
            continue;
          }
          d = hs::normalized(d);
          // on the +z face, within 1e-4 cm of its x edge, or anywhere on it
          hs::Vec3 target{3. * size * unit(engine), 4. * size * unit(engine), 5. * size};
          if (tried % 2 == 0) {
            target.xCoord = 3. * size - 1.e-4 * (0.5 + 0.5 * unit(engine));
          }
          target = target + centre;
          const hs::Vec3 o = target - d * far;
          const double p[3] = {o.xCoord, o.yCoord, o.zCoord};
          const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
          // against the exact solid without a BVH: its own float walk loses crossings beyond about 1 km as well
          differ += hy::distanceToIn(*h, p, dir, hs::kBig) != hs::distanceToInLoop(*f.exact, p, dir, hs::kBig);
          ++tried;
        }
        BOOST_CHECK_MESSAGE(differ == 0, "box size " << size << " centre x " << centre.xCoord << " from " << far
                                                     << " cm: " << differ << " distances differ");
      }
      // points near the surface of a part far from the origin go through the band test in float
      BOOST_CHECK_EQUAL(hy::test::differences(*f.exact, *h, hy::test::concentratedRays(f, 1.e-3, 20000, 9)).total(), 0);
    }
  }
}

BOOST_AUTO_TEST_CASE(SmallHoleInAFineMeshStaysExact)
{
  // review hole.cxx: a 96 x 192 sphere with one small mid-latitude triangle missing, rays aimed at the hole
  const MeshFixture intact = hy::test::splitSphere(96, 192);
  MeshFixture f = intact;
  size_t gone = 0;
  for (size_t t = 0; t < f.triangles.size(); ++t) {
    const auto& tri = f.triangles[t];
    const hs::Vec3 c = (f.vertices[tri[0]] + f.vertices[tri[1]] + f.vertices[tri[2]]) * (1. / 3.);
    if (c.zCoord > 5. && c.zCoord < 5.5) {
      gone = t;
      break;
    }
  }
  const auto& tri = f.triangles[gone];
  const hs::Vec3 centroid = (f.vertices[tri[0]] + f.vertices[tri[1]] + f.vertices[tri[2]]) * (1. / 3.);
  f.triangles.erase(f.triangles.begin() + std::ptrdiff_t(gone));
  f.patch.erase(f.patch.begin() + std::ptrdiff_t(gone));
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
  std::mt19937_64 engine(5);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long differ = 0;
  for (int i = 0; i < 4000; ++i) {
    hs::Vec3 d{unit(engine), unit(engine), unit(engine)};
    if (hs::norm(d) < 0.1 || hs::norm(d) > 1.) {
      continue;
    }
    d = hs::normalized(d);
    if (hs::dot(d, centroid) > -0.3 * hs::norm(centroid)) {
      continue;
    }
    const hs::Vec3 o = centroid - d * 5.;
    const double p[3] = {o.xCoord, o.yCoord, o.zCoord};
    const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
    differ += hy::distanceToIn(*h, p, dir, hs::kBig) != hs::distanceToIn(*f.exact, p, dir, hs::kBig);
  }
  BOOST_CHECK_EQUAL(differ, 0);
  const auto rays = hy::test::concentratedRays(intact, h->maxEpsilon, 20000, 6);
  BOOST_CHECK_EQUAL(hy::test::differences(*f.exact, *h, rays).total(), 0);
}

BOOST_AUTO_TEST_CASE(SliverSlabHoldsItsCorners)
{
  // review sliver.cxx: a 10 cm sliver whose width runs down to 1e-14 cm
  const hs::Vec3 a{12.3456789, -7.654321, 33.3333333};
  const hs::Vec3 along = hs::normalized(hs::Vec3{0.7, -1.3, 2.1});
  const hs::Vec3 side = hs::normalized(hs::cross(along, hs::Vec3{0.3, 0.9, 0.1}));
  for (const double width : {1.e-3, 1.e-6, 1.e-9, 1.e-12, 1.e-13, 1.e-14}) {
    const hs::Vec3 b = a + along * 10.;
    const hs::Vec3 c = a + along * 5. + side * width;
    const auto slab = hy::makeSlab(a, b, c, 1.e-5);
    double worst = 0.;
    for (const hs::Vec3& v : {a, b, c}) {
      worst = std::max(worst, std::abs(hs::dot(slab.normal, v) - slab.offset));
    }
    // a slab either holds its own corners within its pad, without growing past a sane size, or is degenerate and
    // leaves the test to its box
    BOOST_CHECK_MESSAGE(slab.degenerate || (worst <= slab.pad && slab.pad < 1.e-3),
                        "width " << width << ": corner " << worst << " off the plane, pad " << slab.pad);
    double t0 = 0.;
    double t1 = 0.;
    for (const hs::Vec3& v : {a, b, c, (a + b + c) * (1. / 3.)}) {
      // a ray through each corner and the centroid meets the slab
      BOOST_CHECK(hy::raySlab(slab, v - side * 1., side, -hs::kBig, hs::kBig, t0, t1));
    }
  }
}

BOOST_AUTO_TEST_CASE(DamagedSidecarsAreRefused)
{
  SidecarCase c;
  BOOST_REQUIRE(c.loads());
  const std::string good = readAll(c.sidecar);
  // truncated anywhere: refused, never a crash or an allocation failure
  for (size_t length = 0; length < good.size(); length += std::max<size_t>(1, good.size() / 97)) {
    writeAll(c.sidecar, good.substr(0, length));
    BOOST_CHECK_MESSAGE(!c.loads(), "truncated to " << length << " bytes and loaded");
  }
  // one byte flipped anywhere in the payload: refused
  for (size_t at = 8; at < good.size(); at += std::max<size_t>(1, good.size() / 89)) {
    std::string bad = good;
    bad[at] = char(bad[at] ^ 0x5a);
    writeAll(c.sidecar, bad);
    BOOST_CHECK_MESSAGE(!c.loads(), "byte " << at << " flipped and loaded");
  }
  // a trailing byte: refused
  writeAll(c.sidecar, good + "x");
  BOOST_CHECK(!c.loads());
  writeAll(c.sidecar, good);
  BOOST_CHECK(c.loads());
}

BOOST_AUTO_TEST_CASE(SidecarWithBadValuesIsRefused)
{
  SidecarCase c;
  const std::string digest = hy::sha256Hex(c.surfaces.string());
  // a NaN epsilon, a negative epsilon and an unknown status, each written by the writer itself
  for (int damage = 0; damage < 3; ++damage) {
    std::vector<double> epsilon = c.h->patchEpsilon;
    std::vector<hy::PatchStatus> status = c.h->patchStatus;
    if (damage == 0) {
      epsilon[0] = std::numeric_limits<double>::quiet_NaN();
    } else if (damage == 1) {
      epsilon[1] = -1.e-3;
    } else {
      status[0] = static_cast<hy::PatchStatus>(7);
    }
    const auto bad = hy::assembleHybrid(c.f.exact, c.h->vertices, c.h->triangles, c.h->trianglePatch, epsilon,
                                        c.h->options, status);
    BOOST_REQUIRE(bad);
    BOOST_REQUIRE(hy::writeHybridSidecar(c.sidecar.string(), *bad, digest));
    BOOST_CHECK_MESSAGE(!c.loads(), "damage " << damage << " loaded");
  }
}

BOOST_AUTO_TEST_CASE(VolumeGuardRefusesASidecarWhoseMeshIsOffsetOrScaled)
{
  // fine enough that epsilon is small against the radius, so that the mesh's area hardly grows with the offset
  SidecarCase c(32);
  const hy::VolumeCheck faithful = hy::checkVolume(*c.h);
  BOOST_REQUIRE(faithful.applies);
  BOOST_TEST_MESSAGE("faithful split sphere: " << faithful.ratio() << " of the bound");
  BOOST_CHECK_LT(faithful.ratio(), 0.5);
  const std::string digest = hy::sha256Hex(c.surfaces.string());
  // the mesh scaled about the centre so that it moves out, or in, by 1.5 times epsilon along the sphere's normal
  for (const double offset : {1.5 * c.h->maxEpsilon, -1.5 * c.h->maxEpsilon}) {
    std::vector<hs::Vec3> vertices = c.h->vertices;
    for (hs::Vec3& v : vertices) {
      v = v * (1. + offset / 10.);
    }
    const auto planted = hy::assembleHybrid(c.f.exact, vertices, c.h->triangles, c.h->trianglePatch,
                                            c.h->patchEpsilon, c.h->options, c.h->patchStatus, c.h->crossingsLeft);
    BOOST_REQUIRE(planted);
    BOOST_CHECK_GT(hy::checkVolume(*planted).ratio(), 1.);
    BOOST_REQUIRE(hy::writeHybridSidecar(c.sidecar.string(), *planted, digest));
    std::string reason;
    BOOST_CHECK(!hy::loadHybrid(c.sidecar.string(), c.surfaces.string(), c.f.exact, hy::testOptions(), &reason));
    BOOST_TEST_MESSAGE(reason);
    BOOST_CHECK(reason.find("its mesh encloses") != std::string::npos);
  }
}

BOOST_AUTO_TEST_CASE(VolumeGuardRefusesTwoConcentricSpheresAroundOne)
{
  // a sphere of radius 10 meshed as a shell 0.02 cm either side of it: both walls within epsilon of the sphere, but
  // the mesh puts the centre outside
  MeshFixture f;
  f.exact = hs::buildSurfaceData(
    {hy::test::sphereBand(10., 0., 0.5 * hs::kPi, false), hy::test::sphereBand(10., 0.5 * hs::kPi, hs::kPi, false)},
    1.e-7);
  hy::test::appendSphereMesh(f, 10.02, 64, 128, 0, 1, false);
  hy::test::appendSphereMesh(f, 9.98, 64, 128, 0, 1, true);
  const double deflection = 0.02 + hy::test::sphereMeshSag(f, 10.02, 0, f.triangles.size() / 2);
  f.deflection = {deflection, deflection};
  std::string reason;
  BOOST_CHECK(!hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions(),
                                          {}, &reason));
  BOOST_TEST_MESSAGE(reason);
  BOOST_CHECK(reason.find("its mesh encloses") != std::string::npos);
  // without the guard the shell decides containment and gets the centre wrong
  hy::testing::Hooks unguarded;
  unguarded.volumeGuard = false;
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection,
                                            hy::testOptions(), unguarded);
  BOOST_REQUIRE(h);
  BOOST_CHECK(h->meshContainment);
  const double centre[3] = {0., 0., 0.};
  BOOST_CHECK(hs::classify(*f.exact, centre) == PointClass::Inside);
  BOOST_CHECK(hy::classify(*h, centre) == PointClass::Outside);
}

BOOST_AUTO_TEST_CASE(VolumeGuardRefusesExtraWallsThatWouldWidenTheirOwnBound)
{
  // a sidecar's sphere meshed as walls at 10, 10 - 1.5 e (inward) and 10 - 3 e: the shell between the inner two is
  // outside the band and wrongly outside; three walls of mesh area must not triple the bound
  MeshFixture f;
  f.exact = hs::buildSurfaceData(
    {hy::test::sphereBand(10., 0., 0.5 * hs::kPi, false), hy::test::sphereBand(10., 0.5 * hs::kPi, hs::kPi, false)},
    1.e-7);
  const double e = 0.05;
  hy::test::appendSphereMesh(f, 10., 64, 128, 0, 1, false);
  hy::test::appendSphereMesh(f, 10. - 1.5 * e, 64, 128, 0, 1, true);
  hy::test::appendSphereMesh(f, 10. - 3. * e, 64, 128, 0, 1, false);
  const auto h = hy::assembleHybrid(f.exact, f.vertices, f.triangles, f.patch, {e, e}, hy::testOptions());
  BOOST_REQUIRE(h);
  BOOST_REQUIRE(h->meshContainment);
  const hy::VolumeCheck check = hy::checkVolume(*h);
  BOOST_TEST_MESSAGE("three walls: " << check.ratio() << " of the bound");
  BOOST_CHECK(!check.passes());
}

namespace
{
/// One trimmed patch alone, meshed by a grid over its parametric box that keeps the triangles whose corners and
/// centroid lie on the patch: the mesh stops short of the trims, which the measurement and the check must cover.
template <typename PointAt>
MeshFixture gridMeshedPatch(std::shared_ptr<hs::BoundedSurface> patch, PointAt&& pointAt, double u0, double u1,
                            double v0, double v1, int cells)
{
  MeshFixture f;
  f.exact = hs::buildSurfaceData({patch}, 1.e-7);
  std::vector<int> index((cells + 1) * (cells + 1));
  std::vector<std::array<double, 2>> uv;
  for (int i = 0; i <= cells; ++i) {
    for (int j = 0; j <= cells; ++j) {
      index[i * (cells + 1) + j] = int(f.vertices.size());
      uv.push_back({u0 + (u1 - u0) * i / cells, v0 + (v1 - v0) * j / cells});
      f.vertices.push_back(pointAt(uv.back()[0], uv.back()[1]));
    }
  }
  auto onPatch = [&](const hs::Vec3& p) { return patch->containsPointOnSurface(p); };
  for (int i = 0; i < cells; ++i) {
    for (int j = 0; j < cells; ++j) {
      const int a = index[i * (cells + 1) + j], b = index[(i + 1) * (cells + 1) + j];
      const int c = index[(i + 1) * (cells + 1) + j + 1], d = index[i * (cells + 1) + j + 1];
      for (const std::array<int, 3>& t : {std::array<int, 3>{a, b, c}, std::array<int, 3>{a, c, d}}) {
        // the centroid in parameter space, mapped onto the patch: a chord's centroid lies off a curved patch
        const hs::Vec3 centroid = pointAt((uv[t[0]][0] + uv[t[1]][0] + uv[t[2]][0]) / 3.,
                                          (uv[t[0]][1] + uv[t[1]][1] + uv[t[2]][1]) / 3.);
        if (onPatch(f.vertices[t[0]]) && onPatch(f.vertices[t[1]]) && onPatch(f.vertices[t[2]]) && onPatch(centroid)) {
          f.triangles.push_back(t);
          f.patch.push_back(0);
        }
      }
    }
  }
  f.deflection = {0.};
  f.reach = 4.;
  return f;
}

std::vector<MeshFixture> trimmedPatches()
{
  using hs::Curve2D;
  std::vector<MeshFixture> fixtures;
  std::string error;
  // a cylinder with a polygon trim and a circular hole, as in the core tests
  auto cylinder = std::make_shared<hs::CylindricalBoundedSurface>();
  BOOST_REQUIRE(cylinder->initialize(
    {0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 2., -1., 1., -0.5, 2., false,
    {Curve2D::makeLine({-0.5, -1.}, {1.5, -1.}), Curve2D::makeLine({1.5, -1.}, {1.5, 1.}),
     Curve2D::makeLine({1.5, 1.}, {-0.5, 1.}), Curve2D::makeLine({-0.5, 1.}, {-0.5, -1.})},
    {{Curve2D::makeCircle({0.5, 0.}, 0.3, true)}}, error));
  fixtures.push_back(gridMeshedPatch(
    cylinder, [&](double phi, double h) { return cylinder->pointAt(phi, h); }, -0.5, 1.5, -1., 1., 40));
  // a cone with a triangular trim
  auto cone = std::make_shared<hs::ConicalBoundedSurface>();
  BOOST_REQUIRE(cone->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 1., 3., -1., 1., 5.5, 2., false,
                                 {Curve2D::makeLine({5.6, -0.9}, {7.4, -0.9}),
                                  Curve2D::makeLine({7.4, -0.9}, {6.5, 0.9}),
                                  Curve2D::makeLine({6.5, 0.9}, {5.6, -0.9})},
                                 {}, error));
  fixtures.push_back(
    gridMeshedPatch(cone, [&](double phi, double h) { return cone->pointAt(phi, h); }, 5.5, 7.5, -1., 1., 40));
  // a plane trimmed by an arc and a B-spline, with a circular hole
  auto plane = std::make_shared<hs::CurvedPlanarBoundedSurface>();
  BOOST_REQUIRE(plane->initialize(
    {0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.},
    {Curve2D::makeArc({0., 0.}, 3., 0., hs::kPi),
     Curve2D::makeBSpline(2, {{-3., 0.}, {0., -1.}, {3., 0.}}, {}, {0., 0., 0., 1., 1., 1.})},
    {{Curve2D::makeCircle({0., 1.}, 0.5, true)}}, error));
  fixtures.push_back(
    gridMeshedPatch(plane, [&](double u, double v) { return plane->toGlobal({u, v}); }, -3., 3., -1., 3., 60));
  return fixtures;
}

/// Ray distance and containment answers that differ from the exact solid, and safeties above the true distance as a
/// ray probe bounds it (the exact safety of a wire-trimmed quadric ignores its trim, so it cannot be the reference).
long trimmedDifferences(const MeshFixture& f, const hy::HybridData& h, int count, unsigned seed)
{
  long differ = 0;
  for (const auto& ray : hy::test::concentratedRays(f, std::max(h.maxEpsilon, 1.e-3), count, seed)) {
    const double* p = ray.data();
    const double* d = ray.data() + 3;
    differ += hy::distanceToIn(h, p, d, hs::kBig) != hs::distanceToIn(*f.exact, p, d, hs::kBig);
    differ += hy::distanceToOut(h, p, d, hs::kBig) != hs::distanceToOut(*f.exact, p, d, hs::kBig);
    differ += hy::classify(h, p) != hs::classify(*f.exact, p);
    const double bound = hy::safety(h, p);
    if (bound > hs::safety(*f.exact, p, false)) {
      // the nearest in-trim hit of rays in 2000 directions bounds the true distance from above
      double probe = hs::kBig;
      std::vector<hs::RayHit> hits;
      for (int k = 0; k < 2000; ++k) {
        const double z = 1. - 2. * (k + 0.5) / 2000.;
        const double r = std::sqrt(1. - z * z);
        const hs::Vec3 dir{r * std::cos(2.399963229728653 * k), r * std::sin(2.399963229728653 * k), z};
        hits.clear();
        f.exact->surfaces[0]->appendIntersections(hs::detail::toVec3(p), dir, 0., probe, hits);
        for (const auto& hit : hits) {
          if (!hit.outsideTrim) {
            probe = std::min(probe, hit.distance);
          }
        }
      }
      differ += bound > probe;
    }
  }
  return differ;
}

/// The split sphere of 96 x 192 with one mid-latitude triangle (5 < z < 5.5) removed, and that triangle's centroid.
MeshFixture sphereWithSmallHole(hs::Vec3& centroid)
{
  MeshFixture f = hy::test::splitSphere(96, 192);
  size_t gone = 0;
  for (size_t t = 0; t < f.triangles.size(); ++t) {
    const auto& tri = f.triangles[t];
    const double z = (f.vertices[tri[0]].zCoord + f.vertices[tri[1]].zCoord + f.vertices[tri[2]].zCoord) / 3.;
    if (z > 5. && z < 5.5) {
      gone = t;
      break;
    }
  }
  const auto& tri = f.triangles[gone];
  centroid = (f.vertices[tri[0]] + f.vertices[tri[1]] + f.vertices[tri[2]]) * (1. / 3.);
  f.triangles.erase(f.triangles.begin() + std::ptrdiff_t(gone));
  f.patch.erase(f.patch.begin() + std::ptrdiff_t(gone));
  return f;
}

/// distanceToIn answers that differ from the exact solid on rays from outside aimed at \a target.
long differAt(const MeshFixture& f, const hy::HybridData& h, const hs::Vec3& target)
{
  std::mt19937_64 engine(5);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long differ = 0;
  for (int i = 0; i < 4000; ++i) {
    hs::Vec3 d{unit(engine), unit(engine), unit(engine)};
    if (hs::norm(d) < 0.1 || hs::norm(d) > 1.) {
      continue;
    }
    d = hs::normalized(d);
    if (hs::dot(d, target) > -0.3 * hs::norm(target)) {
      continue;
    }
    const hs::Vec3 o = target - d * 5.;
    const double p[3] = {o.xCoord, o.yCoord, o.zCoord};
    const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
    differ += hy::distanceToIn(h, p, dir, hs::kBig) != hs::distanceToIn(*f.exact, p, dir, hs::kBig);
  }
  return differ;
}

/// distanceToIn answers that differ from the exact loop oracle on rays from \a far cm at the +x edge of a box face.
long farDifferences(const MeshFixture& f, const hy::HybridData& h, const hs::Vec3& half, const hs::Vec3& centre,
                    double far)
{
  std::mt19937_64 engine(7);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long differ = 0;
  for (int tried = 0; tried < 20000;) {
    hs::Vec3 d{unit(engine), unit(engine), unit(engine)};
    if (hs::norm(d) < 0.1 || hs::norm(d) > 1. || d.zCoord > -0.05 * hs::norm(d)) {
      continue;
    }
    d = hs::normalized(d);
    const hs::Vec3 target =
      hs::Vec3{half.xCoord - 1.e-4 * (0.5 + 0.5 * unit(engine)), half.yCoord * unit(engine), half.zCoord} + centre;
    const hs::Vec3 o = target - d * far;
    const double p[3] = {o.xCoord, o.yCoord, o.zCoord};
    const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
    differ += hy::distanceToIn(h, p, dir, hs::kBig) != hs::distanceToInLoop(*f.exact, p, dir, hs::kBig);
    ++tried;
  }
  return differ;
}
} // namespace

BOOST_AUTO_TEST_CASE(WireAndSplineTrimmedPatchesStayExact)
{
  // single open patches: the closure fallback is off, so that what is tested is the coverage of their trims
  hy::testing::Hooks openPatch;
  openPatch.closureFallback = false;
  for (const MeshFixture& f : trimmedPatches()) {
    BOOST_TEST_MESSAGE("trimmed patch with " << f.triangles.size() << " triangles");
    BOOST_REQUIRE_GT(f.triangles.size(), 100u);
    const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection,
                                              hy::testOptions(), openPatch);
    BOOST_CHECK_EQUAL(trimmedDifferences(f, *h, 20000, 3), 0);
    // caught variant: the deflection of 0 trusted, the mesh's shortfall at the trims unseen
    hy::testing::Hooks trusting = openPatch;
    trusting.trustDeflection = true;
    const auto broken =
      hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions(), trusting);
    BOOST_CHECK_GT(trimmedDifferences(f, *broken, 20000, 3), 0);
  }
}

BOOST_AUTO_TEST_CASE(SafetyOverAFallbackPatchIsALowerBoundAndTight)
{
  // the +z face has no triangles, so it falls back to its cover box and its exact distance
  MeshFixture f = hy::test::box(3., 4., 5.);
  std::vector<std::array<int, 3>> triangles;
  std::vector<int> patches;
  for (size_t t = 0; t < f.triangles.size(); ++t) {
    if (f.patch[t] != 4) {
      triangles.push_back(f.triangles[t]);
      patches.push_back(f.patch[t]);
    }
  }
  f.triangles = triangles;
  f.patch = patches;
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
  BOOST_REQUIRE(h->patchUncovered[4]);
  std::mt19937_64 engine(2);
  std::uniform_real_distribution<double> unit(-1., 1.);
  for (int i = 0; i < 20000; ++i) {
    // above the +z face, where its fallback distance is the answer
    const double p[3] = {3. * unit(engine), 4. * unit(engine), 5. + 0.5 * (1. + unit(engine))};
    const double exact = hs::safety(*f.exact, p, false);
    const double bound = hy::safety(*h, p);
    BOOST_REQUIRE_LE(bound, exact);
    BOOST_REQUIRE_GE(bound, exact - 2. * h->maxEpsilon - 1.e-9);
  }
}

BOOST_AUTO_TEST_CASE(EachReviewSafeguardBites)
{
  // C1: without the crossing check the wall's crossing meshes decide containment
  const MeshFixture wall = nestedSpheres({{10., 8, false}, {9.95, 48, true}});
  hy::testing::Hooks noCheck;
  noCheck.checkCrossings = false;
  const auto unchecked =
    hy::buildHybridWithPatches(wall.exact, wall.vertices, wall.triangles, wall.patch, wall.deflection,
                               hy::testOptions(), noCheck);
  BOOST_CHECK_GT(wrongInside(wall, *unchecked, 8., 5000, 3), 0);
  // C1: crossings found but not repaired leave the mesh out of containment, which stays exact
  hy::testing::Hooks noRepair;
  noRepair.repairCrossings = false;
  const auto unrepaired =
    hy::buildHybridWithPatches(wall.exact, wall.vertices, wall.triangles, wall.patch, wall.deflection,
                               hy::testOptions(), noRepair);
  BOOST_CHECK_GT(unrepaired->crossingsLeft, 0);
  BOOST_CHECK(!unrepaired->meshContainment);
  BOOST_CHECK_EQUAL(wrongInside(wall, *unrepaired, 8., 5000, 3), 0);
  // C2: the absolute float walk loses far crossings
  const hs::Vec3 half{3., 4., 5.};
  const hs::Vec3 centre{3000., -2000., 1000.};
  const MeshFixture box = offsetBox(half, centre);
  hy::testing::Hooks absolute;
  absolute.relativeTraversal = false;
  // on bvh v2, whose walk has no advance of its own; Embree's backend advances to its root box itself
  hy::HybridBuildOptions onBvh2;
  onBvh2.accel = Accel::Bvh2;
  const auto absoluteWalk =
    hy::buildHybridWithPatches(box.exact, box.vertices, box.triangles, box.patch, box.deflection, onBvh2, absolute);
  BOOST_CHECK_GT(farDifferences(box, *absoluteWalk, half, centre, 1.e4), 0);
  // C3: without the closure fallback the small hole of a fine mesh loses crossings; the coverage check, which
  // since I1 also sees this hole, is off too, as it missed it on the reviewed branch
  hs::Vec3 centroid;
  const MeshFixture holed = sphereWithSmallHole(centroid);
  hy::testing::Hooks keepOpen;
  keepOpen.closureFallback = false;
  keepOpen.verifyCoverage = false;
  const auto open =
    hy::buildHybridWithPatches(holed.exact, holed.vertices, holed.triangles, holed.patch, holed.deflection,
                               hy::testOptions(),
                               keepOpen);
  BOOST_CHECK_GT(differAt(holed, *open, centroid), 0);
}

BOOST_AUTO_TEST_CASE(DistanceToANeedleTriangleKeepsItsDigits)
{
  // a needle 48 cm long and 0.05 um wide, as a mesher leaves on long free-form faces; every point lies on it
  hy::HybridData h;
  h.vertices = {{0., 0., 0.}, {0.2, 0.1, -48.}, {0.19999, 0.1, -47.9987}};
  h.triangles = {{0, 1, 2}};
  std::mt19937 engine(1);
  std::uniform_real_distribution<double> unit(0., 1.);
  double worst = 0.;
  double worstEricson = 0.;
  for (int k = 0; k < 20000; ++k) {
    const double s = unit(engine);
    const double t = 0.0005 + 0.999 * unit(engine);
    const hs::Vec3 q = h.vertices[0] + ((h.vertices[1] - h.vertices[0]) * (1. - t) + (h.vertices[2] - h.vertices[0]) * t) * s;
    worst = std::max(worst, hy::detail::pointTriangleDistanceSq(h, 0, q));
    worstEricson = std::max(worstEricson, hepcad::mesh::detail::pointTriangleDistSq(
                                            hy::detail::toMesh(q), hy::detail::toMesh(h.vertices[0]),
                                            hy::detail::toMesh(h.vertices[1]), hy::detail::toMesh(h.vertices[2])));
  }
  BOOST_CHECK_LT(std::sqrt(worst), 1.e-6);
  BOOST_CHECK_GT(std::sqrt(worstEricson), 1.e-3); // the barycentric projection, as mesh::detail has it
  // three distinct corners on a line: the distance to the segment they span
  h.vertices = {{0., 0., 0.}, {48., 0., 0.}, {20., 0., 0.}};
  for (int k = 0; k < 2000; ++k) {
    const hs::Vec3 q{-5. + 58. * unit(engine), unit(engine) - 0.5, 0.};
    const double along = std::clamp(q.xCoord, 0., 48.);
    const double truth = (q.xCoord - along) * (q.xCoord - along) + q.yCoord * q.yCoord;
    BOOST_CHECK_SMALL(hy::detail::pointTriangleDistanceSq(h, 0, q) - truth, 1.e-9);
  }
}

BOOST_AUTO_TEST_CASE(BSplineTrimToleranceIsInTheEpsilon)
{
  // the plane trimmed by a B-spline: its epsilon holds the trim's representation tolerance, the others' none
  for (const MeshFixture& f : trimmedPatches()) {
    const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
    BOOST_REQUIRE(h);
    const double trim = f.exact->surfaces[0]->trimRepresentationLength();
    const double sampled = h->options.safetyFactor * std::max(h->meshToPatch[0], h->patchToMesh[0]);
    BOOST_CHECK_GE(h->patchEpsilon[0], std::max(h->patchDeflection[0], sampled) + h->options.epsilonFloor + trim);
  }
  BOOST_CHECK_GT(trimmedPatches().back().exact->surfaces[0]->trimRepresentationLength(), 0.);
}

BOOST_AUTO_TEST_CASE(InTrimSamplesAreHeldToEpsilon)
{
  // I1: the +z face overhangs its neighbours by 2e-4 cm; with epsilon from the deflection alone the coverage check
  // must widen it, since the safety subtracts epsilon only, not the trim band
  const MeshFixture f = hy::test::box(3., 4., 5., 1.e-4, 4.5e-4, 2.e-4);
  hy::testing::Hooks checked;
  checked.skipMeasurement = true;
  checked.closureFallback = true;
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection,
                                            hy::testOptions(), checked);
  BOOST_CHECK(h->patchStatus[4] == hy::PatchStatus::Widened);
  BOOST_CHECK_EQUAL(hy::test::differences(*f.exact, *h, hy::test::concentratedRays(f, 1.e-3, 40000, 1)).total(), 0);
  // caught variant: the check accepts in-trim samples anywhere in the slab; the volume guard refuses it too, so it is
  // built without the guard
  checked.checkInTrimAgainstPad = true;
  BOOST_CHECK(!hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions(),
                                          checked));
  checked.volumeGuard = false;
  const auto broken = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection,
                                                 hy::testOptions(), checked);
  BOOST_CHECK_GT(hy::test::differences(*f.exact, *broken, hy::test::concentratedRays(f, 1.e-3, 40000, 1)).safety, 0);
}

BOOST_AUTO_TEST_CASE(TouchingFacesCannotBeRepairedAndStayExact)
{
  // a box with a second +z face lying on the first: the meshes coincide, so no refinement separates them
  MeshFixture f = hy::test::box(3., 4., 5.);
  auto lid = std::make_shared<hs::PlanarBoundedSurface>();
  std::string error;
  BOOST_REQUIRE(lid->initialize({-3., -4., 5.}, {1., 0., 0.}, {0., 1., 0.}, {{0., 0.}, {6., 0.}, {6., 8.}, {0., 8.}},
                                {}, error));
  hs::SurfaceList surfaces = f.exact->surfaces;
  surfaces.push_back(lid);
  f.exact = hs::buildSurfaceData(surfaces, 1.e-7);
  const int b = int(f.vertices.size());
  for (const auto& v : {hs::Vec3{-3., -4., 5.}, hs::Vec3{3., -4., 5.}, hs::Vec3{-3., 4., 5.}, hs::Vec3{3., 4., 5.}}) {
    f.vertices.push_back(v);
  }
  f.triangles.push_back({b, b + 1, b + 3});
  f.triangles.push_back({b, b + 3, b + 2});
  f.patch.push_back(6);
  f.patch.push_back(6);
  f.deflection.push_back(0.);
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
  BOOST_CHECK_GT(h->crossingsLeft, 0);
  BOOST_CHECK(!h->meshContainment);
  // a repair that does not converge hands back the mesher's own mesh, unchanged, with its crossings marked
  BOOST_CHECK_EQUAL(h->triangles.size(), f.triangles.size());
  BOOST_CHECK_EQUAL(h->crossingsLeft, h->crossingsFound);
  BOOST_CHECK_EQUAL(hy::test::differences(*f.exact, *h, hy::test::concentratedRays(f, 1.e-3, 20000, 8)).total(), 0);
}

BOOST_AUTO_TEST_CASE(FarRaysThroughAThinWallClusterAsTheExactLoop)
{
  // a plate 0.008 cm thick seen from 1 km: from the advanced origin entry and exit are two clusters, which the
  // pruning margin must keep apart as the exact loop does
  const hs::Vec3 half{3., 4., 0.004};
  const MeshFixture f = offsetBox(half, {0., 0., 0.});
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
  std::mt19937_64 engine(13);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long differ = 0;
  for (int tried = 0; tried < 4000;) {
    hs::Vec3 d{unit(engine), unit(engine), unit(engine)};
    if (hs::norm(d) < 0.1 || hs::norm(d) > 1. || d.zCoord > -0.3 * hs::norm(d)) {
      continue;
    }
    d = hs::normalized(d);
    const hs::Vec3 target{2.9 * unit(engine), 3.9 * unit(engine), 0.};
    const hs::Vec3 o = target - d * 1.e5;
    const double p[3] = {o.xCoord, o.yCoord, o.zCoord};
    const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
    differ += hy::distanceToIn(*h, p, dir, hs::kBig) != hs::distanceToInLoop(*f.exact, p, dir, hs::kBig);
    ++tried;
  }
  BOOST_CHECK_EQUAL(differ, 0);
}

BOOST_AUTO_TEST_CASE(FarRaysEqualTheRayFromNearby)
{
  // the hybrid over each far-ray shape's display mesh, on the backend HEPCAD_HYBRID_ACCEL names
  namespace far = hepcad::test::far;
  far::checkFarRays(
    [](const std::string& name, const hs::SurfaceList& surfaces) {
      std::shared_ptr<const hs::SurfaceData> exact = hs::buildSurfaceData(surfaces, 1.e-7);
      std::shared_ptr<const hy::HybridData> h = hy::buildHybrid(exact, exact->displayVertices,
                                                                exact->displayTriangles, hy::testOptions());
      BOOST_REQUIRE(h);
      far::Part part;
      part.name = name;
      part.distanceToIn = [h](const double* p, const double* d) { return hy::distanceToIn(*h, p, d, hs::kBig); };
      part.centre = {exact->origin[0], exact->origin[1], exact->origin[2]};
      part.half = {exact->half[0], exact->half[1], exact->half[2]};
      part.aimAt(exact->displayVertices, exact->displayTriangles);
      return part;
    },
    2000);
}

namespace
{
/// Hybrid answers that differ from the exact solid in the crescents between each cap's arcs and its mesh chords:
/// ray distances out through the cap and in from beyond it, and containment, at depths \a depths below and above
/// the cap. \a queries counts the answers compared.
long crescentDifferences(const MeshFixture& f, const hy::HybridData& h, double radius, double halfHeight, int chords,
                         long& queries)
{
  const int n = 4 * chords;
  const double sag = radius * (1. - std::cos(hs::kPi / n));
  long differ = 0;
  queries = 0;
  for (int k = 0; k < n; ++k) {
    for (const double across : {0.1, 0.5, 0.9}) {
      for (const double along : {0.25, 0.5, 0.75}) {
        const double phi = hs::kTwoPi * (k + along) / n;
        const double rho = radius - across * sag;
        for (const double side : {1., -1.}) {
          for (const double depth : {1.e-6, 1.e-5, 1.e-4}) {
            const double in[3] = {rho * std::cos(phi), rho * std::sin(phi), side * (halfHeight - depth)};
            const double out[3] = {in[0], in[1], side * (halfHeight + depth)};
            const double up[3] = {0., 0., side};
            const double down[3] = {0., 0., -side};
            differ += hy::distanceToOut(h, in, up, hs::kBig) != hs::distanceToOut(*f.exact, in, up, hs::kBig);
            differ += hy::distanceToIn(h, out, down, hs::kBig) != hs::distanceToIn(*f.exact, out, down, hs::kBig);
            differ += hy::classify(h, in) != hs::classify(*f.exact, in);
            differ += hy::classify(h, out) != hs::classify(*f.exact, out);
            queries += 4;
          }
        }
      }
    }
  }
  return differ;
}
} // namespace

BOOST_AUTO_TEST_CASE(CircularTrimChordSagIsCovered)
{
  // the caps' mesh cuts chords across their arcs, and the 33 fixed samples of each quarter arc fall on the 32 chord
  // vertices: the crescents between arc and chord must still lie within the caps' epsilon
  const double radius = 1., halfHeight = 5.;
  const int chords = 32;
  const MeshFixture f = hy::test::discCappedCylinder(radius, halfHeight, chords);
  const double sag = radius * (1. - std::cos(hs::kPi / (4 * chords)));
  const auto h = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, hy::testOptions());
  BOOST_REQUIRE(h);
  BOOST_TEST_MESSAGE("sag " << sag << ", cap epsilon " << h->patchEpsilon[1] << " and " << h->patchEpsilon[2]);
  BOOST_CHECK_GE(h->patchEpsilon[1], sag);
  BOOST_CHECK_GE(h->patchEpsilon[2], sag);
  BOOST_CHECK_LE(h->patchEpsilon[1], 3. * sag);
  BOOST_CHECK_LE(h->patchEpsilon[2], 3. * sag);
  long queries = 0;
  BOOST_CHECK_EQUAL(crescentDifferences(f, *h, radius, halfHeight, chords, queries), 0);
  BOOST_TEST_MESSAGE(queries << " crescent queries");
  BOOST_CHECK_EQUAL(hy::test::differences(*f.exact, *h, hy::test::concentratedRays(f, h->maxEpsilon, 40000, 3)).total(),
                    0);
  // the coverage check alone finds the crescents of a measurement at the 33 fixed samples; at thirty times the caps'
  // epsilon they fall back
  hy::testing::Hooks sparse;
  sparse.sparseTrimMeasurement = true;
  const auto checked = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection,
                                                  hy::testOptions(), sparse);
  BOOST_REQUIRE(checked);
  BOOST_CHECK(checked->patchStatus[1] == hy::PatchStatus::Fallback);
  BOOST_CHECK(checked->patchStatus[2] == hy::PatchStatus::Fallback);
  BOOST_CHECK_EQUAL(crescentDifferences(f, *checked, radius, halfHeight, chords, queries), 0);
  // caught variant: the check at the 33 fixed samples too
  sparse.sparseTrimCheck = true;
  const auto broken = hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection,
                                                 hy::testOptions(), sparse);
  BOOST_REQUIRE(broken);
  BOOST_CHECK_LT(broken->patchEpsilon[1], sag);
  BOOST_CHECK_GT(crescentDifferences(f, *broken, radius, halfHeight, chords, queries), 0);
}
