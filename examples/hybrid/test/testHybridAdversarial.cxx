// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Broken meshes and mappings: the hybrid must stay exact through its coverage check and fallback. Each case also
// runs the broken variant it guards against and requires that variant to differ, so the case is shown to bite.

#define BOOST_TEST_MODULE Test hybrid adversarial
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "HybridFixtures.h"
#include "HybridTestOptions.h"

#include <algorithm>

using namespace hepcad;
namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;
using hy::test::MeshFixture;

namespace
{
/// The conversion path: given patch ids, the mesher's deflection, measured and checked epsilon; \a hooks break one
/// safeguard.
std::shared_ptr<const hy::HybridData> prepared(const MeshFixture& f, const hy::testing::Hooks& hooks = {},
                                               hy::HybridBuildOptions options = hy::testOptions())
{
  return hy::buildHybridWithPatches(f.exact, f.vertices, f.triangles, f.patch, f.deflection, options, hooks);
}

/// Broken variant: the mesher's deflection is trusted, nothing is sampled or checked.
hy::testing::Hooks trustingDeflection()
{
  hy::testing::Hooks hooks;
  hooks.trustDeflection = true;
  return hooks;
}

/// Differences on rays concentrated at the triangles of \a rays (the intact mesh, when \a f is a damaged one).
hy::test::Differences check(const MeshFixture& f, const hy::HybridData& h, int count = 20000, unsigned seed = 1,
                            const MeshFixture* rays = nullptr)
{
  return hy::test::differences(
    *f.exact, h, hy::test::concentratedRays(rays ? *rays : f, std::max(h.maxEpsilon, 1.e-3), count, seed));
}

/// Index of the first triangle of \a patch whose centroid lies between \a minZ and \a maxZ from the equator plane.
size_t triangleOf(const MeshFixture& f, int patch, double minZ, double maxZ = 1.e30)
{
  for (size_t t = 0; t < f.triangles.size(); ++t) {
    const auto& tri = f.triangles[t];
    const hs::Vec3 c = (f.vertices[tri[0]] + f.vertices[tri[1]] + f.vertices[tri[2]]) * (1. / 3.);
    if (f.patch[t] == patch && std::abs(c.zCoord) > minZ && std::abs(c.zCoord) < maxZ) {
      return t;
    }
  }
  throw std::runtime_error("no such triangle");
}
} // namespace

BOOST_AUTO_TEST_CASE(CorrectMeshesAreExactAndNeedNoFallback)
{
  for (const MeshFixture& f : {hy::test::splitSphere(), hy::test::box(3., 4., 5.), hy::test::hollowSphere(2.)}) {
    const auto h = prepared(f);
    BOOST_REQUIRE(h);
    BOOST_CHECK_EQUAL(h->fallbackPatches, 0);
    BOOST_CHECK_EQUAL(check(f, *h).total(), 0);
  }
}

BOOST_AUTO_TEST_CASE(MisassignedTriangleStaysExact)
{
  MeshFixture f = hy::test::splitSphere();
  // a northern triangle well away from the equator, given to the southern patch
  f.patch[triangleOf(f, 0, 5.)] = 1;
  const auto h = prepared(f);
  BOOST_CHECK_GT(h->widenedPatches + h->fallbackPatches, 0);
  BOOST_CHECK_EQUAL(check(f, *h).total(), 0);
  // caught variant: the mapping trusted with the mesher's deflection, no coverage check
  BOOST_CHECK_GT(check(f, *prepared(f, trustingDeflection())).total(), 0);
}

BOOST_AUTO_TEST_CASE(MissingTriangleStaysExact)
{
  const MeshFixture intact = hy::test::splitSphere();
  MeshFixture f = intact;
  // a large mid-latitude triangle; rays are aimed at the intact mesh, so some go through the hole
  const size_t gone = triangleOf(f, 0, 2., 6.);
  f.triangles.erase(f.triangles.begin() + std::ptrdiff_t(gone));
  f.patch.erase(f.patch.begin() + std::ptrdiff_t(gone));
  const auto h = prepared(f);
  BOOST_CHECK(!h->meshContainment); // the mesh has a hole
  // the hole is seen: epsilon grows past the mesher's deflection, or the check widens or drops the patch
  BOOST_CHECK(h->patchEpsilon[0] > 1.5 * f.deflection[0] || h->patchStatus[0] != hy::PatchStatus::Covered);
  BOOST_CHECK_EQUAL(check(f, *h, 40000, 1, &intact).total(), 0);
  // caught variant: no coverage check, and the patch kept although its mesh has a hole
  hy::testing::Hooks blind = trustingDeflection();
  blind.closureFallback = false;
  BOOST_CHECK_GT(check(f, *prepared(f, blind), 40000, 1, &intact).total(), 0);
}

BOOST_AUTO_TEST_CASE(UntriangulatedFaceStaysExact)
{
  // OCCT left the +z face without triangles
  MeshFixture f = hy::test::box(3., 4., 5.);
  std::vector<std::array<int, 3>> triangles;
  std::vector<int> patch;
  for (size_t t = 0; t < f.triangles.size(); ++t) {
    if (f.patch[t] != 4) {
      triangles.push_back(f.triangles[t]);
      patch.push_back(f.patch[t]);
    }
  }
  f.triangles = triangles;
  f.patch = patch;
  const auto h = prepared(f);
  BOOST_CHECK(h->patchUncovered[4]);
  BOOST_CHECK_EQUAL(check(f, *h).total(), 0);
  // caught variant: uncovered patches left out of the BVH
  hy::testing::Hooks dropping;
  dropping.keepUncovered = false;
  BOOST_CHECK_GT(check(f, *prepared(f, dropping)).total(), 0);
}

BOOST_AUTO_TEST_CASE(NearCoincidentFacesWithSwappedIdsStayExact)
{
  // a box with a second +z face 3e-5 cm above the first, and their triangles' ids swapped
  MeshFixture f = hy::test::box(3., 4., 5.);
  auto lid = std::make_shared<hs::PlanarBoundedSurface>();
  std::string error;
  BOOST_REQUIRE(lid->initialize({-3., -4., 5. + 3.e-5}, {1., 0., 0.}, {0., 1., 0.},
                                {{0., 0.}, {6., 0.}, {6., 8.}, {0., 8.}}, {}, error));
  hs::SurfaceList surfaces = f.exact->surfaces;
  surfaces.push_back(lid);
  f.exact = hs::buildSurfaceData(surfaces, 1.e-7);
  const size_t first = f.vertices.size();
  for (const auto& v : {hs::Vec3{-3., -4., 5. + 3.e-5}, hs::Vec3{3., -4., 5. + 3.e-5}, hs::Vec3{-3., 4., 5. + 3.e-5},
                        hs::Vec3{3., 4., 5. + 3.e-5}}) {
    f.vertices.push_back(v);
  }
  const int b = int(first);
  f.triangles.push_back({b, b + 1, b + 3});
  f.triangles.push_back({b, b + 3, b + 2});
  f.patch.push_back(6);
  f.patch.push_back(6);
  f.deflection.push_back(0.);
  for (int& p : f.patch) {
    p = p == 4 ? 6 : p == 6 ? 4 : p;
  }
  const auto h = prepared(f);
  BOOST_CHECK_EQUAL(check(f, *h).total(), 0);
  // caught variant: the swapped mapping trusted, so the slabs miss the faces by 2e-5 cm
  BOOST_CHECK_GT(check(f, *prepared(f, trustingDeflection())).total(), 0);
}

BOOST_AUTO_TEST_CASE(SeamWithinModelToleranceHasNoLostCrossings)
{
  // the +z face 1e-4 cm above the side faces and overhanging them by 2e-4 cm, under a model tolerance of 4.5e-4 cm;
  // the mesher's triangles stop at the box, so the overhang is covered by the trim band alone
  const MeshFixture f = hy::test::box(3., 4., 5., 1.e-4, 4.5e-4, 2.e-4);
  BOOST_CHECK_EQUAL(check(f, *prepared(f), 40000).total(), 0);
  // with the deflection trusted the band still keeps every crossing; the safety needs the measured epsilon, since the
  // overhang is patch area beyond the mesh
  const auto trusted = check(f, *prepared(f, trustingDeflection()), 40000);
  BOOST_TEST_MESSAGE("trusted deflection: distance " << trusted.distance << " containment " << trusted.containment
                                                     << " safety " << trusted.safety);
  BOOST_CHECK_EQUAL(trusted.distance + trusted.containment, 0);
  BOOST_CHECK_GT(trusted.safety, 0);
  // caught variant: slabs without the trim band, so crossings of the overhang are lost
  hy::testing::Hooks noBand = trustingDeflection();
  noBand.trimBandScale = 0.;
  BOOST_CHECK_GT(check(f, *prepared(f, noBand), 40000).total(), 0);
}

BOOST_AUTO_TEST_CASE(ThinShellContainmentGoesToThePatches)
{
  // a wall of 0.05 cm under a mesh whose sag is about 0.5 cm: the inner and outer meshes cross each other
  const MeshFixture f = hy::test::hollowSphere(0.05);
  const auto h = prepared(f);
  BOOST_CHECK_GT(2. * h->maxEpsilon, 0.05);
  BOOST_CHECK_EQUAL(check(f, *h, 40000).total(), 0);
  // caught variant: the mesh decides containment inside the epsilon band too
  hy::testing::Hooks meshEverywhere;
  meshEverywhere.bandToPatches = false;
  BOOST_CHECK_GT(check(f, *prepared(f, meshEverywhere), 40000).containment, 0);
}

BOOST_AUTO_TEST_CASE(RandomisedDifferentialNearSeamsAndTrims)
{
  // 400k queries over the fixtures, concentrated at vertices, edges and seams
  long total = 0;
  long broken = 0;
  for (const MeshFixture& f : {hy::test::splitSphere(), hy::test::box(3., 4., 5., 1.e-4, 4.5e-4, 2.e-4),
                               hy::test::hollowSphere(0.05), hy::test::hollowSphere(2.)}) {
    total += check(f, *prepared(f), 100000, 11).total();
    // caught variant: epsilon a tenth of what the mesh needs
    hy::testing::Hooks tooSmall = trustingDeflection();
    MeshFixture shrunk = f;
    for (double& d : shrunk.deflection) {
      d *= 0.1;
    }
    broken += check(shrunk, *prepared(shrunk, tooSmall), 20000, 12).total();
  }
  BOOST_CHECK_EQUAL(total, 0);
  BOOST_CHECK_GT(broken, 0);
}

BOOST_AUTO_TEST_CASE(CoverageCheckCatchesWhatTheMeasurementMissed)
{
  // a hole the weakened measurement (no random lines) cannot see: only the independent check can
  const MeshFixture intact = hy::test::splitSphere();
  MeshFixture f = intact;
  const size_t gone = triangleOf(f, 0, 2., 6.);
  f.triangles.erase(f.triangles.begin() + std::ptrdiff_t(gone));
  f.patch.erase(f.patch.begin() + std::ptrdiff_t(gone));
  hy::HybridBuildOptions weak = hy::testOptions();
  weak.randomRays = 0;
  // the closure fallback would catch the hole first; it is off here, so that only the coverage check can
  hy::testing::Hooks openMesh;
  openMesh.closureFallback = false;
  const auto h = prepared(f, openMesh, weak);
  BOOST_CHECK(h->patchStatus[0] != hy::PatchStatus::Covered);
  BOOST_CHECK_EQUAL(check(f, *h, 40000, 1, &intact).total(), 0);
  // caught variant: the coverage check disabled
  openMesh.verifyCoverage = false;
  BOOST_CHECK_GT(check(f, *prepared(f, openMesh, weak), 40000, 1, &intact).total(), 0);
}
