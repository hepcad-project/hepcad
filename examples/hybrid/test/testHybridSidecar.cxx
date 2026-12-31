// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid sidecar: given patch ids, epsilon from deflection and sampling at preparation, a load that never samples
// and refuses a sidecar made for other surfaces.

#define BOOST_TEST_MODULE Test hybrid sidecar
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/hybrid/HybridSidecar.h"
#include "HybridTestOptions.h"

#include "SurfaceFixtures.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

using namespace hepcad;
namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;
namespace fs = std::filesystem;

namespace
{
using Triangles = std::vector<std::array<int, 3>>;

/// Two hemispheres of radius 10 and a UV mesh of them, each triangle with its hemisphere.
struct Sphere {
  std::shared_ptr<const hs::SurfaceData> exact;
  std::vector<hs::Vec3> vertices;
  Triangles triangles;
  std::vector<int> patch;
};

Sphere makeSphere()
{
  hs::SurfaceList surfaces;
  for (const auto& [thetaMin, thetaMax] : {std::pair{0., 0.5 * hs::kPi}, std::pair{0.5 * hs::kPi, hs::kPi}}) {
    auto sphere = std::make_shared<hs::SphericalBoundedSurface>();
    std::string error;
    BOOST_REQUIRE(sphere->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 10., thetaMin, thetaMax, 0., hs::kTwoPi,
                                     false, error));
    surfaces.push_back(sphere);
  }
  Sphere s{hs::buildSurfaceData(surfaces, 1.e-7), {}, {}, {}};
  const int rings = 8;
  const int segments = 16;
  auto point = [&](int i, int j) {
    const double theta = hs::kPi * i / rings;
    const double phi = hs::kTwoPi * j / segments;
    return hs::Vec3{10. * std::sin(theta) * std::cos(phi), 10. * std::sin(theta) * std::sin(phi),
                    10. * std::cos(theta)};
  };
  // pole vertices once, rings in between
  s.vertices.push_back(point(0, 0));
  for (int i = 1; i < rings; ++i) {
    for (int j = 0; j < segments; ++j) {
      s.vertices.push_back(point(i, j));
    }
  }
  s.vertices.push_back(point(rings, 0));
  const int south = int(s.vertices.size()) - 1;
  auto index = [&](int i, int j) { return i == 0 ? 0 : i == rings ? south : 1 + (i - 1) * segments + (j % segments); };
  for (int i = 0; i < rings; ++i) {
    for (int j = 0; j < segments; ++j) {
      const int a = index(i, j), b = index(i + 1, j), c = index(i + 1, j + 1), d = index(i, j + 1);
      const int hemisphere = i < rings / 2 ? 0 : 1;
      if (i != rings - 1) {
        s.triangles.push_back({a, b, c});
        s.patch.push_back(hemisphere);
      }
      if (i != 0) {
        s.triangles.push_back({a, c, d});
        s.patch.push_back(hemisphere);
      }
    }
  }
  return s;
}

/// A scratch path unique to this process, so that parallel ctest runs never share a file.
fs::path unique(const std::string& name)
{
  return fs::temp_directory_path() / ("hepcad_" + std::to_string(::getpid()) + "_" + name);
}

/// A scratch file holding \a text.
fs::path scratchFile(const std::string& name, const std::string& text)
{
  const fs::path path = unique(name);
  std::ofstream(path, std::ios::binary) << text;
  return path;
}

/// Distance answers of two hybrids that differ, bit for bit, on random rays; safeties and classify too.
long differingAnswers(const hy::HybridData& a, const hy::HybridData& b)
{
  std::mt19937 engine(3);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long differ = 0;
  for (int i = 0; i < 3000; ++i) {
    const double p[3] = {14. * unit(engine), 14. * unit(engine), 14. * unit(engine)};
    double d[3] = {unit(engine), unit(engine), unit(engine)};
    const double n = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& c : d) {
      c /= n;
    }
    differ += hy::distanceToIn(a, p, d, hs::kBig) != hy::distanceToIn(b, p, d, hs::kBig);
    differ += hy::distanceToOut(a, p, d, hs::kBig) != hy::distanceToOut(b, p, d, hs::kBig);
    differ += hy::safety(a, p) != hy::safety(b, p);
    differ += hy::classify(a, p) != hy::classify(b, p);
  }
  return differ;
}
} // namespace

BOOST_AUTO_TEST_CASE(GivenPatchIdsAreKeptAndEpsilonCoversTheDeflection)
{
  const Sphere s = makeSphere();
  // a deflection well above the sag of this mesh, and one well below it
  const std::vector<double> deflection = {2., 1.e-4};
  const auto h = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, deflection, hy::testOptions());
  BOOST_CHECK(h->trianglePatch == s.patch);
  BOOST_CHECK_GE(h->patchEpsilon[0], 2.);
  BOOST_CHECK_GE(h->patchEpsilon[1], h->options.safetyFactor * std::max(h->meshToPatch[1], h->patchToMesh[1]));
  BOOST_CHECK_GT(h->patchEpsilon[1], 1.e-4);
  BOOST_CHECK_EQUAL(h->suspectPatches, 0);
}

BOOST_AUTO_TEST_CASE(WrongPatchIdsAreReported)
{
  Sphere s = makeSphere();
  for (int& patch : s.patch) {
    patch = 1 - patch;
  }
  const auto h = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.}, hy::testOptions());
  BOOST_CHECK_EQUAL(h->suspectPatches, 2);
}

BOOST_AUTO_TEST_CASE(SidecarRoundTripAnswersAlikeWithoutSampling)
{
  const Sphere s = makeSphere();
  const auto prepared = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.},
                                                   hy::testOptions());
  const fs::path surfaces = scratchFile("hybrid_test_surfaces.bin", "the exact surfaces");
  const fs::path sidecar = unique("hybrid_test_sidecar.bin");
  BOOST_REQUIRE(hy::writeHybridSidecar(sidecar.string(), *prepared, hy::sha256Hex(surfaces.string())));
  hy::gHybridSampleCount = 0;
  const auto loaded = hy::loadHybrid(sidecar.string(), surfaces.string(), s.exact, hy::testOptions());
  BOOST_REQUIRE(loaded);
  BOOST_CHECK_EQUAL(hy::gHybridSampleCount, 0);
  BOOST_CHECK(loaded->trianglePatch == prepared->trianglePatch);
  BOOST_CHECK(loaded->patchEpsilon == prepared->patchEpsilon);
  BOOST_CHECK_EQUAL(loaded->triangles.size(), prepared->triangles.size());
  BOOST_CHECK_EQUAL(differingAnswers(*loaded, *prepared), 0);
}

BOOST_AUTO_TEST_CASE(AnAnalyticSidecarOfAnOlderKernelIsRefused)
{
  const Sphere s = makeSphere();
  const auto prepared = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.},
                                                   hy::testOptions());
  const fs::path surfaces = scratchFile("hybrid_test_surfaces_kernel.bin", "the exact surfaces");
  const fs::path sidecar = unique("hybrid_test_sidecar_kernel.bin");
  BOOST_REQUIRE(hy::writeHybridSidecar(sidecar.string(), *prepared, hy::sha256Hex(surfaces.string())));
  std::string bytes;
  BOOST_REQUIRE(hy::detail::readFile(sidecar.string(), bytes));
  uint32_t kernel = 0;
  std::memcpy(&kernel, bytes.data() + 12, 4);
  BOOST_CHECK_EQUAL(kernel, hy::kHybridKernelVersion);
  for (const uint32_t old : {3u, 4u}) {
    std::string stamped = bytes;
    std::memcpy(stamped.data() + 12, &old, 4);
    const auto digest = hy::detail::digestOf(stamped, stamped.size() - 32);
    std::memcpy(stamped.data() + stamped.size() - 32, digest.data(), 32);
    std::ofstream(sidecar, std::ios::binary).write(stamped.data(), std::streamsize(stamped.size()));
    BOOST_CHECK(!hy::loadHybrid(sidecar.string(), surfaces.string(), s.exact, hy::testOptions()));
  }
}

BOOST_AUTO_TEST_CASE(StaleSidecarIsRefused)
{
  const Sphere s = makeSphere();
  const auto prepared = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.},
                                                   hy::testOptions());
  const fs::path surfaces = scratchFile("hybrid_test_surfaces_stale.bin", "the exact surfaces");
  const fs::path sidecar = unique("hybrid_test_sidecar_stale.bin");
  BOOST_REQUIRE(hy::writeHybridSidecar(sidecar.string(), *prepared, hy::sha256Hex(surfaces.string())));
  scratchFile("hybrid_test_surfaces_stale.bin", "other exact surfaces");
  BOOST_CHECK(!hy::loadHybrid(sidecar.string(), surfaces.string(), s.exact, hy::testOptions()));
  // and one made for a solid with another number of patches
  scratchFile("hybrid_test_surfaces_stale.bin", "the exact surfaces");
  const auto box = hs::buildSurfaceData(hs::test::makeCoreBox(1., 1., 1.), 1.e-7);
  BOOST_CHECK(!hy::loadHybrid(sidecar.string(), surfaces.string(), box, hy::testOptions()));
}

BOOST_AUTO_TEST_CASE(ConverterMeshIsRead)
{
  // the layout write_hybrid_mesh_bin of the converter writes: two triangles of faces 1 and 0
  const fs::path path = unique("hybrid_test_hybridmesh.bin");
  {
    std::ofstream out(path, std::ios::binary);
    out.write("HCADHMSH", 8);
    const uint32_t version = 1;
    out.write(reinterpret_cast<const char*>(&version), 4);
    const std::string digest(32, '\x5a');
    out.write(digest.data(), 32);
    const uint32_t faces = 2;
    out.write(reinterpret_cast<const char*>(&faces), 4);
    const double deflection[2] = {0.25, 0.5};
    out.write(reinterpret_cast<const char*>(deflection), sizeof(deflection));
    const uint32_t count = 2;
    out.write(reinterpret_cast<const char*>(&count), 4);
    const float xyz[18] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
    out.write(reinterpret_cast<const char*>(xyz), sizeof(xyz));
    const uint32_t face[2] = {1, 0};
    out.write(reinterpret_cast<const char*>(face), sizeof(face));
  }
  hy::ConverterMesh mesh;
  BOOST_REQUIRE(hy::readConverterMesh(path.string(), mesh));
  std::string expected;
  for (int k = 0; k < 32; ++k) {
    expected += "5a";
  }
  BOOST_CHECK_EQUAL(mesh.surfacesSha256, expected);
  BOOST_CHECK_EQUAL(mesh.vertices.size(), 4u);
  BOOST_CHECK(mesh.triangles.size() == 2u);
  BOOST_CHECK(mesh.face == (std::vector<int>{1, 0}));
  BOOST_CHECK(mesh.deflection == (std::vector<double>{0.25, 0.5}));
}

BOOST_AUTO_TEST_CASE(FallbackAndWideningSurviveTheRoundTrip)
{
  // a northern triangle given to the south: the south falls back to its cover boxes
  Sphere s = makeSphere();
  for (size_t t = 0; t < s.patch.size(); ++t) {
    const auto& tri = s.triangles[t];
    if (s.patch[t] == 0 && (s.vertices[tri[0]].zCoord + s.vertices[tri[1]].zCoord + s.vertices[tri[2]].zCoord) > 15.) {
      s.patch[t] = 1;
      break;
    }
  }
  const auto prepared = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.},
                                                   hy::testOptions());
  BOOST_REQUIRE(prepared);
  BOOST_REQUIRE_GT(prepared->fallbackPatches, 0);
  const fs::path surfaces = scratchFile("hybrid_test_surfaces_fallback.bin", "the exact surfaces");
  const fs::path sidecar = unique("hybrid_test_sidecar_fallback.bin");
  BOOST_REQUIRE(hy::writeHybridSidecar(sidecar.string(), *prepared, hy::sha256Hex(surfaces.string())));
  const auto loaded = hy::loadHybrid(sidecar.string(), surfaces.string(), s.exact, hy::testOptions());
  BOOST_REQUIRE(loaded);
  BOOST_CHECK(loaded->patchStatus == prepared->patchStatus);
  BOOST_CHECK(loaded->patchUncovered == prepared->patchUncovered);
  BOOST_CHECK_EQUAL(loaded->fallbackPatches, prepared->fallbackPatches);
  BOOST_CHECK_EQUAL(differingAnswers(*loaded, *prepared), 0);
}

BOOST_AUTO_TEST_CASE(ThePreferenceIsCountedDeterministicallyAndFollowsTheThreshold)
{
  const Sphere s = makeSphere();
  const auto prepared = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.},
                                                   hy::testOptions());
  const hy::HybridPreference first = hy::measurePreference(*prepared);
  const hy::HybridPreference again = hy::measurePreference(*prepared);
  BOOST_TEST_MESSAGE("queries " << first.queries << " exact " << first.exactPerQuery() << " hybrid "
                                << first.hybridPerQuery() << " leaves " << first.leavesPerQuery());
  BOOST_CHECK_GT(first.queries, prepared->options.randomRays);
  BOOST_CHECK_GT(first.exactCandidates, 0);
  BOOST_CHECK_GT(first.hybridCandidates, 0);
  BOOST_CHECK_EQUAL(first.queries, again.queries);
  BOOST_CHECK_EQUAL(first.exactCandidates, again.exactCandidates);
  BOOST_CHECK_EQUAL(first.hybridCandidates, again.hybridCandidates);
  BOOST_CHECK_EQUAL(first.hybridLeaves, again.hybridLeaves);
  BOOST_CHECK(!first.freeForm);
  BOOST_CHECK_EQUAL(first.threshold, hy::kHybridPreferenceThreshold);
  BOOST_CHECK_EQUAL(first.preferExact, first.exactPerQuery() <= hy::kHybridPreferenceThreshold);
  // the threshold decides a part without free-form faces
  BOOST_CHECK(hy::measurePreference(*prepared, first.exactPerQuery() + 0.5).preferExact);
  BOOST_CHECK(!hy::measurePreference(*prepared, first.exactPerQuery() - 0.5).preferExact);
  BOOST_CHECK(hy::prefersHybrid(true, 0., 1.e9));
  BOOST_CHECK(!hy::prefersHybrid(false, 1.5, 1.5));
  BOOST_CHECK(hy::prefersHybrid(false, 1.5001, 1.5));
}

BOOST_AUTO_TEST_CASE(AnExactPreferenceIsStoredAndRead)
{
  const Sphere s = makeSphere();
  const auto prepared = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.},
                                                   hy::testOptions());
  const hy::HybridPreference exact = hy::measurePreference(*prepared, 1.e9);
  BOOST_REQUIRE(exact.preferExact);
  const fs::path surfaces = scratchFile("hybrid_test_surfaces_pref.bin", "the exact surfaces");
  const fs::path sidecar = unique("hybrid_test_sidecar_pref.bin");
  BOOST_REQUIRE(hy::writeHybridSidecar(sidecar.string(), *prepared, hy::sha256Hex(surfaces.string()), &exact));
  std::string bytes;
  BOOST_REQUIRE(hy::detail::readFile(sidecar.string(), bytes));
  uint32_t version = 0;
  std::memcpy(&version, bytes.data() + 8, 4);
  BOOST_CHECK_EQUAL(version, hy::kSidecarPreferenceVersion);
  const auto loaded = hy::loadHybrid(sidecar.string(), surfaces.string(), s.exact, hy::testOptions());
  BOOST_REQUIRE(loaded);
  BOOST_REQUIRE(loaded->preference.has_value());
  BOOST_CHECK(loaded->preference->preferExact);
  BOOST_CHECK(!loaded->preference->freeForm);
  BOOST_CHECK_EQUAL(loaded->preference->threshold, 1.e9);
  BOOST_CHECK_EQUAL(loaded->preference->queries, exact.queries);
  BOOST_CHECK_EQUAL(loaded->preference->exactCandidates, exact.exactCandidates);
  BOOST_CHECK_EQUAL(loaded->preference->hybridCandidates, exact.hybridCandidates);
  BOOST_CHECK_EQUAL(loaded->preference->hybridLeaves, exact.hybridLeaves);
  BOOST_CHECK_EQUAL(differingAnswers(*loaded, *prepared), 0);

  // an unknown preference code is refused, though the digest is right
  bytes[bytes.size() - 32 - 42] = 2;
  const auto digest = hy::detail::digestOf(bytes, bytes.size() - 32);
  std::memcpy(bytes.data() + bytes.size() - 32, digest.data(), 32);
  const fs::path damaged = scratchFile("hybrid_test_sidecar_pref_bad.bin", bytes);
  std::string reason;
  BOOST_CHECK(!hy::loadHybrid(damaged.string(), surfaces.string(), s.exact, hy::testOptions(), &reason));
  BOOST_CHECK(reason.find("unknown preference") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(AHybridPreferenceLeavesTheSidecarAsBefore)
{
  const Sphere s = makeSphere();
  const auto prepared = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, {0., 0.},
                                                   hy::testOptions());
  const hy::HybridPreference hybrid = hy::measurePreference(*prepared, 0.);
  BOOST_REQUIRE(!hybrid.preferExact);
  const fs::path surfaces = scratchFile("hybrid_test_surfaces_same.bin", "the exact surfaces");
  const fs::path plain = unique("hybrid_test_sidecar_plain.bin");
  const fs::path withHybrid = unique("hybrid_test_sidecar_hybrid.bin");
  BOOST_REQUIRE(hy::writeHybridSidecar(plain.string(), *prepared, hy::sha256Hex(surfaces.string())));
  BOOST_REQUIRE(hy::writeHybridSidecar(withHybrid.string(), *prepared, hy::sha256Hex(surfaces.string()), &hybrid));
  std::string a, b;
  BOOST_REQUIRE(hy::detail::readFile(plain.string(), a));
  BOOST_REQUIRE(hy::detail::readFile(withHybrid.string(), b));
  BOOST_CHECK(a == b);
  uint32_t version = 0;
  std::memcpy(&version, b.data() + 8, 4);
  BOOST_CHECK_EQUAL(version, hy::kSidecarVersion);
  // a sidecar without a preference has none, so auto takes the hybrid as before
  const auto loaded = hy::loadHybrid(withHybrid.string(), surfaces.string(), s.exact, hy::testOptions());
  BOOST_REQUIRE(loaded);
  BOOST_CHECK(!loaded->preference.has_value());
}
