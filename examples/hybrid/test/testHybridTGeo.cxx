// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid TGeo shape answers as the exact surface solid it wraps, with a safety that never exceeds the exact one.

#define BOOST_TEST_MODULE Test hybrid TGeo shape
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadHybridSolid.h"
#include "HybridTestOptions.h"

#include "Fixtures.h"

#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMedium.h"
#include "TGeoNavigator.h"
#include "TGeoVolume.h"

#include <cmath>
#include <memory>
#include <random>

using namespace hepcad::test;
namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;

namespace
{
/// The hybrid data of an exact solid over its display mesh, which is trim-respecting for these fixtures.
std::shared_ptr<const hy::HybridData> hybridOf(const SurfaceSolid& solid)
{
  const auto data = solid.GetSurfaceData();
  // display meshes are not welded across faces; the closure fallback would send every patch to its cover boxes and
  // leave the slabs untested, so it is off here
  hy::testing::Hooks unwelded;
  unwelded.closureFallback = false;
  return hy::buildHybrid(data, data->displayVertices, data->displayTriangles, hy::testOptions(), unwelded);
}

/// Queries on which the hybrid shape and the exact solid differ; safeties above the exact one count as differences.
long differences(const SurfaceSolid& exact, const hepcad::HEPCadHybridSolid& hybrid, double extent, unsigned seed)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long diff = 0;
  for (int i = 0; i < 20000; ++i) {
    const double p[3] = {extent * unit(engine), extent * unit(engine), extent * unit(engine)};
    double d[3] = {unit(engine), unit(engine), unit(engine)};
    const double norm = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& c : d) {
      c /= norm;
    }
    const bool in = exact.Contains(p);
    diff += in != hybrid.Contains(p);
    diff += hybrid.Safety(p, in) > exact.Safety(p, in);
    diff += hybrid.Safety(p, in) < 0.;
    if (in) {
      diff += exact.DistFromInside(p, d, 3) != hybrid.DistFromInside(p, d, 3);
    } else {
      diff += exact.DistFromOutside(p, d, 3) != hybrid.DistFromOutside(p, d, 3);
    }
    double exactNormal[3], hybridNormal[3];
    exact.ComputeNormal(p, d, exactNormal);
    hybrid.ComputeNormal(p, d, hybridNormal);
    diff += exactNormal[0] != hybridNormal[0] || exactNormal[1] != hybridNormal[1] || exactNormal[2] != hybridNormal[2];
  }
  return diff;
}

void checkShape(const SurfaceSolid& exact, double extent, unsigned seed)
{
  const hepcad::HEPCadHybridSolid hybrid("hybrid", hybridOf(exact));
  BOOST_CHECK_EQUAL(hybrid.GetDX(), exact.GetDX());
  BOOST_CHECK_EQUAL(hybrid.GetDY(), exact.GetDY());
  BOOST_CHECK_EQUAL(hybrid.GetDZ(), exact.GetDZ());
  for (int k = 0; k < 3; ++k) {
    BOOST_CHECK_EQUAL(hybrid.GetOrigin()[k], exact.GetOrigin()[k]);
  }
  BOOST_CHECK_EQUAL(differences(exact, hybrid, extent, seed), 0);
}
} // namespace

BOOST_AUTO_TEST_CASE(PrimitivesAnswerAsTheExactSolid)
{
  if (gGeoManager == nullptr) {
    new TGeoManager("hybridTest", "hybrid test");
  }
  checkShape(*makeSurfaceBox("hyBox", 10., 20., 30.), 40., 1);
  checkShape(*makeSurfaceTube("hyTube", 5., 10., 20.), 26., 2);
  checkShape(*makeSurfaceSphere("hySphere", 12.), 16., 3);
  checkShape(*makeSurfaceTorus("hyTorus", 20., 5.), 33., 4);
}

BOOST_AUTO_TEST_CASE(SafetyArgumentsFollowTGeo)
{
  const auto exact = makeSurfaceBox("hyBoxIact", 10., 20., 30.);
  const hepcad::HEPCadHybridSolid hybrid("hybrid", hybridOf(*exact));
  const double p[3] = {50., 0., 0.};
  const double d[3] = {-1., 0., 0.};
  double safe = -1.;
  // iact 0: the safety only
  BOOST_CHECK_EQUAL(hybrid.DistFromOutside(p, d, 0, TGeoShape::Big(), &safe), TGeoShape::Big());
  BOOST_CHECK_LE(safe, 40.);
  BOOST_CHECK_GT(safe, 39.);
  // iact 1: no distance when the step is within the safety
  BOOST_CHECK_EQUAL(hybrid.DistFromOutside(p, d, 1, 10., &safe), TGeoShape::Big());
  BOOST_CHECK_CLOSE(hybrid.DistFromOutside(p, d, 1, 100., &safe), 40., 1.e-9);
}

BOOST_AUTO_TEST_CASE(NavigatorPathsEqualTheExactSolid)
{
  // the same rays through a world holding the exact solid and one holding the hybrid shape
  // a new manager deletes the previous geometry with its shapes, so each shape is made after its manager
  const auto hybridData = hybridOf(*makeSurfaceTorus("hyTorusData", 20., 5.));
  auto pathsThrough = [](auto&& makeShape, const char* name) {
    auto* manager = new TGeoManager(name, name);
    TGeoShape* shape = makeShape();
    auto* medium = new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0., 0., 0.));
    TGeoVolume* top = manager->MakeBox("world", medium, 100., 100., 100.);
    top->AddNode(new TGeoVolume("target", shape, medium), 1);
    manager->SetTopVolume(top);
    manager->CloseGeometry();
    std::mt19937 engine(9);
    std::uniform_real_distribution<double> unit(-1., 1.);
    std::vector<double> paths;
    for (int i = 0; i < 2000; ++i) {
      double d[3] = {unit(engine), unit(engine), unit(engine)};
      const double norm = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
      for (double& c : d) {
        c /= norm;
      }
      const double start[3] = {30. * unit(engine) - 60. * d[0], 30. * unit(engine) - 60. * d[1],
                               10. * unit(engine) - 60. * d[2]};
      TGeoNavigator* navigator = manager->GetCurrentNavigator();
      navigator->InitTrack(start, d);
      double path = 0.;
      for (int step = 0; step < 1000 && !navigator->IsOutside(); ++step) {
        const bool inTarget = std::string(navigator->GetCurrentVolume()->GetName()) == "target";
        navigator->FindNextBoundaryAndStep();
        if (inTarget) {
          path += navigator->GetStep();
        }
      }
      paths.push_back(path);
    }
    return paths;
  };
  const auto exactPaths = pathsThrough([] { return makeSurfaceTorus("hyTorusNav", 20., 5.).release(); }, "exactNav");
  const auto hybridPaths =
    pathsThrough([&] { return new hepcad::HEPCadHybridSolid("hybridNav", hybridData); }, "hybridNav");
  long differ = 0;
  long through = 0;
  for (size_t i = 0; i < exactPaths.size(); ++i) {
    differ += std::abs(exactPaths[i] - hybridPaths[i]) > 1.e-9;
    through += exactPaths[i] > 0.;
  }
  BOOST_CHECK_GT(through, 100);
  BOOST_CHECK_EQUAL(differ, 0);
}

// ROOT draws the hybrid from its own triangles, not as its bounding box.
BOOST_AUTO_TEST_CASE(BufferHoldsTheHybridTriangles)
{
  if (gGeoManager == nullptr) {
    new TGeoManager("hybridTest", "hybrid test");
  }
  const auto tube = makeSurfaceTube("hyTubeDraw", 5., 10., 20.);
  const auto data = hybridOf(*tube);
  const hepcad::HEPCadHybridSolid hybrid("hyTubeDraw", data);
  std::unique_ptr<TBuffer3D> buffer(hybrid.MakeBuffer3D());
  BOOST_REQUIRE(buffer);
  BOOST_CHECK_EQUAL(buffer->NbPols(), data->triangles.size());
  BOOST_CHECK_EQUAL(buffer->NbPnts(), data->vertices.size());
  // every vertex lies within the tube's radii, which a bounding box's corners do not
  for (UInt_t i = 0; i < buffer->NbPnts(); ++i) {
    const double r = std::hypot(buffer->fPnts[3 * i], buffer->fPnts[3 * i + 1]);
    BOOST_CHECK(r > 5. - 1.e-9 && r < 10. + 1.e-9);
  }
  const TBuffer3D& drawn = hybrid.GetBuffer3D(TBuffer3D::kRawSizes | TBuffer3D::kRaw, kTRUE);
  BOOST_CHECK_EQUAL(drawn.NbPols(), data->triangles.size());
}
