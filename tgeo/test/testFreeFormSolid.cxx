// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// B-spline faces in the TGeo surface solid: sidecar type 6, the add path and ROOT persistence.
#define BOOST_TEST_MODULE FreeFormSolid
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/core/SurfaceData.h"
#include "hepcad/core/SurfaceKernels.h"
#include "hepcad/core/freeform/FreeFormBoundedSurface.h"

#include "TFile.h"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

using hepcad::HEPCadSurfaceSolid;
using Curve = HEPCadSurfaceSolid::PlanarBoundaryCurve;
namespace ff = hepcad::freeform;

namespace
{
/// The rational biquadratic octant of the unit sphere, mirrored by the signs (sx, sy, sz).
ff::BSplineSurfaceData octant(double sx, double sy, double sz, double radius = 1.)
{
  const double r2 = std::sqrt(0.5);
  const double meridian[3][3] = {{0., 1., 1.}, {1., 1., r2}, {1., 0., 1.}};
  const double arc[3][3] = {{1., 0., 1.}, {1., 1., r2}, {0., 1., 1.}};
  ff::BSplineSurfaceData d;
  d.degreeU = d.degreeV = 2;
  d.countU = d.countV = 3;
  d.knotsU = d.knotsV = {0., 0., 0., 1., 1., 1.};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      d.poles.push_back({radius * sx * meridian[i][0] * arc[j][0], radius * sy * meridian[i][0] * arc[j][1],
                         radius * sz * meridian[i][1]});
      d.weights.push_back(meridian[i][2] * arc[j][2]);
    }
  }
  return d;
}

/// The octant as a type-6 record, reversed when S_u x S_v points into the sphere.
std::vector<double> octantRecord(double sx, double sy, double sz, double radius = 1.)
{
  ff::BSplineFaceRecord r;
  r.surface = octant(sx, sy, sz, radius);
  ff::BSplinePatch patch;
  std::string error;
  BOOST_REQUIRE(patch.build(r.surface, error));
  const ff::SurfacePoint s = patch.at(0.5, 0.5);
  r.reversed = hepcad::dot(hepcad::cross(s.du, s.dv), s.point) < 0.;
  r.capacity = std::acos(-1.) / 6. * radius * radius * radius;
  return ff::packBSplineRecord(r);
}

const double kSquare[4][4] = {{0., 0., 1., 0.}, {1., 0., 1., 1.}, {1., 1., 0., 1.}, {0., 1., 0., 0.}};

std::vector<Curve> unitSquare()
{
  std::vector<Curve> wire;
  for (const auto& e : kSquare) {
    wire.push_back(Curve::makeLine({e[0], e[1]}, {e[2], e[3]}));
  }
  return wire;
}

void appendU32(std::vector<char>& bytes, uint32_t value)
{
  const char* p = reinterpret_cast<const char*>(&value);
  bytes.insert(bytes.end(), p, p + sizeof(value));
}

void appendDoubles(std::vector<char>& bytes, const std::vector<double>& values)
{
  const char* p = reinterpret_cast<const char*>(values.data());
  bytes.insert(bytes.end(), p, p + values.size() * sizeof(double));
}

/// A version-3 header: magic, version, count, reserved, model tolerance, edge-table size.
void appendHeader(std::vector<char>& bytes, uint32_t nSurfaces, double tolerance = 1e-7)
{
  bytes.insert(bytes.end(), {'O', '2', 'S', 'S'});
  appendU32(bytes, 3);
  appendU32(bytes, nSurfaces);
  appendU32(bytes, 0);
  appendDoubles(bytes, {tolerance});
  appendU32(bytes, 0);
}

/// A type-6 record trimmed by the unit square, with \a params as given.
void appendBSplineRecord(std::vector<char>& bytes, const std::vector<double>& params, bool withTrim = true)
{
  appendU32(bytes, 6);
  appendU32(bytes, 0);
  appendU32(bytes, static_cast<uint32_t>(params.size()));
  appendDoubles(bytes, params);
  appendU32(bytes, withTrim ? 1 : 0);
  if (withTrim) {
    appendU32(bytes, 0); // outer
    appendU32(bytes, 4);
    for (const auto& e : kSquare) {
      appendU32(bytes, 0); // line
      appendU32(bytes, 4);
      appendDoubles(bytes, {e[0], e[1], e[2], e[3]});
    }
  }
  appendU32(bytes, 0); // no edge identities
}

std::filesystem::path tempPath(const std::string& name)
{
  return std::filesystem::temp_directory_path() / (std::to_string(::getpid()) + "_" + name);
}

std::filesystem::path writeFile(const std::string& name, const std::vector<char>& bytes)
{
  const auto path = tempPath(name);
  std::ofstream out(path, std::ios::binary);
  out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  BOOST_REQUIRE(out.good());
  return path;
}

std::vector<char> sphereSidecar(double radius = 1.)
{
  std::vector<char> bytes;
  appendHeader(bytes, 8);
  for (double sx : {-1., 1.}) {
    for (double sy : {-1., 1.}) {
      for (double sz : {-1., 1.}) {
        appendBSplineRecord(bytes, octantRecord(sx, sy, sz, radius));
      }
    }
  }
  return bytes;
}

/// The solid against the analytic sphere of \a radius: containment, both distances, safety as a lower bound.
void checkAgainstSphere(const HEPCadSurfaceSolid& solid, double radius, int samples)
{
  std::mt19937_64 rng(23);
  std::uniform_real_distribution<double> uni(-1.5 * radius, 1.5 * radius), unit(-1., 1.);
  int checked = 0;
  for (int k = 0; k < samples; ++k) {
    const double p[3] = {uni(rng), uni(rng), uni(rng)};
    const double r = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    if (std::abs(r - radius) < 1e-6 * radius) {
      continue;
    }
    ++checked;
    double d[3] = {unit(rng), unit(rng), unit(rng)};
    const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& x : d) {
      x /= len;
    }
    const double b = p[0] * d[0] + p[1] * d[1] + p[2] * d[2], disc = b * b - (r * r - radius * radius);
    BOOST_TEST_CONTEXT("point " << p[0] << " " << p[1] << " " << p[2])
    {
      BOOST_TEST(solid.Contains(p) == (r < radius));
      if (r < radius) {
        BOOST_TEST(std::abs(solid.DistFromInside(p, d) - (-b + std::sqrt(disc))) < 1e-9 * radius);
        const double safe = solid.Safety(p, kTRUE);
        BOOST_TEST(safe <= radius - r + 1e-12);
        BOOST_TEST(safe >= 0.);
      } else {
        const bool hit = disc > 0. && -b - std::sqrt(disc) > 0.;
        const double got = solid.DistFromOutside(p, d);
        if (hit) {
          BOOST_TEST(std::abs(got - (-b - std::sqrt(disc))) < 1e-9 * radius);
        } else {
          BOOST_TEST(got >= 1e29);
        }
        BOOST_TEST(solid.Safety(p, kFALSE) <= r - radius + 1e-12);
      }
    }
  }
  BOOST_TEST(checked > samples * 9 / 10);
}

std::unique_ptr<HEPCadSurfaceSolid> writeAndReadBack(const HEPCadSurfaceSolid& solid)
{
  const auto path = tempPath(std::string("hepcad_freeform_persist_") + solid.GetName() + ".root");
  {
    TFile file(path.string().c_str(), "RECREATE");
    BOOST_REQUIRE(!file.IsZombie());
    file.WriteObject(const_cast<HEPCadSurfaceSolid*>(&solid), "solid");
  }
  std::unique_ptr<HEPCadSurfaceSolid> restored;
  {
    TFile file(path.string().c_str(), "READ");
    BOOST_REQUIRE(!file.IsZombie());
    restored.reset(file.Get<HEPCadSurfaceSolid>("solid"));
  }
  std::filesystem::remove(path);
  return restored;
}
} // namespace

BOOST_AUTO_TEST_CASE(SidecarSphereOfNurbsOctantsMatchesTheSphere)
{
  const auto path = writeFile("hepcad_freeform_sphere.bin", sphereSidecar(2.));
  HEPCadSurfaceSolid solid("ffSphere");
  BOOST_REQUIRE(hepcad::LoadSurfaceSolid(path.string(), solid));
  std::filesystem::remove(path);
  BOOST_TEST(solid.GetNsurfaces() == 8);
  solid.CloseShape();
  BOOST_TEST(solid.IsDefined());
  BOOST_TEST(solid.GetNavigationReliabilityName(solid.GetNavigationReliability()) == std::string("reliable"));
  BOOST_TEST(std::abs(solid.Capacity() - 4. / 3. * std::acos(-1.) * 8.) < 1e-12);
  BOOST_TEST(solid.GetDX() >= 2.);
  BOOST_TEST(solid.GetDX() < 2. + 1e-6); // the box is padded, never short
  checkAgainstSphere(solid, 2., 2000);
}

BOOST_AUTO_TEST_CASE(TheSphereIsAnsweredByTheReducedSolve)
{
  // every octant is a surface of revolution, so its cell takes the reduced solve; the solid answers as without it
  const auto path = writeFile("hepcad_freeform_sphere_reduced.bin", sphereSidecar(2.));
  HEPCadSurfaceSolid reduced("ffSphereReduced"), general("ffSphereGeneral");
  BOOST_REQUIRE(hepcad::LoadSurfaceSolid(path.string(), reduced));
  ff::gDimensionalReduction = false;
  BOOST_REQUIRE(hepcad::LoadSurfaceSolid(path.string(), general));
  ff::gDimensionalReduction = true;
  std::filesystem::remove(path);
  reduced.CloseShape();
  general.CloseShape();
  for (const auto& [solid, cells] : {std::pair{&reduced, 1u}, std::pair{&general, 0u}}) {
    for (const auto& s : solid->GetSurfaceData()->surfaces) {
      const auto* face = dynamic_cast<const hepcad::surface::FreeFormBoundedSurface*>(s.get());
      BOOST_REQUIRE(face != nullptr);
      BOOST_TEST(face->reducedCellCount() == cells);
    }
  }
  checkAgainstSphere(reduced, 2., 2000);
  std::mt19937_64 rng(31);
  std::uniform_real_distribution<double> uni(-3., 3.), unit(-1., 1.);
  int rays = 0;
  for (int k = 0; k < 5000; ++k) {
    const double p[3] = {uni(rng), uni(rng), uni(rng)};
    double d[3] = {unit(rng), unit(rng), unit(rng)};
    const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& x : d) {
      x /= len;
    }
    const bool inside = general.Contains(p);
    BOOST_TEST(reduced.Contains(p) == inside);
    const double a = inside ? general.DistFromInside(p, d) : general.DistFromOutside(p, d);
    const double b = inside ? reduced.DistFromInside(p, d) : reduced.DistFromOutside(p, d);
    BOOST_TEST(std::abs(a - b) <= 1e-12 * std::max(1., std::abs(a)), "ray " << k << ": " << a << " " << b);
    rays += a < 1e29;
  }
  BOOST_TEST(rays > 1200); // about 28 % of random rays from the cube meet the sphere
}

BOOST_AUTO_TEST_CASE(AddFreeFormSurfaceBuildsTheSameSolid)
{
  HEPCadSurfaceSolid solid("ffSphereApi");
  for (double sx : {-1., 1.}) {
    for (double sy : {-1., 1.}) {
      for (double sz : {-1., 1.}) {
        BOOST_REQUIRE(solid.AddFreeFormSurface(octantRecord(sx, sy, sz), unitSquare()));
      }
    }
  }
  solid.CloseShape();
  checkAgainstSphere(solid, 1., 1000);
  BOOST_TEST(solid.GetSurfaceRecords().size() == 8u);
  BOOST_TEST(solid.GetSurfaceRecords()[0].kind == hepcad::BVHSurfaceRecord::FreeForm);
}

BOOST_AUTO_TEST_CASE(MalformedBSplineRecordsAreRefused)
{
  // a record one value short
  {
    std::vector<double> params = octantRecord(1., 1., 1.);
    params.pop_back();
    std::vector<char> bytes;
    appendHeader(bytes, 1);
    appendBSplineRecord(bytes, params);
    const auto path = writeFile("hepcad_freeform_short.bin", bytes);
    HEPCadSurfaceSolid solid("ffShort");
    BOOST_TEST(!hepcad::LoadSurfaceSolid(path.string(), solid));
    std::filesystem::remove(path);
  }
  // a record without a trim
  {
    std::vector<char> bytes;
    appendHeader(bytes, 1);
    appendBSplineRecord(bytes, octantRecord(1., 1., 1.), false);
    const auto path = writeFile("hepcad_freeform_untrimmed.bin", bytes);
    HEPCadSurfaceSolid solid("ffUntrimmed");
    BOOST_TEST(!hepcad::LoadSurfaceSolid(path.string(), solid));
    std::filesystem::remove(path);
  }
  // unclamped knots
  {
    std::vector<double> params = octantRecord(1., 1., 1.);
    params[ff::kBSplineRecordHeader + 1] = 0.1;
    HEPCadSurfaceSolid solid("ffUnclamped");
    BOOST_TEST(!solid.AddFreeFormSurface(params, unitSquare()));
    BOOST_TEST(solid.GetNsurfaces() == 0);
  }
}

BOOST_AUTO_TEST_CASE(PersistenceRoundTripAnswersIdentically)
{
  const auto path = writeFile("hepcad_freeform_persist.bin", sphereSidecar(1.5));
  HEPCadSurfaceSolid solid("ffPersist");
  BOOST_REQUIRE(hepcad::LoadSurfaceSolid(path.string(), solid));
  std::filesystem::remove(path);
  solid.CloseShape(false);
  const auto restored = writeAndReadBack(solid);
  BOOST_REQUIRE(restored != nullptr);
  BOOST_TEST(restored->GetNsurfaces() == solid.GetNsurfaces());
  BOOST_TEST(static_cast<int>(restored->GetNavigationReliability()) ==
             static_cast<int>(solid.GetNavigationReliability()));
  BOOST_TEST(restored->Capacity() == solid.Capacity());
  BOOST_TEST(restored->GetDX() == solid.GetDX());
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> uni(-2.5, 2.5), unit(-1., 1.);
  for (int k = 0; k < 500; ++k) {
    const double p[3] = {uni(rng), uni(rng), uni(rng)};
    double d[3] = {unit(rng), unit(rng), unit(rng)};
    const double len = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& x : d) {
      x /= len;
    }
    const bool in = solid.Contains(p);
    BOOST_TEST(restored->Contains(p) == in);
    BOOST_TEST(restored->Safety(p, in) == solid.Safety(p, in));
    BOOST_TEST(restored->DistFromOutside(p, d) == solid.DistFromOutside(p, d));
    BOOST_TEST(restored->DistFromInside(p, d) == solid.DistFromInside(p, d));
  }
  checkAgainstSphere(*restored, 1.5, 500);
}

// A free-form patch distance is zero anywhere inside the control hull, so projection must end on the patch itself.
BOOST_AUTO_TEST_CASE(ProjectionEndsOnTheFreeFormPatch)
{
  const auto path = writeFile("hepcad_freeform_projection.bin", sphereSidecar(2.));
  HEPCadSurfaceSolid solid("ffSphere");
  BOOST_REQUIRE(hepcad::LoadSurfaceSolid(path.string(), solid));
  std::filesystem::remove(path);
  solid.CloseShape();
  const auto data = solid.GetSurfaceData();
  int projected = 0;
  double worst = 0.;
  for (size_t t = 0; t < data->displayTriangles.size(); ++t) {
    const auto& corners = data->displayTriangles[t];
    hepcad::surface::Vec3 point = (data->displayVertices[corners[0]] + data->displayVertices[corners[1]] +
                                   data->displayVertices[corners[2]]) * (1. / 3.);
    const auto& patch = *data->surfaces[data->displayTriangleSurface[t]];
    if (!hepcad::surface::projectOntoPatch(patch, point, 1.e-11)) {
      continue;
    }
    ++projected;
    BOOST_TEST(patch.containsPointOnSurface(point));
    worst = std::max(worst, std::abs(hepcad::surface::norm(point) - 2.));
  }
  BOOST_TEST(projected == static_cast<int>(data->displayTriangles.size()));
  BOOST_TEST(worst < 1.e-9);
}
