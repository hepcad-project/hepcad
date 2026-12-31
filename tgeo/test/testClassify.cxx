// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The three-state classification of a point by the exact solid and by the mesh.

#define BOOST_TEST_MODULE Test point classification
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/core/MeshData.h"
#include "hepcad/tgeo/PointClass.h"

#include "../../geant4/test/Fixtures.h"

#include <array>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <random>
#include <string>

#include <unistd.h>

using hepcad::PointClass;
using namespace hepcad::test;

namespace
{
constexpr double kBand = 1.e-9; // cm, the surface tolerance of both kernels

template <typename Solid>
PointClass at(const Solid& solid, double x, double y, double z)
{
  const double point[3] = {x, y, z};
  return solid.Classify(point);
}

/// A box of half lengths 10, 20, 30 cm must classify points on, just off and well off its boundary.
template <typename Solid>
void checkBox(const Solid& box)
{
  BOOST_CHECK(at(box, 0., 0., 0.) == PointClass::Inside);
  BOOST_CHECK(at(box, 9.9, -19.9, 29.9) == PointClass::Inside);
  BOOST_CHECK(at(box, 10.1, 0., 0.) == PointClass::Outside);
  BOOST_CHECK(at(box, 50., 50., 50.) == PointClass::Outside);

  // on a face, within the band on either side, and beyond it
  BOOST_CHECK(at(box, 10., 3., -7.) == PointClass::Surface);
  BOOST_CHECK(at(box, 10. + 0.5 * kBand, 3., -7.) == PointClass::Surface);
  BOOST_CHECK(at(box, 10. - 0.5 * kBand, 3., -7.) == PointClass::Surface);
  BOOST_CHECK(at(box, 10. + 1.e-6, 3., -7.) == PointClass::Outside);
  BOOST_CHECK(at(box, 10. - 1.e-6, 3., -7.) == PointClass::Inside);
  BOOST_CHECK(at(box, -4., -20., 11.) == PointClass::Surface);
  BOOST_CHECK(at(box, -4., 6., 30.) == PointClass::Surface);

  // on an edge and on a corner
  BOOST_CHECK(at(box, 10., 20., 5.) == PointClass::Surface);
  BOOST_CHECK(at(box, -10., -20., -30.) == PointClass::Surface);
  // level with a face but beside the box
  BOOST_CHECK(at(box, 10., 20.5, 0.) == PointClass::Outside);
}

/// Contains() must be "not outside", everywhere.
template <typename Solid>
void checkAgainstContains(const Solid& solid, double extent)
{
  std::mt19937_64 engine(7);
  std::uniform_real_distribution<double> coordinate(-extent, extent);
  long inside = 0, outside = 0;
  for (int trial = 0; trial < 200000; ++trial) {
    const double point[3] = {coordinate(engine), coordinate(engine), coordinate(engine)};
    const PointClass where = solid.Classify(point);
    BOOST_REQUIRE_EQUAL(solid.Contains(point), where != PointClass::Outside);
    inside += where == PointClass::Inside;
    outside += where == PointClass::Outside;
  }
  BOOST_CHECK_GT(inside, 1000);
  BOOST_CHECK_GT(outside, 1000);
}
} // namespace

BOOST_AUTO_TEST_CASE(SurfaceBox)
{
  const auto box = makeSurfaceBox("classifyBox", 10., 20., 30.);
  checkBox(*box);
  checkAgainstContains(*box, 35.);
}

BOOST_AUTO_TEST_CASE(MeshBox)
{
  const auto box = makeMeshBox("classifyMeshBox", 10., 20., 30.);
  checkBox(*box);
  checkAgainstContains(*box, 35.);
}

BOOST_AUTO_TEST_CASE(SurfaceTubeWallsAndCaps)
{
  const auto tube = makeSurfaceTube("classifyTube", 5., 10., 20.);
  BOOST_CHECK(at(*tube, 7.5, 0., 0.) == PointClass::Inside);
  BOOST_CHECK(at(*tube, 0., 0., 0.) == PointClass::Outside); // in the bore
  BOOST_CHECK(at(*tube, 10., 0., 3.) == PointClass::Surface);
  BOOST_CHECK(at(*tube, 0., -5., 3.) == PointClass::Surface); // the inner wall
  BOOST_CHECK(at(*tube, 6., 6., 20.) == PointClass::Surface); // a cap
  BOOST_CHECK(at(*tube, 3., 0., 20.) == PointClass::Outside); // level with the cap, over the bore
  checkAgainstContains(*tube, 25.);
}

// A concave mesh: the bore of the prism is outside, its inner wall is surface.
BOOST_AUTO_TEST_CASE(MeshPrismTube)
{
  const auto prism = makeMeshPrismTube("classifyPrism", 16, 5., 10., 20.);
  BOOST_CHECK(at(*prism, 7.5, 0., 0.) == PointClass::Inside);
  BOOST_CHECK(at(*prism, 0., 0., 0.) == PointClass::Outside);
  BOOST_CHECK(at(*prism, 10., 0., 0.) == PointClass::Surface); // a corner line of the outer wall
  BOOST_CHECK(at(*prism, 5., 0., 0.) == PointClass::Surface);  // a corner line of the inner wall
  BOOST_CHECK(at(*prism, 7.5, 0., 20.) == PointClass::Surface);
  checkAgainstContains(*prism, 25.);
}

// Half a cylinder, the flat side at y = 0. Its wall is a full cylinder trimmed by a wire, and the solid's
// bounding box must follow the trim, not the full cylinder: Geant4's voxels prune on that box.
BOOST_AUTO_TEST_CASE(BoundingBoxFollowsTheTrim)
{
  constexpr double radius = 4.;
  constexpr double halfHeight = 6.;
  constexpr double pi = 3.14159265358979323846;
  SurfaceSolid solid("halfCylinder");
  const std::vector<BoundaryCurve> trim = {
    BoundaryCurve::makeLine({0., -halfHeight}, {pi, -halfHeight}), BoundaryCurve::makeLine({pi, -halfHeight}, {pi, halfHeight}),
    BoundaryCurve::makeLine({pi, halfHeight}, {0., halfHeight}), BoundaryCurve::makeLine({0., halfHeight}, {0., -halfHeight})};
  BOOST_REQUIRE(solid.AddCylindricalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, radius, -halfHeight, halfHeight, 0.,
                                            kTwoPi, false, trim));
  BOOST_REQUIRE(solid.AddPlanarSurface({-radius, 0., -halfHeight}, {1., 0., 0.}, {0., 0., 1.},
                                       {{0., 0.}, {2. * radius, 0.}, {2. * radius, 2. * halfHeight}, {0., 2. * halfHeight}}));
  const std::vector<BoundaryCurve> halfDisk = {BoundaryCurve::makeArc({0., 0.}, radius, 0., pi),
                                               BoundaryCurve::makeLine({-radius, 0.}, {radius, 0.})};
  BOOST_REQUIRE(solid.AddCurvedPlanarSurface({0., 0., halfHeight}, {1., 0., 0.}, {0., 1., 0.}, halfDisk));
  BOOST_REQUIRE(solid.AddCurvedPlanarSurface({0., 0., -halfHeight}, {-1., 0., 0.}, {0., 1., 0.}, halfDisk));
  solid.CloseShape(false);
  BOOST_REQUIRE(solid.IsNavigable());
  BOOST_CHECK_CLOSE(solid.Capacity(), 0.5 * pi * radius * radius * 2. * halfHeight, 1.e-4);

  BOOST_CHECK_SMALL(solid.GetDX() - radius, 2.e-3);
  BOOST_CHECK_SMALL(solid.GetDY() - 0.5 * radius, 2.e-3);
  BOOST_CHECK_SMALL(solid.GetDZ() - halfHeight, 2.e-3);
  BOOST_CHECK_SMALL(solid.GetOrigin()[1] - 0.5 * radius, 2.e-3);
  // the box may be padded, but it must hold the solid
  BOOST_CHECK_GE(solid.GetOrigin()[1] + solid.GetDY(), radius);
  BOOST_CHECK_LE(solid.GetOrigin()[1] - solid.GetDY(), 0.);
}

namespace
{
/// A cube of half length 7 cm, with its first facet wound inward or with every facet wound inward.
std::unique_ptr<hepcad::HEPCadTessellated> windingBox(bool flipFirst, bool reverseAll)
{
  using V = hepcad::HEPCadTessellated::Vertex_t;
  auto mesh = std::make_unique<hepcad::HEPCadTessellated>("windingBox");
  const double h = 7.;
  const V c[8] = {V(-h, -h, -h), V(h, -h, -h), V(h, h, -h), V(-h, h, -h), V(-h, -h, h), V(h, -h, h), V(h, h, h), V(-h, h, h)};
  const int quads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
  bool first = true;
  for (const auto& q : quads) {
    const bool inward = reverseAll || (flipFirst && first);
    first = false;
    if (inward) {
      mesh->AddFacet(c[q[0]], c[q[2]], c[q[1]]);
      mesh->AddFacet(c[q[0]], c[q[3]], c[q[2]]);
    } else {
      mesh->AddFacet(c[q[0]], c[q[1]], c[q[2]]);
      mesh->AddFacet(c[q[0]], c[q[2]], c[q[3]]);
    }
  }
  mesh->CloseShape(true, true, false);
  return mesh;
}

/// Every normal of the mesh data points away from the centre of the cube.
void checkOutwardNormals(const hepcad::HEPCadTessellated& mesh)
{
  const auto& m = *mesh.GetMeshData();
  for (size_t k = 0; k < m.triangles.size(); ++k) {
    const auto& t = m.triangles[k];
    const auto centroid = (m.vertices[t[0]] + m.vertices[t[1]] + m.vertices[t[2]]) * (1. / 3.);
    BOOST_CHECK_GT(hepcad::dot(m.normals[k], centroid), 0.);
  }
}
} // namespace

BOOST_AUTO_TEST_CASE(FlippedFacetGetsAnOutwardNormal)
{
  const auto mesh = windingBox(true, false);
  checkOutwardNormals(*mesh);
  // straight down through the facet that was flipped
  const double point[3] = {3., -3., 0.}, down[3] = {0., 0., -1.};
  BOOST_CHECK_CLOSE(mesh->DistFromInside(point, down, 3), 7., 1.e-9);
}

BOOST_AUTO_TEST_CASE(InsideOutMeshIsTurnedOutward)
{
  const auto mesh = windingBox(false, true);
  checkOutwardNormals(*mesh);
  const double centre[3] = {0., 0., 0.}, far[3] = {6.9, -6.9, 6.9};
  BOOST_CHECK(mesh->Contains(centre));
  BOOST_CHECK(mesh->Contains(far));
}

BOOST_AUTO_TEST_CASE(CrossedWallContainsByWinding)
{
  const auto mesh = makeMeshFromWelded("crossedWall", crossedWall());
  BOOST_REQUIRE(mesh->GetMeshData());
  BOOST_CHECK_GT(mesh->GetMeshData()->crossingPairs, 0);
  for (const auto& point : crossedWallPoints()) {
    BOOST_CHECK_MESSAGE(mesh->Contains(point.p.data()) == point.inside, point.what);
  }
}

BOOST_AUTO_TEST_CASE(ThinWallMeshContainsByWinding, *boost::unit_test::label("model"))
{
  // A thin-walled part of model-01 at 0.25 mm deflection through the converter's reader: the faces of its wall cross
  hepcad::HEPCadTessellated mesh("thin-wall");
  BOOST_REQUIRE(hepcad::LoadFacetSolid(testModel(HEPCAD_THIN_WALL_FACETS), mesh));
  mesh.CloseShape(true, true, false);
  BOOST_REQUIRE(mesh.GetMeshData());
  BOOST_CHECK_GT(mesh.GetMeshData()->crossingPairs, 0);
  const auto probes = readProbes(testModel(HEPCAD_THIN_WALL_PROBES));
  BOOST_REQUIRE(probes.ok && probes.points.size() == 5u);
  for (const auto& point : probes.points) {
    BOOST_CHECK_MESSAGE(mesh.Contains(point.p.data()) == point.inside, point.what);
  }
}

namespace
{
/// The crossing pairs the check counts on the crossed tube, as written by writeFacets.
constexpr std::int64_t kTubePairs = 6;

/// A file of the temporary directory for this process and \a tag.
std::string tempFile(const char* tag)
{
  return (std::filesystem::temp_directory_path() /
          ("hepcad_classify_" + std::to_string(::getpid()) + "_" + tag + ".bin")).string();
}

/// The crossed tube's facets, without the converter's mesh record, in the temporary directory.
std::string plainTube(const char* tag)
{
  const auto path = tempFile(tag);
  BOOST_REQUIRE(writeFacets(crossedWall(), path));
  return path;
}

/// The crossed tube's facets with the converter's mesh record appended, in the temporary directory.
std::string flaggedTube(const char* tag, std::uint32_t status, double deflectionCm, std::int64_t pairs,
                        std::uint32_t version = 1)
{
  const auto plain = plainTube("tube"), flagged = tempFile(tag);
  BOOST_REQUIRE(writeFacetsWithStatus(plain, flagged, status, deflectionCm, pairs, version));
  std::filesystem::remove(plain);
  return flagged;
}
} // namespace

BOOST_AUTO_TEST_CASE(OldFacetsFileHasNoStatusAndIsChecked)
{
  const auto file = plainTube("old");
  hepcad::HEPCadTessellated mesh("tube");
  hepcad::FacetMeshStatus status;
  BOOST_REQUIRE(hepcad::LoadFacetSolid(file, mesh, &status));
  mesh.CloseShape(true, true, false);
  BOOST_CHECK(!status.present);
  BOOST_CHECK_EQUAL(mesh.GetMeshData()->crossingPairs, kTubePairs);
  std::filesystem::remove(file);
}

BOOST_AUTO_TEST_CASE(CleanStatusIsObeyedWithoutTheCheck)
{
  // the tube crosses, so a count of 0 can only come from the record and not from the check
  const auto file = flaggedTube("clean", 0, 0.025, 0);
  hepcad::HEPCadTessellated mesh("tube");
  hepcad::FacetMeshStatus status;
  BOOST_REQUIRE(hepcad::LoadFacetSolid(file, mesh, &status));
  mesh.CloseShape(true, true, false);
  BOOST_CHECK(status.present);
  BOOST_CHECK_EQUAL(status.status, hepcad::FacetMeshStatus::Clean);
  BOOST_CHECK_EQUAL(status.deflectionCm, 0.025);
  BOOST_CHECK_EQUAL(mesh.GetMeshData()->crossingPairs, 0);
  std::filesystem::remove(file);
}

BOOST_AUTO_TEST_CASE(RepairedStatusKeepsItsDeflectionAndTheFirstHit)
{
  const auto file = flaggedTube("repaired", 1, 0.005, 0);
  hepcad::HEPCadTessellated mesh("tube");
  hepcad::FacetMeshStatus status;
  BOOST_REQUIRE(hepcad::LoadFacetSolid(file, mesh, &status));
  mesh.CloseShape(true, true, false);
  BOOST_CHECK_EQUAL(status.status, hepcad::FacetMeshStatus::Repaired);
  BOOST_CHECK_EQUAL(status.deflectionCm, 0.005);
  BOOST_CHECK_EQUAL(mesh.GetMeshData()->crossingPairs, 0);
  std::filesystem::remove(file);
}

BOOST_AUTO_TEST_CASE(CrossingStatusContainsByWinding)
{
  // the record says one pair more than the check finds, so the count can only come from the record
  const auto file = flaggedTube("crossing", 2, 0.025, kTubePairs + 1);
  hepcad::HEPCadTessellated mesh("tube");
  hepcad::FacetMeshStatus status;
  BOOST_REQUIRE(hepcad::LoadFacetSolid(file, mesh, &status));
  mesh.CloseShape(true, true, false);
  BOOST_CHECK_EQUAL(status.status, hepcad::FacetMeshStatus::Crossing);
  BOOST_CHECK_EQUAL(status.crossingPairs, kTubePairs + 1);
  BOOST_CHECK_EQUAL(mesh.GetMeshData()->crossingPairs, kTubePairs + 1);
  for (const auto& point : crossedWallPoints()) {
    BOOST_CHECK_MESSAGE(mesh.Contains(point.p.data()) == point.inside, point.what);
  }
  std::filesystem::remove(file);
}

BOOST_AUTO_TEST_CASE(OpenStatusIsRead)
{
  const auto file = flaggedTube("open", 3, 0.025, 0);
  hepcad::HEPCadTessellated mesh("tube");
  hepcad::FacetMeshStatus status;
  BOOST_REQUIRE(hepcad::LoadFacetSolid(file, mesh, &status));
  BOOST_CHECK(status.present);
  BOOST_CHECK_EQUAL(status.status, hepcad::FacetMeshStatus::Open);
  std::filesystem::remove(file);
}

BOOST_AUTO_TEST_CASE(UnknownStatusVersionFallsBackToTheCheck)
{
  const auto file = flaggedTube("version2", 0, 0.025, 0, 2);
  hepcad::HEPCadTessellated mesh("tube");
  hepcad::FacetMeshStatus status;
  BOOST_REQUIRE(hepcad::LoadFacetSolid(file, mesh, &status));
  mesh.CloseShape(true, true, false);
  BOOST_CHECK(!status.present);
  BOOST_CHECK_EQUAL(mesh.GetMeshData()->crossingPairs, kTubePairs);
  std::filesystem::remove(file);
}

BOOST_AUTO_TEST_CASE(ThinWallMeshRaysThatEnterAlsoLeave, *boost::unit_test::label("model"))
{
  // TGeo could not bound these rays: the mesh was entered at a crossed outer wall and had no exit ahead
  hepcad::HEPCadTessellated mesh("thin-wall");
  BOOST_REQUIRE(hepcad::LoadFacetSolid(testModel(HEPCAD_THIN_WALL_FACETS), mesh));
  mesh.CloseShape(true, true, false);
  const auto probes = readProbes(testModel(HEPCAD_THIN_WALL_PROBES));
  BOOST_REQUIRE(probes.ok && probes.rays.size() == 2u);
  for (const auto& ray : probes.rays) {
    const double in = mesh.DistFromOutside(ray.start.data(), ray.direction.data(), 3);
    if (in >= 1.e20) {
      continue;
    }
    const double past[3] = {ray.start[0] + (in + 1.e-7) * ray.direction[0],
                            ray.start[1] + (in + 1.e-7) * ray.direction[1],
                            ray.start[2] + (in + 1.e-7) * ray.direction[2]};
    BOOST_CHECK_MESSAGE(mesh.Contains(past), ray.what);
    BOOST_CHECK_MESSAGE(mesh.DistFromInside(past, ray.direction.data(), 3) < 1.e20, ray.what);
  }
}
