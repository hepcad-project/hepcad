// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A mesh written to a ROOT file and read back answers as before.

#define BOOST_TEST_MODULE Test mesh I/O
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/core/MeshData.h"

#include "../../geant4/test/Fixtures.h"

#include "TClass.h"
#include "TError.h"
#include "TFile.h"
#include "TGeoTessellated.h"

#include <cstdio>
#include <fstream>
#include <memory>
#include <vector>

using namespace hepcad::test;
using hepcad::HEPCadTessellated;

BOOST_AUTO_TEST_CASE(ReadBackMeshHasDataAndSameAnswers)
{
  const auto original = makeMeshPrismTube("ioPrism", 32, 5., 10., 20.);
  {
    TFile file("meshio.root", "RECREATE");
    file.WriteObject(original.get(), "mesh");
  }
  TFile file("meshio.root");
  auto* back = file.Get<HEPCadTessellated>("mesh");
  BOOST_REQUIRE(back != nullptr);
  BOOST_REQUIRE(back->GetMeshData() != nullptr);
  const double p[3] = {7., 0.3, 1.}, d[3] = {0.6, 0.8, 0.};
  BOOST_CHECK_EQUAL(back->SafetyExact(p), original->SafetyExact(p));
  BOOST_CHECK_EQUAL(back->DistFromInside(p, d, 3), original->DistFromInside(p, d, 3));
  BOOST_CHECK_EQUAL(back->Contains(p), original->Contains(p));
}

// A mesh that was never closed answers as before the split instead of dereferencing missing data: its volume from the
// facets, "outside" and -1 for ray distances (no normals exist before CloseShape), zero safety.
BOOST_AUTO_TEST_CASE(UnclosedMeshAnswersWithoutData)
{
  HEPCadTessellated mesh("unclosedBox");
  using V = HEPCadTessellated::Vertex_t;
  const double h = 5.;
  const V c[8] = {V(-h, -h, -h), V(h, -h, -h), V(h, h, -h), V(-h, h, -h), V(-h, -h, h), V(h, -h, h), V(h, h, h), V(-h, h, h)};
  const int quads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
  for (const auto& q : quads) {
    mesh.AddFacet(c[q[0]], c[q[1]], c[q[2]]);
    mesh.AddFacet(c[q[0]], c[q[2]], c[q[3]]);
  }
  BOOST_REQUIRE(mesh.GetMeshData() == nullptr);
  BOOST_CHECK(!mesh.IsUsable());
  const double in[3] = {1., 2., 3.}, out[3] = {-20., 2., 3.}, d[3] = {1., 0., 0.};
  BOOST_CHECK_CLOSE(mesh.Capacity(), 1000., 1.e-9);
  BOOST_CHECK(!mesh.Contains(in));
  BOOST_CHECK_EQUAL(mesh.DistFromInside(in, d, 3), -1.);
  BOOST_CHECK_EQUAL(mesh.DistFromOutside(out, d, 3), -1.);
  BOOST_CHECK_EQUAL(mesh.Safety(in, kTRUE), 0.);
  BOOST_CHECK_EQUAL(mesh.SafetyApprox(in), 0.);
}

namespace
{
using V = TGeoTessellated::Vertex_t;
/// The cube of half-size 1 and its six outward-wound quads.
const V kCorners[8] = {V(-1, -1, -1), V(1, -1, -1), V(1, 1, -1), V(-1, 1, -1),
                       V(-1, -1, 1),  V(1, -1, 1),  V(1, 1, 1),  V(-1, 1, 1)};
const int kQuads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};

/// The cube's answers: volume, both points inside, a ray onto the second half of the top quad, the inside safety.
void checkCube(TGeoShape& cube, double half = 1.)
{
  const double centre[3] = {0., 0., 0.}, underTop[3] = {-0.5 * half, 0.5 * half, 0.9 * half};
  const double above[3] = {-0.5 * half, 0.5 * half, 5. * half}, down[3] = {0., 0., -1.}, up[3] = {0., 0., 1.};
  BOOST_CHECK_CLOSE(cube.Capacity(), 8. * half * half * half, 1e-9);
  BOOST_CHECK(cube.Contains(centre));
  BOOST_CHECK(cube.Contains(underTop));
  BOOST_CHECK_CLOSE(cube.DistFromOutside(above, down), 4. * half, 1e-9);
  BOOST_CHECK_CLOSE(cube.DistFromInside(centre, up), half, 1e-9);
  // the mesh safety is a float lower bound
  BOOST_CHECK(cube.Safety(centre, true) <= half && cube.Safety(centre, true) > half * (1. - 1e-6));
}
} // namespace

// Quads reach the kernels as two triangles on every way in (review 2, X2)
BOOST_AUTO_TEST_CASE(QuadFacetsAreFanned)
{
  HEPCadTessellated added("quadAdded");
  for (const auto& q : kQuads) {
    added.AddFacet(kCorners[q[0]], kCorners[q[1]], kCorners[q[2]], kCorners[q[3]]);
  }
  added.CloseShape(true, true, false);
  BOOST_CHECK_EQUAL(added.GetMeshData()->triangles.size(), 12u);
  checkCube(added);
  {
    TFile file("quadcube.root", "RECREATE");
    file.WriteObject(&added, "mesh");
  }
  {
    TFile file("quadcube.root");
    auto* back = file.Get<HEPCadTessellated>("mesh");
    BOOST_REQUIRE(back != nullptr);
    checkCube(*back);
  }
  std::remove("quadcube.root");

  TGeoTessellated root("quadRoot");
  for (const auto& q : kQuads) {
    root.AddFacet(kCorners[q[0]], kCorners[q[1]], kCorners[q[2]], kCorners[q[3]]);
  }
  root.CloseShape(true, true, false);
  HEPCadTessellated copied(root, true);
  checkCube(copied);

  {
    std::ofstream obj("quadcube.obj");
    for (const auto& c : kCorners) {
      obj << "v " << c[0] << " " << c[1] << " " << c[2] << "\n";
    }
    for (const auto& q : kQuads) {
      obj << "f " << q[0] + 1 << " " << q[1] + 1 << " " << q[2] + 1 << " " << q[3] + 1 << "\n";
    }
  }
  std::unique_ptr<HEPCadTessellated> imported(HEPCadTessellated::ImportFromObjFormat("quadcube.obj", true, false));
  BOOST_REQUIRE(imported != nullptr);
  checkCube(*imported);
  std::remove("quadcube.obj");
}

// The mutators after CloseShape rebuild the kernels' data, and FlipFacets flips (review 2, X2)
BOOST_AUTO_TEST_CASE(MutatorsAfterCloseRebuildTheKernelData)
{
  HEPCadTessellated cube("mutatedCube");
  for (const auto& q : kQuads) {
    cube.AddFacet(kCorners[q[0]], kCorners[q[1]], kCorners[q[2]]);
    cube.AddFacet(kCorners[q[0]], kCorners[q[2]], kCorners[q[3]]);
  }
  cube.CloseShape(true, true, false);
  BOOST_CHECK(cube.IsUsable());
  cube.ResizeCenter(10.); // the half size becomes 10
  checkCube(cube, 10.);

  const int first[3] = {cube.GetFacet(0)[0], cube.GetFacet(0)[1], cube.GetFacet(0)[2]};
  cube.FlipFacets();
  BOOST_CHECK_EQUAL(cube.GetFacet(0)[0], first[2]);
  BOOST_CHECK_EQUAL(cube.GetFacet(0)[2], first[0]);
  // inside out, the kernels see the volume negative or the centre outside; turning it outward restores the cube
  const double centre[3] = {0., 0., 0.};
  BOOST_CHECK(!cube.Contains(centre) || cube.Capacity() < 0.);
  cube.OrientOutward();
  checkCube(cube, 10.);
}

// A CAD shape refuses division and has no runtime form, instead of the boxes TGeoBBox would make (review 2, X15)
BOOST_AUTO_TEST_CASE(CADShapesAreNotDivided)
{
  const auto mesh = makeMeshBox("divideMesh", 10., 20., 30.);
  const auto exact = makeSurfaceBox("divideExact", 10., 20., 30.);
  for (TGeoShape* shape : {static_cast<TGeoShape*>(mesh.get()), static_cast<TGeoShape*>(exact.get())}) {
    BOOST_CHECK(shape->Divide(nullptr, "slices", 1, 4, -10., 5.) == nullptr);
    BOOST_CHECK(shape->GetMakeRuntimeShape(nullptr, nullptr) == nullptr);
  }
}

namespace
{
int errors = 0;
void countErrors(int level, bool abort, const char* location, const char* message)
{
  if (level >= kError) {
    ++errors;
  }
  DefaultErrorHandler(level, abort, location, message);
}

/// The Errors that \a run prints.
template <typename Run>
int errorsOf(Run run)
{
  errors = 0;
  const ErrorHandlerFunc_t previous = SetErrorHandler(countErrors);
  run();
  SetErrorHandler(previous);
  return errors;
}
} // namespace

// A mesh closed through ROOT's CloseShape() has no mesh data: it answers as unclosed and says so once.
BOOST_AUTO_TEST_CASE(ClosedPastThisClassSaysSoOnce)
{
  HEPCadTessellated mesh("baseClosedBox");
  fillMeshBox(mesh, 1., 2., 3.);
  const double centre[3] = {0., 0., 0.}, out[3] = {-20., 0., 0.}, d[3] = {1., 0., 0.};
  // never closed: silent, as before
  BOOST_CHECK_EQUAL(errorsOf([&] { mesh.Contains(centre); }), 0);
  static_cast<TGeoTessellated&>(mesh).CloseShape(false, true, false);
  BOOST_REQUIRE(mesh.IsDefined());
  BOOST_REQUIRE(mesh.GetMeshData() == nullptr);
  BOOST_CHECK(!mesh.IsUsable());
  bool contains = true;
  double fromInside = 0., fromOutside = 0.;
  BOOST_CHECK_EQUAL(errorsOf([&] {
                      contains = mesh.Contains(centre);
                      fromInside = mesh.DistFromInside(centre, d);
                      fromOutside = mesh.DistFromOutside(out, d);
                    }),
                    1);
  BOOST_CHECK(!contains);
  BOOST_CHECK_EQUAL(fromInside, -1.);
  BOOST_CHECK_EQUAL(fromOutside, -1.);
}

// A shape made with a facet count, as the converter's macros do, stays open until CloseShape.
BOOST_AUTO_TEST_CASE(FacetCountLeavesTheShapeOpen)
{
  HEPCadTessellated mesh("countedCube", 6);
  BOOST_CHECK(!mesh.IsDefined());
  for (const auto& q : kQuads) {
    BOOST_REQUIRE(mesh.AddFacet(kCorners[q[0]], kCorners[q[1]], kCorners[q[2]], kCorners[q[3]]));
  }
  BOOST_CHECK(!mesh.IsDefined());
  mesh.CloseShape(true, true, false);
  BOOST_CHECK_EQUAL(mesh.GetNfacets(), 6);
  checkCube(mesh);
}

// Stored normals that do not match the facets leave the shape without mesh data, with one Error in all.
BOOST_AUTO_TEST_CASE(NormalCountMismatchIsOneError)
{
  HEPCadTessellated mesh("mismatchBox");
  fillMeshBox(mesh, 1., 2., 3.);
  // as a file with one normal for twelve facets would give
  const Long_t offset = HEPCadTessellated::Class()->GetDataMemberOffset("fOutwardNormals");
  BOOST_REQUIRE(offset > 0);
  reinterpret_cast<std::vector<V>*>(reinterpret_cast<char*>(&mesh) + offset)->assign(1, V(1, 0, 0));
  const double centre[3] = {0., 0., 0.};
  BOOST_CHECK_EQUAL(errorsOf([&] { mesh.CloseShape(false); }), 1);
  // on ROOT 6.40 the base is defined by then, so the first query would report it again without the mark
  static_cast<TGeoTessellated&>(mesh).CloseShape(false, true, false);
  BOOST_CHECK_EQUAL(errorsOf([&] { BOOST_CHECK(!mesh.Contains(centre)); }), 0);
  BOOST_CHECK(mesh.GetMeshData() == nullptr);
  BOOST_CHECK(!mesh.IsUsable());
}
