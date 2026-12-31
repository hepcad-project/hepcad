// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Test solids built three ways each: as a TGeo primitive, as an exact surface solid and as a mesh.

#ifndef HEPCAD_TGEO_TEST_FIXTURES_H
#define HEPCAD_TGEO_TEST_FIXTURES_H

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#include "../../core/test/CrossedWall.h"

#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

namespace hepcad::test
{

using SurfaceSolid = hepcad::HEPCadSurfaceSolid;
using Mesh = hepcad::HEPCadTessellated;
using Point2D = SurfaceSolid::Point2D;
using Point3D = SurfaceSolid::Point3D;
using BoundaryCurve = SurfaceSolid::PlanarBoundaryCurve;

inline constexpr double kTwoPi = 6.283185307179586;

inline void require(bool ok, const char* what)
{
  if (!ok) {
    throw std::runtime_error(what);
  }
}

inline std::vector<BoundaryCurve> circleWire(double radius, bool clockwise = false)
{
  return {BoundaryCurve::makeArc({0., 0.}, radius, 0., clockwise ? -kTwoPi : kTwoPi)};
}

inline void addDisk(SurfaceSolid& solid, const Point3D& center, const Point3D& axisU, const Point3D& axisV,
                    double radius, double holeRadius = 0.)
{
  std::vector<std::vector<BoundaryCurve>> inners;
  if (holeRadius > 0.) {
    inners.push_back(circleWire(holeRadius, true));
  }
  require(solid.AddCurvedPlanarSurface(center, axisU, axisV, circleWire(radius), inners), "disk face rejected");
}

/// A box centred at the origin from six planar faces; half lengths in cm.
inline std::unique_ptr<SurfaceSolid> makeSurfaceBox(const char* name, double hx, double hy, double hz)
{
  struct Face {
    Point3D origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{hx, -hy, -hz}, {0., 1., 0.}, {0., 0., 1.}, 2. * hy, 2. * hz},
                         {{-hx, -hy, -hz}, {0., 0., 1.}, {0., 1., 0.}, 2. * hz, 2. * hy},
                         {{-hx, hy, -hz}, {0., 0., 1.}, {1., 0., 0.}, 2. * hz, 2. * hx},
                         {{-hx, -hy, -hz}, {1., 0., 0.}, {0., 0., 1.}, 2. * hx, 2. * hz},
                         {{-hx, -hy, hz}, {1., 0., 0.}, {0., 1., 0.}, 2. * hx, 2. * hy},
                         {{-hx, -hy, -hz}, {0., 1., 0.}, {1., 0., 0.}, 2. * hy, 2. * hx}};
  auto solid = std::make_unique<SurfaceSolid>(name);
  for (const auto& face : faces) {
    const std::vector<Point2D> wire = {{0., 0.}, {face.extentU, 0.}, {face.extentU, face.extentV}, {0., face.extentV}};
    require(solid->AddPlanarSurface(face.origin, face.axisU, face.axisV, wire), "box face rejected");
  }
  solid->CloseShape();
  return solid;
}

/// A box from planar faces, leaving out face \a skip (-1 keeps all six); closed only if \a close.
inline std::unique_ptr<SurfaceSolid> makeSurfaceBoxFaces(const char* name, double hx, double hy, double hz, int skip, bool close)
{
  struct Face {
    Point3D origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{hx, -hy, -hz}, {0., 1., 0.}, {0., 0., 1.}, 2. * hy, 2. * hz},
                         {{-hx, -hy, -hz}, {0., 0., 1.}, {0., 1., 0.}, 2. * hz, 2. * hy},
                         {{-hx, hy, -hz}, {0., 0., 1.}, {1., 0., 0.}, 2. * hz, 2. * hx},
                         {{-hx, -hy, -hz}, {1., 0., 0.}, {0., 0., 1.}, 2. * hx, 2. * hz},
                         {{-hx, -hy, hz}, {1., 0., 0.}, {0., 1., 0.}, 2. * hx, 2. * hy},
                         {{-hx, -hy, -hz}, {0., 1., 0.}, {1., 0., 0.}, 2. * hy, 2. * hx}};
  auto solid = std::make_unique<SurfaceSolid>(name);
  for (int i = 0; i < 6; ++i) {
    if (i == skip) {
      continue;
    }
    const auto& f = faces[i];
    const std::vector<Point2D> wire = {{0., 0.}, {f.extentU, 0.}, {f.extentU, f.extentV}, {0., f.extentV}};
    require(solid->AddPlanarSurface(f.origin, f.axisU, f.axisV, wire), "box face rejected");
  }
  if (close) {
    solid->CloseShape(false);
  }
  return solid;
}

/// A tube along z from cylinder walls and annular caps; rmin > 0 makes it hollow. Lengths in cm.
inline std::unique_ptr<SurfaceSolid> makeSurfaceTube(const char* name, double rmin, double rmax, double hz)
{
  auto solid = std::make_unique<SurfaceSolid>(name);
  require(solid->AddCylindricalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, rmax, -hz, hz), "outer wall rejected");
  if (rmin > 0.) {
    require(solid->AddCylindricalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, rmin, -hz, hz, 0., kTwoPi, true),
            "inner wall rejected");
  }
  addDisk(*solid, {0., 0., hz}, {1., 0., 0.}, {0., 1., 0.}, rmax, rmin);
  addDisk(*solid, {0., 0., -hz}, {1., 0., 0.}, {0., -1., 0.}, rmax, rmin);
  solid->CloseShape();
  return solid;
}

/// A cone frustum along z; radii at -hz and +hz in cm.
inline std::unique_ptr<SurfaceSolid> makeSurfaceCone(const char* name, double rBottom, double rTop, double hz)
{
  auto solid = std::make_unique<SurfaceSolid>(name);
  require(solid->AddConicalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, rBottom, rTop, -hz, hz), "cone rejected");
  addDisk(*solid, {0., 0., hz}, {1., 0., 0.}, {0., 1., 0.}, rTop);
  addDisk(*solid, {0., 0., -hz}, {1., 0., 0.}, {0., -1., 0.}, rBottom);
  solid->CloseShape();
  return solid;
}

inline std::unique_ptr<SurfaceSolid> makeSurfaceSphere(const char* name, double radius)
{
  auto solid = std::make_unique<SurfaceSolid>(name);
  require(solid->AddSphericalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, radius), "sphere rejected");
  solid->CloseShape();
  return solid;
}

inline std::unique_ptr<SurfaceSolid> makeSurfaceTorus(const char* name, double rMajor, double rMinor)
{
  auto solid = std::make_unique<SurfaceSolid>(name);
  require(solid->AddToroidalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, rMajor, rMinor), "torus rejected");
  solid->CloseShape();
  return solid;
}

/// A box centred at the origin as twelve triangles.
/// Add the twelve triangles of a box of half-lengths hx, hy, hz to \a mesh, without closing it.
inline void fillMeshBox(Mesh& mesh, double hx, double hy, double hz)
{
  using V = Mesh::Vertex_t;
  const V c[8] = {V(-hx, -hy, -hz), V(hx, -hy, -hz), V(hx, hy, -hz), V(-hx, hy, -hz),
                  V(-hx, -hy, hz),  V(hx, -hy, hz),  V(hx, hy, hz),  V(-hx, hy, hz)};
  const int quads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
  for (const auto& q : quads) {
    mesh.AddFacet(c[q[0]], c[q[1]], c[q[2]]);
    mesh.AddFacet(c[q[0]], c[q[2]], c[q[3]]);
  }
}

inline std::unique_ptr<Mesh> makeMeshBox(const char* name, double hx, double hy, double hz)
{
  auto mesh = std::make_unique<Mesh>(name);
  fillMeshBox(*mesh, hx, hy, hz);
  mesh->CloseShape(true, true, false);
  return mesh;
}

/// A hollow regular prism along z with \a sides sides; rmin and rmax are the corner radii, in cm.
/// It is concave, and G4Polyhedra describes the same body exactly.
inline std::unique_ptr<Mesh> makeMeshPrismTube(const char* name, int sides, double rmin, double rmax, double hz)
{
  auto mesh = std::make_unique<Mesh>(name);
  using V = Mesh::Vertex_t;
  auto corner = [&](double radius, int index, double z) {
    const double phi = kTwoPi * index / sides;
    return V(radius * std::cos(phi), radius * std::sin(phi), z);
  };
  for (int i = 0; i < sides; ++i) {
    const int j = (i + 1) % sides;
    const V oLo0 = corner(rmax, i, -hz), oLo1 = corner(rmax, j, -hz), oHi0 = corner(rmax, i, hz), oHi1 = corner(rmax, j, hz);
    const V iLo0 = corner(rmin, i, -hz), iLo1 = corner(rmin, j, -hz), iHi0 = corner(rmin, i, hz), iHi1 = corner(rmin, j, hz);
    // outer wall, normal away from the axis
    mesh->AddFacet(oLo0, oLo1, oHi1);
    mesh->AddFacet(oLo0, oHi1, oHi0);
    // inner wall, normal towards the axis
    mesh->AddFacet(iLo0, iHi1, iLo1);
    mesh->AddFacet(iLo0, iHi0, iHi1);
    // top cap, normal +z
    mesh->AddFacet(iHi0, oHi0, oHi1);
    mesh->AddFacet(iHi0, oHi1, iHi1);
    // bottom cap, normal -z
    mesh->AddFacet(iLo0, oLo1, oLo0);
    mesh->AddFacet(iLo0, iLo1, oLo1);
  }
  mesh->CloseShape(true, true, false);
  return mesh;
}

/// A mesh of the welded triangles, closed as the converter's meshes are.
inline std::unique_ptr<Mesh> makeMeshFromWelded(const char* name, const WeldedMesh& welded)
{
  auto mesh = std::make_unique<Mesh>(name);
  auto vertex = [&](int i) { return Mesh::Vertex_t(welded.vertices[i].x, welded.vertices[i].y, welded.vertices[i].z); };
  for (const auto& t : welded.triangles) {
    mesh->AddFacet(vertex(t[0]), vertex(t[1]), vertex(t[2]));
  }
  mesh->CloseShape(true, true, false);
  return mesh;
}

} // namespace hepcad::test

#endif
