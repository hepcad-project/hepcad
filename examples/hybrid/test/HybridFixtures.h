// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Analytic solids with a mesh and a patch per triangle, and a differential check of the hybrid against the exact solid.
#ifndef HEPCAD_HYBRID_TEST_HYBRIDFIXTURES_H
#define HEPCAD_HYBRID_TEST_HYBRIDFIXTURES_H

#include "hepcad/hybrid/HybridSolid.h"

#include <array>
#include <cmath>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace hepcad::hybrid::test
{
namespace hs = hepcad::surface;

/// An exact solid with a mesh whose triangles carry the patch they were made from.
struct MeshFixture {
  std::shared_ptr<const hs::SurfaceData> exact;
  std::vector<hs::Vec3> vertices;
  std::vector<std::array<int, 3>> triangles;
  std::vector<int> patch;
  std::vector<double> deflection; ///< per patch: the true largest distance of its mesh from it, as a mesher reports
  double reach = 0.;              ///< half size of a box around the solid, for sampling
};

/// Append a UV mesh of a sphere of \a radius split at the equator into patches \a north and \a south, wound outward
/// (inward for an inner wall); the pole vertices are shared.
inline void appendSphereMesh(MeshFixture& f, double radius, int rings, int segments, int north, int south, bool inward)
{
  const int base = int(f.vertices.size());
  auto point = [&](int i, int j) {
    const double theta = hs::kPi * i / rings;
    const double phi = hs::kTwoPi * j / segments;
    return hs::Vec3{radius * std::sin(theta) * std::cos(phi), radius * std::sin(theta) * std::sin(phi),
                    radius * std::cos(theta)};
  };
  f.vertices.push_back(point(0, 0));
  for (int i = 1; i < rings; ++i) {
    for (int j = 0; j < segments; ++j) {
      f.vertices.push_back(point(i, j));
    }
  }
  f.vertices.push_back(point(rings, 0));
  const int southPole = int(f.vertices.size()) - 1;
  auto index = [&](int i, int j) {
    return i == 0 ? base : i == rings ? southPole : base + 1 + (i - 1) * segments + (j % segments);
  };
  auto add = [&](int a, int b, int c, int patch) {
    f.triangles.push_back(inward ? std::array<int, 3>{a, c, b} : std::array<int, 3>{a, b, c});
    f.patch.push_back(patch);
  };
  for (int i = 0; i < rings; ++i) {
    for (int j = 0; j < segments; ++j) {
      const int a = index(i, j), b = index(i + 1, j), c = index(i + 1, j + 1), d = index(i, j + 1);
      const int patch = i < rings / 2 ? north : south;
      if (i != rings - 1) {
        add(a, b, c, patch);
      }
      if (i != 0) {
        add(a, c, d, patch);
      }
    }
  }
}

/// The largest distance between a UV sphere mesh and its sphere: the sag over the largest triangle's circumcircle.
inline double sphereMeshSag(const MeshFixture& f, double radius, size_t firstTriangle, size_t endTriangle)
{
  double sag = 0.;
  for (size_t t = firstTriangle; t < endTriangle; ++t) {
    const auto& tri = f.triangles[t];
    const hs::Vec3& a = f.vertices[tri[0]];
    const hs::Vec3 n = hs::normalized(hs::cross(f.vertices[tri[1]] - a, f.vertices[tri[2]] - a));
    sag = std::max(sag, radius - std::abs(hs::dot(n, f.vertices[tri[0]])));
  }
  return sag;
}

inline std::shared_ptr<hs::SphericalBoundedSurface> sphereBand(double radius, double thetaMin, double thetaMax,
                                                             bool innerWall)
{
  auto sphere = std::make_shared<hs::SphericalBoundedSurface>();
  std::string error;
  if (!sphere->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, radius, thetaMin, thetaMax, 0., hs::kTwoPi,
                          innerWall, error)) {
    throw std::runtime_error(error);
  }
  return sphere;
}

/// A sphere of radius 10 in two hemispheres with a coarse mesh.
inline MeshFixture splitSphere(int rings = 8, int segments = 16)
{
  MeshFixture f;
  f.exact = hs::buildSurfaceData(
    {sphereBand(10., 0., 0.5 * hs::kPi, false), sphereBand(10., 0.5 * hs::kPi, hs::kPi, false)}, 1.e-7);
  appendSphereMesh(f, 10., rings, segments, 0, 1, false);
  const double sag = sphereMeshSag(f, 10., 0, f.triangles.size());
  f.deflection = {sag, sag};
  f.reach = 12.;
  return f;
}

/// A hollow sphere: outer radius 10, wall \a thickness, each wall in two hemispheres; patches 0, 1 outer, 2, 3 inner.
inline MeshFixture hollowSphere(double thickness, int rings = 8, int segments = 16)
{
  MeshFixture f;
  const double inner = 10. - thickness;
  f.exact = hs::buildSurfaceData({sphereBand(10., 0., 0.5 * hs::kPi, false),
                                  sphereBand(10., 0.5 * hs::kPi, hs::kPi, false),
                                  sphereBand(inner, 0., 0.5 * hs::kPi, true),
                                  sphereBand(inner, 0.5 * hs::kPi, hs::kPi, true)},
                                 1.e-7);
  appendSphereMesh(f, 10., rings, segments, 0, 1, false);
  const size_t outerTriangles = f.triangles.size();
  appendSphereMesh(f, inner, rings, segments, 2, 3, true);
  const double outerSag = sphereMeshSag(f, 10., 0, outerTriangles);
  const double innerSag = sphereMeshSag(f, inner, outerTriangles, f.triangles.size());
  f.deflection = {outerSag, outerSag, innerSag, innerSag};
  f.reach = 12.;
  return f;
}

/// An axis-aligned box of six planar faces, the +z face raised by \a topShift and grown by \a topGrow on every side
/// (within the model tolerance \a modelTolerance: a seam whose sides differ), meshed with two triangles per face at
/// the unshifted corners.
inline MeshFixture box(double hx, double hy, double hz, double topShift = 0., double modelTolerance = 1.e-7,
                       double topGrow = 0.)
{
  struct Face {
    hs::Vec3 origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{hx, -hy, -hz}, {0., 1., 0.}, {0., 0., 1.}, 2. * hy, 2. * hz},
                         {{-hx, -hy, -hz}, {0., 0., 1.}, {0., 1., 0.}, 2. * hz, 2. * hy},
                         {{-hx, hy, -hz}, {0., 0., 1.}, {1., 0., 0.}, 2. * hz, 2. * hx},
                         {{-hx, -hy, -hz}, {1., 0., 0.}, {0., 0., 1.}, 2. * hx, 2. * hz},
                         {{-hx - topGrow, -hy - topGrow, hz + topShift}, {1., 0., 0.}, {0., 1., 0.},
                          2. * (hx + topGrow), 2. * (hy + topGrow)},
                         {{-hx, -hy, -hz}, {0., 1., 0.}, {1., 0., 0.}, 2. * hy, 2. * hx}};
  hs::SurfaceList surfaces;
  for (const auto& face : faces) {
    auto plane = std::make_shared<hs::PlanarBoundedSurface>();
    std::string error;
    if (!plane->initialize(face.origin, face.axisU, face.axisV,
                           {{0., 0.}, {face.extentU, 0.}, {face.extentU, face.extentV}, {0., face.extentV}}, {},
                           error)) {
      throw std::runtime_error(error);
    }
    surfaces.push_back(plane);
  }
  MeshFixture f;
  f.exact = hs::buildSurfaceData(surfaces, modelTolerance);
  for (int k = 0; k < 8; ++k) {
    f.vertices.push_back({(k & 1) ? hx : -hx, (k & 2) ? hy : -hy, (k & 4) ? hz : -hz});
  }
  // two triangles per face, wound outward, with the face index of the surface list
  f.triangles = {{0, 2, 3}, {0, 3, 1}, {4, 5, 7}, {4, 7, 6}, {0, 1, 5}, {0, 5, 4},
                 {2, 6, 7}, {2, 7, 3}, {0, 4, 6}, {0, 6, 2}, {1, 3, 7}, {1, 7, 5}};
  f.patch = {5, 5, 4, 4, 3, 3, 2, 2, 1, 1, 0, 0};
  f.deflection = {0., 0., 0., 0., std::abs(topShift), 0.}; // what a mesher reports: it never sees the overhang
  f.reach = 1.2 * std::max({hx, hy, hz});
  return f;
}

/// A closed cylinder of \a radius and half height \a halfHeight: an outward wall (patch 0) and two disc caps (patches
/// 1 at +z, 2 at -z), each a plane trimmed by four quarter arcs. The mesh has \a chords uniform chords per quarter,
/// starting at angle 0, and fans the caps from their centres; the deflections are what OCCT reports, the wall's sag
/// and none for a plane.
inline MeshFixture discCappedCylinder(double radius, double halfHeight, int chords)
{
  using hs::Curve2D;
  const auto quarters = [&] {
    std::vector<Curve2D> arcs;
    for (int q = 0; q < 4; ++q) {
      arcs.push_back(Curve2D::makeArc({0., 0.}, radius, q * 0.5 * hs::kPi, (q + 1) * 0.5 * hs::kPi));
    }
    return arcs;
  };
  std::string error;
  auto wall = std::make_shared<hs::CylindricalBoundedSurface>();
  auto top = std::make_shared<hs::CurvedPlanarBoundedSurface>();
  auto bottom = std::make_shared<hs::CurvedPlanarBoundedSurface>();
  if (!wall->initialize({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, radius, -halfHeight, halfHeight, 0., hs::kTwoPi,
                        false, error) ||
      !top->initialize({0., 0., halfHeight}, {1., 0., 0.}, {0., 1., 0.}, quarters(), {}, error) ||
      !bottom->initialize({0., 0., -halfHeight}, {0., 1., 0.}, {1., 0., 0.}, quarters(), {}, error)) {
    throw std::runtime_error(error);
  }
  MeshFixture f;
  f.exact = hs::buildSurfaceData({wall, top, bottom}, 1.e-7);
  const int n = 4 * chords;
  for (int k = 0; k < n; ++k) {
    const double phi = hs::kTwoPi * k / n;
    f.vertices.push_back({radius * std::cos(phi), radius * std::sin(phi), halfHeight});
    f.vertices.push_back({radius * std::cos(phi), radius * std::sin(phi), -halfHeight});
  }
  f.vertices.push_back({0., 0., halfHeight});
  f.vertices.push_back({0., 0., -halfHeight});
  const int topCentre = 2 * n;
  const int bottomCentre = 2 * n + 1;
  for (int k = 0; k < n; ++k) {
    const int up = 2 * k, down = 2 * k + 1, nextUp = 2 * ((k + 1) % n), nextDown = nextUp + 1;
    f.triangles.push_back({down, nextDown, nextUp});
    f.triangles.push_back({down, nextUp, up});
    f.triangles.push_back({topCentre, up, nextUp});
    f.triangles.push_back({bottomCentre, nextDown, down});
    f.patch.insert(f.patch.end(), {0, 0, 1, 2});
  }
  f.deflection = {radius * (1. - std::cos(hs::kPi / n)), 0., 0.};
  f.reach = 1.2 * std::max(radius, halfHeight);
  return f;
}

/// Rays concentrated where a mesh and its patches part: at vertices, edge midpoints and centroids of the triangles,
/// offset by lengths from 0 to beyond epsilon, aimed at random or along the triangle; plus uniform ones.
inline std::vector<std::array<double, 6>> concentratedRays(const MeshFixture& f, double epsilon, int count,
                                                          unsigned seed)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  std::uniform_int_distribution<size_t> pick(0, f.triangles.size() - 1);
  const double scales[] = {0., 1.e-7, 1.e-5, 2.e-4, 5.e-4, 1.e-3, 0.5 * epsilon, epsilon, 2. * epsilon};
  auto randomUnit = [&] {
    hs::Vec3 v;
    do {
      v = {unit(engine), unit(engine), unit(engine)};
    } while (hs::norm(v) < 1.e-3 || hs::norm(v) > 1.);
    return hs::normalized(v);
  };
  std::vector<std::array<double, 6>> rays;
  for (int i = 0; i < count; ++i) {
    hs::Vec3 p;
    hs::Vec3 d = randomUnit();
    if (i % 5 == 4) {
      p = {f.reach * unit(engine), f.reach * unit(engine), f.reach * unit(engine)};
    } else {
      const auto& t = f.triangles[pick(engine)];
      const hs::Vec3& a = f.vertices[t[0]];
      const hs::Vec3& b = f.vertices[t[1]];
      const hs::Vec3& c = f.vertices[t[2]];
      const int where = i % 4;
      p = where == 0 ? a : where == 1 ? (a + b) * 0.5 : where == 2 ? (a + b + c) * (1. / 3.) : (b + c) * 0.5;
      p = p + randomUnit() * scales[i % 9];
      if (i % 3 == 0) {
        // along the triangle, tilted slightly: grazing the patch and crossing seams
        const hs::Vec3 n = hs::normalized(hs::cross(b - a, c - a));
        d = hs::normalized(d - n * hs::dot(d, n) + n * (1.e-3 * unit(engine)));
      }
    }
    rays.push_back({p.xCoord, p.yCoord, p.zCoord, d.xCoord, d.yCoord, d.zCoord});
  }
  return rays;
}

/// Differences of the hybrid from the exact solid on \a rays: ray distances (bit for bit), classify, and safeties
/// above the exact one (a lower bound of the true distance for these untrimmed fixtures).
struct Differences {
  long distance = 0;
  long containment = 0;
  long safety = 0;
  long total() const { return distance + containment + safety; }
};

inline Differences differences(const hs::SurfaceData& exact, const HybridData& h,
                               const std::vector<std::array<double, 6>>& rays)
{
  Differences diff;
  for (const auto& ray : rays) {
    const double* p = ray.data();
    const double* d = ray.data() + 3;
    const PointClass where = hs::classify(exact, p);
    diff.containment += classify(h, p) != where;
    diff.distance += distanceToIn(h, p, d, hs::kBig) != hs::distanceToIn(exact, p, d, hs::kBig);
    diff.distance += distanceToOut(h, p, d, hs::kBig) != hs::distanceToOut(exact, p, d, hs::kBig);
    diff.safety += safety(h, p) > hs::safety(exact, p, false);
  }
  return diff;
}

} // namespace hepcad::hybrid::test

#endif
