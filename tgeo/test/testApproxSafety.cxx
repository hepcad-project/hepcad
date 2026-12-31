// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The approximate safety of the mesh and of the exact surface solid, which may stop early: a lower bound of the
// exact distance, and equal to it near the surface. The mesh's exact kernel is checked against a brute-force minimum.

#define BOOST_TEST_MODULE Test approximate safety
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#include "../../geant4/test/Fixtures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <random>
#include <vector>

using namespace hepcad::test;
using hepcad::HEPCadTessellated;
using hepcad::HEPCadSurfaceSolid;

namespace
{
using P = std::array<double, 3>;

P sub(const P& a, const P& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double dot(const P& a, const P& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
P along(const P& a, const P& d, double t) { return {a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]}; }

/// Distance from p to the triangle abc (Ericson, Real-Time Collision Detection, 5.1.5).
double triangleDistance(const P& p, const P& a, const P& b, const P& c)
{
  const P ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
  const double d1 = dot(ab, ap), d2 = dot(ac, ap);
  auto distance = [&](const P& q) { const P d = sub(p, q); return std::sqrt(dot(d, d)); };
  if (d1 <= 0 && d2 <= 0) {
    return distance(a);
  }
  const P bp = sub(p, b);
  const double d3 = dot(ab, bp), d4 = dot(ac, bp);
  if (d3 >= 0 && d4 <= d3) {
    return distance(b);
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0 && d1 >= 0 && d3 <= 0) {
    return distance(along(a, ab, d1 / (d1 - d3)));
  }
  const P cp = sub(p, c);
  const double d5 = dot(ab, cp), d6 = dot(ac, cp);
  if (d6 >= 0 && d5 <= d6) {
    return distance(c);
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0 && d2 >= 0 && d6 <= 0) {
    return distance(along(a, ac, d2 / (d2 - d6)));
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
    return distance(along(b, sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
  }
  const double denom = 1. / (va + vb + vc);
  const P q = along(along(a, ab, vb * denom), ac, vc * denom);
  return distance(q);
}

double bruteForce(const HEPCadTessellated& mesh, const P& p)
{
  double best = std::numeric_limits<double>::max();
  for (int i = 0; i < mesh.GetNfacets(); ++i) {
    const auto& facet = mesh.GetFacet(i);
    auto vertex = [&](int k) { const auto& v = mesh.GetVertex(facet[k]); return P{v[0], v[1], v[2]}; };
    for (int k = 2; k < facet.GetNvert(); ++k) {
      best = std::min(best, triangleDistance(p, vertex(0), vertex(k - 1), vertex(k)));
    }
  }
  return best;
}

/// Points spread over the shape's box and a margin around it; half of them within 0.05 cm of a display vertex,
/// which lies on the surface.
std::vector<P> samplePoints(const TGeoBBox& shape, int count)
{
  std::mt19937 engine(20261018);
  std::uniform_real_distribution<double> unit(-1., 1.);
  const double* origin = shape.GetOrigin();
  const double half[3] = {shape.GetDX(), shape.GetDY(), shape.GetDZ()};
  std::vector<double> vertices(3 * shape.GetNmeshVertices());
  shape.SetPoints(vertices.data());
  const int nVertices = int(vertices.size() / 3);
  std::vector<P> points;
  for (int i = 0; i < count; ++i) {
    if (i % 2 == 0 || nVertices == 0) {
      P p;
      for (int k = 0; k < 3; ++k) {
        p[k] = origin[k] + 1.3 * half[k] * unit(engine);
      }
      points.push_back(p);
    } else {
      const double* v = &vertices[3 * std::uniform_int_distribution<int>(0, nVertices - 1)(engine)];
      points.push_back({v[0] + 0.05 * unit(engine), v[1] + 0.05 * unit(engine), v[2] + 0.05 * unit(engine)});
    }
  }
  return points;
}

/// The approximate safety against the exact one: never above, equal near the surface, never zero away from it.
template <typename Approx, typename Exact>
void checkApproximate(const TGeoBBox& shape, double threshold, Approx approx, Exact exact)
{
  long overestimates = 0, nearWrong = 0, zeroAway = 0, near = 0;
  for (const P& p : samplePoints(shape, 20000)) {
    const double reference = exact(p);
    const double value = approx(p);
    overestimates += value > reference + 1.e-6 || value < 0.;
    near += reference < 0.5 * threshold;
    nearWrong += reference < 0.5 * threshold && std::abs(value - reference) > 1.e-5;
    zeroAway += reference > 1.e-3 && value <= 0.;
  }
  BOOST_CHECK_GT(near, 1000);
  BOOST_CHECK_EQUAL(overestimates, 0);
  BOOST_CHECK_EQUAL(nearWrong, 0);
  BOOST_CHECK_EQUAL(zeroAway, 0);
}

void checkMesh(const HEPCadTessellated& mesh)
{
  long exactWrong = 0;
  for (const P& p : samplePoints(mesh, 5000)) {
    exactWrong += std::abs(mesh.SafetyExact(p.data()) - bruteForce(mesh, p)) > 1.e-5;
  }
  BOOST_CHECK_EQUAL(exactWrong, 0);
  checkApproximate(mesh, HEPCadTessellated::kSafetyApproxThreshold, [&](const P& p) { return mesh.SafetyApprox(p.data()); },
                   [&](const P& p) { return bruteForce(mesh, p); });
}

void checkSurface(const HEPCadSurfaceSolid& solid)
{
  checkApproximate(solid, HEPCadSurfaceSolid::kSafetyApproxThreshold,
                   [&](const P& p) { return solid.SafetyApprox(p.data()); },
                   [&](const P& p) { return solid.Safety_Loop(p.data(), kFALSE); });
}
} // namespace

BOOST_AUTO_TEST_CASE(BoxSafety)
{
  checkMesh(*makeMeshBox("safetyBox", 10., 20., 30.));
}

BOOST_AUTO_TEST_CASE(ConcavePrismSafety)
{
  checkMesh(*makeMeshPrismTube("safetyPrism", 96, 5., 10., 20.));
}

// Safety() keeps its contract for the TGeo tools: within the bounding box an outside point gets the exact kernel.
BOOST_AUTO_TEST_CASE(SafetyIsTheExactKernelOutside)
{
  const auto prism = makeMeshPrismTube("safetyPrismTGeo", 96, 5., 10., 20.);
  for (const P& p : samplePoints(*prism, 2000)) {
    const bool inBox = std::abs(p[0]) < prism->GetDX() && std::abs(p[1]) < prism->GetDY() && std::abs(p[2]) < prism->GetDZ();
    if (inBox && !prism->Contains(p.data())) {
      BOOST_REQUIRE_EQUAL(prism->Safety(p.data(), kFALSE), prism->SafetyExact(p.data()));
    }
  }
}

BOOST_AUTO_TEST_CASE(SurfaceBoxSafety)
{
  checkSurface(*makeSurfaceBox("safetySurfaceBox", 10., 20., 30.));
}

BOOST_AUTO_TEST_CASE(SurfaceTubeSafety)
{
  checkSurface(*makeSurfaceTube("safetySurfaceTube", 5., 10., 20.));
}

BOOST_AUTO_TEST_CASE(SurfaceTorusSafety)
{
  checkSurface(*makeSurfaceTorus("safetySurfaceTorus", 20., 4.));
}

namespace
{
/// A box of half-lengths h around \a centre, closed.
std::unique_ptr<HEPCadTessellated> makeOffsetBox(const char* name, const P& centre, const P& h)
{
  auto mesh = std::make_unique<HEPCadTessellated>(name);
  using V = HEPCadTessellated::Vertex_t;
  auto corner = [&](int sx, int sy, int sz) {
    return V(centre[0] + sx * h[0], centre[1] + sy * h[1], centre[2] + sz * h[2]);
  };
  const V c[8] = {corner(-1, -1, -1), corner(1, -1, -1), corner(1, 1, -1), corner(-1, 1, -1),
                  corner(-1, -1, 1),  corner(1, -1, 1),  corner(1, 1, 1),  corner(-1, 1, 1)};
  const int quads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
  for (const auto& q : quads) {
    mesh->AddFacet(c[q[0]], c[q[1]], c[q[2]]);
    mesh->AddFacet(c[q[0]], c[q[2]], c[q[3]]);
  }
  mesh->CloseShape(true, true, false);
  return mesh;
}
} // namespace

// The cached inside safety, asked again from nearby, never exceeds a fresh one: a mesh 1 m from the origin, short steps.
BOOST_AUTO_TEST_CASE(CachedSafetyNeverExceedsFresh)
{
  const P centre{97.3, 113.9, -88.1};
  const auto box = makeOffsetBox("cachedSafetyBox", centre, {3., 4., 5.});
  std::mt19937_64 engine(7);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long hits = 0, exceeded = 0;
  double worst = 0.;
  for (int track = 0; track < 200; ++track) {
    P p{centre[0] + 2.5 * unit(engine), centre[1] + 3.5 * unit(engine), centre[2] + 4.5 * unit(engine)};
    double last = box->Safety(p.data(), kTRUE);
    for (int step = 0; step < 50; ++step) {
      // straight at the nearest face, where the cached value is exact and any rounding shows
      const double length = 0.3 * last * std::abs(unit(engine)) + 1.e-9;
      const P h{3., 4., 5.};
      int axis = 0;
      double gap = std::numeric_limits<double>::infinity();
      for (int k = 0; k < 3; ++k) {
        const double g = h[k] - std::abs(p[k] - centre[k]);
        if (g < gap) {
          gap = g;
          axis = k;
        }
      }
      P d{0., 0., 0.};
      d[axis] = p[axis] > centre[axis] ? 1. : -1.;
      p = along(p, d, length);
      const double cached = box->Safety(p.data(), kTRUE);
      const double fresh = box->SafetyExact(p.data());
      hits += cached < fresh;
      worst = std::max(worst, cached - fresh);
      exceeded += cached > fresh;
      last = cached;
    }
  }
  BOOST_TEST_MESSAGE("cache hits " << hits << ", largest excess " << worst);
  BOOST_CHECK_GT(hits, 1000);
  BOOST_CHECK_EQUAL(exceeded, 0);
}

// A new solid never answers from the cache of an old one, even at the same address.
BOOST_AUTO_TEST_CASE(CachedSafetyIsPerClosedMesh)
{
  const P centre{97.3, 113.9, -88.1};
  long exceeded = 0;
  for (int round = 0; round < 20; ++round) {
    auto large = makeOffsetBox("cachedSafetyLarge", centre, {30., 30., 30.});
    BOOST_CHECK_GT(large->Safety(centre.data(), kTRUE), 29.9); // the kernel rounds in float
    large.reset();
    const auto small = makeOffsetBox("cachedSafetySmall", centre, {1., 1., 1.});
    exceeded += small->Safety(centre.data(), kTRUE) > small->SafetyExact(centre.data());
  }
  BOOST_CHECK_EQUAL(exceeded, 0);
}
