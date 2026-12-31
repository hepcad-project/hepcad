// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Free-form faces in the hybrid: each triangle widened by a certified epsilon, solving only the cells under it.

#define BOOST_TEST_MODULE Test hybrid free-form faces
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/freeform/FreeFormBoundedSurface.h"
#include "HybridTestOptions.h"
#include "hepcad/hybrid/HybridSidecar.h"

#include <array>
#include <cmath>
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
namespace ff = hepcad::freeform;

namespace
{
/// The homogeneous control points of a Bézier curve raised by one degree.
std::vector<ff::detail::Homogeneous> elevate(const std::vector<ff::detail::Homogeneous>& curve)
{
  const int n = int(curve.size()) - 1;
  std::vector<ff::detail::Homogeneous> out(n + 2);
  out[0] = curve[0];
  out[n + 1] = curve[n];
  for (int i = 1; i <= n; ++i) {
    const double a = double(i) / (n + 1);
    for (int c = 0; c < 4; ++c) {
      out[i][c] = a * curve[i - 1][c] + (1. - a) * curve[i][c];
    }
  }
  return out;
}

/// How an octant face is made: its degrees, the cells per direction and the speed ratio of its meridian.
struct OctantShape {
  int degreeU = 2;
  int degreeV = 2;
  int refine = 3;     ///< cells per direction
  double speed = 1.;  ///< meridian weights (1, c / sqrt 2, c^2): the same arc, its speed varying by about c^2
};

/// The rational biquadratic octant of a sphere of \a radius, mirrored by the signs, raised to the degrees of
/// \a shape and refined to its cells.
ff::BSplineSurfaceData octant(double radius, double sx, double sy, double sz, const OctantShape& shape = {})
{
  const double r2 = std::sqrt(0.5);
  const double c = shape.speed;
  const double meridian[3][3] = {{0., 1., 1.}, {1., 1., r2 * c}, {1., 0., c * c}};
  const double arc[3][3] = {{1., 0., 1.}, {1., 1., r2}, {0., 1., 1.}};
  std::vector<std::vector<ff::detail::Homogeneous>> rows(3);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const double w = meridian[i][2] * arc[j][2];
      rows[i].push_back({w * radius * sx * meridian[i][0] * arc[j][0], w * radius * sy * meridian[i][0] * arc[j][1],
                         w * radius * sz * meridian[i][1], w});
    }
  }
  // raise and refine each row in v, then each column in u
  auto refineCurve = [&](std::vector<ff::detail::Homogeneous>& curve, int degree) {
    while (int(curve.size()) - 1 < degree) {
      curve = elevate(curve);
    }
    std::vector<double> knots(degree + 1, 0.);
    knots.insert(knots.end(), degree + 1, 1.);
    for (int k = 1; k < shape.refine; ++k) {
      ff::detail::insertKnot(curve, knots, degree, double(k) / shape.refine);
    }
    return knots;
  };
  std::vector<double> knotsV, knotsU;
  for (auto& row : rows) {
    knotsV = refineCurve(row, shape.degreeV);
  }
  const int countV = int(rows[0].size());
  std::vector<std::vector<ff::detail::Homogeneous>> columns(countV);
  for (int j = 0; j < countV; ++j) {
    for (int i = 0; i < 3; ++i) {
      columns[j].push_back(rows[i][j]);
    }
    knotsU = refineCurve(columns[j], shape.degreeU);
  }
  ff::BSplineSurfaceData d;
  d.degreeU = shape.degreeU;
  d.degreeV = shape.degreeV;
  d.countU = int(columns[0].size());
  d.countV = countV;
  d.knotsU = knotsU;
  d.knotsV = knotsV;
  for (int i = 0; i < d.countU; ++i) {
    for (int j = 0; j < d.countV; ++j) {
      const auto& h = columns[j][i];
      d.poles.push_back({h[0] / h[3], h[1] / h[3], h[2] / h[3]});
      d.weights.push_back(h[3]);
    }
  }
  return d;
}

std::vector<hs::Curve2D> rectangle(double u0, double u1)
{
  return {hs::Curve2D::makeLine({u0, 0.}, {u1, 0.}), hs::Curve2D::makeLine({u1, 0.}, {u1, 1.}),
          hs::Curve2D::makeLine({u1, 1.}, {u0, 1.}), hs::Curve2D::makeLine({u0, 1.}, {u0, 0.})};
}

std::vector<hs::Curve2D> unitSquare() { return rectangle(0., 1.); }

/// The octant index of a point: faces are made in the order sx, sy, sz in {-1, 1}.
int octantOf(const hs::Vec3& p)
{
  return ((p.xCoord > 0.) * 2 + (p.yCoord > 0.)) * 2 + (p.zCoord > 0.);
}

/// A sphere of eight NURBS octant faces, and a UV mesh of a sphere of radius scale * radius whose rings and
/// segments follow the octants, each triangle with its octant face.
struct FreeFormSphere {
  double radius = 10.;
  std::shared_ptr<const hs::SurfaceData> exact;
  std::vector<hs::Vec3> vertices;
  std::vector<std::array<int, 3>> triangles;
  std::vector<int> patch;
  std::vector<double> deflection; ///< per face: the largest sampled distance of its mesh from the sphere
  double splitU = 0.;             ///< the parameter of the split ring, when the first octant is split
};

/// What the sphere is made of: the mesh's scale and resolution, the octant faces, and optionally the first octant
/// (x, y, z > 0) split at ring \a splitRing into a polar face and the rest, each trimmed to its part of the octant.
struct SphereShape {
  double meshScale = 1.;
  int rings = 16;
  int segments = 32;
  OctantShape octant;
  int splitRing = 0;
};

FreeFormSphere makeSphereOf(const SphereShape& shape)
{
  FreeFormSphere s;
  hs::SurfaceList faces;
  const int rings = shape.rings, segments = shape.segments;
  double splitU = 0.;
  auto addFace = [&](const ff::BSplineSurfaceData& data, const std::vector<hs::Curve2D>& trim, const hs::Vec3& c) {
    for (bool reversed : {false, true}) {
      auto face = std::make_shared<hs::FreeFormBoundedSurface>();
      std::string error;
      BOOST_REQUIRE_MESSAGE(face->initialize(data, trim, {}, reversed, 0., error), error);
      if (hs::dot(face->normalAt(hs::normalized(c) * s.radius), c) > 0.) {
        // the face's divergence-theorem term, radius times area over three on a sphere about the origin
        BOOST_REQUIRE_MESSAGE(face->initialize(data, trim, {}, reversed, s.radius * face->surfaceArea() / 3., error),
                              error);
        faces.push_back(face);
        return face;
      }
    }
    BOOST_FAIL("no orientation of the octant points out");
    return std::shared_ptr<hs::FreeFormBoundedSurface>();
  };
  for (double sx : {-1., 1.}) {
    for (double sy : {-1., 1.}) {
      for (double sz : {-1., 1.}) {
        const ff::BSplineSurfaceData data = octant(s.radius, sx, sy, sz, shape.octant);
        const hs::Vec3 c{sx, sy, sz};
        if (shape.splitRing <= 0 || sx < 0. || sy < 0. || sz < 0.) {
          addFace(data, unitSquare(), c);
          continue;
        }
        // the parameter u of the ring's polar angle, by bisection on the meridian
        auto whole = addFace(data, unitSquare(), c);
        faces.pop_back();
        const double theta = hs::kPi * shape.splitRing / rings;
        double low = 0., high = 1.;
        for (int k = 0; k < 200; ++k) {
          const double mid = 0.5 * (low + high);
          (std::acos(whole->pointAt(mid, 0.5).zCoord / s.radius) < theta ? low : high) = mid;
        }
        splitU = 0.5 * (low + high);
        addFace(data, rectangle(0., splitU), c);
        addFace(data, rectangle(splitU, 1.), c);
      }
    }
  }
  s.splitU = splitU;
  s.exact = hs::buildSurfaceData(faces, 1.e-7);
  const double r = shape.meshScale * s.radius;
  auto point = [&](int i, int j) {
    const double theta = hs::kPi * i / rings;
    const double phi = hs::kTwoPi * j / segments;
    return hs::Vec3{r * std::sin(theta) * std::cos(phi), r * std::sin(theta) * std::sin(phi), r * std::cos(theta)};
  };
  s.vertices.push_back(point(0, 0));
  for (int i = 1; i < rings; ++i) {
    for (int j = 0; j < segments; ++j) {
      s.vertices.push_back(point(i, j));
    }
  }
  s.vertices.push_back(point(rings, 0));
  const int southPole = int(s.vertices.size()) - 1;
  auto index = [&](int i, int j) {
    return i == 0 ? 0 : i == rings ? southPole : 1 + (i - 1) * segments + (j % segments);
  };
  auto add = [&](int a, int b, int c, int ring) {
    s.triangles.push_back({a, b, c});
    int face = octantOf((s.vertices[a] + s.vertices[b] + s.vertices[c]) * (1. / 3.));
    if (shape.splitRing > 0 && face == 7 && ring >= shape.splitRing) {
      face = 8; // below the split ring: the rest of the first octant
    }
    s.patch.push_back(face);
  };
  for (int i = 0; i < rings; ++i) {
    for (int j = 0; j < segments; ++j) {
      const int a = index(i, j), b = index(i + 1, j), c = index(i + 1, j + 1), d = index(i, j + 1);
      if (i != rings - 1) {
        add(a, b, c, i);
      }
      if (i != 0) {
        add(a, c, d, i);
      }
    }
  }
  // what a mesher reports: the largest distance of sampled triangle points from the sphere
  s.deflection.assign(faces.size(), 0.);
  for (size_t t = 0; t < s.triangles.size(); ++t) {
    const auto& tri = s.triangles[t];
    for (int i = 0; i <= 6; ++i) {
      for (int j = 0; i + j <= 6; ++j) {
        const hs::Vec3 q = s.vertices[tri[0]] * (1. - (i + j) / 6.) + s.vertices[tri[1]] * (i / 6.) +
                           s.vertices[tri[2]] * (j / 6.);
        s.deflection[s.patch[t]] = std::max(s.deflection[s.patch[t]], std::abs(hs::norm(q) - s.radius));
      }
    }
  }
  return s;
}

FreeFormSphere makeSphere(double meshScale = 1., int rings = 16, int segments = 32, int degreeU = 2)
{
  SphereShape shape;
  shape.meshScale = meshScale;
  shape.rings = rings;
  shape.segments = segments;
  shape.octant.degreeU = degreeU;
  return makeSphereOf(shape);
}

std::shared_ptr<const hy::HybridData> hybridOf(const FreeFormSphere& s, const hy::testing::Hooks& hooks = {},
                                               double deflectionScale = 1.)
{
  std::vector<double> deflection = s.deflection;
  for (double& d : deflection) {
    d *= deflectionScale;
  }
  auto h = hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, deflection, hy::testOptions(), hooks);
  BOOST_REQUIRE(h);
  return h;
}

/// The analytic answers of the sphere.
double truthIn(double radius, const hs::Vec3& p, const hs::Vec3& d)
{
  const double b = hs::dot(p, d), c = hs::dot(p, p) - radius * radius, disc = b * b - c;
  if (disc <= 0.) {
    return hs::kBig;
  }
  const double t = -b - std::sqrt(disc);
  return t > 0. ? t : hs::kBig;
}

double truthOut(double radius, const hs::Vec3& p, const hs::Vec3& d)
{
  const double b = hs::dot(p, d), c = hs::dot(p, p) - radius * radius;
  return -b + std::sqrt(std::max(0., b * b - c));
}

/// How the hybrid differs from the exact solid, and both from the sphere.
struct Tally {
  long rays = 0;
  long bits = 0;         ///< ray distances of the hybrid that differ from the exact solid's in any bit
  long beyond = 0;       ///< ray distances of the hybrid further than 1e-9 from the exact solid's
  long exactWrong = 0;   ///< exact distances further than 1e-9 from the sphere (where it is decidable)
  long containment = 0;  ///< classify of the hybrid differs from the exact solid's
  long safetyAbove = 0;  ///< hybrid safeties above the distance to the sphere
};

void check(const FreeFormSphere& s, const hy::HybridData& h, const hs::Vec3& p, const hs::Vec3& d, Tally& tally,
           bool decidable = true)
{
  const double point[3] = {p.xCoord, p.yCoord, p.zCoord};
  const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
  ++tally.rays;
  for (bool in : {true, false}) {
    const double exact = in ? hs::distanceToIn(*s.exact, point, dir, hs::kBig)
                            : hs::distanceToOut(*s.exact, point, dir, hs::kBig);
    const double hybrid = in ? hy::distanceToIn(h, point, dir, hs::kBig) : hy::distanceToOut(h, point, dir, hs::kBig);
    tally.bits += exact != hybrid;
    tally.beyond += std::abs(exact - hybrid) > 1.e-9 * std::max(1., std::abs(exact));
    const double r = hs::norm(p);
    if (decidable && std::abs(r - s.radius) > 1.e-6 && (in == (r > s.radius))) {
      const double truth = in ? truthIn(s.radius, p, d) : truthOut(s.radius, p, d);
      // a chord shorter than 0.02 is near tangency, where the solver may report a graze instead of the entry
      const bool tangent = in && truth < hs::kBig && std::abs(hs::dot(p, d) * hs::dot(p, d) -
                                                              (hs::dot(p, p) - s.radius * s.radius)) < 1.e-4;
      if (!tangent) {
        tally.exactWrong += std::abs(exact - truth) > 1.e-9 * std::max(1., std::abs(truth));
      }
    }
  }
  tally.containment += hy::classify(h, point) != hs::classify(*s.exact, point);
  tally.safetyAbove += hy::safety(h, point) > std::abs(hs::norm(p) - s.radius) + 1.e-12;
}

hs::Vec3 randomUnit(std::mt19937_64& rng)
{
  std::uniform_real_distribution<double> unit(-1., 1.);
  hs::Vec3 v;
  do {
    v = {unit(rng), unit(rng), unit(rng)};
  } while (hs::norm(v) < 1.e-3 || hs::norm(v) > 1.);
  return hs::normalized(v);
}

/// Points of a triangle: corners (where == 0), edge midpoints (1) and random interior points (2).
hs::Vec3 trianglePoint(const FreeFormSphere& s, size_t t, int where, std::mt19937_64& rng)
{
  const auto& tri = s.triangles[t];
  const hs::Vec3 &a = s.vertices[tri[0]], &b = s.vertices[tri[1]], &c = s.vertices[tri[2]];
  std::uniform_real_distribution<double> unit(0., 1.);
  if (where == 0) {
    return std::array<hs::Vec3, 3>{a, b, c}[rng() % 3];
  }
  if (where == 1) {
    return std::array<hs::Vec3, 3>{(a + b) * 0.5, (b + c) * 0.5, (c + a) * 0.5}[rng() % 3];
  }
  double u = unit(rng), v = unit(rng);
  if (u + v > 1.) {
    u = 1. - u;
    v = 1. - v;
  }
  return a * (1. - u - v) + b * u + c * v;
}
} // namespace

BOOST_AUTO_TEST_CASE(FreeFormFacesGetTriangleCellsAndCertifiedEpsilons)
{
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s);
  BOOST_TEST(h->freeFormPatches == 8);
  BOOST_TEST(h->triangleEpsilon.size() == s.triangles.size());
  BOOST_TEST(h->triangleCellOffset.size() == h->triangles.size() + 1);
  BOOST_TEST(h->cellBoxes.empty());
  BOOST_TEST(h->fallbackPatches == 0);
  // every triangle lists a cell, and its epsilon bounds the sphere's distance from it
  std::mt19937_64 rng(3);
  for (size_t t = 0; t < h->triangles.size(); ++t) {
    BOOST_TEST(h->triangleCellOffset[t + 1] > h->triangleCellOffset[t]);
    for (int k = 0; k < 20; ++k) {
      const hs::Vec3 q = trianglePoint(s, t, 2, rng);
      BOOST_TEST(std::abs(hs::norm(q) - s.radius) <= h->triangleEpsilon[t]);
    }
  }
  // and the sphere's points lie within epsilon of a triangle of their face
  for (int k = 0; k < 4000; ++k) {
    const hs::Vec3 p = randomUnit(rng) * s.radius;
    double best = hs::kBig;
    for (size_t t = 0; t < h->triangles.size(); ++t) {
      if (h->trianglePatch[t] == octantOf(p)) {
        const double distance = std::sqrt(hy::detail::pointTriangleDistanceSq(*h, t, p));
        best = std::min(best, distance - h->triangleEpsilon[t]);
      }
    }
    BOOST_TEST(best <= 0.);
  }
}

BOOST_AUTO_TEST_CASE(RaysThroughTrianglesEdgesSeamsAndGrazesAnswerAsTheExactSolid)
{
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s);
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> unit(0., 1.);
  std::uniform_int_distribution<size_t> pick(0, s.triangles.size() - 1);
  Tally triangles, seams, grazes;
  for (int k = 0; k < 6000; ++k) {
    // through a triangle's corner, edge or interior, from outside and from inside
    const hs::Vec3 q = trianglePoint(s, pick(rng), k % 3, rng);
    const hs::Vec3 d = randomUnit(rng);
    check(s, *h, q - d * (2. * s.radius), d, triangles);
    check(s, *h, q * 0.5, hs::normalized(q - q * 0.5 + randomUnit(rng) * 0.3), triangles);
    check(s, *h, q * (1. + 1e-3 * unit(rng)), randomUnit(rng), triangles);
  }
  for (int k = 0; k < 3000; ++k) {
    // through the seams between octant faces, the great circles x = 0, y = 0 and z = 0
    hs::Vec3 p = randomUnit(rng);
    const int axis = k % 3;
    p = hs::normalized(hs::Vec3{axis == 0 ? 0. : p.xCoord, axis == 1 ? 0. : p.yCoord, axis == 2 ? 0. : p.zCoord}) *
        s.radius;
    const hs::Vec3 d = randomUnit(rng);
    check(s, *h, p - d * (2. * s.radius), d, seams);
    check(s, *h, p * 0.3, hs::normalized(p - p * 0.3), seams);
  }
  for (int k = 0; k < 3000; ++k) {
    // tangent rays at heights R (1 + delta) above the centre
    const double deltas[] = {1e-2, 1e-3, -1e-3, 1e-6, -1e-6, 1e-9, -1e-9, 0.};
    const double delta = deltas[k % 8];
    const hs::Vec3 radial = randomUnit(rng);
    hs::Vec3 along = hs::normalized(hs::cross(radial, randomUnit(rng)));
    const hs::Vec3 p = radial * (s.radius * (1. + delta)) - along * (2. * s.radius);
    check(s, *h, p, along, grazes, std::abs(delta) > 1e-6);
  }
  for (const Tally* tally : {&triangles, &seams, &grazes}) {
    BOOST_TEST(tally->beyond == 0);
    BOOST_TEST(tally->exactWrong == 0);
    BOOST_TEST(tally->containment == 0);
    BOOST_TEST(tally->safetyAbove == 0);
  }
  BOOST_TEST(triangles.bits == 0);
  BOOST_TEST(seams.bits == 0);
  BOOST_TEST_MESSAGE("grazing rays whose distance differs in a bit: " << grazes.bits << " of " << 2 * grazes.rays);
}

// The octants' parametrisation collapses at the poles, where the cell solver ends in a graze site: the hybrid and
// the exact solid must still find the crossing there, and agree (review B2).
BOOST_AUTO_TEST_CASE(RaysThroughThePolesFindTheCrossing)
{
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s);
  const hs::Vec3 d = hs::normalized({1., 1.41421356237, 1.73205080757});
  const hs::Vec3 side = hs::normalized(hs::cross(d, {0., 0., 1.}));
  const double dir[3] = {d.xCoord, d.yCoord, d.zCoord};
  for (double rho : {0., 1e-11, 1e-10, 1e-9}) {
    // from outside into the south pole, and from inside out of the north pole, both after 0.5
    const hs::Vec3 below = hs::Vec3{0., 0., -s.radius} + side * rho - d * 0.5;
    const hs::Vec3 above = hs::Vec3{0., 0., s.radius} + side * rho - d * 0.5;
    const double out[3] = {below.xCoord, below.yCoord, below.zCoord};
    const double in[3] = {above.xCoord, above.yCoord, above.zCoord};
    const double exactIn = hs::distanceToIn(*s.exact, out, dir, hs::kBig);
    const double exactOut = hs::distanceToOut(*s.exact, in, dir, hs::kBig);
    BOOST_TEST(std::abs(exactIn - 0.5) < 1e-8, "rho " << rho << " exact in " << exactIn);
    BOOST_TEST(std::abs(exactOut - 0.5) < 1e-8, "rho " << rho << " exact out " << exactOut);
    BOOST_TEST(std::abs(hy::distanceToIn(*h, out, dir, hs::kBig) - exactIn) < 1e-9, "rho " << rho);
    BOOST_TEST(std::abs(hy::distanceToOut(*h, in, dir, hs::kBig) - exactOut) < 1e-9, "rho " << rho);
    BOOST_TEST((hy::classify(*h, out) == hepcad::PointClass::Outside), "rho " << rho);
    BOOST_TEST((hy::classify(*h, in) == hepcad::PointClass::Inside), "rho " << rho);
  }
  // a ray that passes just outside the sphere, within the surface band, touches it without entering
  for (double delta : {1e-7, 1e-8, 1e-9, 1e-10}) {
    const double from[3] = {s.radius * (1. + delta), -2. * s.radius, 0.};
    const double along[3] = {0., 1., 0.};
    BOOST_TEST(hs::distanceToIn(*s.exact, from, along, hs::kBig) == hs::kBig, "delta " << delta);
    BOOST_TEST(hy::distanceToIn(*h, from, along, hs::kBig) == hs::kBig, "delta " << delta);
    // the same just below the south pole, where the cell solver ends in a graze site
    const double below[3] = {-2. * s.radius, 0., -s.radius * (1. + delta)};
    const double across[3] = {1., 0., 0.};
    BOOST_TEST(hs::distanceToIn(*s.exact, below, across, hs::kBig) == hs::kBig, "pole delta " << delta);
    BOOST_TEST(hy::distanceToIn(*h, below, across, hs::kBig) == hs::kBig, "pole delta " << delta);
  }
}

BOOST_AUTO_TEST_CASE(RaysBetweenTheSurfaceAndAnInscribedTriangleAreCaught)
{
  // the inscribed mesh lies inside the sphere: rays through the gap hit the sphere and miss every triangle
  const FreeFormSphere s = makeSphere();
  auto gapRays = [&](const hy::HybridData& h) {
    Tally tally;
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> unit(0., 1.);
    for (size_t t = 0; t < s.triangles.size(); ++t) {
      const auto& tri = s.triangles[t];
      const hs::Vec3 centroid = (s.vertices[tri[0]] + s.vertices[tri[1]] + s.vertices[tri[2]]) * (1. / 3.);
      const double gap = s.radius - hs::norm(centroid);
      for (int k = 0; k < 4; ++k) {
        const hs::Vec3 radial = hs::normalized(centroid);
        const hs::Vec3 along = hs::normalized(hs::cross(radial, randomUnit(rng)));
        // a chord at a height between the triangle and the sphere, from outside the sphere
        const double height = s.radius - gap * (0.1 + 0.8 * unit(rng));
        check(s, h, radial * height - along * (2. * s.radius), along, tally);
      }
    }
    return tally;
  };
  const Tally tally = gapRays(*hybridOf(s));
  BOOST_TEST(tally.bits == 0);
  BOOST_TEST(tally.exactWrong == 0);
  BOOST_TEST(tally.containment == 0);
  // the broken variant: epsilon zero and no coverage check to widen it, so the slabs no longer reach the sphere
  hy::testing::Hooks broken;
  broken.freeFormEpsilonScale = 0.;
  broken.verifyCoverage = false;
  // the volume guard refuses it too, so it is built without the guard
  BOOST_CHECK(!hy::buildHybridWithPatches(s.exact, s.vertices, s.triangles, s.patch, s.deflection, hy::testOptions(),
                                          broken));
  broken.volumeGuard = false;
  const Tally missed = gapRays(*hybridOf(s, broken));
  BOOST_TEST(missed.bits > 0);
}

BOOST_AUTO_TEST_CASE(RaysThroughTrianglesThatMissTheSurfaceAnswerAsTheExactSolid)
{
  // a mesh a little larger than the sphere: near its corners it is outside, and rays there hit it but not the sphere
  const FreeFormSphere s = makeSphere(1.003);
  const auto h = hybridOf(s);
  Tally tally;
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (const auto& corner : s.vertices) {
    const hs::Vec3 radial = hs::normalized(corner);
    for (int k = 0; k < 4; ++k) {
      const hs::Vec3 along = hs::normalized(hs::cross(radial, randomUnit(rng)));
      const double height = s.radius * (1. + 0.003 * unit(rng));
      check(s, *h, radial * height - along * (2. * s.radius), along, tally);
    }
  }
  BOOST_TEST(tally.rays > 1000);
  BOOST_TEST(tally.bits == 0);
  BOOST_TEST(tally.exactWrong == 0);
  BOOST_TEST(tally.containment == 0);
  BOOST_TEST(tally.safetyAbove == 0);
}

BOOST_AUTO_TEST_CASE(ARayTestsFewerCellsThanInTheExactSolid)
{
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s);
  std::mt19937_64 rng(13);
  long exactCells = 0, hybridCells = 0;
  for (int k = 0; k < 4000; ++k) {
    const hs::Vec3 d = randomUnit(rng);
    const hs::Vec3 p = randomUnit(rng) * (0.9 * s.radius);
    const double point[3] = {p.xCoord, p.yCoord, p.zCoord}, dir[3] = {d.xCoord, d.yCoord, d.zCoord};
    ff::gCellSolves = 0;
    const double exact = hs::distanceToOut(*s.exact, point, dir, hs::kBig);
    exactCells += ff::gCellSolves;
    ff::gCellSolves = 0;
    const double hybrid = hy::distanceToOut(*h, point, dir, hs::kBig);
    hybridCells += ff::gCellSolves;
    BOOST_TEST(exact == hybrid);
  }
  BOOST_TEST_MESSAGE("cells solved per ray: exact " << exactCells / 4000. << ", hybrid " << hybridCells / 4000.);
  BOOST_TEST(hybridCells < exactCells);
}

BOOST_AUTO_TEST_CASE(PiecesThatFailCertificationFallBackToTheirCells)
{
  // a target far below the mesh's sag: no piece is certified, every cell falls back to its box
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s, {}, 1.e-6);
  BOOST_TEST(!h->cellBoxes.empty());
  Tally tally;
  std::mt19937_64 rng(17);
  std::uniform_int_distribution<size_t> pick(0, s.triangles.size() - 1);
  for (int k = 0; k < 3000; ++k) {
    const hs::Vec3 q = trianglePoint(s, pick(rng), k % 3, rng);
    const hs::Vec3 d = randomUnit(rng);
    check(s, *h, q - d * (2. * s.radius), d, tally);
    check(s, *h, q * 0.5, randomUnit(rng), tally);
  }
  BOOST_TEST(tally.bits == 0);
  BOOST_TEST(tally.containment == 0);
  BOOST_TEST(tally.safetyAbove == 0);
}

BOOST_AUTO_TEST_CASE(TheSidecarKeepsTheFreeFormCover)
{
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s);
  const std::string dir = std::filesystem::temp_directory_path().string();
  const std::string tag = std::to_string(::getpid());
  const std::string surfaces = dir + "/hybrid_ff_surfaces_" + tag + ".bin";
  const std::string sidecar = dir + "/hybrid_ff_sidecar_" + tag + ".bin";
  std::ofstream(surfaces) << "the free-form sphere";
  BOOST_REQUIRE(hy::writeHybridSidecar(sidecar, *h, hy::sha256Hex(surfaces)));
  std::string bytes;
  BOOST_REQUIRE(hy::detail::readFile(sidecar, bytes));
  uint32_t version = 0;
  std::memcpy(&version, bytes.data() + 8, 4);
  BOOST_TEST(version == 4u);
  const auto loaded = hy::loadHybrid(sidecar, surfaces, s.exact, hy::testOptions());
  BOOST_REQUIRE(loaded);
  BOOST_TEST(loaded->triangleEpsilon == h->triangleEpsilon);
  BOOST_TEST(loaded->triangleCells == h->triangleCells);
  BOOST_TEST(loaded->triangleCellOffset == h->triangleCellOffset);
  std::mt19937_64 rng(19);
  for (int k = 0; k < 3000; ++k) {
    const hs::Vec3 p = randomUnit(rng) * (2. * s.radius * std::uniform_real_distribution<double>(0., 1.)(rng));
    const hs::Vec3 d = randomUnit(rng);
    const double point[3] = {p.xCoord, p.yCoord, p.zCoord}, direction[3] = {d.xCoord, d.yCoord, d.zCoord};
    BOOST_TEST(hy::distanceToIn(*loaded, point, direction, hs::kBig) ==
               hy::distanceToIn(*h, point, direction, hs::kBig));
    BOOST_TEST(hy::distanceToOut(*loaded, point, direction, hs::kBig) ==
               hy::distanceToOut(*h, point, direction, hs::kBig));
    BOOST_TEST(hy::safety(*loaded, point) == hy::safety(*h, point));
    BOOST_TEST((hy::classify(*loaded, point) == hy::classify(*h, point)));
  }
}

BOOST_AUTO_TEST_CASE(AFreeFormFaceThatFallsBackKeepsAValidSafety)
{
  // one triangle given to the opposite octant: that octant is suspect, falls back to its cell boxes and gets no
  // certified epsilon, so its triangles must keep the measured one
  FreeFormSphere s = makeSphere();
  const int moved = s.patch[0];
  s.patch[0] = 7 - moved;
  const auto h = hybridOf(s);
  BOOST_TEST(h->suspectPatches >= 1);
  BOOST_TEST((h->patchStatus[7 - moved] == hy::PatchStatus::Fallback));
  Tally tally;
  std::mt19937_64 rng(23);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (int k = 0; k < 4000; ++k) {
    const hs::Vec3 p = randomUnit(rng) * (s.radius * (1. + 0.02 * (unit(rng) - 0.5)));
    check(s, *h, p, randomUnit(rng), tally);
  }
  BOOST_TEST(tally.safetyAbove == 0);
  BOOST_TEST(tally.bits == 0);
  BOOST_TEST(tally.containment == 0);
}

BOOST_AUTO_TEST_CASE(OctantsOfDegreeSixAnswerAsTheExactSolid)
{
  // the meridian raised to degree 6: faces of degree 6 x 2, like the converter's revolution faces, in the hybrid
  const FreeFormSphere s = makeSphere(1., 16, 32, 6);
  const auto h = hybridOf(s);
  BOOST_TEST(h->freeFormPatches == 8);
  BOOST_TEST(h->fallbackPatches == 0);
  BOOST_TEST(h->cellBoxes.empty());
  std::mt19937_64 rng(43);
  for (size_t t = 0; t < h->triangles.size(); ++t) {
    BOOST_TEST(h->triangleCellOffset[t + 1] > h->triangleCellOffset[t]);
    for (int k = 0; k < 5; ++k) {
      BOOST_TEST(std::abs(hs::norm(trianglePoint(s, t, 2, rng)) - s.radius) <= h->triangleEpsilon[t]);
    }
  }
  std::uniform_int_distribution<size_t> pick(0, s.triangles.size() - 1);
  std::uniform_real_distribution<double> unit(0., 1.);
  Tally triangles, grazes;
  for (int k = 0; k < 3000; ++k) {
    const hs::Vec3 q = trianglePoint(s, pick(rng), k % 3, rng);
    const hs::Vec3 d = randomUnit(rng);
    check(s, *h, q - d * (2. * s.radius), d, triangles);
    check(s, *h, q * 0.5, hs::normalized(q - q * 0.5 + randomUnit(rng) * 0.3), triangles);
    check(s, *h, q * (1. + 1e-3 * unit(rng)), randomUnit(rng), triangles);
  }
  for (int k = 0; k < 1000; ++k) {
    const double deltas[] = {1e-2, 1e-3, -1e-3, 1e-6, -1e-6, 1e-9, -1e-9, 0.};
    const double delta = deltas[k % 8];
    const hs::Vec3 radial = randomUnit(rng);
    hs::Vec3 along = hs::normalized(hs::cross(radial, randomUnit(rng)));
    check(s, *h, radial * (s.radius * (1. + delta)) - along * (2. * s.radius), along, grazes, std::abs(delta) > 1e-6);
  }
  for (const Tally* tally : {&triangles, &grazes}) {
    BOOST_TEST(tally->beyond == 0);
    BOOST_TEST(tally->exactWrong == 0);
    BOOST_TEST(tally->containment == 0);
    BOOST_TEST(tally->safetyAbove == 0);
  }
  BOOST_TEST(triangles.bits == 0);
}

namespace
{
/// Rays through points of face \a patch at face parameters in [u0, u1] x [v0, v1], from outside and from inside.
Tally raysThroughFace(const FreeFormSphere& s, const hy::HybridData& h, size_t patch, double u0, double u1, double v0,
                      double v1, int count, unsigned seed)
{
  const auto* face = dynamic_cast<const hs::FreeFormBoundedSurface*>(s.exact->surfaces[patch].get());
  BOOST_REQUIRE(face != nullptr);
  Tally tally;
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (int k = 0; k < count; ++k) {
    const hs::Vec3 q = face->pointAt(u0 + (u1 - u0) * unit(rng), v0 + (v1 - v0) * unit(rng));
    const hs::Vec3 d = randomUnit(rng);
    check(s, h, q - d * (2. * s.radius), d, tally);
    check(s, h, q * 0.5, hs::normalized(q * 0.5 + randomUnit(rng) * 0.3), tally);
  }
  return tally;
}

/// Whether every free-form face keeps at least its measured epsilon: the safety factor times the larger sampled
/// deviation, plus the floor.
bool keepsMeasuredEpsilon(const hy::HybridData& h)
{
  bool ok = true;
  for (size_t p = 0; p < h.patchEpsilon.size(); ++p) {
    const double measured =
      h.options.safetyFactor * std::max(h.meshToPatch[p], h.patchToMesh[p]) + h.options.epsilonFloor;
    if (h.freeForm[p] != nullptr && h.patchEpsilon[p] < measured * (1. - 1.e-12)) {
      BOOST_TEST_MESSAGE("patch " << p << ": epsilon " << h.patchEpsilon[p] << " below measured " << measured);
      ok = false;
    }
  }
  return ok;
}

/// The sidecar of \a h written and its bytes, with the surfaces file it is bound to.
struct WrittenSidecar {
  std::string surfaces;
  std::string sidecar;
  std::string bytes;
};

WrittenSidecar writeSidecar(const hy::HybridData& h, const std::string& name)
{
  WrittenSidecar w;
  const std::string dir = std::filesystem::temp_directory_path().string();
  const std::string tag = std::to_string(::getpid());
  w.surfaces = dir + "/hybrid_ff_" + name + "_surfaces_" + tag + ".bin";
  w.sidecar = dir + "/hybrid_ff_" + name + "_sidecar_" + tag + ".bin";
  std::ofstream(w.surfaces) << "the free-form sphere";
  BOOST_REQUIRE(hy::writeHybridSidecar(w.sidecar, h, hy::sha256Hex(w.surfaces)));
  BOOST_REQUIRE(hy::detail::readFile(w.sidecar, w.bytes));
  return w;
}

uint32_t u32At(const std::string& bytes, size_t at)
{
  uint32_t value = 0;
  std::memcpy(&value, bytes.data() + at, 4);
  return value;
}
} // namespace

BOOST_AUTO_TEST_CASE(ACoverWithARemovedCellIsCaughtAndTheFaceFallsBack)
{
  // the middle cell of the first face taken out of every triangle's list: the coverage check must see that its
  // points are listed under no triangle, and the face must fall back rather than be widened
  const FreeFormSphere s = makeSphere();
  hy::testing::Hooks broken;
  broken.removeCoverPatch = 0;
  broken.removeCoverCell = 4;
  const auto h = hybridOf(s, broken);
  BOOST_TEST((h->patchStatus[0] == hy::PatchStatus::Fallback));
  BOOST_TEST(h->widenedPatches == 0);
  const Tally tally = raysThroughFace(s, *h, 0, 0.4, 0.6, 0.4, 0.6, 1000, 31);
  BOOST_TEST(tally.bits == 0);
  BOOST_TEST(tally.containment == 0);
  BOOST_TEST(tally.safetyAbove == 0);
  // the correct cover passes the same check
  const auto correct = hybridOf(s);
  BOOST_TEST(correct->fallbackPatches == 0);
  BOOST_TEST(correct->widenedPatches == 0);
}

BOOST_AUTO_TEST_CASE(BuildHybridKeepsTheMeasuredEpsilonAndPassesItsCoverageCheck)
{
  // without the mesher's patch ids: the free-form faces keep the measured mesh-to-surface term, and their samples,
  // in-trim or in cell boxes, pass the coverage check
  const FreeFormSphere s = makeSphere();
  const auto h = hy::buildHybrid(s.exact, s.vertices, s.triangles, hy::testOptions());
  BOOST_REQUIRE(h);
  BOOST_TEST(h->freeFormPatches == 8);
  BOOST_TEST(h->fallbackPatches == 0);
  BOOST_TEST(h->widenedPatches == 0);
  BOOST_TEST(keepsMeasuredEpsilon(*h));
  // each triangle's epsilon holds the safety factor times its own distance from the sphere on the measurement grid
  std::vector<hs::Vec3> grid;
  long below = 0;
  for (size_t t = 0; t < h->triangles.size(); ++t) {
    hy::detail::triangleSamples(*h, t, h->options.triangleSubdivisions, grid);
    double worst = 0.;
    for (const auto& q : grid) {
      worst = std::max(worst, std::abs(hs::norm(q) - s.radius));
    }
    below += h->triangleEpsilon[t] < h->options.safetyFactor * worst * (1. - 1.e-9);
  }
  BOOST_TEST(below == 0);
  Tally tally;
  std::mt19937_64 rng(37);
  std::uniform_int_distribution<size_t> pick(0, s.triangles.size() - 1);
  for (int k = 0; k < 2000; ++k) {
    const hs::Vec3 q = trianglePoint(s, pick(rng), k % 3, rng);
    const hs::Vec3 d = randomUnit(rng);
    check(s, *h, q - d * (2. * s.radius), d, tally);
  }
  BOOST_TEST(tally.bits == 0);
  BOOST_TEST(tally.containment == 0);
  BOOST_TEST(tally.safetyAbove == 0);
  // with the mesher's ids too, the measured epsilon is kept
  BOOST_TEST(keepsMeasuredEpsilon(*hybridOf(s)));
}

BOOST_AUTO_TEST_CASE(BandHitsNextToDroppedPiecesAnswerAsTheExactSolid)
{
  // the first octant split at a ring into a polar face and the rest: each face's support runs on beyond its trim,
  // where pieces are dropped, and rays across the seam hit the trim band of both
  for (const double speed : {1., 30.}) {
    SphereShape shape;
    shape.splitRing = 3;
    shape.octant.speed = speed;
    const FreeFormSphere s = makeSphereOf(shape);
    BOOST_REQUIRE(s.exact->surfaces.size() == 9u);
    const auto h = hybridOf(s);
    BOOST_TEST(h->freeFormDropped > 0, "speed " << speed);
    BOOST_TEST_MESSAGE("speed " << speed << ": fallback " << h->fallbackPatches << ", cell boxes "
                                << h->cellBoxes.size() << ", dropped " << h->freeFormDropped);
    const double du = 0.02;
    for (size_t face : {7u, 8u}) {
      const Tally tally = raysThroughFace(s, *h, face, s.splitU - du, s.splitU + du, 0., 1., 1500, 41 + face);
      BOOST_TEST(tally.bits == 0, "speed " << speed << " face " << face);
      BOOST_TEST(tally.containment == 0, "speed " << speed << " face " << face);
      BOOST_TEST(tally.safetyAbove == 0, "speed " << speed << " face " << face);
    }
    // rays along the seam circle itself, the trim line of both faces
    Tally seam;
    std::mt19937_64 rng(47);
    std::uniform_real_distribution<double> unit(0., 1.);
    const double theta = hs::kPi * shape.splitRing / shape.rings;
    for (int k = 0; k < 2000; ++k) {
      const double phi = 0.5 * hs::kPi * unit(rng);
      const hs::Vec3 q = hs::Vec3{std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)} *
                         s.radius;
      const hs::Vec3 d = randomUnit(rng);
      check(s, *h, q - d * (2. * s.radius), d, seam);
    }
    BOOST_TEST(seam.bits == 0, "speed " << speed);
    BOOST_TEST(seam.containment == 0, "speed " << speed);
    BOOST_TEST(seam.safetyAbove == 0, "speed " << speed);
  }
}

BOOST_AUTO_TEST_CASE(WideMixedDegreeCellsAnswerAsTheExactSolid)
{
  // octants raised to degrees (3, 7) and (6, 6): wide cells of every pair the run-time path solves
  for (const auto& [degreeU, degreeV] : {std::pair<int, int>{3, 7}, std::pair<int, int>{6, 6}}) {
    SphereShape shape;
    shape.octant.degreeU = degreeU;
    shape.octant.degreeV = degreeV;
    const FreeFormSphere s = makeSphereOf(shape);
    const auto h = hybridOf(s);
    BOOST_TEST(h->freeFormPatches == 8);
    BOOST_TEST(h->fallbackPatches == 0);
    std::mt19937_64 rng(53);
    std::uniform_int_distribution<size_t> pick(0, s.triangles.size() - 1);
    Tally tally;
    for (int k = 0; k < 1500; ++k) {
      const hs::Vec3 q = trianglePoint(s, pick(rng), k % 3, rng);
      const hs::Vec3 d = randomUnit(rng);
      check(s, *h, q - d * (2. * s.radius), d, tally);
      check(s, *h, q * 0.5, hs::normalized(q * 0.5 + randomUnit(rng) * 0.3), tally);
    }
    BOOST_TEST(tally.bits == 0, degreeU << "x" << degreeV);
    BOOST_TEST(tally.exactWrong == 0, degreeU << "x" << degreeV);
    BOOST_TEST(tally.containment == 0, degreeU << "x" << degreeV);
    BOOST_TEST(tally.safetyAbove == 0, degreeU << "x" << degreeV);
  }
}

BOOST_AUTO_TEST_CASE(TheSidecarOfAFreeFormSolidCarriesTheNewKernelVersion)
{
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s);
  WrittenSidecar w = writeSidecar(*h, "kernel");
  BOOST_TEST(u32At(w.bytes, 8) == 4u);
  BOOST_TEST(u32At(w.bytes, 12) == hy::kHybridKernelVersion);
  BOOST_TEST(bool(hy::loadHybrid(w.sidecar, w.surfaces, s.exact, hy::testOptions())));
  // the same bytes stamped with the previous kernel version are refused
  const uint32_t old = hy::kHybridKernelVersion - 1;
  std::memcpy(w.bytes.data() + 12, &old, 4);
  const size_t payload = w.bytes.size() - 32;
  const auto digest = hy::detail::digestOf(w.bytes, payload);
  std::memcpy(w.bytes.data() + payload, digest.data(), 32);
  std::ofstream(w.sidecar, std::ios::binary).write(w.bytes.data(), std::streamsize(w.bytes.size()));
  BOOST_TEST(!hy::loadHybrid(w.sidecar, w.surfaces, s.exact, hy::testOptions()));
}

BOOST_AUTO_TEST_CASE(AVersionThreeSidecarOfAFreeFormSolidIsRefused)
{
  // an older build wrote free-form solids as version 3, culled per patch with a box-bound epsilon
  const FreeFormSphere s = makeSphere();
  hy::testing::Hooks old;
  old.trustDeflection = true;
  const auto h = hybridOf(s, old);
  BOOST_REQUIRE(!h->hasFreeFormCover());
  const WrittenSidecar w = writeSidecar(*h, "v3");
  BOOST_TEST(u32At(w.bytes, 8) == 3u);
  BOOST_TEST(!hy::loadHybrid(w.sidecar, w.surfaces, s.exact, hy::testOptions()));
}

BOOST_AUTO_TEST_CASE(AVersionFourSidecarOfOtherCellsIsRefused)
{
  // the cover's cell indices are those of the faces it was made for: faces cut into other cells must refuse it,
  // although every index is in range
  const FreeFormSphere s = makeSphere();
  const WrittenSidecar w = writeSidecar(*hybridOf(s), "cells");
  SphereShape finer;
  finer.octant.refine = 4;
  const FreeFormSphere other = makeSphereOf(finer);
  BOOST_REQUIRE(other.exact->surfaces.size() == s.exact->surfaces.size());
  BOOST_TEST(!hy::loadHybrid(w.sidecar, w.surfaces, other.exact, hy::testOptions()));
  BOOST_TEST(bool(hy::loadHybrid(w.sidecar, w.surfaces, s.exact, hy::testOptions())));
}

BOOST_AUTO_TEST_CASE(AFreeFormPartPrefersTheHybridAndAStoredExactPreferenceKeepsTheCover)
{
  const FreeFormSphere s = makeSphere();
  const auto h = hybridOf(s);
  // free-form faces prefer the hybrid at any threshold
  const hy::HybridPreference preference = hy::measurePreference(*h, 1.e9);
  BOOST_TEST(preference.freeForm);
  BOOST_TEST(!preference.preferExact);
  BOOST_TEST(preference.leavesPerQuery() > 0.);
  const WrittenSidecar plain = writeSidecar(*h, "pref_plain");
  BOOST_TEST(u32At(plain.bytes, 8) == hy::kSidecarFreeFormVersion);
  // a preference for the exact solid, as a recalibrated rule could give, is stored after the cover
  hy::HybridPreference exact = preference;
  exact.preferExact = true;
  const std::string sidecar = plain.sidecar + ".exact";
  BOOST_REQUIRE(hy::writeHybridSidecar(sidecar, *h, hy::sha256Hex(plain.surfaces), &exact));
  std::string bytes;
  BOOST_REQUIRE(hy::detail::readFile(sidecar, bytes));
  BOOST_TEST(u32At(bytes, 8) == hy::kSidecarFreeFormPreferenceVersion);
  const auto loaded = hy::loadHybrid(sidecar, plain.surfaces, s.exact, hy::testOptions());
  BOOST_REQUIRE(loaded);
  BOOST_REQUIRE(loaded->preference.has_value());
  BOOST_TEST(loaded->preference->preferExact);
  BOOST_TEST(loaded->preference->freeForm);
  BOOST_TEST(loaded->preference->hybridLeaves == preference.hybridLeaves);
  BOOST_TEST(loaded->triangleCells == h->triangleCells);
}
