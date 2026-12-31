// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// HEPCadTessellated's ray distances on a mesh with many facets along each ray, against a loop over every facet.

#define BOOST_TEST_MODULE Test HEPCadTessellated rays
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadTessellated.h"

#include "TGeoShape.h"

#include <algorithm>
#include <cmath>

namespace
{
using hepcad::HEPCadTessellated;
using Vertex_t = HEPCadTessellated::Vertex_t;

constexpr double kTolerance = 1.e-9; // cm

/// A small deterministic generator, so a failing ray is reproducible from its seed alone.
class Rng
{
 public:
  explicit Rng(unsigned long long seed) : mState(seed) {}
  double uniform(double low, double high)
  {
    mState = mState * 6364136223846793005ULL + 1442695040888963407ULL;
    const double unit = static_cast<double>((mState >> 11) & ((1ULL << 53) - 1)) / static_cast<double>(1ULL << 53);
    return low + unit * (high - low);
  }

 private:
  unsigned long long mState;
};

/// The twelve outward-wound triangles of an axis-aligned box.
void addBox(HEPCadTessellated& shape, double cx, double hx, double hy, double hz)
{
  const double x0 = cx - hx, x1 = cx + hx;
  const Vertex_t corner[8] = {{x0, -hy, -hz}, {x1, -hy, -hz}, {x1, hy, -hz}, {x0, hy, -hz},
                              {x0, -hy, hz}, {x1, -hy, hz}, {x1, hy, hz}, {x0, hy, hz}};
  const int quad[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
  for (const auto& face : quad) {
    shape.AddFacet(corner[face[0]], corner[face[1]], corner[face[2]]);
    shape.AddFacet(corner[face[0]], corner[face[2]], corner[face[3]]);
  }
}

/// Eight boxes in a row, so every axial ray meets sixteen facets and the BVH has many leaves.
void buildRow(HEPCadTessellated& shape)
{
  for (int index = 0; index < 8; ++index) {
    addBox(shape, -21. + 6. * index, 2., 3., 4.);
  }
  shape.CloseShape(true, false, false);
}

/// The distance along the ray to the nearest facet it crosses, over every facet; Big() if none.
double bruteForce(const HEPCadTessellated& shape, const double* origin, const double* dir)
{
  double best = TGeoShape::Big();
  for (int facet = 0; facet < shape.GetNfacets(); ++facet) {
    const auto& description = shape.GetFacet(facet);
    const Vertex_t& v0 = shape.GetVertex(description[0]);
    const Vertex_t& v1 = shape.GetVertex(description[1]);
    const Vertex_t& v2 = shape.GetVertex(description[2]);
    const double e1[3] = {v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]};
    const double e2[3] = {v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2]};
    const double p[3] = {dir[1] * e2[2] - dir[2] * e2[1], dir[2] * e2[0] - dir[0] * e2[2],
                         dir[0] * e2[1] - dir[1] * e2[0]};
    const double det = e1[0] * p[0] + e1[1] * p[1] + e1[2] * p[2];
    if (std::abs(det) <= 1.e-12) {
      continue;
    }
    const double tvec[3] = {origin[0] - v0[0], origin[1] - v0[1], origin[2] - v0[2]};
    const double u = (tvec[0] * p[0] + tvec[1] * p[1] + tvec[2] * p[2]) / det;
    const double q[3] = {tvec[1] * e1[2] - tvec[2] * e1[1], tvec[2] * e1[0] - tvec[0] * e1[2],
                         tvec[0] * e1[1] - tvec[1] * e1[0]};
    const double v = (dir[0] * q[0] + dir[1] * q[1] + dir[2] * q[2]) / det;
    const double t = (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) / det;
    if (u >= 0. && v >= 0. && u + v <= 1. && t > 0.) {
      best = std::min(best, t);
    }
  }
  return best;
}
} // namespace

BOOST_AUTO_TEST_CASE(RayDistancesEqualTheNearestFacetOverAllFacets)
{
  HEPCadTessellated shape("row");
  buildRow(shape);
  BOOST_REQUIRE(shape.IsUsable());
  BOOST_CHECK_EQUAL(shape.GetNfacets(), 96);

  Rng rng(20260912);
  int outsideHits = 0;
  int insideHits = 0;
  for (int trial = 0; trial < 4000; ++trial) {
    // odd trials start in the row's bounding box, mostly inside a box; even ones anywhere, mostly outside;
    // the distance is asked on the side Contains() reports
    const double reach = trial % 2 ? 1. : 0.;
    const double origin[3] = {rng.uniform(-40. + 17. * reach, 40. - 17. * reach),
                              rng.uniform(-12. + 9. * reach, 12. - 9. * reach),
                              rng.uniform(-12. + 8. * reach, 12. - 8. * reach)};
    double dir[3] = {rng.uniform(-1., 1.), rng.uniform(-1., 1.), rng.uniform(-1., 1.)};
    const double norm = std::sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
    if (norm < 1.e-6) {
      continue;
    }
    for (auto& component : dir) {
      component /= norm;
    }
    const double reference = bruteForce(shape, origin, dir);
    const bool inside = shape.Contains(origin);
    const double distance = inside ? shape.DistFromInside(origin, dir, 1, TGeoShape::Big(), nullptr)
                                   : shape.DistFromOutside(origin, dir, 1, TGeoShape::Big(), nullptr);
    if (reference >= TGeoShape::Big()) {
      BOOST_CHECK_MESSAGE(distance >= TGeoShape::Big(), "trial " << trial << ": " << distance << " on a miss");
      continue;
    }
    BOOST_CHECK_MESSAGE(std::abs(distance - reference) <= kTolerance,
                        "trial " << trial << (inside ? " inside: " : " outside: ") << distance << " vs " << reference);
    (inside ? insideHits : outsideHits) += 1;
  }
  // the case is only meaningful if many rays hit the mesh from both sides
  BOOST_CHECK_GT(outsideHits, 200);
  BOOST_CHECK_GT(insideHits, 200);
}

BOOST_AUTO_TEST_CASE(ARayFindsTheNearestOfManyFacetsAlongIt)
{
  HEPCadTessellated shape("row");
  buildRow(shape);

  // straight down the row: sixteen faces in line, each crossed on the diagonal its two triangles share
  const double origin[3] = {-40., 0., 0.};
  const double dir[3] = {1., 0., 0.};
  BOOST_CHECK_CLOSE_FRACTION(shape.DistFromOutside(origin, dir, 1, TGeoShape::Big(), nullptr), 17., 1.e-12);
  BOOST_CHECK_CLOSE_FRACTION(bruteForce(shape, origin, dir), 17., 1.e-12);

  // from inside the first box, the exit is its own far face and not a later box's
  const double inner[3] = {-21., 0., 0.};
  BOOST_CHECK_CLOSE_FRACTION(shape.DistFromInside(inner, dir, 1, TGeoShape::Big(), nullptr), 2., 1.e-12);
  BOOST_CHECK_CLOSE_FRACTION(bruteForce(shape, inner, dir), 2., 1.e-12);
  // and the entry from there skips the exit face, which faces away, for the next box's near face
  BOOST_CHECK_CLOSE_FRACTION(shape.DistFromOutside(inner, dir, 1, TGeoShape::Big(), nullptr), 4., 1.e-12);
}
