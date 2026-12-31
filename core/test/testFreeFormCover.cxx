// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The cells under each mesh triangle of a free-form face, with a certified distance bound per triangle.
#define BOOST_TEST_MODULE FreeFormCover
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "FreeFormFixtures.h"
#include "hepcad/core/freeform/TriangleCover.h"

#include <cmath>
#include <random>

using namespace hepcad::freeform;

namespace
{
/// The mesh of an n x n grid in (s, t) of the cells, two triangles per square, vertices on the surface.
std::vector<CoverTriangle> gridMesh(const std::vector<BezierCell>& cells, int n, double sMax = 1.)
{
  std::vector<CoverTriangle> out;
  for (const auto& cell : cells) {
    auto at = [&](int i, int j) { return evaluate(cell, sMax * i / n, double(j) / n).point; };
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        out.push_back({at(i, j), at(i + 1, j), at(i + 1, j + 1)});
        out.push_back({at(i, j), at(i + 1, j + 1), at(i, j + 1)});
      }
    }
  }
  return out;
}

double distanceToTriangle(const Vec& p, const CoverTriangle& t)
{
  return std::sqrt(hepcad::mesh::detail::pointTriangleDistSq(p, t.a, t.b, t.c));
}

/// The largest distance of sampled surface points (s up to sMax) from the mesh.
double sampledSag(const std::vector<BezierCell>& cells, const std::vector<CoverTriangle>& triangles, double sMax = 1.)
{
  std::mt19937_64 rng(3);
  std::uniform_real_distribution<double> unit(0., 1.);
  double sag = 0.;
  for (int k = 0; k < 4000; ++k) {
    const Vec p = evaluate(cells[k % cells.size()], sMax * unit(rng), unit(rng)).point;
    double nearest = 1e30;
    for (const auto& t : triangles) {
      nearest = std::min(nearest, distanceToTriangle(p, t));
    }
    sag = std::max(sag, nearest);
  }
  return sag;
}

bool inBox(const Vec& p, const Box3& b)
{
  return p.x >= b.lower.x && p.x <= b.upper.x && p.y >= b.lower.y && p.y <= b.upper.y && p.z >= b.lower.z &&
         p.z <= b.upper.z;
}

/// Whether surface point \a p of cell \a cell is held: within the epsilon of a triangle that lists the cell, or in
/// a fallback box of the cell.
bool held(const TriangleCover& cover, const std::vector<CoverTriangle>& triangles, uint32_t cell, const Vec& p)
{
  for (size_t t = 0; t < triangles.size(); ++t) {
    for (uint32_t k = cover.offset[t]; k < cover.offset[t + 1]; ++k) {
      if (cover.cells[k] == cell && distanceToTriangle(p, triangles[t]) <= cover.epsilon[t]) {
        return true;
      }
    }
  }
  for (const auto& box : cover.fallback) {
    if (box.cell == cell && inBox(p, box.box)) {
      return true;
    }
  }
  return false;
}
} // namespace

BOOST_AUTO_TEST_CASE(EverySurfacePointLiesWithinTheEpsilonOfATriangleListingItsCell)
{
  const std::vector<BezierCell> cells = {testing::sphereOctant(2.), testing::graphPatch(testing::domeHeights())};
  const auto triangles = gridMesh(cells, 8);
  // the largest sampled distance of the surface from its mesh, the target's scale
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> unit(0., 1.);
  double sag = 0.;
  for (int k = 0; k < 4000; ++k) {
    const Vec p = evaluate(cells[k % 2], unit(rng), unit(rng)).point;
    double nearest = 1e30;
    for (const auto& t : triangles) {
      nearest = std::min(nearest, distanceToTriangle(p, t));
    }
    sag = std::max(sag, nearest);
  }
  const TriangleCover cover = coverCells(cells, triangles, {2. * sag});
  BOOST_TEST(cover.fallback.empty());
  BOOST_TEST(cover.offset.size() == triangles.size() + 1);
  double largest = 0.;
  for (size_t t = 0; t < triangles.size(); ++t) {
    largest = std::max(largest, cover.epsilon[t]);
    BOOST_TEST(cover.epsilon[t] <= 2. * sag);
  }
  BOOST_TEST(largest >= sag);
  for (int k = 0; k < 20000; ++k) {
    const uint32_t c = k % 2;
    const Vec p = evaluate(cells[c], unit(rng), unit(rng)).point;
    BOOST_TEST(held(cover, triangles, c, p), "point " << k);
  }
}

BOOST_AUTO_TEST_CASE(PiecesWithoutATriangleBecomeFallbackBoxesOfTheirCell)
{
  // the mesh covers the octant only for s in [0, 0.5], the face; a coarse mesh leaves pieces without a triangle
  const std::vector<BezierCell> cells = {testing::sphereOctant(1.)};
  const auto triangles = gridMesh(cells, 8, 0.5);
  const TriangleCover coarse = coverCells(cells, triangles, {1e-4});
  BOOST_TEST(!coarse.fallback.empty());
  std::mt19937_64 rng(7);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (int k = 0; k < 20000; ++k) {
    const Vec p = evaluate(cells[0], unit(rng), unit(rng)).point;
    BOOST_TEST(held(coarse, triangles, 0, p), "point " << k);
  }
  // with the face's own target and the rest beyond the face, every piece of the face is assigned
  CoverOptions options{2. * sampledSag(cells, triangles, 0.5)};
  options.beyondFace = [](uint32_t, double s0, double, double, double) { return s0 > 0.5 + 1e-3; };
  const TriangleCover cover = coverCells(cells, triangles, options);
  BOOST_TEST(cover.fallback.empty());
  BOOST_TEST(cover.dropped > 0);
  for (int k = 0; k < 20000; ++k) {
    const Vec p = evaluate(cells[0], 0.5 * unit(rng), unit(rng)).point;
    BOOST_TEST(held(cover, triangles, 0, p), "point " << k);
  }
}

BOOST_AUTO_TEST_CASE(ATargetBelowTheSagLeavesOnlyFallbackBoxes)
{
  const std::vector<BezierCell> cells = {testing::sphereOctant(1.)};
  const auto triangles = gridMesh(cells, 4);
  const TriangleCover cover = coverCells(cells, triangles, {1e-9});
  BOOST_TEST(!cover.fallback.empty());
  for (size_t t = 0; t < triangles.size(); ++t) {
    BOOST_TEST(cover.offset[t + 1] == cover.offset[t]);
  }
  std::mt19937_64 rng(9);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (int k = 0; k < 5000; ++k) {
    BOOST_TEST(held(cover, triangles, 0, evaluate(cells[0], unit(rng), unit(rng)).point));
  }
}

BOOST_AUTO_TEST_CASE(EpsilonIsNearTheTrueDistanceOnFineMeshes)
{
  // the hull bound converges to the sag: a target a quarter above the sampled distance is met at every mesh size
  const std::vector<BezierCell> cells = {testing::graphPatch(testing::domeHeights())};
  for (int n : {4, 8, 16}) {
    const auto triangles = gridMesh(cells, n);
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> unit(0., 1.);
    double sag = 0.;
    for (int k = 0; k < 20000; ++k) {
      const Vec p = evaluate(cells[0], unit(rng), unit(rng)).point;
      double nearest = 1e30;
      for (const auto& t : triangles) {
        nearest = std::min(nearest, distanceToTriangle(p, t));
      }
      sag = std::max(sag, nearest);
    }
    const TriangleCover cover = coverCells(cells, triangles, {1.25 * sag});
    BOOST_TEST(cover.fallback.empty(), "n " << n);
    double largest = 0.;
    for (double e : cover.epsilon) {
      largest = std::max(largest, e);
    }
    BOOST_TEST(largest >= sag);
    BOOST_TEST(largest <= 1.25 * sag, "n " << n << " epsilon " << largest << " sag " << sag);
  }
}

BOOST_AUTO_TEST_CASE(TheTriangleGridFindsTrianglesForABoxReachingFarBeyondIt)
{
  // a piece of support far beyond the trim has a control box reaching far outside the mesh: its range on the grid
  // must still hold every bin the box meets
  const std::vector<BezierCell> cells = {testing::sphereOctant(2.)};
  const std::vector<CoverTriangle> triangles = gridMesh(cells, 8);
  detail::TriangleGrid grid(triangles, 0.01);
  std::vector<uint32_t> all, found;
  grid.query({{-10., -10., -10.}, {10., 10., 10.}}, all);
  BOOST_TEST(all.size() == triangles.size());
  for (const double far : {1e10, 1e30, 1e300}) {
    grid.query({{-10., -10., -10.}, {far, far, far}}, found);
    BOOST_TEST(found.size() == triangles.size(), "upper corner at " << far);
    grid.query({{-far, -far, -far}, {10., 10., 10.}}, found);
    BOOST_TEST(found.size() == triangles.size(), "lower corner at " << -far);
  }
}
