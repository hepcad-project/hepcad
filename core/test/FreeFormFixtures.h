// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Test patches of the free-form note: bicubic graphs, a rational sphere octant and rational cylinder quarters.
#ifndef HEPCAD_CORE_TEST_FREEFORMFIXTURES_H
#define HEPCAD_CORE_TEST_FREEFORMFIXTURES_H

#include "hepcad/core/freeform/BezierCell.h"

#include <array>
#include <cmath>
#include <vector>

namespace hepcad::freeform::testing
{

/// A bicubic graph patch x = u, y = v, z from 4x4 control heights.
inline BezierCell graphPatch(const std::array<std::array<double, 4>, 4>& heights)
{
  std::vector<Vec> points;
  std::vector<double> weights;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      points.push_back({i / 3., j / 3., heights[i][j]});
      weights.push_back(1.);
    }
  }
  return makeCell(3, 3, points.data(), weights.data());
}

/// The note's dome: a bicubic graph with curvature about 2.4.
inline std::array<std::array<double, 4>, 4> domeHeights()
{
  std::array<std::array<double, 4>, 4> z{};
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      const double x = i / 3., y = j / 3.;
      z[i][j] = 0.6 - 1.2 * ((x - 0.5) * (x - 0.5) + (y - 0.45) * (y - 0.45)) + 0.05 * x * (1. - y);
    }
  }
  return z;
}

/// The rational biquadratic octant x, y, z >= 0 of a sphere; row u = 0 collapses to the pole (0, 0, R).
inline BezierCell sphereOctant(double radius = 1., double rhoU = 1., double rhoV = 1.)
{
  const double r2 = std::sqrt(0.5);
  const double meridian[3][3] = {{0., 1., 1.}, {1., 1., r2}, {1., 0., 1.}}; // (r, z, w)
  const double arc[3][3] = {{1., 0., 1.}, {1., 1., r2}, {0., 1., 1.}};      // (x, y, w)
  std::vector<Vec> points;
  std::vector<double> weights;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      points.push_back({radius * meridian[i][0] * arc[j][0], radius * meridian[i][0] * arc[j][1],
                        radius * meridian[i][1]});
      weights.push_back(meridian[i][2] * arc[j][2] * std::pow(rhoU, i) * std::pow(rhoV, j));
    }
  }
  return makeCell(2, 2, points.data(), weights.data());
}

/// Four rational quadratic-by-linear quarters of a cylinder about z, seams at 0, 90, 180 and 270 degrees.
inline std::vector<BezierCell> cylinderQuarters(double radius = 1., double height = 2.)
{
  std::vector<BezierCell> cells;
  for (int q = 0; q < 4; ++q) {
    const double pi = std::acos(-1.), a0 = q * pi / 2., a1 = a0 + pi / 2.;
    const double cx[3] = {std::cos(a0), std::cos(a0) + std::cos(a1), std::cos(a1)};
    const double cy[3] = {std::sin(a0), std::sin(a0) + std::sin(a1), std::sin(a1)};
    std::vector<Vec> points;
    std::vector<double> weights;
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 2; ++j) {
        points.push_back({radius * cx[i], radius * cy[i], -height / 2. + j * height});
        weights.push_back(i == 1 ? std::sqrt(0.5) : 1.);
      }
    }
    cells.push_back(makeCell(2, 1, points.data(), weights.data()));
  }
  return cells;
}

/// The homogeneous control points of a Bézier curve raised by one degree; the curve is unchanged.
inline std::vector<std::array<double, 4>> elevate(const std::vector<std::array<double, 4>>& curve)
{
  const int n = int(curve.size()) - 1;
  std::vector<std::array<double, 4>> out(n + 2);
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

/// The sphere octant of sphereOctant with its meridian (u) raised to \a degreeU and its arc (v) to \a degreeV.
inline WideBezierCell elevatedSphereOctant(int degreeU, int degreeV, double radius = 1.)
{
  const BezierCell base = sphereOctant(radius);
  std::vector<std::vector<std::array<double, 4>>> rows(3); // rows[i]: arc of meridian point i
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      rows[i].push_back({base.h[i][j][0], base.h[i][j][1], base.h[i][j][2], base.h[i][j][3]});
    }
    while (int(rows[i].size()) - 1 < degreeV) {
      rows[i] = elevate(rows[i]);
    }
  }
  WideBezierCell cell;
  cell.degreeU = degreeU;
  cell.degreeV = degreeV;
  for (int j = 0; j <= degreeV; ++j) {
    std::vector<std::array<double, 4>> column{rows[0][j], rows[1][j], rows[2][j]};
    while (int(column.size()) - 1 < degreeU) {
      column = elevate(column);
    }
    for (int i = 0; i <= degreeU; ++i) {
      std::copy(column[i].begin(), column[i].end(), cell.h[i][j]);
    }
  }
  return cell;
}

} // namespace hepcad::freeform::testing

#endif
