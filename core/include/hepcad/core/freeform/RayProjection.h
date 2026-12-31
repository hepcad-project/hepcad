// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The ray as two planes: projected control values of a cell, whose common zeros are the ray's hits.
#ifndef HEPCAD_CORE_FREEFORM_RAYPROJECTION_H
#define HEPCAD_CORE_FREEFORM_RAYPROJECTION_H

#include "hepcad/core/freeform/BezierCell.h"

#include <array>
#include <cmath>

namespace hepcad::freeform
{

/// Two unit normals spanning the plane orthogonal to a unit direction.
struct RayFrame {
  Vec n1;
  Vec n2;
};

/// The frame of unit direction \a d.
inline RayFrame makeRayFrame(const Vec& d)
{
  const Vec a = std::abs(d.x) < 0.9 ? Vec{1., 0., 0.} : Vec{0., 1., 0.};
  Vec n1 = hepcad::cross(d, a);
  n1 = n1 * (1. / std::sqrt(hepcad::dot(n1, n1)));
  return {n1, hepcad::cross(d, n1)};
}

/// Control values g[i][j] = w · (n_k · (P - o)) of the two projected scalar Bézier functions.
struct ProjectedCell {
  int degreeU = 0;
  int degreeV = 0;
  double g[kMaxOrder][kMaxOrder][2] = {};
};

/// The projection of \a cell; control points are taken relative to \a origin before projecting.
template <int O>
inline ProjectedCell project(const BezierCellT<O>& cell, const Vec& origin, const RayFrame& frame)
{
  ProjectedCell out;
  out.degreeU = cell.degreeU;
  out.degreeV = cell.degreeV;
  for (int i = 0; i <= cell.degreeU; ++i) {
    for (int j = 0; j <= cell.degreeV; ++j) {
      const double w = cell.h[i][j][3];
      const Vec p = controlPoint(cell, i, j) - origin;
      out.g[i][j][0] = w * hepcad::dot(frame.n1, p);
      out.g[i][j][1] = w * hepcad::dot(frame.n2, p);
    }
  }
  return out;
}

/// The two projected values at (u, v).
inline std::array<double, 2> evaluateProjected(const ProjectedCell& g, double u, double v)
{
  double bu[kMaxOrder], bv[kMaxOrder];
  detail::bernstein<kMaxOrder>(g.degreeU, u, bu);
  detail::bernstein<kMaxOrder>(g.degreeV, v, bv);
  std::array<double, 2> value{0., 0.};
  for (int i = 0; i <= g.degreeU; ++i) {
    for (int j = 0; j <= g.degreeV; ++j) {
      value[0] += bu[i] * bv[j] * g.g[i][j][0];
      value[1] += bu[i] * bv[j] * g.g[i][j][1];
    }
  }
  return value;
}

/// The ray parameter of the surface point (u, v), for unit \a direction.
template <int O>
inline double rayT(const BezierCellT<O>& cell, const Vec& origin, const Vec& direction, double u, double v)
{
  return hepcad::dot(evaluate(cell, u, v).point - origin, direction);
}

} // namespace hepcad::freeform

#endif
