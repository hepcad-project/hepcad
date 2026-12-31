// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A rational tensor-product Bézier cell in homogeneous form: evaluation, sub-box extraction and control bounds.
#ifndef HEPCAD_CORE_FREEFORM_BEZIERCELL_H
#define HEPCAD_CORE_FREEFORM_BEZIERCELL_H

#include "hepcad/core/Vec3.h"

#include <algorithm>
#include <cmath>

namespace hepcad::freeform
{

using Vec = hepcad::Vec3<double>;

/// Forces inlining, so that degrees passed as constants become fixed loop bounds.
#define HEPCAD_FF_INLINE [[gnu::always_inline]] inline

/// The largest degree per direction: 7, for revolution faces of degree 2 x 6 and 2 x 7.
inline constexpr int kMaxDegree = 7;
inline constexpr int kMaxOrder = kMaxDegree + 1;
/// The storage order of cells up to degree 5, which keep the sizes they had before degrees 6 and 7.
inline constexpr int kNarrowOrder = 6;

/// A cell of degree (degreeU, degreeV) up to O - 1; h[i][j] = (w·x, w·y, w·z, w) with w > 0.
template <int O>
struct BezierCellT {
  static constexpr int kOrder = O;
  int degreeU = 0;
  int degreeV = 0;
  double h[O][O][4]; ///< only [0, degreeU] x [0, degreeV] is defined
};

/// A cell up to degree 5, and one up to degree 7.
using BezierCell = BezierCellT<kNarrowOrder>;
using WideBezierCell = BezierCellT<kMaxOrder>;

/// A cell from Euclidean control points and weights, both indexed i * (degreeV + 1) + j.
template <int O = kNarrowOrder>
inline BezierCellT<O> makeCell(int degreeU, int degreeV, const Vec* points, const double* weights)
{
  BezierCellT<O> cell;
  cell.degreeU = degreeU;
  cell.degreeV = degreeV;
  for (int i = 0; i <= degreeU; ++i) {
    for (int j = 0; j <= degreeV; ++j) {
      const int k = i * (degreeV + 1) + j;
      const double w = weights[k];
      cell.h[i][j][0] = w * points[k].x;
      cell.h[i][j][1] = w * points[k].y;
      cell.h[i][j][2] = w * points[k].z;
      cell.h[i][j][3] = w;
    }
  }
  return cell;
}

/// Whether a cell is usable: degrees 1 to O - 1, finite coordinates and positive finite weights.
template <int O>
inline bool isValid(const BezierCellT<O>& cell)
{
  if (cell.degreeU < 1 || cell.degreeU > O - 1 || cell.degreeV < 1 || cell.degreeV > O - 1) {
    return false;
  }
  for (int i = 0; i <= cell.degreeU; ++i) {
    for (int j = 0; j <= cell.degreeV; ++j) {
      const double* h = cell.h[i][j];
      if (!(h[3] > 0.) || !std::isfinite(h[3]) || !std::isfinite(h[0]) || !std::isfinite(h[1]) ||
          !std::isfinite(h[2])) {
        return false;
      }
    }
  }
  return true;
}

/// The Euclidean control point (i, j).
template <int O>
inline Vec controlPoint(const BezierCellT<O>& cell, int i, int j)
{
  const double* p = cell.h[i][j];
  return {p[0] / p[3], p[1] / p[3], p[2] / p[3]};
}

namespace detail
{
/// Bernstein values b[i] = B_i^n(t), n < O, and, when db is given, their derivatives.
template <int O>
HEPCAD_FF_INLINE void bernstein(int n, double t, double* b, double* db = nullptr)
{
  // de Casteljau-style recurrence: stable on [0, 1]
  double prev[O] = {1.};
  for (int k = 1; k <= n; ++k) {
    if (k == n && db) {
      for (int i = 0; i <= n; ++i) {
        db[i] = n * ((i > 0 ? prev[i - 1] : 0.) - (i < n ? prev[i] : 0.));
      }
    }
    double next[O];
    for (int i = 0; i <= k; ++i) {
      next[i] = (i < k ? (1. - t) * prev[i] : 0.) + (i > 0 ? t * prev[i - 1] : 0.);
    }
    std::copy(next, next + k + 1, prev);
  }
  if (n == 0 && db) {
    db[0] = 0.;
  }
  std::copy(prev, prev + n + 1, b);
}

/// de Casteljau split of \a count (at most O) homogeneous points at t; writes the left and right halves.
template <int O>
HEPCAD_FF_INLINE void split(const double (*in)[4], int count, double t, double (*left)[4], double (*right)[4])
{
  if (count < 1 || count > O) {
    return;
  }
  double work[O][4];
  std::copy(&in[0][0], &in[0][0] + 4 * count, &work[0][0]);
  const int n = count - 1;
  for (int c = 0; c < 4; ++c) {
    left[0][c] = work[0][c];
    right[n][c] = work[n][c];
  }
  for (int k = 1; k <= n; ++k) {
    for (int i = 0; i <= n - k; ++i) {
      for (int c = 0; c < 4; ++c) {
        work[i][c] = (1. - t) * work[i][c] + t * work[i + 1][c];
      }
    }
    for (int c = 0; c < 4; ++c) {
      left[k][c] = work[0][c];
      right[n - k][c] = work[n - k][c];
    }
  }
}

/// The control points of a curve restricted to [a, b]; a < 0 or b > 1 extrapolates the polynomial.
template <int O>
HEPCAD_FF_INLINE void restrictCurve(const double (*in)[4], int count, double a, double b, double (*out)[4])
{
  if (count < 1 || count > O) {
    return;
  }
  double left[O][4], right[O][4];
  if (b != 1.) {
    split<O>(in, count, b, left, right);
  } else {
    std::copy(&in[0][0], &in[0][0] + 4 * count, &left[0][0]);
  }
  const double s = b != 0. ? a / b : 0.;
  if (s != 0.) {
    split<O>(left, count, s, right, out);
  } else {
    std::copy(&left[0][0], &left[0][0] + 4 * count, &out[0][0]);
  }
}
} // namespace detail

/// A surface point with its first partial derivatives.
struct SurfacePoint {
  Vec point;
  Vec du;
  Vec dv;
};

// GCC only: a false uninitialised warning on the basis arrays, which bernstein fills before they are read
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wuninitialized"
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
/// The point and the derivatives of \a cell, of degrees (n, m), at (u, v).
template <int O>
HEPCAD_FF_INLINE SurfacePoint evaluateN(const BezierCellT<O>& cell, int n, int m, double u, double v)
{
  double bu[O], dbu[O], bv[O], dbv[O];
  detail::bernstein<O>(n, u, bu, dbu);
  detail::bernstein<O>(m, v, bv, dbv);
  double s[4] = {}, su[4] = {}, sv[4] = {};
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; j <= m; ++j) {
      for (int c = 0; c < 4; ++c) {
        s[c] += bu[i] * bv[j] * cell.h[i][j][c];
        su[c] += dbu[i] * bv[j] * cell.h[i][j][c];
        sv[c] += bu[i] * dbv[j] * cell.h[i][j][c];
      }
    }
  }
  const double inv = 1. / s[3];
  const Vec p{s[0] * inv, s[1] * inv, s[2] * inv};
  // quotient rule: d(H/w) = (dH - p dw) / w
  return {p, {(su[0] - p.x * su[3]) * inv, (su[1] - p.y * su[3]) * inv, (su[2] - p.z * su[3]) * inv},
          {(sv[0] - p.x * sv[3]) * inv, (sv[1] - p.y * sv[3]) * inv, (sv[2] - p.z * sv[3]) * inv}};
}
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif

/// The point and the derivatives of \a cell at (u, v).
template <int O>
inline SurfacePoint evaluate(const BezierCellT<O>& cell, double u, double v)
{
  return evaluateN(cell, cell.degreeU, cell.degreeV, u, v);
}

/// Restricts \a cell, of degrees (n, m), in place to [u0, u1] x [v0, v1], reparametrised to [0, 1]^2.
template <int O>
HEPCAD_FF_INLINE void restrictInPlaceN(BezierCellT<O>& cell, int n, int m, double u0, double u1, double v0, double v1)
{
  double column[O][4], piece[O][4];
  if (u0 != 0. || u1 != 1.) {
    for (int j = 0; j <= m; ++j) {
      for (int i = 0; i <= n; ++i) {
        std::copy(cell.h[i][j], cell.h[i][j] + 4, column[i]);
      }
      detail::restrictCurve<O>(column, n + 1, u0, u1, piece);
      for (int i = 0; i <= n; ++i) {
        std::copy(piece[i], piece[i] + 4, cell.h[i][j]);
      }
    }
  }
  if (v0 != 0. || v1 != 1.) {
    for (int i = 0; i <= n; ++i) {
      detail::restrictCurve<O>(cell.h[i], m + 1, v0, v1, piece);
      std::copy(&piece[0][0], &piece[0][0] + 4 * (m + 1), &cell.h[i][0][0]);
    }
  }
}

/// Restricts \a cell in place to [u0, u1] x [v0, v1], reparametrised to [0, 1]^2.
template <int O>
inline void restrictInPlace(BezierCellT<O>& cell, double u0, double u1, double v0, double v1)
{
  restrictInPlaceN(cell, cell.degreeU, cell.degreeV, u0, u1, v0, v1);
}

/// The cell restricted to [u0, u1] x [v0, v1], reparametrised to [0, 1]^2.
template <int O>
inline BezierCellT<O> extract(const BezierCellT<O>& cell, double u0, double u1, double v0, double v1)
{
  BezierCellT<O> out = cell;
  restrictInPlace(out, u0, u1, v0, v1);
  return out;
}

/// The cell, of degrees (n, m), restricted to [u0, u1] x [v0, v1], reparametrised to [0, 1]^2.
template <int O>
HEPCAD_FF_INLINE BezierCellT<O> extractN(const BezierCellT<O>& cell, int n, int m, double u0, double u1, double v0,
                                         double v1)
{
  BezierCellT<O> out = cell;
  restrictInPlaceN(out, n, m, u0, u1, v0, v1);
  return out;
}

/// Halves \a cell, of degrees (n, m), along u (axis 0) or v: \a cell becomes the lower half, \a upper the other.
template <int O>
HEPCAD_FF_INLINE void halveInPlaceN(BezierCellT<O>& cell, int n, int m, int axis, BezierCellT<O>& upper)
{
  upper.degreeU = n;
  upper.degreeV = m;
  double column[O][4], left[O][4], right[O][4];
  if (axis == 0) {
    for (int j = 0; j <= m; ++j) {
      for (int i = 0; i <= n; ++i) {
        std::copy(cell.h[i][j], cell.h[i][j] + 4, column[i]);
      }
      detail::split<O>(column, n + 1, 0.5, left, right);
      for (int i = 0; i <= n; ++i) {
        std::copy(left[i], left[i] + 4, cell.h[i][j]);
        std::copy(right[i], right[i] + 4, upper.h[i][j]);
      }
    }
  } else {
    for (int i = 0; i <= n; ++i) {
      detail::split<O>(cell.h[i], m + 1, 0.5, left, right);
      std::copy(&left[0][0], &left[0][0] + 4 * (m + 1), &cell.h[i][0][0]);
      std::copy(&right[0][0], &right[0][0] + 4 * (m + 1), &upper.h[i][0][0]);
    }
  }
}

/// Halves \a cell along u (axis 0) or v: \a cell becomes the lower half, \a upper the other one.
template <int O>
inline void halveInPlace(BezierCellT<O>& cell, int axis, BezierCellT<O>& upper)
{
  halveInPlaceN(cell, cell.degreeU, cell.degreeV, axis, upper);
}

/// An axis-aligned box.
struct Box3 {
  Vec lower;
  Vec upper;
};

/// The box of the Euclidean control points, which contains the cell when all weights are positive.
template <int O>
inline Box3 controlBounds(const BezierCellT<O>& cell)
{
  Box3 box{controlPoint(cell, 0, 0), controlPoint(cell, 0, 0)};
  for (int i = 0; i <= cell.degreeU; ++i) {
    for (int j = 0; j <= cell.degreeV; ++j) {
      const Vec p = controlPoint(cell, i, j);
      box.lower = {std::min(box.lower.x, p.x), std::min(box.lower.y, p.y), std::min(box.lower.z, p.z)};
      box.upper = {std::max(box.upper.x, p.x), std::max(box.upper.y, p.y), std::max(box.upper.z, p.z)};
    }
  }
  return box;
}

} // namespace hepcad::freeform

#endif
