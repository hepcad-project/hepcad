// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The root-finding policies of the cell solver: Krawczyk interval Newton, fat-hull Bézier clipping, seeded Newton.
#ifndef HEPCAD_CORE_FREEFORM_CELLSOLVERPOLICIES_H
#define HEPCAD_CORE_FREEFORM_CELLSOLVERPOLICIES_H

#include "hepcad/core/freeform/CellSolverCore.h"

namespace hepcad::freeform
{

/// Projected control values of a cell stored with order O.
template <int O>
using ValuesT = const double (*)[O][2];

namespace detail
{
/// Maps (u, v) of a box's local [0, 1]^2 to the cell's parameters.
template <int O>
inline void toCell(const ItemT<O>& item, double a, double b, double& u, double& v)
{
  u = item.u0 + a * (item.u1 - item.u0);
  v = item.v0 + b * (item.v1 - item.v0);
}

/// Whether the cell parameters lie in the box, closed.
template <int O>
inline bool inBox(const ItemT<O>& item, double u, double v)
{
  return u >= item.u0 && u <= item.u1 && v >= item.v0 && v <= item.v1;
}

/// The interval where the hull of the points (x_k, low_k), (x_k, high_k) meets zero; false when it does not.
HEPCAD_FF_INLINE bool hullZero(const double* x, const double* low, const double* high, int count, double& a, double& b)
{
  a = std::numeric_limits<double>::max();
  b = -a;
  for (int p = 0; p < 2 * count; ++p) {
    const double px = x[p / 2], pd = p % 2 ? high[p / 2] : low[p / 2];
    if (pd > 0.) {
      continue;
    }
    for (int q = 0; q < 2 * count; ++q) {
      const double qx = x[q / 2], qd = q % 2 ? high[q / 2] : low[q / 2];
      if (qd < 0.) {
        continue;
      }
      const double c = qd == pd ? px : px + (qx - px) * (-pd) / (qd - pd);
      a = std::min(a, std::min(c, qd == pd ? qx : c));
      b = std::max(b, std::max(c, qd == pd ? qx : c));
    }
  }
  if (a > b) {
    return false;
  }
  a = std::max(a, 0.);
  b = std::min(b, 1.);
  return a <= b;
}

/// The clipping interval along one axis: distances to the line through the origin parallel to the other axis.
template <int O>
HEPCAD_FF_INLINE bool clipAxis(int n, int m, ValuesT<O> g, double tol, int axis, double& a, double& b)
{
  double dx = 0., dy = 0.; // averaged edge direction of the other parameter
  if (axis == 0) {
    for (int i = 0; i <= n; ++i) {
      dx += g[i][m][0] - g[i][0][0];
      dy += g[i][m][1] - g[i][0][1];
    }
  } else {
    for (int j = 0; j <= m; ++j) {
      dx += g[n][j][0] - g[0][j][0];
      dy += g[n][j][1] - g[0][j][1];
    }
  }
  const double len = std::hypot(dx, dy);
  if (len == 0.) {
    dx = axis == 0 ? 0. : 1.;
    dy = axis == 0 ? 1. : 0.;
  } else {
    dx /= len;
    dy /= len;
  }
  const int count = (axis == 0 ? n : m) + 1;
  double x[O], low[O], high[O];
  for (int k = 0; k < count; ++k) {
    x[k] = count > 1 ? double(k) / (count - 1) : 0.5;
    low[k] = std::numeric_limits<double>::max();
    high[k] = -low[k];
    const int others = axis == 0 ? m : n;
    for (int r = 0; r <= others; ++r) {
      const double* p = axis == 0 ? g[k][r] : g[r][k];
      const double d = dx * p[1] - dy * p[0];
      low[k] = std::min(low[k], d - tol);
      high[k] = std::max(high[k], d + tol);
    }
  }
  return hullZero(x, low, high, count, a, b);
}
} // namespace detail

namespace detail
{
/// Bernstein values and derivatives at t = 1/2 for every degree, computed once.
struct CentreBernstein {
  double value[kMaxOrder][kMaxOrder];
  double derivative[kMaxOrder][kMaxOrder];
  CentreBernstein()
  {
    for (int n = 0; n <= kMaxDegree; ++n) {
      bernstein<kMaxOrder>(n, 0.5, value[n], derivative[n]);
    }
  }
};

inline const CentreBernstein& centreBernstein()
{
  static const CentreBernstein table;
  return table;
}

/// The Krawczyk box K of projected values g over [0, 1]^2: false when the centre Jacobian is singular.
template <int O>
HEPCAD_FF_INLINE bool krawczykBox(ValuesT<O> g, int n, int m, double tol, double* klo, double* khi)
{
  double jlo[2][2], jhi[2][2]; // Bernstein enclosures of the Jacobian
  for (int k = 0; k < 2; ++k) {
    for (int a = 0; a < 2; ++a) {
      jlo[k][a] = (a == 0 ? n : m) == 0 ? 0. : std::numeric_limits<double>::max();
      jhi[k][a] = (a == 0 ? n : m) == 0 ? 0. : -std::numeric_limits<double>::max();
    }
    for (int i = 0; i <= n; ++i) {
      for (int j = 0; j <= m; ++j) {
        if (i < n) {
          const double d = n * (g[i + 1][j][k] - g[i][j][k]);
          jlo[k][0] = std::min(jlo[k][0], d);
          jhi[k][0] = std::max(jhi[k][0], d);
        }
        if (j < m) {
          const double d = m * (g[i][j + 1][k] - g[i][j][k]);
          jlo[k][1] = std::min(jlo[k][1], d);
          jhi[k][1] = std::max(jhi[k][1], d);
        }
      }
    }
    jlo[k][0] -= 2. * n * tol;
    jhi[k][0] += 2. * n * tol;
    jlo[k][1] -= 2. * m * tol;
    jhi[k][1] += 2. * m * tol;
  }
  const double* bu = centreBernstein().value[n];
  const double* dbu = centreBernstein().derivative[n];
  const double* bv = centreBernstein().value[m];
  const double* dbv = centreBernstein().derivative[m];
  double gy[2] = {}, jy[2][2] = {};
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; j <= m; ++j) {
      for (int k = 0; k < 2; ++k) {
        gy[k] += bu[i] * bv[j] * g[i][j][k];
        jy[k][0] += dbu[i] * bv[j] * g[i][j][k];
        jy[k][1] += bu[i] * dbv[j] * g[i][j][k];
      }
    }
  }
  const double det = jy[0][0] * jy[1][1] - jy[0][1] * jy[1][0];
  if (!(std::abs(det) > 0.) || !std::isfinite(det)) {
    return false;
  }
  const double y[2][2] = {{jy[1][1] / det, -jy[0][1] / det}, {-jy[1][0] / det, jy[0][0] / det}};
  for (int i = 0; i < 2; ++i) {
    const double centre = 0.5 - (y[i][0] * gy[0] + y[i][1] * gy[1]);
    double radius = (std::abs(y[i][0]) + std::abs(y[i][1])) * tol;
    for (int j = 0; j < 2; ++j) {
      double lo = i == j ? 1. : 0., hi = lo; // I - Y J(X), as an interval
      for (int k = 0; k < 2; ++k) {
        const double p = y[i][k] * jlo[k][j], q = y[i][k] * jhi[k][j];
        lo -= std::max(p, q);
        hi -= std::min(p, q);
      }
      radius += 0.5 * std::max(std::abs(lo), std::abs(hi));
    }
    klo[i] = centre - radius;
    khi[i] = centre + radius;
  }
  return true;
}
} // namespace detail

/// Krawczyk interval Newton: proves a unique root, excludes, shrinks or splits; boxes whose K reaches past their
/// edge are tested again enlarged by options.grow, so that roots on edges are proven.
struct KrawczykPolicy {
  static constexpr bool kWideInstances = true; ///< fixed instances for the revolution pairs of degree 6 and 7
  template <int N, int M, int O>
  static Verdict classify(const ItemT<O>& item, ValuesT<O> g, double tol, const ContextT<O>& ctx)
  {
    const SolverOptions& opt = ctx.options;
    if (item.size < opt.sizeTolerance) {
      return {Action::Graze};
    }
    const int n = HEPCAD_FF_DEGREE(N, item.cell.degreeU), m = HEPCAD_FF_DEGREE(M, item.cell.degreeV);
    const Verdict split{Action::Split};
    double klo[2], khi[2];
    if (!detail::krawczykBox<O>(g, n, m, tol, klo, khi)) {
      return split;
    }
    double e = 0.;
    const bool inside = klo[0] > 0. && khi[0] < 1. && klo[1] > 0. && khi[1] < 1.;
    const bool empty = khi[0] < 0. || klo[0] > 1. || khi[1] < 0. || klo[1] > 1.;
    const double area = (std::min(khi[0], 1.) - std::max(klo[0], 0.)) * (std::min(khi[1], 1.) - std::max(klo[1], 0.));
    if (!inside && !empty && area < 0.5 && opt.grow > 0.) {
      // K is small but reaches past the edge: a root may lie on it, so test the enlarged box
      e = opt.grow;
      double ge[O][O][2];
      detail::projectedValues(extractN(item.cell, n, m, -e, 1. + e, -e, 1. + e), n, m, ctx.frame, ge);
      if (!detail::krawczykBox<O>(ge, n, m, tol, klo, khi)) {
        return split;
      }
    }
    if (khi[0] < 0. || klo[0] > 1. || khi[1] < 0. || klo[1] > 1.) {
      return {Action::Exclude};
    }
    const auto toLocal = [e](double s) { return -e + (1. + 2. * e) * s; };
    if (klo[0] > 0. && khi[0] < 1. && klo[1] > 0. && khi[1] < 1.) {
      // a unique root in the tested box: polish it and keep it if this box owns it
      double u, v;
      detail::toCell(item, toLocal(0.5 * (klo[0] + khi[0])), toLocal(0.5 * (klo[1] + khi[1])), u, v);
      double pu = u, pv = v;
      double ku0, kv0, ku1, kv1;
      detail::toCell(item, toLocal(klo[0]), toLocal(klo[1]), ku0, kv0);
      detail::toCell(item, toLocal(khi[0]), toLocal(khi[1]), ku1, kv1);
      if (!detail::newton<N, M>(ctx, pu, pv, opt.maxNewton) || pu < ku0 || pu > ku1 || pv < kv0 || pv > kv1) {
        // the polish did not settle in K: keep narrowing on K instead of reporting its middle
        return {Action::Shrink, 0., 0., toLocal(klo[0]), toLocal(khi[0]), toLocal(klo[1]), toLocal(khi[1])};
      }
      u = pu;
      v = pv;
      if (!detail::inBox(item, u, v)) {
        return {Action::Exclude};
      }
      return {Action::Root, u, v};
    }
    // inflate the kept box by 1e-6 of this box, so that a root on its edge, or a dimension that K pinned to
    // rounding width, lies inside the next box
    const double ia = 1e-6, ib = 1e-6;
    const double a0 = toLocal(std::max(klo[0], 0.)) - ia, a1 = toLocal(std::min(khi[0], 1.)) + ia;
    const double b0 = toLocal(std::max(klo[1], 0.)) - ib, b1 = toLocal(std::min(khi[1], 1.)) + ib;
    if ((a1 - a0) * (b1 - b0) < 0.5) {
      return {Action::Shrink, 0., 0., a0, a1, b0, b1};
    }
    return split;
  }
};

/// Bézier clipping with a fat hull: rigorous exclusion, termination on size with a polished root.
struct ClippingPolicy {
  static constexpr bool kWideInstances = false; ///< run-time degrees for every cell of degree 6 or 7
  template <int N, int M, int O>
  static Verdict classify(const ItemT<O>& item, ValuesT<O> g, double tol, const ContextT<O>& ctx)
  {
    const int n = HEPCAD_FF_DEGREE(N, item.cell.degreeU), m = HEPCAD_FF_DEGREE(M, item.cell.degreeV);
    if (item.size < ctx.options.sizeTolerance) {
      // size termination proves nothing: report the polished root if Newton converges, else a graze
      double u, v;
      detail::toCell(item, 0.5, 0.5, u, v);
      // a root that Newton carried beyond one box width may be the other root of a near-tangent pair
      const double wu = item.u1 - item.u0, wv = item.v1 - item.v0;
      if (!detail::newton<N, M>(ctx, u, v, ctx.options.maxNewton) || u < item.u0 - wu || u > item.u1 + wu ||
          v < item.v0 - wv || v > item.v1 + wv) {
        return {Action::Graze};
      }
      // at a pole or a collapsed edge many parameters give the root: take those in the box when they do
      const double cu = std::clamp(u, item.u0, item.u1), cv = std::clamp(v, item.v0, item.v1);
      const Vec d = evaluateN(ctx.root, n, m, cu, cv).point - evaluateN(ctx.root, n, m, u, v).point;
      if (std::sqrt(hepcad::dot(d, d)) <= ctx.options.sizeTolerance) {
        return {Action::Root, cu, cv};
      }
      return {Action::Root, u, v};
    }
    double a0, a1, b0, b1;
    if (!detail::clipAxis<O>(n, m, g, tol, 0, a0, a1) || !detail::clipAxis<O>(n, m, g, tol, 1, b0, b1)) {
      return {Action::Exclude};
    }
    if (a1 - a0 > 0.8 && b1 - b0 > 0.8) {
      return {Action::Split};
    }
    return {Action::Shrink, 0., 0., a0, a1, b0, b1};
  }
};

/// Subdivision to flat boxes, then Newton from the box centre; no certificate (Martin et al. 2000).
struct SeededNewtonPolicy {
  static constexpr bool kWideInstances = false; ///< run-time degrees for every cell of degree 6 or 7
  template <int N, int M, int O>
  static Verdict classify(const ItemT<O>& item, ValuesT<O>, double, const ContextT<O>& ctx)
  {
    const BezierCellT<O>& c = item.cell;
    const int n = HEPCAD_FF_DEGREE(N, c.degreeU), m = HEPCAD_FF_DEGREE(M, c.degreeV);
    const double diag = item.size;
    const Vec p00 = controlPoint(c, 0, 0), p10 = controlPoint(c, n, 0);
    const Vec p01 = controlPoint(c, 0, m), p11 = controlPoint(c, n, m);
    double deviation = 0.;
    for (int i = 0; i <= n; ++i) {
      for (int j = 0; j <= m; ++j) {
        const double s = n ? double(i) / n : 0., t = m ? double(j) / m : 0.;
        const Vec bilinear = (p00 * (1. - s) + p10 * s) * (1. - t) + (p01 * (1. - s) + p11 * s) * t;
        const Vec d = controlPoint(c, i, j) - bilinear;
        deviation = std::max(deviation, std::sqrt(hepcad::dot(d, d)));
      }
    }
    if (deviation > ctx.options.flatness * diag && diag > ctx.options.sizeTolerance) {
      return {Action::Split};
    }
    double u, v;
    detail::toCell(item, 0.5, 0.5, u, v);
    // own roots on the box edge with a small margin; the hit deduplication removes the neighbour's copy
    const double mu = 1e-9 * (item.u1 - item.u0), mv = 1e-9 * (item.v1 - item.v0);
    if (!detail::newton<N, M>(ctx, u, v, ctx.options.maxNewton) || u < item.u0 - mu || u > item.u1 + mu ||
        v < item.v0 - mv || v > item.v1 + mv) {
      return {Action::Exclude};
    }
    return {Action::Root, u, v};
  }
};

} // namespace hepcad::freeform

#endif
