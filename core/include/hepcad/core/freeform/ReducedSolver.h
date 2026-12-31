// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Dimensional reduction: cells whose structure turns the two-parameter ray solve into univariate ones.
#ifndef HEPCAD_CORE_FREEFORM_REDUCEDSOLVER_H
#define HEPCAD_CORE_FREEFORM_REDUCEDSOLVER_H

#include "hepcad/core/Diagnostics.h"
#include "hepcad/core/freeform/CellSolver.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <utility>

namespace hepcad::freeform
{

namespace detail
{
/// False when HEPCAD_DIMENSIONAL_REDUCTION is 0, off, false or no.
inline bool dimensionalReductionFromEnvironment()
{
  const char* value = std::getenv("HEPCAD_DIMENSIONAL_REDUCTION");
  if (!value) {
    return true;
  }
  for (const char* off : {"0", "off", "OFF", "false", "no"}) {
    if (std::strcmp(value, off) == 0) {
      return false;
    }
  }
  return true;
}
} // namespace detail

/// Whether faces look for reducible cells when they are built: HEPCAD_DIMENSIONAL_REDUCTION, read once at start-up;
/// benches and tests also set it for A/B runs.
inline bool gDimensionalReduction = detail::dimensionalReductionFromEnvironment();

/// Per-thread counts of reduced solves and of those handed back to the general solver, with
/// HEPCAD_DIAGNOSTIC_COUNTERS.
inline thread_local long long gReducedSolves = 0;
inline thread_local long long gReducedFallbacks = 0;

/// The largest degree of a univariate polynomial the reduced solves form.
inline constexpr int kMaxReducedDegree = 2 * kMaxDegree;

/// The structure a cell has that reduces its ray solve.
enum class ReductionKind : std::uint8_t { None, Extrusion, Revolution };

/// A cell's reduction. rowAxis is the parameter along which the rows are lines (extrusion) or circular arcs of degree
/// 2 (revolution); direction is the lines' unit direction or the unit axis; axisPoint and radial are a point of the
/// axis and the unit direction from it to row 0 of the profile; deviation is how far the control net is from the
/// exact structure (cm), weightDeviation how far its weights are from a product of a row and a profile factor.
struct CellReduction {
  ReductionKind kind = ReductionKind::None;
  int rowAxis = 0;
  Vec direction{0., 0., 0.};
  Vec axisPoint{0., 0., 0.};
  Vec radial{0., 0., 0.};
  double deviation = 0.;
  double weightDeviation = 0.;
};

/// The largest deviation from an exact extrusion or revolution that detection accepts, relative to the cell's size.
inline constexpr double kReductionTolerance = 1e-9;
/// The largest relative deviation of the weights from a product of a row and a profile factor; STEP files round
/// weights to their printed digits (up to 6.4e-13 in one model), and the deviation enters the solves' error bounds.
inline constexpr double kWeightSeparability = 1e-9;
/// The largest arc of a revolution cell, in radians: a rational quadratic arc stays below a half turn.
inline constexpr double kMaxRevolutionArc = 3.;

namespace detail
{
/// The largest relative deviation of the weights from w_ij = alpha_i beta_j, rows i along \a axis.
template <int O>
inline double weightSeparability(const BezierCellT<O>& cell, int axis)
{
  const int nR = axis == 0 ? cell.degreeU : cell.degreeV, nP = axis == 0 ? cell.degreeV : cell.degreeU;
  const auto weight = [&](int i, int j) { return axis == 0 ? cell.h[i][j][3] : cell.h[j][i][3]; };
  double separability = 0.;
  for (int i = 0; i <= nR; ++i) {
    for (int j = 0; j <= nP; ++j) {
      separability = std::max(separability, std::abs(weight(i, j) * weight(0, 0) - weight(i, 0) * weight(0, j)) /
                                              (weight(i, 0) * weight(0, j)));
    }
  }
  return separability;
}

/// The extrusion along \a axis: every row a line along a common direction, ordered along it.
template <int O>
inline CellReduction detectExtrusion(const BezierCellT<O>& cell, int axis, double size)
{
  const int nL = axis == 0 ? cell.degreeU : cell.degreeV, nP = axis == 0 ? cell.degreeV : cell.degreeU;
  const auto point = [&](int i, int j) { return axis == 0 ? controlPoint(cell, i, j) : controlPoint(cell, j, i); };
  Vec direction{0., 0., 0.};
  double length = 0.;
  for (int j = 0; j <= nP; ++j) {
    const Vec e = point(nL, j) - point(0, j);
    const double l = std::sqrt(hepcad::dot(e, e));
    if (l > length) {
      length = l;
      direction = e;
    }
  }
  if (!(length > 1e-9 * size)) {
    return {};
  }
  direction = direction * (1. / length);
  double deviation = 0.;
  for (int j = 0; j <= nP; ++j) {
    for (int i = 0; i <= nL; ++i) {
      const Vec r = point(i, j) - point(0, j);
      const Vec off = r - direction * hepcad::dot(r, direction);
      deviation = std::max(deviation, std::sqrt(hepcad::dot(off, off)));
      if (i > 0 && !(hepcad::dot(point(i, j) - point(i - 1, j), direction) > 0.)) {
        return {};
      }
    }
  }
  const double separability = weightSeparability(cell, axis);
  if (!(deviation <= kReductionTolerance * size) || !(separability <= kWeightSeparability)) {
    return {};
  }
  return {ReductionKind::Extrusion, axis, direction, {0., 0., 0.}, {0., 0., 0.}, deviation, separability};
}

/// The revolution along \a axis (of degree 2): every row a circular arc about a common axis over a common angle; the
/// axis is taken from the row with the longest chord, and every control point is compared with the exact net.
template <int O>
inline CellReduction detectRevolution(const BezierCellT<O>& cell, int axis, double size)
{
  if ((axis == 0 ? cell.degreeU : cell.degreeV) != 2) {
    return {};
  }
  const int nP = axis == 0 ? cell.degreeV : cell.degreeU;
  const auto point = [&](int i, int j) { return axis == 0 ? controlPoint(cell, i, j) : controlPoint(cell, j, i); };
  const auto weight = [&](int i, int j) { return axis == 0 ? cell.h[i][j][3] : cell.h[j][i][3]; };
  int ref = -1;
  double chord = 0.;
  for (int j = 0; j <= nP; ++j) {
    const Vec e = point(2, j) - point(0, j);
    const double l = std::sqrt(hepcad::dot(e, e));
    if (l > chord) {
      chord = l;
      ref = j;
    }
  }
  if (ref < 0 || !(chord > 1e-6 * size)) {
    return {};
  }
  // the circle of the reference row: normal, centre (on the normal to its first leg at P0, equidistant from P2)
  const Vec p0 = point(0, ref), p1 = point(1, ref), p2 = point(2, ref);
  const Vec a = p1 - p0, b = p2 - p1;
  Vec k = hepcad::cross(a, b);
  const double kl = std::sqrt(hepcad::dot(k, k)), al = std::sqrt(hepcad::dot(a, a));
  if (!(kl > 1e-9 * al * std::sqrt(hepcad::dot(b, b))) || !(al > 0.)) {
    return {};
  }
  k = k * (1. / kl);
  const Vec q = hepcad::cross(k, a) * (1. / al);
  const Vec c2 = p2 - p0;
  const double rho = hepcad::dot(c2, c2) / (2. * hepcad::dot(c2, q));
  const Vec centre = p0 + q * rho;
  const Vec r0 = p0 - centre, r2 = p2 - centre;
  const Vec e0 = r0 * (1. / std::sqrt(hepcad::dot(r0, r0))), e1 = hepcad::cross(k, e0);
  const double arc = std::atan2(hepcad::dot(r2, e1), hepcad::dot(r2, e0));
  if (!(arc > 0. && arc < kMaxRevolutionArc)) {
    return {};
  }
  const double half = 0.5 * arc;
  // the exact net from each row's first point, and the arc weights' condition w1^2 = w0 w2 cos^2(half)
  double deviation = 0., rMax = 0.;
  for (int j = 0; j <= nP; ++j) {
    const Vec rel = point(0, j) - centre;
    const double z = hepcad::dot(rel, k), r = hepcad::dot(rel, e0);
    rMax = std::max(rMax, std::abs(r));
    const Vec base = centre + k * z;
    const Vec expected[3] = {base + e0 * r, base + (e0 + e1 * std::tan(half)) * r,
                             base + (e0 * std::cos(arc) + e1 * std::sin(arc)) * r};
    for (int i = 0; i < 3; ++i) {
      const Vec d = point(i, j) - expected[i];
      deviation = std::max(deviation, std::sqrt(hepcad::dot(d, d)));
    }
  }
  const double arcWeight =
    std::abs(weight(1, 0) / std::sqrt(weight(0, 0) * weight(2, 0)) - std::cos(half)) / std::cos(half);
  const double separability = weightSeparability(cell, axis);
  // a relative weight error moves the arc's points by about that much of its radius
  deviation += (arcWeight + separability) * rMax;
  if (!(deviation <= kReductionTolerance * size) || !(separability <= kWeightSeparability)) {
    return {};
  }
  return {ReductionKind::Revolution, axis, k, centre, e0, deviation, separability};
}
} // namespace detail

/// The reduction of \a cell: an extrusion (every row along one parameter a line along a common direction, ordered
/// along it) or else a revolution (every row along a parameter of degree 2 a circular arc about a common axis), with
/// weights w_ij = alpha_i beta_j, up to kReductionTolerance of the cell's size; the closer of the two parameters wins.
template <int O>
inline CellReduction detectReduction(const BezierCellT<O>& cell)
{
  if (!isValid(cell)) {
    return {};
  }
  const double size = detail::size3D(cell);
  CellReduction best;
  for (const auto detect : {&detail::detectExtrusion<O>, &detail::detectRevolution<O>}) {
    for (int axis = 0; axis < 2; ++axis) {
      const CellReduction r = detect(cell, axis, size);
      if (r.kind != ReductionKind::None && (best.kind == ReductionKind::None || r.deviation < best.deviation)) {
        best = r;
      }
    }
    if (best.kind != ReductionKind::None) {
      return best; // an extrusion is preferred: its solve has the lower degree and no flat-ray limit
    }
  }
  return best;
}

namespace detail
{
/// The value of sum c_k B_k^n(x), also outside [0, 1].
inline double bernsteinValue(const double* c, int n, double x)
{
  if (n < 0 || n > kMaxReducedDegree) {
    return 0.;
  }
  double w[kMaxReducedDegree + 1];
  std::copy(c, c + n + 1, w);
  for (int k = 1; k <= n; ++k) {
    for (int i = 0; i <= n - k; ++i) {
      w[i] = (1. - x) * w[i] + x * w[i + 1];
    }
  }
  return w[0];
}

/// The value of sum c_k B_k^n(x) (n >= 1) and its derivative, in one de Casteljau pass.
inline double bernsteinValueAndSlope(const double* c, int n, double x, double& slope)
{
  if (n < 1 || n > kMaxReducedDegree) {
    slope = 0.;
    return 0.;
  }
  double w[kMaxReducedDegree + 1];
  std::copy(c, c + n + 1, w);
  for (int k = 1; k < n; ++k) {
    for (int i = 0; i <= n - k; ++i) {
      w[i] = (1. - x) * w[i] + x * w[i + 1];
    }
  }
  slope = n * (w[1] - w[0]);
  return (1. - x) * w[0] + x * w[1];
}

/// de Casteljau split of a scalar Bernstein polynomial at x into its pieces on [0, x] and [x, 1].
inline void splitScalar(const double* c, int n, double x, double* left, double* right)
{
  double w[kMaxReducedDegree + 1];
  std::copy(c, c + n + 1, w);
  left[0] = w[0];
  right[n] = w[n];
  for (int k = 1; k <= n; ++k) {
    for (int i = 0; i <= n - k; ++i) {
      w[i] = (1. - x) * w[i] + x * w[i + 1];
    }
    left[k] = w[0];
    right[n - k] = w[n - k];
  }
}

/// The coefficients of the polynomial on [a, b], reparametrised to [0, 1]; a < 0 or b > 1 extrapolates.
inline void restrictScalar(const double* c, int n, double a, double b, double* out)
{
  double left[kMaxReducedDegree + 1], right[kMaxReducedDegree + 1];
  splitScalar(c, n, b, left, right);
  splitScalar(left, n, a / b, right, out);
}
} // namespace detail

/// Roots of a univariate solve, sorted.
struct RootSet {
  double x[kMaxHits];
  int count = 0;
};

/// The real roots in [lo, hi] of sum c_k B_k^n(x) (n >= 1, hi > 0), each coefficient known to within \a error: false
/// when a piece cannot be decided (a multiple root, roots closer than the error resolves, a root in [0, 1] that the
/// error may carry beyond lo or hi, or more than \a maxWork pieces). A piece is excluded when its coefficients keep
/// one sign beyond the error, and holds one simple root when its derivative coefficients do and the polynomial
/// changes sign over it. The signs at the piece ends are its end coefficients, which a de Casteljau split hands to
/// both halves as the same double, so that neighbouring pieces agree on them and a root on a split point is counted
/// once. The error bound adds the rounding of the restriction to [lo, hi] and of each split. Roots are polished by
/// Newton until the rounding of the evaluation stops it, or to \a precision (in x) when one is asked.
inline bool bernsteinRoots(const double* c, int n, double error, double lo, double hi, RootSet& roots, int& work,
                           int maxWork = 600, double precision = 0.)
{
  struct Piece {
    double c[kMaxReducedDegree + 1];
    double a, b;
    int depth;
  };
  constexpr int kDepth = 64;
  Piece stack[kDepth];
  int top = 0;
  roots.count = 0;
  if (n < 1 || n > kMaxReducedDegree || !(hi > lo)) {
    return false;
  }
  double scale = 0.;
  for (int k = 0; k <= n; ++k) {
    if (!std::isfinite(c[k])) {
      return false;
    }
    scale = std::max(scale, std::abs(c[k]));
  }
  const double eps = std::numeric_limits<double>::epsilon();
  // restricting to [lo, hi] extrapolates by (|1 - x| + |x|)^n per split, which scales the error and the coefficients;
  // each de Casteljau level then rounds by 3 ulps of that, and each later halving by 1 ulp per level
  const double ratio = lo / hi;
  const double grow = std::pow((std::abs(1. - hi) + std::abs(hi)) * (std::abs(1. - ratio) + std::abs(ratio)), n);
  const double e0 = error * grow + 6. * n * eps * grow * scale;
  if (n == 1) {
    // a line: excluded when both ends keep one sign beyond the error over [lo, hi], else one root if it is steep; a
    // root outside [lo, hi] is refused when the line is within the error of zero at the domain's ends in [0, 1]
    const double flo = (1. - lo) * c[0] + lo * c[1], fhi = (1. - hi) * c[0] + hi * c[1];
    const double e = e0 + 2. * eps * grow * scale;
    ++work;
    if ((flo > e && fhi > e) || (flo < -e && fhi < -e)) {
      return true;
    }
    if (!(std::abs(c[1] - c[0]) > 2. * e)) {
      return false;
    }
    const double x = c[0] / (c[0] - c[1]);
    if (x >= lo && x <= hi) {
      roots.x[roots.count++] = x;
      return true;
    }
    for (const double end : {std::clamp(0., lo, hi), std::clamp(1., lo, hi)}) {
      if (std::abs((1. - end) * c[0] + end * c[1]) <= e) {
        return false;
      }
    }
    return true;
  }
  Piece& first = stack[top++];
  detail::restrictScalar(c, n, lo, hi, first.c);
  first.a = lo;
  first.b = hi;
  first.depth = 0;
  // children are convex combinations of their parent, so the restricted coefficients bound every piece's
  double restricted = 0.;
  for (int k = 0; k <= n; ++k) {
    restricted = std::max(restricted, std::abs(first.c[k]));
  }
  // the rounding of evaluating near the polished root, which stops Newton
  const double noise = 4. * (n + 1) * eps * grow * scale;
  const auto sign = [](double f) { return f > 0. ? 1 : f < 0. ? -1 : 0; };
  while (top > 0) {
    const Piece p = stack[--top];
    if (++work > maxWork) {
      return false;
    }
    const double e = e0 + (p.depth + 2.) * n * eps * restricted;
    double low = p.c[0], high = p.c[0];
    for (int k = 1; k <= n; ++k) {
      low = std::min(low, p.c[k]);
      high = std::max(high, p.c[k]);
    }
    if (low > e || high < -e) {
      continue;
    }
    bool rising = true, falling = true;
    for (int k = 0; k < n; ++k) {
      const double d = p.c[k + 1] - p.c[k];
      rising = rising && d > 2. * e;
      falling = falling && d < -2. * e;
    }
    if (rising || falling) {
      // one simple root at most: it is here if the sign changes over [a, b), or at b for the last piece
      const double fa = p.c[0], fb = p.c[n];
      const int sa = sign(fa), sb = sign(fb);
      if (sa == sb && sa != 0) {
        // no root here; at an end of the domain, the error may have carried one out of [0, 1]
        for (const auto& [atEnd, cell] : {std::pair{p.a == lo, 0.}, std::pair{p.b == hi, 1.}}) {
          const double x = std::clamp(cell, p.a, p.b);
          if (atEnd && std::abs(detail::bernsteinValue(p.c, n, (x - p.a) / (p.b - p.a))) <= e) {
            return false;
          }
        }
        continue;
      }
      double x;
      if (sa == 0) {
        x = p.a;
      } else if (sb == 0) {
        if (p.b != hi) {
          continue; // the next piece owns a root at its start
        }
        x = p.b;
      } else {
        // safeguarded Newton on the original coefficients, the bracket kept by sign, from the secant point
        double x0 = p.a, x1 = p.b;
        x = x0 + (x1 - x0) * fa / (fa - fb);
        for (int it = 0; it < 100; ++it) {
          double df;
          const double f = detail::bernsteinValueAndSlope(c, n, x, df);
          const int s = sign(f);
          if (s == 0 || std::abs(f) <= noise) {
            break; // as close as the evaluation's rounding resolves
          }
          (s == sa ? x0 : x1) = x;
          double next = df != 0. ? x - f / df : 0.5 * (x0 + x1);
          if (!(next > x0 && next < x1)) {
            next = 0.5 * (x0 + x1);
          }
          const double step = std::abs(next - x);
          x = next;
          const double tol = std::max(precision, 2. * eps * std::max(1., std::abs(x)));
          if (step <= tol || x1 - x0 <= tol) {
            break;
          }
        }
      }
      if (roots.count == kMaxHits) {
        return false;
      }
      roots.x[roots.count++] = x;
      continue;
    }
    if (p.b - p.a < 1e-13 * (hi - lo) || top + 2 > kDepth) {
      return false;
    }
    Piece& right = stack[top++];
    Piece& left = stack[top++];
    detail::splitScalar(p.c, n, 0.5, left.c, right.c);
    const double mid = 0.5 * (p.a + p.b);
    left.a = p.a;
    left.b = right.a = mid;
    right.b = p.b;
    left.depth = right.depth = p.depth + 1;
  }
  std::sort(roots.x, roots.x + roots.count);
  return true;
}

namespace detail
{
/// The margin by which a reduced solve looks beyond the cell for profile roots that its polish may bring back inside.
inline constexpr double kReducedReach = 1e-6;
/// The margin of the second stage, whose seed carries the profile root's error amplified by the ray's angle: its roots
/// are polished on the cell, whose edge test decides in or out.
inline constexpr double kSeedReach = 1e-3;
/// The sine below which a ray counts as along an extrusion's lines, or as perpendicular to a revolution's axis: its
/// seed is then off by about eps / sine^2, so the general solver answers it.
inline constexpr double kReducedParallel = 1e-4;

/// How far a root x of \a c (degree n, coefficients known to \a error) may be from the exact one: twice the error
/// over the slope, and a few ulps; negative when the slope vanishes.
inline double rootUncertainty(const double* c, int n, double error, double x)
{
  double slope;
  const double f = bernsteinValueAndSlope(c, n, x, slope);
  if (!(std::abs(slope) > 0.)) {
    return -1.;
  }
  return 2. * (error + std::abs(f)) / std::abs(slope) + 4. * std::numeric_limits<double>::epsilon();
}

/// Binomial coefficients up to kMaxReducedDegree.
struct Binomials {
  double c[kMaxReducedDegree + 1][kMaxReducedDegree + 1] = {};
  constexpr Binomials()
  {
    for (int n = 0; n <= kMaxReducedDegree; ++n) {
      c[n][0] = c[n][n] = 1.;
      for (int k = 1; k < n; ++k) {
        c[n][k] = c[n - 1][k - 1] + c[n - 1][k];
      }
    }
  }
};
inline constexpr Binomials kBinomials{};

/// out += sign * f g, for Bernstein coefficients f, g of degree m and out of degree 2m.
inline void addProduct(const double* f, const double* g, int m, double sign, double* out)
{
  for (int i = 0; i <= m; ++i) {
    for (int j = 0; j <= m; ++j) {
      out[i + j] += sign * kBinomials.c[m][i] * kBinomials.c[m][j] / kBinomials.c[2 * m][i + j] * f[i] * g[j];
    }
  }
}

/// A ray advanced to the control-net box of a cell, as the general solver advances it.
struct Advanced {
  Vec origin;
  double advance = 0., tMin = 0., tMax = 0., scale = 0.;
};

/// False when the ray misses the cell's control-net box (no hits).
template <int O>
inline bool advanceToCell(const BezierCellT<O>& cell, const RayQuery& ray, const SolverOptions& options, Advanced& out)
{
  const Box3 box = controlBounds(cell);
  double enter = 0., leave = std::numeric_limits<double>::max(), pMax = 0.;
  const double o[3] = {ray.origin.x, ray.origin.y, ray.origin.z};
  const double d[3] = {ray.direction.x, ray.direction.y, ray.direction.z};
  const double lo[3] = {box.lower.x, box.lower.y, box.lower.z}, hi[3] = {box.upper.x, box.upper.y, box.upper.z};
  for (int k = 0; k < 3; ++k) {
    pMax = std::max(pMax, std::max(std::abs(lo[k]), std::abs(hi[k])));
    if (d[k] == 0.) {
      if (o[k] < lo[k] || o[k] > hi[k]) {
        return false;
      }
      continue;
    }
    double a = (lo[k] - o[k]) / d[k], b = (hi[k] - o[k]) / d[k];
    if (a > b) {
      std::swap(a, b);
    }
    enter = std::max(enter, a);
    leave = std::min(leave, b);
  }
  const double slack = 1e-9 * (1. + pMax);
  if (enter > leave + slack || leave < ray.tMin - slack || enter > ray.tMax + slack) {
    return false;
  }
  out.advance = std::max(0., enter - slack);
  out.origin = ray.origin + ray.direction * out.advance;
  out.tMin = ray.tMin - out.advance;
  out.tMax = ray.tMax - out.advance;
  out.scale = pMax * std::sqrt(3.) + std::sqrt(hepcad::dot(out.origin, out.origin)) +
              4. / options.roundingUlps * (std::sqrt(hepcad::dot(ray.origin, ray.origin)) + out.advance);
  return true;
}

/// The cell translated to the advanced origin, and the general solver's Newton on it: each seed of a reduced solve
/// is polished as the general solver polishes a proven root, and kept when it lies in the cell and the ray interval.
template <int O>
struct Polish {
  BezierCellT<O> root;
  RayFrame frame;
  double radius = 0.;

  Polish(const BezierCellT<O>& cell, const Vec& origin, const Vec& direction) : frame(makeRayFrame(direction))
  {
    // only the defined control points are copied
    root.degreeU = cell.degreeU;
    root.degreeV = cell.degreeV;
    for (int i = 0; i <= cell.degreeU; ++i) {
      for (int j = 0; j <= cell.degreeV; ++j) {
        const double* g = cell.h[i][j];
        double* h = root.h[i][j];
        h[0] = g[0] - g[3] * origin.x;
        h[1] = g[1] - g[3] * origin.y;
        h[2] = g[2] - g[3] * origin.z;
        h[3] = g[3];
        const Vec p = controlPoint(root, i, j);
        radius = std::max(radius, std::sqrt(hepcad::dot(p, p)));
      }
    }
  }

  /// False when Newton does not settle within the seed's uncertainty (\a du, \a dv, at least 1e-6), inside which the
  /// univariate solves admit one root, or settles on a hit another seed found: the caller then asks the general solver.
  bool add(double u, double v, double du, double dv, const Vec& direction, const Advanced& at,
           const SolverOptions& options, CellResult& result) const
  {
    const ContextT<O> ctx{root, frame, direction, options, radius, at.scale, result.newtonSteps};
    const double seedU = u, seedV = v;
    if (!newton<0, 0>(ctx, u, v, options.maxNewton) || std::abs(u - seedU) > std::max(1e-6, du) ||
        std::abs(v - seedV) > std::max(1e-6, dv)) {
      return false;
    }
    const double edge = 1e-12;
    if (u < -edge || u > 1. + edge || v < -edge || v > 1. + edge) {
      return true;
    }
    for (int k = 0; k < result.hitCount; ++k) {
      if (std::abs(result.hits[k].u - u) <= 1e-9 && std::abs(result.hits[k].v - v) <= 1e-9) {
        return false; // two seeds on one root: one root may be missing
      }
    }
    const double t = hepcad::dot(evaluateN(root, root.degreeU, root.degreeV, u, v).point, direction);
    if (t >= at.tMin && t <= at.tMax) {
      result.addHit({t, u, v}, options.grazeMerge, options.hitMerge);
    }
    return true;
  }
};

/// The extrusion solve: the profile against the plane of the ray and the extrusion direction (degree of the profile),
/// then the line parameter of each profile root (degree of the line), then Newton on the cell as the general solver
/// polishes. False when a step cannot be decided; the caller then asks the general solver.
template <int O>
bool solveExtrusion(const BezierCellT<O>& cell, const CellReduction& red, const RayQuery& ray,
                    const SolverOptions& options, CellResult& result)
{
  const int nL = red.rowAxis == 0 ? cell.degreeU : cell.degreeV, nP = red.rowAxis == 0 ? cell.degreeV : cell.degreeU;
  const auto H = [&](int i, int j) -> const double* { return red.rowAxis == 0 ? cell.h[i][j] : cell.h[j][i]; };
  Advanced at;
  if (!advanceToCell(cell, ray, options, at)) {
    return true;
  }
  const Vec& origin = at.origin;
  const Vec& dir = ray.direction;
  const Vec& D = red.direction;
  // the plane of the ray and the lines; a ray within kReducedParallel of the lines is left to the general solver
  Vec normal = hepcad::cross(D, dir);
  const double sine = std::sqrt(hepcad::dot(normal, normal));
  if (!(sine > kReducedParallel)) {
    return false;
  }
  normal = normal * (1. / sine);
  const double eps = std::numeric_limits<double>::epsilon();
  // the profile's signed distance from the plane, homogeneous, on line row 0
  double f[kMaxOrder];
  double betaMax = 0.;
  for (int j = 0; j <= nP; ++j) {
    const double* h = H(0, j);
    f[j] = normal.x * (h[0] - h[3] * origin.x) + normal.y * (h[1] - h[3] * origin.y) +
           normal.z * (h[2] - h[3] * origin.z);
    betaMax = std::max(betaMax, h[3]);
  }
  // rounding as the general solver widens, the plane normal's rounding (eps over the sine), the net's distance from
  // an exact extrusion, and its weights' deviation
  const double fError = (options.roundingUlps * eps * at.scale + 4. * eps / sine * at.scale + red.deviation +
                         red.weightDeviation * at.scale) *
                        betaMax;
  RootSet profileRoots;
  if (!bernsteinRoots(f, nP, fError, -kReducedReach, 1. + kReducedReach, profileRoots, result.work)) {
    return false;
  }
  if (profileRoots.count == 0) {
    return true;
  }
  const Polish<O> polish(cell, origin, dir);
  const auto RH = [&](int i, int j) -> const double* {
    return red.rowAxis == 0 ? polish.root.h[i][j] : polish.root.h[j][i];
  };
  const Vec dxD = hepcad::cross(dir, D);
  const double dxD2 = hepcad::dot(dxD, dxD);
  // the line rows at profile parameter v, homogeneous, as the line polynomial against the ray point's D coordinate
  const auto lineAt = [&](double v, double* g, double& sStar, double& rowMax) {
    double bv[O];
    bernstein<O>(nP, v, bv);
    rowMax = 0.;
    for (int i = 0; i <= nL; ++i) {
      double q[4] = {0., 0., 0., 0.};
      for (int j = 0; j <= nP; ++j) {
        const double* h = RH(i, j);
        for (int c = 0; c < 4; ++c) {
          q[c] += bv[j] * h[c];
        }
      }
      if (i == 0) {
        // the ray point on the line through the profile point C: C + lambda D = t dir
        const Vec C{q[0] / q[3], q[1] / q[3], q[2] / q[3]};
        sStar = hepcad::dot(hepcad::cross(C, D), dxD) / dxD2 * hepcad::dot(dir, D);
      }
      g[i] = D.x * q[0] + D.y * q[1] + D.z * q[2] - q[3] * sStar;
      rowMax = std::max(rowMax, std::abs(q[3]));
    }
  };
  for (int r = 0; r < profileRoots.count; ++r) {
    const double v = profileRoots.x[r];
    const double dv = rootUncertainty(f, nP, fError, v);
    if (dv < 0.) {
      return false;
    }
    double g[kMaxOrder], sStar = 0., rowMax = 0.;
    lineAt(v, g, sStar, rowMax);
    // the profile root's uncertainty, which the ray's angle amplifies in sStar, as the change of g over v -+ dv
    double moved = 0.;
    for (const double side : {-dv, dv}) {
      double gs[kMaxOrder], ss, rs;
      lineAt(v + side, gs, ss, rs);
      for (int i = 0; i <= nL; ++i) {
        moved = std::max(moved, std::abs(gs[i] - g[i]));
      }
    }
    // rounding, the net's distance from an exact extrusion and its weights' deviation, and the profile root's error
    const double gError = (options.roundingUlps * eps + red.weightDeviation) * (at.scale + std::abs(sStar)) * rowMax +
                          red.deviation * rowMax + 2. * moved;
    RootSet lineRoots;
    if (!bernsteinRoots(g, nL, gError, -kSeedReach, 1. + kSeedReach, lineRoots, result.work)) {
      return false;
    }
    for (int k = 0; k < lineRoots.count; ++k) {
      const double s = lineRoots.x[k], ds = rootUncertainty(g, nL, gError, s);
      if (ds < 0.) {
        return false;
      }
      const bool rows = red.rowAxis == 0;
      if (!polish.add(rows ? s : v, rows ? v : s, rows ? ds : dv, rows ? dv : ds, dir, at, options, result)) {
        return false;
      }
    }
  }
  for (int k = 0; k < result.hitCount; ++k) {
    result.hits[k].t += at.advance;
  }
  return true;
}

/// The revolution solve: in the axis frame the ray meets the circle of profile point v when
/// (dz R)^2 = |Zhat e + dz W q|^2 (degree twice the profile's), with R, Zhat, W the profile's homogeneous radius, height
/// above the ray origin and weight, e and q the ray's direction and origin perpendicular to the axis and dz its axial
/// direction; each root's ray point gives the arc parameter by a quadratic, then Newton on the cell polishes. False
/// when a step cannot be decided; the caller then asks the general solver.
template <int O>
bool solveRevolution(const BezierCellT<O>& cell, const CellReduction& red, const RayQuery& ray,
                     const SolverOptions& options, CellResult& result)
{
  const int nP = red.rowAxis == 0 ? cell.degreeV : cell.degreeU;
  Advanced at;
  if (!advanceToCell(cell, ray, options, at)) {
    return true;
  }
  const Vec& dir = ray.direction;
  const Vec& k = red.direction;
  const double dz = hepcad::dot(dir, k);
  if (!(std::abs(dz) > kReducedParallel)) {
    return false;
  }
  const Polish<O> polish(cell, at.origin, dir);
  const auto RH = [&](int i, int j) -> const double* {
    return red.rowAxis == 0 ? polish.root.h[i][j] : polish.root.h[j][i];
  };
  // the axis relative to the advanced origin, and the ray in the axis frame
  const Vec A = red.axisPoint - at.origin;
  const Vec rel = A * -1.;
  const double z0 = hepcad::dot(rel, k);
  const Vec q = rel - k * z0, e = dir - k * dz;
  // the profile of row 0: homogeneous radius, height above z0 and weight
  double F[kMaxOrder], W[kMaxOrder], Zh[kMaxOrder], X[3][kMaxOrder];
  double betaMax = 0., fMax = 0., xMax = 0.;
  for (int j = 0; j <= nP; ++j) {
    const double* h = RH(0, j);
    const Vec y{h[0] - h[3] * A.x, h[1] - h[3] * A.y, h[2] - h[3] * A.z};
    W[j] = h[3];
    Zh[j] = hepcad::dot(y, k) - z0 * h[3];
    F[j] = dz * hepcad::dot(y, red.radial);
    const Vec x = e * Zh[j] + q * (dz * h[3]);
    X[0][j] = x.x;
    X[1][j] = x.y;
    X[2][j] = x.z;
    betaMax = std::max(betaMax, h[3]);
    fMax = std::max(fMax, std::abs(F[j]));
    xMax = std::max(xMax, std::sqrt(hepcad::dot(x, x)));
  }
  double G[kMaxReducedDegree + 1] = {};
  addProduct(F, F, nP, 1., G);
  for (int c = 0; c < 3; ++c) {
    addProduct(X[c], X[c], nP, -1., G);
  }
  const double eps = std::numeric_limits<double>::epsilon();
  // each input coefficient is known to the general solver's widening plus the net's deviation (and the axis
  // frame's rounding, of the same order); the products add twice that times the larger factor
  const double eta = (options.roundingUlps * eps * at.scale + red.deviation + red.weightDeviation * at.scale) * betaMax;
  const double gError = 2. * eta * (fMax + 2. * xMax) + 4. * eta * eta + 8. * (2 * nP + 1) * eps * (fMax * fMax + xMax * xMax);
  RootSet profileRoots;
  if (!bernsteinRoots(G, 2 * nP, gError, -kReducedReach, 1. + kReducedReach, profileRoots, result.work)) {
    return false;
  }
  // the arc row at profile parameter v, and the arc polynomial k . ((Q(u) - w A) x perp) = 0 that points it along
  // perp, the ray point on the circle of profile point v
  const auto arcAt = [&](double v, double* c, Vec* arm, Vec& perp, double& wMax) {
    const double t = bernsteinValue(Zh, nP, v) / (bernsteinValue(W, nP, v) * dz);
    const Vec p = dir * t - A;
    perp = p - k * hepcad::dot(p, k);
    double bv[O];
    bernstein<O>(nP, v, bv);
    wMax = 0.;
    for (int i = 0; i < 3; ++i) {
      double qh[4] = {0., 0., 0., 0.};
      for (int j = 0; j <= nP; ++j) {
        const double* h = RH(i, j);
        for (int m = 0; m < 4; ++m) {
          qh[m] += bv[j] * h[m];
        }
      }
      arm[i] = Vec{qh[0] - qh[3] * A.x, qh[1] - qh[3] * A.y, qh[2] - qh[3] * A.z};
      c[i] = hepcad::dot(k, hepcad::cross(arm[i], perp));
      wMax = std::max(wMax, qh[3]);
    }
  };
  for (int r = 0; r < profileRoots.count; ++r) {
    const double v = profileRoots.x[r];
    const double dv = rootUncertainty(G, 2 * nP, gError, v);
    if (dv < 0.) {
      return false;
    }
    double c[3], wMax = 0.;
    Vec arm[3], perp;
    arcAt(v, c, arm, perp, wMax);
    // the profile root's uncertainty, which 1 / dz amplifies in the ray point, as the change of c over v -+ dv
    double moved = 0.;
    for (const double side : {-dv, dv}) {
      double cs[3], ws;
      Vec as[3], ps;
      arcAt(v + side, cs, as, ps, ws);
      for (int i = 0; i < 3; ++i) {
        moved = std::max(moved, std::abs(cs[i] - c[i]));
      }
    }
    const double perpLength = std::sqrt(hepcad::dot(perp, perp));
    const double inputs = options.roundingUlps * eps * at.scale + red.deviation + red.weightDeviation * at.scale;
    const double cError = inputs * wMax * perpLength * 4. + 2. * moved;
    RootSet arcRoots;
    if (!bernsteinRoots(c, 2, cError, -kSeedReach, 1. + kSeedReach, arcRoots, result.work)) {
      return false;
    }
    for (int a = 0; a < arcRoots.count; ++a) {
      const double u = arcRoots.x[a];
      // the arc's direction at u, homogeneous: keep the root on the side of the ray point
      const double b0 = (1. - u) * (1. - u), b1 = 2. * u * (1. - u), b2 = u * u;
      const Vec dirAt = arm[0] * b0 + arm[1] * b1 + arm[2] * b2;
      if (!(hepcad::dot(dirAt - k * hepcad::dot(dirAt, k), perp) > 0.)) {
        continue;
      }
      const double du = rootUncertainty(c, 2, cError, u);
      if (du < 0.) {
        return false;
      }
      const bool rows = red.rowAxis == 0;
      if (!polish.add(rows ? u : v, rows ? v : u, rows ? du : dv, rows ? dv : du, dir, at, options, result)) {
        return false;
      }
    }
  }
  for (int h = 0; h < result.hitCount; ++h) {
    result.hits[h].t += at.advance;
  }
  return true;
}
} // namespace detail

/// All crossings of \a ray with \a cell: the reduced solve for a reducible cell, and the general solver with \a kind
/// for any other cell or when the reduced solve cannot decide; \a fellBack says which answered a reducible cell.
template <int O>
inline CellResult solveCellReduced(CellSolverKind kind, const BezierCellT<O>& cell, const CellReduction& reduction,
                                   const RayQuery& ray, const SolverOptions& options = {}, bool* fellBack = nullptr)
{
  if (reduction.kind != ReductionKind::None && isValid(cell)) {
    HEPCAD_COUNT(gReducedSolves);
    CellResult result;
    const bool decided = reduction.kind == ReductionKind::Extrusion
                           ? detail::solveExtrusion(cell, reduction, ray, options, result)
                           : detail::solveRevolution(cell, reduction, ray, options, result);
    if (decided) {
      return result;
    }
    HEPCAD_COUNT(gReducedFallbacks);
    if (fellBack) {
      *fellBack = true;
    }
  }
  return solveCell(kind, cell, ray, options);
}

} // namespace hepcad::freeform

#endif
