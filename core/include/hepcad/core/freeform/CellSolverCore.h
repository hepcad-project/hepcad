// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The generic cell solver: a stack of parameter boxes, each given a verdict by a root-finding policy.
#ifndef HEPCAD_CORE_FREEFORM_CELLSOLVERCORE_H
#define HEPCAD_CORE_FREEFORM_CELLSOLVERCORE_H

#include "hepcad/core/freeform/RayProjection.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <type_traits>

namespace hepcad::freeform
{

/// A ray with unit direction and the interval of t in which hits count.
struct RayQuery {
  Vec origin;
  Vec direction;
  double tMin = 0.;
  double tMax = std::numeric_limits<double>::max();
};

/// A crossing at distance t and cell parameters (u, v).
struct CellHit {
  double t = 0.;
  double u = 0.;
  double v = 0.;
  bool strip = false; ///< found on an edge strip past the patch's domain
};

/// A stretch of the ray where the solver could not decide: a graze site.
struct GrazeSite {
  double tLow = 0.;
  double tHigh = 0.;
};

/// Tuning of the solver; the defaults are those of the research note.
struct SolverOptions {
  double sizeTolerance = 1e-10; ///< 3D size at which a box is no longer split
  int maxWork = 30000;          ///< boxes per cell before the rest is reported as a graze
  double grow = 1e-6;           ///< Krawczyk's box enlargement, relative to the box width
  int maxNewton = 7;            ///< Newton steps of the seeded and polishing solves
  double flatness = 0.02;       ///< seeded Newton's cell flatness, relative to the cell diagonal
  double roundingUlps = 64.;    ///< enclosure widening in units of the rounding error of a control value
  double grazeMerge = 1e-6;     ///< graze sites closer than this along the ray are one site
  double hitMerge = 1e-9;       ///< hits closer than this times max(1, |t|) are one hit, also across cells
};

inline constexpr int kMaxHits = 16;
inline constexpr int kMaxSites = 16;
inline constexpr int kStackDepth = 96;

/// The answer for one cell: hits, graze sites and the work spent.
struct CellResult {
  CellHit hits[kMaxHits];
  int hitCount = 0;
  GrazeSite sites[kMaxSites];
  int siteCount = 0;
  int work = 0;
  int newtonSteps = 0;
  bool capped = false;

  /// Adds a graze site, merging it with an existing one within \a merge.
  void addGraze(double low, double high, double merge)
  {
    for (int k = 0; k < siteCount; ++k) {
      if (low <= sites[k].tHigh + merge && high >= sites[k].tLow - merge) {
        sites[k] = {std::min(low, sites[k].tLow), std::max(high, sites[k].tHigh)};
        return;
      }
    }
    if (siteCount < kMaxSites) {
      sites[siteCount++] = {low, high};
    } else {
      sites[kMaxSites - 1] = {std::min(low, sites[kMaxSites - 1].tLow), std::max(high, sites[kMaxSites - 1].tHigh)};
    }
  }

  /// Adds a hit unless one lies within \a hitMerge times max(1, |t|); a full list becomes a graze.
  void addHit(const CellHit& hit, double merge, double hitMerge)
  {
    for (int k = 0; k < hitCount; ++k) {
      if (std::abs(hits[k].t - hit.t) <= hitMerge * std::max(1., std::abs(hit.t))) {
        return;
      }
    }
    if (hitCount < kMaxHits) {
      hits[hitCount++] = hit;
    } else {
      capped = true;
      addGraze(hit.t, hit.t, merge);
    }
  }
};

/// What a policy decided about one box.
enum class Action { Exclude, Root, Shrink, Split, Graze };

/// A verdict: for Root the root's cell parameters, for Shrink the kept local box, for Split the axis (0 = u, -1 =
/// the longer side).
struct Verdict {
  Action action = Action::Exclude;
  double u = 0., v = 0.;
  double a0 = 0., a1 = 1., b0 = 0., b1 = 1.;
  int axis = -1;
};

/// A box of the stack: the sub-cell over [u0, u1] x [v0, v1] of the cell, translated to the ray origin.
template <int O>
struct ItemT {
  BezierCellT<O> cell;
  double u0 = 0., u1 = 1., v0 = 0., v1 = 1.;
  double size = 0.; ///< diagonal of the control-net box, set by the driver before a verdict
};

using Item = ItemT<kNarrowOrder>;

namespace detail
{
/// The box stack of a wide cell (order above kNarrowOrder), one per thread on the heap: 96 wide items are about
/// 200 KB, too much for a thread's stack.
template <int O>
ItemT<O>* wideStack()
{
  static thread_local const std::unique_ptr<ItemT<O>[]> items(new ItemT<O>[kStackDepth]);
  return items.get();
}

/// The solver's view of that buffer, indexed like the narrow array.
template <int O>
struct WideStack {
  ItemT<O>* items = wideStack<O>();
  ItemT<O>& operator[](int k) const { return items[k]; }
};

/// The box stack: the array of before for a narrow cell, the thread's buffer for a wide one.
template <int O>
using SolverStack = std::conditional_t<(O > kNarrowOrder), WideStack<O>, ItemT<O>[kStackDepth]>;
} // namespace detail

/// What a policy may use besides the box: the whole translated cell, the ray and the options.
template <int O>
struct ContextT {
  const BezierCellT<O>& root;
  const RayFrame& frame;
  const Vec& direction;
  const SolverOptions& options;
  double radius;     ///< largest control-point distance from the (advanced) ray origin
  double scale;      ///< bound on the coordinates that rounded into the translated control values
  int& newtonSteps;
};

using Context = ContextT<kNarrowOrder>;

/// A degree fixed at compile time, or (D = 0) the cell's own degree at run time.
#define HEPCAD_FF_DEGREE(D, runtime) ((D) != 0 ? (D) : (runtime))

namespace detail
{
/// The projected control values of a translated cell: g = n_k · (w P).
template <int O>
HEPCAD_FF_INLINE void projectedValues(const BezierCellT<O>& c, int n, int m, const RayFrame& f, double (*g)[O][2])
{
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; j <= m; ++j) {
      const double* h = c.h[i][j];
      g[i][j][0] = f.n1.x * h[0] + f.n1.y * h[1] + f.n1.z * h[2];
      g[i][j][1] = f.n2.x * h[0] + f.n2.y * h[1] + f.n2.z * h[2];
    }
  }
}

/// The widening that covers rounding of a box's control values: a fixed budget of ulps of w · (|P| + |o|), no depth term.
template <int O>
HEPCAD_FF_INLINE double rounding(const BezierCellT<O>& c, int n, int m, const ContextT<O>& ctx)
{
  double wMax = 0.;
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; j <= m; ++j) {
      wMax = std::max(wMax, c.h[i][j][3]);
    }
  }
  return ctx.options.roundingUlps * std::numeric_limits<double>::epsilon() * ctx.scale * wMax;
}

/// The length of the cell's control net along u (axis 0) or v (axis 1), averaged over the rows.
template <int O>
inline double sideLength(const BezierCellT<O>& c, int axis)
{
  double sum = 0.;
  const int rows = axis == 0 ? c.degreeV : c.degreeU;
  for (int r = 0; r <= rows; ++r) {
    const Vec a = axis == 0 ? controlPoint(c, 0, r) : controlPoint(c, r, 0);
    const Vec b = axis == 0 ? controlPoint(c, c.degreeU, r) : controlPoint(c, r, c.degreeV);
    const Vec d = b - a;
    sum += std::sqrt(hepcad::dot(d, d));
  }
  return sum / (rows + 1);
}

/// The diagonal of the control-net box.
template <int O>
inline double size3D(const BezierCellT<O>& c)
{
  const Box3 b = controlBounds(c);
  const Vec d = b.upper - b.lower;
  return std::sqrt(hepcad::dot(d, d));
}

/// The range of t = d · P over the control points of a translated cell.
template <int O>
inline void tRange(const BezierCellT<O>& c, const Vec& d, double& low, double& high)
{
  low = std::numeric_limits<double>::max();
  high = -low;
  for (int i = 0; i <= c.degreeU; ++i) {
    for (int j = 0; j <= c.degreeV; ++j) {
      const double t = hepcad::dot(controlPoint(c, i, j), d);
      low = std::min(low, t);
      high = std::max(high, t);
    }
  }
}

/// Newton on the whole translated cell, of degrees (N, M), from (u, v); true when it converged.
template <int N, int M, int O>
bool newton(const ContextT<O>& ctx, double& u, double& v, int steps)
{
  const int n = HEPCAD_FF_DEGREE(N, ctx.root.degreeU), m = HEPCAD_FF_DEGREE(M, ctx.root.degreeV);
  for (int k = 0; k < steps; ++k) {
    ++ctx.newtonSteps;
    const SurfacePoint s = evaluateN(ctx.root, n, m, u, v);
    const double g1 = hepcad::dot(ctx.frame.n1, s.point), g2 = hepcad::dot(ctx.frame.n2, s.point);
    const double a = hepcad::dot(ctx.frame.n1, s.du), b = hepcad::dot(ctx.frame.n1, s.dv);
    const double c = hepcad::dot(ctx.frame.n2, s.du), d = hepcad::dot(ctx.frame.n2, s.dv);
    const double det = a * d - b * c;
    if (det == 0. || !std::isfinite(det)) {
      return false;
    }
    const double du = (d * g1 - b * g2) / det, dv = (a * g2 - c * g1) / det;
    u -= du;
    v -= dv;
    if (std::abs(du) + std::abs(dv) < 1e-15) {
      return true;
    }
  }
  const SurfacePoint s = evaluateN(ctx.root, n, m, u, v);
  return std::abs(hepcad::dot(ctx.frame.n1, s.point)) + std::abs(hepcad::dot(ctx.frame.n2, s.point)) <
         1e-12 * (1. + ctx.radius);
}
} // namespace detail

/// The split axis of a box: its longer side in 3D.
template <int O>
inline int longerAxis(const BezierCellT<O>& c) { return detail::sideLength(c, 0) >= detail::sideLength(c, 1) ? 0 : 1; }

namespace detail
{
/// The solver for cells of degrees (N, M), stored with order O: constant loop bounds throughout; N = M = 0 takes the
/// cell's degrees at run time.
template <typename Policy, int N, int M, int O>
CellResult solveFixed(const BezierCellT<O>& cell, const RayQuery& ray, const SolverOptions& options)
{
  const int n = HEPCAD_FF_DEGREE(N, cell.degreeU), m = HEPCAD_FF_DEGREE(M, cell.degreeV);
  CellResult result;
  // advance the origin to where the ray enters the control-net box, so that tolerances stay relative to the cell
  const Box3 box = controlBounds(cell);
  double enter = 0., leave = std::numeric_limits<double>::max(), pMax = 0.;
  const double o[3] = {ray.origin.x, ray.origin.y, ray.origin.z};
  const double d[3] = {ray.direction.x, ray.direction.y, ray.direction.z};
  const double lo[3] = {box.lower.x, box.lower.y, box.lower.z}, hi[3] = {box.upper.x, box.upper.y, box.upper.z};
  for (int k = 0; k < 3; ++k) {
    pMax = std::max(pMax, std::max(std::abs(lo[k]), std::abs(hi[k])));
    if (d[k] == 0.) {
      if (o[k] < lo[k] || o[k] > hi[k]) {
        return result;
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
    return result; // the ray misses the box that holds the cell
  }
  const double advance = std::max(0., enter - slack);
  const Vec origin = ray.origin + ray.direction * advance;
  const RayQuery local{origin, ray.direction, ray.tMin - advance, ray.tMax - advance};
  BezierCellT<O> root = cell;
  double radius = 0.;
  for (int i = 0; i <= n; ++i) {
    for (int j = 0; j <= m; ++j) {
      double* h = root.h[i][j];
      h[0] -= h[3] * origin.x;
      h[1] -= h[3] * origin.y;
      h[2] -= h[3] * origin.z;
      const Vec p = controlPoint(root, i, j);
      radius = std::max(radius, std::sqrt(hepcad::dot(p, p)));
    }
  }
  const RayFrame frame = makeRayFrame(ray.direction);
  // the coordinates that rounded into the translated values, in units of roundingUlps: the cell's and the advanced
  // origin's, plus the advance itself, which rounds once per coordinate (a few ulps)
  const double scale = pMax * std::sqrt(3.) + std::sqrt(hepcad::dot(origin, origin)) +
                       4. / options.roundingUlps * (std::sqrt(hepcad::dot(ray.origin, ray.origin)) + advance);
  const ContextT<O> ctx{root, frame, ray.direction, options, radius, scale, result.newtonSteps};
  detail::SolverStack<O> stack;
  int top = 0;
  stack[top++] = {root, 0., 1., 0., 1.};
  double g[O][O][2];
  while (top > 0) {
    ItemT<O>& item = stack[top - 1]; // children replace it in place
    // one pass over the control points: the t range and the size of the box
    double tLow = std::numeric_limits<double>::max(), tHigh = -tLow;
    Vec lower = controlPoint(item.cell, 0, 0), upper = lower;
    for (int i = 0; i <= n; ++i) {
      for (int j = 0; j <= m; ++j) {
        const Vec p = controlPoint(item.cell, i, j);
        const double t = hepcad::dot(p, ray.direction);
        tLow = std::min(tLow, t);
        tHigh = std::max(tHigh, t);
        lower = {std::min(lower.x, p.x), std::min(lower.y, p.y), std::min(lower.z, p.z)};
        upper = {std::max(upper.x, p.x), std::max(upper.y, p.y), std::max(upper.z, p.z)};
      }
    }
    const Vec extent = upper - lower;
    item.size = std::sqrt(hepcad::dot(extent, extent));
    if (!std::isfinite(item.size) || !std::isfinite(tLow) || !std::isfinite(tHigh)) {
      --top; // a box that lost its numbers cannot be decided
      result.capped = true;
      result.addGraze(local.tMin, local.tMax, options.grazeMerge);
      continue;
    }
    if (tHigh < local.tMin || tLow > local.tMax) {
      --top;
      continue;
    }
    if (++result.work > options.maxWork) {
      --top;
      result.capped = true;
      result.addGraze(std::max(tLow, local.tMin), std::min(tHigh, local.tMax), options.grazeMerge);
      continue;
    }
    // common exclusion: the box of the projected control values must contain the origin
    projectedValues(item.cell, n, m, frame, g);
    const double tol = rounding(item.cell, n, m, ctx);
    double lo[2] = {g[0][0][0], g[0][0][1]}, hi[2] = {lo[0], lo[1]};
    for (int i = 0; i <= n; ++i) {
      for (int j = 0; j <= m; ++j) {
        for (int k = 0; k < 2; ++k) {
          lo[k] = std::min(lo[k], g[i][j][k]);
          hi[k] = std::max(hi[k], g[i][j][k]);
        }
      }
    }
    if (lo[0] > tol || hi[0] < -tol || lo[1] > tol || hi[1] < -tol) {
      --top;
      continue;
    }
    const Verdict verdict = Policy::template classify<N, M>(item, g, tol, ctx);
    const double du = item.u1 - item.u0, dv = item.v1 - item.v0;
    switch (verdict.action) {
      case Action::Exclude:
        --top;
        break;
      case Action::Root: {
        --top;
        const double edge = 1e-12;
        if (verdict.u < -edge || verdict.u > 1. + edge || verdict.v < -edge || verdict.v > 1. + edge) {
          break;
        }
        const double t = hepcad::dot(evaluateN(root, n, m, verdict.u, verdict.v).point, ray.direction);
        if (t >= local.tMin && t <= local.tMax) {
          result.addHit({t, verdict.u, verdict.v}, options.grazeMerge, options.hitMerge);
        }
        break;
      }
      case Action::Graze:
        --top;
        result.addGraze(std::max(tLow, local.tMin), std::min(tHigh, local.tMax), options.grazeMerge);
        break;
      case Action::Shrink:
        restrictInPlaceN(item.cell, n, m, verdict.a0, verdict.a1, verdict.b0, verdict.b1);
        item.u1 = item.u0 + verdict.a1 * du;
        item.u0 = item.u0 + verdict.a0 * du;
        item.v1 = item.v0 + verdict.b1 * dv;
        item.v0 = item.v0 + verdict.b0 * dv;
        break;
      case Action::Split: {
        if (top + 1 > kStackDepth) {
          --top;
          result.capped = true;
          result.addGraze(std::max(tLow, local.tMin), std::min(tHigh, local.tMax), options.grazeMerge);
          break;
        }
        const int axis = verdict.axis >= 0 ? verdict.axis : longerAxis(item.cell);
        ItemT<O>& next = stack[top++];
        halveInPlaceN(item.cell, n, m, axis, next.cell);
        next.u0 = item.u0;
        next.u1 = item.u1;
        next.v0 = item.v0;
        next.v1 = item.v1;
        if (axis == 0) {
          item.u1 = next.u0 = 0.5 * (item.u0 + item.u1);
        } else {
          item.v1 = next.v0 = 0.5 * (item.v0 + item.v1);
        }
        break;
      }
    }
  }
  for (int k = 0; k < result.hitCount; ++k) {
    result.hits[k].t += advance;
  }
  for (int k = 0; k < result.siteCount; ++k) {
    result.sites[k].tLow += advance;
    result.sites[k].tHigh += advance;
  }
  return result;
}
} // namespace detail

namespace detail
{
/// Cells stored with order 8: a policy with kWideInstances has fixed instances for the revolution pairs (2, 6),
/// (6, 2), (2, 7) and (7, 2); every other pair and policy takes the run-time degrees.
template <typename Policy>
CellResult solveWide(const WideBezierCell& cell, const RayQuery& ray, const SolverOptions& options)
{
  if constexpr (Policy::kWideInstances) {
    switch (cell.degreeU * kMaxOrder + cell.degreeV) {
      case 2 * kMaxOrder + 6:
        return solveFixed<Policy, 2, 6>(cell, ray, options);
      case 6 * kMaxOrder + 2:
        return solveFixed<Policy, 6, 2>(cell, ray, options);
      case 2 * kMaxOrder + 7:
        return solveFixed<Policy, 2, 7>(cell, ray, options);
      case 7 * kMaxOrder + 2:
        return solveFixed<Policy, 7, 2>(cell, ray, options);
      default:
        break;
    }
  }
  return solveFixed<Policy, 0, 0>(cell, ray, options);
}
} // namespace detail

/// All crossings of \a ray with \a cell in [tMin, tMax], found with \a Policy; the cell's degrees select a
/// fixed-degree instance.
template <typename Policy, int O>
CellResult solveCell(const BezierCellT<O>& cell, const RayQuery& ray, const SolverOptions& options = {})
{
  if (!isValid(cell)) {
    CellResult result;
    result.capped = true;
    result.addGraze(ray.tMin, ray.tMax, options.grazeMerge);
    return result;
  }
  if constexpr (O != kNarrowOrder) {
    return detail::solveWide<Policy>(cell, ray, options);
  } else {
#define HEPCAD_FF_CASE(N, M)                                                                                         \
  case N * kNarrowOrder + M:                                                                                         \
    return detail::solveFixed<Policy, N, M>(cell, ray, options);
#define HEPCAD_FF_ROW(N)                                                                                             \
  HEPCAD_FF_CASE(N, 1) HEPCAD_FF_CASE(N, 2) HEPCAD_FF_CASE(N, 3) HEPCAD_FF_CASE(N, 4) HEPCAD_FF_CASE(N, 5)
    switch (cell.degreeU * kNarrowOrder + cell.degreeV) {
      HEPCAD_FF_ROW(1)
      HEPCAD_FF_ROW(2)
      HEPCAD_FF_ROW(3)
      HEPCAD_FF_ROW(4)
      HEPCAD_FF_ROW(5)
    }
#undef HEPCAD_FF_ROW
#undef HEPCAD_FF_CASE
    return {};
  }
}

} // namespace hepcad::freeform

#endif
