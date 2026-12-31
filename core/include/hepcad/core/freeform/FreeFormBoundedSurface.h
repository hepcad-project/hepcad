// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A trimmed rational B-spline face for the surface solid, answered by the free-form cell solver.
#ifndef HEPCAD_CORE_FREEFORM_FREEFORMBOUNDEDSURFACE_H
#define HEPCAD_CORE_FREEFORM_FREEFORMBOUNDEDSURFACE_H

#include "hepcad/core/Diagnostics.h"
#include "hepcad/core/BoundedSurface.h"
#include "hepcad/core/ThreadLocal.h"
#include "hepcad/core/freeform/CellSolver.h"
#include "hepcad/core/freeform/ReducedSolver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace hepcad::freeform
{

/// A rational B-spline surface as STEP and OCCT give it: clamped flat knots, poles i-major, positive weights.
struct BSplineSurfaceData {
  int degreeU = 0;
  int degreeV = 0;
  int countU = 0; ///< poles along u
  int countV = 0; ///< poles along v
  std::vector<double> knotsU; ///< countU + degreeU + 1 values
  std::vector<double> knotsV;
  std::vector<Vec> poles;     ///< index i * countV + j
  std::vector<double> weights;
};

/// The parameter rectangle of the face that one cell covers.
struct ParamRect {
  double u0 = 0., u1 = 1., v0 = 0., v1 = 1.;
};

namespace detail
{
using Homogeneous = std::array<double, 4>;

/// Inserts knot \a t once into a polygon of degree \a p with its knots (Boehm's algorithm).
inline void insertKnot(std::vector<Homogeneous>& points, std::vector<double>& knots, int p, double t)
{
  const int n = static_cast<int>(points.size());
  int k = p;
  while (k < n - 1 && knots[k + 1] <= t) {
    ++k;
  }
  std::vector<Homogeneous> out(n + 1);
  for (int i = 0; i <= n; ++i) {
    if (i <= k - p) {
      out[i] = points[i];
    } else if (i > k) {
      out[i] = points[i - 1];
    } else {
      const double a = (t - knots[i]) / (knots[i + p] - knots[i]);
      for (int c = 0; c < 4; ++c) {
        out[i][c] = (1. - a) * points[i - 1][c] + a * points[i][c];
      }
    }
  }
  knots.insert(knots.begin() + k + 1, t);
  points.swap(out);
}

/// Raises every interior knot of a clamped polygon to multiplicity p, which makes it a chain of Bézier segments.
inline void toBezierSegments(std::vector<Homogeneous>& points, std::vector<double> knots, int p)
{
  // the interior knots and their multiplicities, taken before any insertion
  std::vector<std::pair<double, int>> interior;
  for (size_t k = p + 1; k + p + 1 < knots.size(); ++k) {
    if (!interior.empty() && interior.back().first == knots[k]) {
      ++interior.back().second;
    } else {
      interior.push_back({knots[k], 1});
    }
  }
  for (const auto& [t, multiplicity] : interior) {
    for (int r = multiplicity; r < p; ++r) {
      insertKnot(points, knots, p, t);
    }
  }
}

/// The distinct breakpoints of a clamped knot vector, the domain ends included.
inline std::vector<double> breakpoints(const std::vector<double>& knots, int p)
{
  std::vector<double> out;
  for (size_t k = p; k + p < knots.size(); ++k) {
    if (out.empty() || knots[k] > out.back()) {
      out.push_back(knots[k]);
    }
  }
  return out;
}

/// Whether a knot vector is non-decreasing, of the right length, and clamped at both ends.
inline bool clampedKnots(const std::vector<double>& knots, int degree, int count)
{
  if (static_cast<int>(knots.size()) != count + degree + 1) {
    return false;
  }
  for (size_t k = 1; k < knots.size(); ++k) {
    if (!(knots[k] >= knots[k - 1])) {
      return false;
    }
  }
  for (int k = 1; k <= degree; ++k) {
    if (knots[k] != knots[0] || knots[knots.size() - 1 - k] != knots.back()) {
      return false;
    }
  }
  return knots.back() > knots.front();
}
} // namespace detail

/// Splits a B-spline surface into Bézier cells by knot insertion, with the face rectangle of each cell; the cells'
/// order O bounds the degree at O - 1.
template <int O>
inline bool bsplineToCells(const BSplineSurfaceData& d, std::vector<BezierCellT<O>>& cells,
                           std::vector<ParamRect>& rects, std::string& error)
{
  if (d.degreeU < 1 || d.degreeU > O - 1 || d.degreeV < 1 || d.degreeV > O - 1) {
    error = "B-spline degree " + std::to_string(d.degreeU) + "x" + std::to_string(d.degreeV) + " outside 1.." +
            std::to_string(O - 1);
    return false;
  }
  if (d.countU <= d.degreeU || d.countV <= d.degreeV || static_cast<int>(d.poles.size()) != d.countU * d.countV ||
      d.weights.size() != d.poles.size()) {
    error = "B-spline pole or weight count does not match";
    return false;
  }
  if (!detail::clampedKnots(d.knotsU, d.degreeU, d.countU) || !detail::clampedKnots(d.knotsV, d.degreeV, d.countV)) {
    error = "B-spline knots are not clamped, sorted and of the right length";
    return false;
  }
  for (double w : d.weights) {
    if (!(w > 0.) || !std::isfinite(w)) {
      error = "B-spline weight not positive";
      return false;
    }
  }
  // refine along u, column by column, then along v, row by row
  std::vector<std::vector<detail::Homogeneous>> columns(d.countV);
  for (int j = 0; j < d.countV; ++j) {
    for (int i = 0; i < d.countU; ++i) {
      const int k = i * d.countV + j;
      const double w = d.weights[k];
      columns[j].push_back({w * d.poles[k].x, w * d.poles[k].y, w * d.poles[k].z, w});
    }
    detail::toBezierSegments(columns[j], d.knotsU, d.degreeU);
  }
  const int rowsU = static_cast<int>(columns[0].size());
  std::vector<std::vector<detail::Homogeneous>> rows(rowsU);
  for (int i = 0; i < rowsU; ++i) {
    for (int j = 0; j < d.countV; ++j) {
      rows[i].push_back(columns[j][i]);
    }
    detail::toBezierSegments(rows[i], d.knotsV, d.degreeV);
  }
  const std::vector<double> bu = detail::breakpoints(d.knotsU, d.degreeU), bv = detail::breakpoints(d.knotsV, d.degreeV);
  const int spansU = static_cast<int>(bu.size()) - 1, spansV = static_cast<int>(bv.size()) - 1;
  if (rowsU != spansU * d.degreeU + 1 || static_cast<int>(rows[0].size()) != spansV * d.degreeV + 1) {
    error = "B-spline refinement did not give Bézier segments";
    return false;
  }
  cells.clear();
  rects.clear();
  for (int su = 0; su < spansU; ++su) {
    for (int sv = 0; sv < spansV; ++sv) {
      BezierCellT<O> cell;
      cell.degreeU = d.degreeU;
      cell.degreeV = d.degreeV;
      for (int i = 0; i <= d.degreeU; ++i) {
        for (int j = 0; j <= d.degreeV; ++j) {
          const auto& h = rows[su * d.degreeU + i][sv * d.degreeV + j];
          std::copy(h.begin(), h.end(), cell.h[i][j]);
        }
      }
      cells.push_back(cell);
      rects.push_back({bu[su], bu[su + 1], bv[sv], bv[sv + 1]});
    }
  }
  return true;
}

/// The Bézier cells of a B-spline surface, evaluated in the surface's own (face) parameters. Cells of a surface of
/// degree up to 5 keep the narrow storage; only a surface of degree 6 or 7 takes the wide one.
class BSplinePatch
{
 public:
  bool build(const BSplineSurfaceData& d, std::string& error)
  {
    mCells.clear();
    mWideCells.clear();
    mWide = std::max(d.degreeU, d.degreeV) > kNarrowOrder - 1;
    if (!(mWide ? bsplineToCells(d, mWideCells, mRects, error) : bsplineToCells(d, mCells, mRects, error))) {
      return false;
    }
    mBreaksU = detail::breakpoints(d.knotsU, d.degreeU);
    mBreaksV = detail::breakpoints(d.knotsV, d.degreeV);
    return true;
  }

  /// The cell holding face parameters (u, v), clamped to the domain, with the cell's own (s, t).
  size_t cellAt(double u, double v, double& s, double& t) const
  {
    const auto span = [](const std::vector<double>& breaks, double x, double& local) {
      size_t k = std::upper_bound(breaks.begin(), breaks.end(), x) - breaks.begin();
      k = std::clamp<size_t>(k, 1, breaks.size() - 1) - 1;
      local = std::clamp((x - breaks[k]) / (breaks[k + 1] - breaks[k]), 0., 1.);
      return k;
    };
    const size_t su = span(mBreaksU, u, s), sv = span(mBreaksV, v, t);
    return su * (mBreaksV.size() - 1) + sv;
  }

  /// Calls \a f with the cells, narrow or wide, and returns its result.
  template <typename F>
  decltype(auto) visitCells(F&& f) const
  {
    return mWide ? f(mWideCells) : f(mCells);
  }

  /// Whether the cells are stored wide (a degree of 6 or 7), and their number.
  bool wide() const { return mWide; }
  size_t cellCount() const { return mRects.size(); }

  /// The point and the derivatives per unit of face parameter at (u, v).
  SurfacePoint at(double u, double v) const
  {
    double s, t;
    const size_t c = cellAt(u, v, s, t);
    SurfacePoint p = visitCells([&](const auto& cells) { return evaluate(cells[c], s, t); });
    p.du = p.du * (1. / (mRects[c].u1 - mRects[c].u0));
    p.dv = p.dv * (1. / (mRects[c].v1 - mRects[c].v0));
    return p;
  }

  /// The first fundamental form at (u, v).
  void metric(const surface::Vec2& uv, double& gUU, double& gUV, double& gVV) const
  {
    const SurfacePoint s = at(uv.uCoord, uv.vCoord);
    gUU = hepcad::dot(s.du, s.du);
    gUV = hepcad::dot(s.du, s.dv);
    gVV = hepcad::dot(s.dv, s.dv);
  }

  const std::vector<ParamRect>& rects() const { return mRects; }
  const std::vector<double>& breaksU() const { return mBreaksU; }
  const std::vector<double>& breaksV() const { return mBreaksV; }

 private:
  std::vector<BezierCell> mCells;
  std::vector<WideBezierCell> mWideCells;
  bool mWide = false;
  std::vector<ParamRect> mRects;
  std::vector<double> mBreaksU, mBreaksV;
};

/// A B-spline face as the sidecar (surface type 6) and the persistent solid store it.
struct BSplineFaceRecord {
  BSplineSurfaceData surface;
  bool reversed = false;            ///< the outward normal is -(S_u x S_v)
  double capacity = 0.;             ///< the face's divergence-theorem term, in cm3
  double conversionTolerance = 0.;  ///< how far the record may be from the source face (surface and trims), in cm
};

/// The flat layout: degreeU, degreeV, countU, countV, reversed, capacity, conversionTolerance, then knotsU, knotsV,
/// poles (x, y, z, i-major) and weights.
inline constexpr size_t kBSplineRecordHeader = 7;

inline std::vector<double> packBSplineRecord(const BSplineFaceRecord& r)
{
  const BSplineSurfaceData& d = r.surface;
  std::vector<double> out{double(d.degreeU), double(d.degreeV), double(d.countU), double(d.countV),
                          r.reversed ? 1. : 0., r.capacity, r.conversionTolerance};
  out.insert(out.end(), d.knotsU.begin(), d.knotsU.end());
  out.insert(out.end(), d.knotsV.begin(), d.knotsV.end());
  for (const Vec& p : d.poles) {
    out.insert(out.end(), {p.x, p.y, p.z});
  }
  out.insert(out.end(), d.weights.begin(), d.weights.end());
  return out;
}

/// The inverse of packBSplineRecord; false with a reason when the counts do not match \a n.
inline bool unpackBSplineRecord(const double* p, size_t n, BSplineFaceRecord& r, std::string& error)
{
  if (n < kBSplineRecordHeader) {
    error = "B-spline record shorter than its header";
    return false;
  }
  for (size_t k = 0; k < 4; ++k) {
    if (!(p[k] >= 1. && p[k] <= 1.e6) || p[k] != std::floor(p[k])) {
      error = "B-spline record has a degree or count that is not a positive integer";
      return false;
    }
  }
  BSplineSurfaceData& d = r.surface;
  d.degreeU = int(p[0]);
  d.degreeV = int(p[1]);
  d.countU = int(p[2]);
  d.countV = int(p[3]);
  const size_t nKnotsU = size_t(d.countU) + d.degreeU + 1, nKnotsV = size_t(d.countV) + d.degreeV + 1;
  const size_t nPoles = size_t(d.countU) * d.countV;
  if (n != kBSplineRecordHeader + nKnotsU + nKnotsV + 4 * nPoles) {
    error = "B-spline record length does not match its degrees and counts";
    return false;
  }
  r.reversed = p[4] != 0.;
  r.capacity = p[5];
  r.conversionTolerance = p[6];
  const double* q = p + kBSplineRecordHeader;
  d.knotsU.assign(q, q + nKnotsU);
  q += nKnotsU;
  d.knotsV.assign(q, q + nKnotsV);
  q += nKnotsV;
  d.poles.resize(nPoles);
  for (size_t k = 0; k < nPoles; ++k, q += 3) {
    d.poles[k] = {q[0], q[1], q[2]};
  }
  d.weights.assign(q, q + nPoles);
  return true;
}

} // namespace hepcad::freeform

namespace hepcad::freeform
{
/// Per-thread count of cells handed to the solver by FreeFormBoundedSurface::solveCellInto, with
/// HEPCAD_DIAGNOSTIC_COUNTERS.
inline thread_local long long gCellSolves = 0;

/// A node of an edge strip's capsule tree: a segment from a to a + d, widened by sqrt(rr); child 0 marks a leaf.
struct StripNode {
  Vec a, d;
  double rr = 0.;
  uint32_t child = 0;
};
} // namespace hepcad::freeform

namespace hepcad::surface
{

/// A trimmed rational B-spline face: Bézier cells answered by the free-form cell solver, trims in the face's (u, v).
class FreeFormBoundedSurface final : public BoundedSurface
{
 public:
  /// Builds the face; \a reversed flips the normal (Su x Sv) to point out of the solid; \a capacity is the face's
  /// divergence-theorem term, computed by the converter.
  bool initialize(const freeform::BSplineSurfaceData& data, const std::vector<Curve2D>& outerTrim,
                  const std::vector<std::vector<Curve2D>>& innerTrims, bool reversed, double capacity,
                  std::string& errorMessage, double joinTolerance = kWireJoinTolerance)
  {
    mPieces = std::make_shared<PieceBoxes>();
    if (!mPatch.build(data, errorMessage)) {
      return false;
    }
    // the reductions of the cells, kept only when one cell has one
    mReduction.clear();
    if (freeform::gDimensionalReduction) {
      mPatch.visitCells([&](const auto& cells) {
        std::vector<freeform::CellReduction> reduction(cells.size());
        bool any = false;
        for (size_t c = 0; c < cells.size(); ++c) {
          reduction[c] = freeform::detectReduction(cells[c]);
          any = any || reduction[c].kind != freeform::ReductionKind::None;
        }
        if (any) {
          mReduction.swap(reduction);
        }
      });
    }
    mSign = reversed ? -1. : 1.;
    mCapacity = capacity;
    mBoxes.clear();
    mLengthScale = 1.;
    const auto& rects = mPatch.rects();
    mPatch.visitCells([&](const auto& cells) {
    for (size_t c = 0; c < cells.size(); ++c) {
      const auto& cell = cells[c];
      mBoxes.push_back(freeform::controlBounds(cell));
      // a bound on |S_u| and |S_v| per unit of face parameter, for the trims' 3D representation length
      for (int i = 0; i <= cell.degreeU; ++i) {
        for (int j = 0; j <= cell.degreeV; ++j) {
          if (i < cell.degreeU) {
            const auto e = freeform::controlPoint(cell, i + 1, j) - freeform::controlPoint(cell, i, j);
            mLengthScale = std::max(mLengthScale, cell.degreeU * std::sqrt(hepcad::dot(e, e)) /
                                                    (rects[c].u1 - rects[c].u0));
          }
          if (j < cell.degreeV) {
            const auto e = freeform::controlPoint(cell, i, j + 1) - freeform::controlPoint(cell, i, j);
            mLengthScale = std::max(mLengthScale, cell.degreeV * std::sqrt(hepcad::dot(e, e)) /
                                                    (rects[c].v1 - rects[c].v0));
          }
        }
      }
    }
    });
    Vec2 lower, upper;
    // face parameters are no angle, so the trim may span any width
    const bool built = buildCurveTrim(outerTrim, innerTrims, mTrimOuter, mTrimInner, lower, upper, errorMessage,
                                      parametricMetricOf(*this), joinTolerance, std::numeric_limits<double>::infinity());
    if (built) {
      buildEdgeStrips();
    }
    return built;
  }

  /// The root-finding policy used for rays; Krawczyk unless changed.
  void setSolver(freeform::CellSolverKind kind) { mSolver = kind; }

  /// The surface point at face parameters (u, v).
  Vec3 pointAt(double u, double v) const { return fromVec(mPatch.at(u, v).point); }

  void conservativeBounds(Vec3& lower, Vec3& upper) const override
  {
    for (const auto& b : mBoxes) {
      lower = {std::min(lower.xCoord, b.lower.x), std::min(lower.yCoord, b.lower.y), std::min(lower.zCoord, b.lower.z)};
      upper = {std::max(upper.xCoord, b.upper.x), std::max(upper.yCoord, b.upper.y), std::max(upper.zCoord, b.upper.z)};
    }
  }

  void appendCoverBoxes(std::vector<CoverBox>& boxes) const override
  {
    for (const auto& b : mBoxes) {
      boxes.push_back({fromVec(b.lower), fromVec(b.upper)});
    }
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    // the face lies in its cells' control boxes, so a point farther than the band from all of them is off it
    const double band = mBoundaryTolerance * mBoundaryTolerance;
    if (distanceSqToPatch(point) > band) {
      return false;
    }
    double u, v;
    const double distSq = project(point, u, v);
    if (distSq > band) {
      return false;
    }
    bool outside = false;
    if (curveTrimContains(mTrimOuter, mTrimInner, {u, v}, nullptr, parametricMetricOf(*this), mBoundaryTolerance,
                          &outside) &&
        !outside) {
      return true;
    }
    // past the trim the band is a 3D distance to the trim curves, whatever the face's parametric scales
    return trimCurveWithinBand(mTrimOuter, mTrimInner, {u, v}, parametricMetricOf(*this), mBoundaryTolerance, point,
                               [this](const Vec2& w) { return pointAt(w.uCoord, w.vCoord); });
  }

  void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance, double maxDistance,
                           std::vector<RayHit>& hits) const override
  {
    // per-thread scratch, reused so that a query allocates nothing once warm; classifyHit must not shoot rays
    static thread_local freeform::RayResult foundStore;
    freeform::RayResult& found = boundThreadLocal(foundStore);
    found.hits.clear();
    found.grazes.clear();
    found.work = 0;
    found.newtonSteps = 0;
    for (size_t c = 0; c < mPatch.cellCount(); ++c) {
      solveCellInto(c, rayOrigin, rayDirection, minDistance, maxDistance, found);
    }
    appendFound(found, rayDirection, minDistance, maxDistance, hits);
  }

  /// The number of Bézier cells, and \a f called with the cells (narrow or wide) in their own parameters [0, 1]^2.
  size_t cellCount() const { return mPatch.cellCount(); }
  /// The reduction of each cell, or empty when no cell has one.
  const std::vector<freeform::CellReduction>& cellReductions() const { return mReduction; }
  /// The number of cells answered by a reduced solve.
  size_t reducedCellCount() const
  {
    return std::count_if(mReduction.begin(), mReduction.end(),
                         [](const freeform::CellReduction& r) { return r.kind != freeform::ReductionKind::None; });
  }
  template <typename F>
  decltype(auto) visitCells(F&& f) const
  {
    return mPatch.visitCells(std::forward<F>(f));
  }

  /// The crossings of cell \a c with the ray in [minDistance, maxDistance], in face parameters, and its graze sites,
  /// added to \a found.
  void solveCellInto(size_t c, const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance, double maxDistance,
                     freeform::RayResult& found) const
  {
    const freeform::Vec o = toVec(rayOrigin), d = toVec(rayDirection);
    if (!rayMeetsBox(o, d, minDistance, maxDistance, mBoxes[c], trimReach() + kTolerance)) {
      return;
    }
    HEPCAD_COUNT(freeform::gCellSolves);
    const freeform::RayQuery ray{o, d, minDistance, maxDistance};
    const freeform::CellResult r = mPatch.visitCells([&](const auto& cells) {
      if (!mReduction.empty()) {
        return freeform::solveCellReduced(mSolver, cells[c], mReduction[c], ray);
      }
      return freeform::solveCell(mSolver, cells[c], ray);
    });
    addCellResult(r, mPatch.rects()[c], found);
    const uint32_t begin = mStripBegin.empty() ? 0 : mStripBegin[c], end = mStripBegin.empty() ? 0 : mStripBegin[c + 1];
    if (begin == end) {
      return;
    }
    // a strip is solved when the ray meets its box, with twice the pad for the inverse's rounding, and nears its tree
    const freeform::Vec inverse{1. / d.x, 1. / d.y, 1. / d.z};
    const bool divide = !(std::isfinite(inverse.x) && std::isfinite(inverse.y) && std::isfinite(inverse.z));
    const double inverseLengthSq = 1. / hepcad::dot(d, d);
    for (uint32_t k = begin; k < end; ++k) {
      const freeform::Box3& box = mStripBoxes[k];
      const bool meets = divide ? rayMeetsBox(o, d, minDistance, maxDistance, box, kTolerance)
                                : rayMeetsBoxInverse(o, inverse, minDistance, maxDistance, box, 2. * kTolerance);
      if (meets && rayNearStrip(k, o, d, inverseLengthSq)) {
        addCellResult(solveStrip(k, ray), mStripRects[k], found, true);
      }
    }
  }

  /// Whether the ray's line passes within a leaf capsule of edge strip \a k's tree, which holds the whole strip.
  bool rayMayMeetEdgeStrip(size_t k, const Vec3& rayOrigin, const Vec3& rayDirection) const
  {
    const freeform::Vec d = toVec(rayDirection);
    return rayNearStrip(static_cast<uint32_t>(k), toVec(rayOrigin), d, 1. / hepcad::dot(d, d));
  }

  /// The point of edge strip \a k at its own cell parameters (s, t) in [0, 1].
  Vec3 edgeStripPoint(size_t k, double s, double t) const
  {
    return fromVec(mPatch.wide() ? freeform::evaluate(mStripWideCells[k], s, t).point
                                 : freeform::evaluate(mStripCells[k], s, t).point);
  }

  /// The hits of a cell result, from the cell's own parameters to those of the face rectangle \a rect, and its graze
  /// sites, added to \a found.
  static void addCellResult(const freeform::CellResult& r, const freeform::ParamRect& rect, freeform::RayResult& found,
                            bool strip = false)
  {
    for (int k = 0; k < r.hitCount; ++k) {
      freeform::CellHit h = r.hits[k];
      h.u = rect.u0 + h.u * (rect.u1 - rect.u0);
      h.v = rect.v0 + h.v * (rect.v1 - rect.v0);
      h.strip = strip;
      found.hits.push_back(h);
    }
    found.grazes.insert(found.grazes.end(), r.sites, r.sites + r.siteCount);
  }

  /// The number of edge strips: the support surface extended past the patch's parameter domain by the band.
  size_t edgeStripCount() const { return mStripRects.size(); }

  /// The hits of the cells in \a found, merged across cells and trim-classified, and a mark per graze site.
  void appendFound(freeform::RayResult& found, const Vec3& rayDirection, double minDistance, double maxDistance,
                   std::vector<RayHit>& hits) const
  {
    appendFound(found, rayDirection, minDistance, maxDistance, hits,
                [this](const freeform::CellHit& h, RayHit& hit) { return classifyHit(h, hit); });
  }

  /// appendFound with the trim classification of each kept hit given by \a classify, which a caller may have cached.
  template <typename Classify>
  void appendFound(freeform::RayResult& found, const Vec3& rayDirection, double minDistance, double maxDistance,
                   std::vector<RayHit>& hits, Classify&& classify) const
  {
    found.finish(freeform::SolverOptions{}.grazeMerge);
    for (const freeform::GrazeSite& g : found.grazes) {
      // an undecided stretch: an ambiguous mark at its start, so containment re-aims and distances probe the solid
      // across it
      const double start = std::clamp(g.tLow, minDistance, maxDistance);
      RayHit mark;
      mark.distance = start;
      mark.normal = rayDirection;
      mark.onTrimBoundary = true;
      mark.outsideTrim = true;
      mark.grazeWidth = static_cast<float>(std::max(std::clamp(g.tHigh, minDistance, maxDistance) - start, kTolerance));
      hits.push_back(mark);
    }
    for (const freeform::CellHit& h : found.hits) {
      RayHit hit;
      if (classify(h, hit)) {
        hits.push_back(hit);
      }
    }
  }

  /// The ray hit of a crossing in face parameters; false when it lies beyond the trim's band.
  bool classifyHit(const freeform::CellHit& h, RayHit& hit) const
  {
    bool boundary = false, outside = false;
    const bool inside = curveTrimContains(mTrimOuter, mTrimInner, {h.u, h.v}, &boundary, parametricMetricOf(*this),
                                          mBoundaryTolerance, &outside);
    if (!inside && !outside) {
      return false;
    }
    hit.distance = h.t;
    hit.normal = normalAtParameters(h.u, h.v);
    hit.onTrimBoundary = boundary || outside;
    hit.outsideTrim = outside;
    return true;
  }

  /// Whether the face rectangle [u0, u1] x [v0, v1] lies beyond the trim and its band, so that the trim drops every
  /// hit in it: the trim, asked at the centre with a band of the half diagonal plus the hit band, says outside. The
  /// hit band in face parameters is the boundary tolerance over the surface's largest speed, which is taken as half
  /// the smallest of its values at the corners and the centre.
  bool rectBeyondTrim(double u0, double u1, double v0, double v1) const
  {
    const ParametricMetric metric = parametricMetricOf(*this);
    double slowest = std::numeric_limits<double>::infinity();
    for (const Vec2 at : {Vec2{u0, v0}, Vec2{u1, v0}, Vec2{u0, v1}, Vec2{u1, v1}, Vec2{0.5 * (u0 + u1), 0.5 * (v0 + v1)}}) {
      slowest = std::min(slowest, metric.maxScale(at));
    }
    if (!(slowest > kTolerance) || !std::isfinite(slowest)) {
      return false;
    }
    const double band = 2. * mBoundaryTolerance / slowest;
    const double halfDiagonal = 0.5 * std::sqrt((u1 - u0) * (u1 - u0) + (v1 - v0) * (v1 - v0));
    return classifyTrimWires(mTrimOuter, mTrimInner, Vec2{0.5 * (u0 + u1), 0.5 * (v0 + v1)}, halfDiagonal + band) ==
           WireClassification::Outside;
  }

  /// The face rectangle of cell \a c.
  const freeform::ParamRect& cellRect(size_t c) const { return mPatch.rects()[c]; }

  /// An upper bound of the squared distance to the support surface: that of a surface point found by projection.
  double distanceSqToSupport(const Vec3& point) const
  {
    double u, v;
    return project(point, u, v);
  }

  /// As above, with the face parameters of that surface point.
  double distanceSqToSupport(const Vec3& point, double& u, double& v) const { return project(point, u, v); }

  /// A lower bound: the distance to the nearest cell's control box.
  double distanceSqToPatch(const Vec3& point) const override
  {
    const freeform::Vec p = toVec(point);
    double best = std::numeric_limits<double>::max();
    for (const auto& b : mBoxes) {
      const double dx = std::max({b.lower.x - p.x, 0., p.x - b.upper.x});
      const double dy = std::max({b.lower.y - p.y, 0., p.y - b.upper.y});
      const double dz = std::max({b.lower.z - p.z, 0., p.z - b.upper.z});
      best = std::min(best, dx * dx + dy * dy + dz * dz);
    }
    return best;
  }

  Vec3 normalAt(const Vec3& point) const override
  {
    double u, v;
    project(point, u, v);
    return normalAtParameters(u, v);
  }

  void parametricMetric(const Vec2& uv, double& gUU, double& gUV, double& gVV) const override
  {
    mPatch.metric(uv, gUU, gUV, gVV);
  }

  double capacityContribution() const override { return mCapacity; }
  bool capacityIsExact() const override { return false; }

  /// Green's theorem over the trim with the u-antiderivative of the area element, by Gauss-Legendre per knot span
  /// from the middle of the trim's u range (any u-antiderivative serves: a function of v alone integrates to zero).
  double surfaceArea() const override
  {
    Vec2 lower{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    Vec2 upper{-lower.uCoord, -lower.vCoord};
    mTrimOuter.parametricBounds(lower, upper);
    std::vector<double> breaks{lower.uCoord};
    for (const auto& rect : mPatch.rects()) {
      for (const double u : {rect.u0, rect.u1}) {
        if (u > lower.uCoord && u < upper.uCoord) {
          breaks.push_back(u);
        }
      }
    }
    breaks.push_back(upper.uCoord);
    std::sort(breaks.begin(), breaks.end());
    breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());
    if (breaks.size() < 2 || !std::isfinite(breaks.front()) || !std::isfinite(breaks.back())) {
      return -1.;
    }
    static constexpr double kNodes[6] = {-0.9324695142031521, -0.6612093864662645, -0.2386191860831969,
                                         0.2386191860831969,  0.6612093864662645,  0.9324695142031521};
    static constexpr double kWeights[6] = {0.1713244923791704, 0.3607615730481386, 0.4679139345726910,
                                           0.4679139345726910, 0.3607615730481386, 0.1713244923791704};
    auto element = [&](double u, double v) {
      double gUU = 0., gUV = 0., gVV = 0.;
      parametricMetric({u, v}, gUU, gUV, gVV);
      return std::sqrt(std::max(0., gUU * gVV - gUV * gUV));
    };
    // the integral of the element along u over [from, to], split at the knots
    auto integrate = [&](double from, double to, double v) {
      double total = 0.;
      for (size_t span = 0; span + 1 < breaks.size(); ++span) {
        const double low = std::max(from, breaks[span]);
        const double high = std::min(to, breaks[span + 1]);
        if (high <= low) {
          continue;
        }
        const double half = 0.5 * (high - low);
        for (int node = 0; node < 6; ++node) {
          total += half * kWeights[node] * element(low + half * (1. + kNodes[node]), v);
        }
      }
      return total;
    };
    const double reference = 0.5 * (lower.uCoord + upper.uCoord);
    auto antiderivative = [&](double u, double v) {
      return u >= reference ? integrate(reference, u, v) : -integrate(u, reference, v);
    };
    return std::abs(integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, antiderivative));
  }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    appendCurveTrimMesh(mTrimOuter, mTrimInner, [this](double u, double v) { return pointAt(u, v); }, vertices, triangles);
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    appendCurveTrimEdges(mTrimOuter, mTrimInner, [this](double u, double v) { return pointAt(u, v); }, mSign, edges);
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const override
  {
    return sampleTrimCurveOfCurveWires(mTrimOuter, mTrimInner, index,
                                       [this](double u, double v) { return pointAt(u, v); }, count, samples);
  }

  /// (u, v) scaled by a bound on the surface's speed, and by sqrt 2 since S_u and S_v need not be orthogonal.
  double trimRepresentationLength() const override
  {
    return wiresRepresentationTolerance(mTrimOuter, mTrimInner) * mLengthScale * std::sqrt(2.);
  }
  bool scaleTrimFlatness(double factor) override { return scaleWiresFlatness(mTrimOuter, mTrimInner, factor); }

 private:
  static freeform::Vec toVec(const Vec3& p) { return {p.xCoord, p.yCoord, p.zCoord}; }
  static Vec3 fromVec(const freeform::Vec& p) { return {p.x, p.y, p.z}; }

  /// The outward unit normal at (u, v); at a pole, taken a little inside the domain.
  Vec3 normalAtParameters(double u, double v) const
  {
    freeform::SurfacePoint s = mPatch.at(u, v);
    freeform::Vec n = hepcad::cross(s.du, s.dv);
    if (hepcad::dot(n, n) < 1e-24 * (1. + hepcad::dot(s.du, s.du) + hepcad::dot(s.dv, s.dv))) {
      const auto& bu = mPatch.breaksU();
      const auto& bv = mPatch.breaksV();
      const double mu = 0.5 * (bu.front() + bu.back()), mv = 0.5 * (bv.front() + bv.back());
      s = mPatch.at(u + 1e-7 * (mu - u), v + 1e-7 * (mv - v));
      n = hepcad::cross(s.du, s.dv);
    }
    return normalized(fromVec(n) * mSign);
  }

  /// The squared distance from \a point to the face's support surface, with the parameters of the nearest point found
  /// by Gauss-Newton from the centre of each cell taken by box distance until one is farther than the best; a cell
  /// whose pieces are all farther is skipped, since it cannot hold a nearer point.
  double project(const Vec3& point, double& u, double& v) const
  {
    return mPatch.visitCells([&](const auto& cells) { return projectOn(cells, point, u, v); });
  }

  /// project() on the cells of either storage.
  template <typename Cells>
  double projectOn(const Cells& cells, const Vec3& point, double& u, double& v) const
  {
    u = mPatch.breaksU().empty() ? 0. : mPatch.breaksU().front();
    v = mPatch.breaksV().empty() ? 0. : mPatch.breaksV().front();
    if (cells.empty()) {
      return std::numeric_limits<double>::max();
    }
    const freeform::Vec p = toVec(point);
    const auto& rects = mPatch.rects();
    const std::vector<freeform::Box3>* pieces = nullptr;
    // per-thread scratch, reused so that a projection allocates nothing once warm
    static thread_local std::vector<std::tuple<double, double, size_t>> orderStore;
    auto& order = boundThreadLocal(orderStore);
    order.resize(cells.size());
    for (size_t c = 0; c < cells.size(); ++c) {
      const freeform::Box3& b = mBoxes[c];
      const freeform::Vec centre = (b.lower + b.upper) * 0.5 - p;
      // the centre orders only cells whose box holds the point, so that the break below cuts where it always did
      const double boxDistSq = boxDistanceSq(b, p);
      order[c] = {boxDistSq, boxDistSq > 0. ? 0. : hepcad::dot(centre, centre), c};
    }
    // the cells in key order, taken off a heap as they are visited: a few per point, of up to hundreds per face
    std::make_heap(order.begin(), order.end(), std::greater<>());
    double best = std::numeric_limits<double>::max();
    size_t bestCell = cells.size();
    for (auto end = order.end(); end != order.begin(); --end) {
      std::pop_heap(order.begin(), end, std::greater<>());
      const auto [boxDistSq, centreDistSq, c] = *(end - 1);
      if (boxDistSq > best) {
        break;
      }
      // the first cell always runs, so a face of one cell never needs its pieces
      if (bestCell < cells.size()) {
        pieces = pieces != nullptr ? pieces : &pieceBoxes(cells);
        double pieceDistSq = std::numeric_limits<double>::max();
        for (size_t k = kPiecesPerCell * c; k < kPiecesPerCell * (c + 1); ++k) {
          pieceDistSq = std::min(pieceDistSq, boxDistanceSq((*pieces)[k], p));
        }
        if (pieceDistSq > best) {
          continue;
        }
      }
      double s = 0.5, t = 0.5;
      for (int k = 0; k < 12; ++k) {
        const freeform::SurfacePoint e = freeform::evaluate(cells[c], s, t);
        const freeform::Vec r = p - e.point;
        const double a = hepcad::dot(e.du, e.du), bb = hepcad::dot(e.du, e.dv), cc = hepcad::dot(e.dv, e.dv);
        const double fu = hepcad::dot(e.du, r), fv = hepcad::dot(e.dv, r);
        const double det = a * cc - bb * bb;
        if (!(std::abs(det) > 0.)) {
          break;
        }
        s = std::clamp(s + (cc * fu - bb * fv) / det, 0., 1.);
        t = std::clamp(t + (a * fv - bb * fu) / det, 0., 1.);
      }
      const freeform::Vec r = p - freeform::evaluate(cells[c], s, t).point;
      const double distSq = hepcad::dot(r, r);
      if (distSq < best || (distSq == best && c < bestCell)) {
        best = distSq;
        bestCell = c;
        u = rects[c].u0 + s * (rects[c].u1 - rects[c].u0);
        v = rects[c].v0 + t * (rects[c].v1 - rects[c].v0);
      }
    }
    return best;
  }

  /// The squared distance from \a p to the box \a b, 0 inside.
  static double boxDistanceSq(const freeform::Box3& b, const freeform::Vec& p)
  {
    const double dx = std::max({b.lower.x - p.x, 0., p.x - b.upper.x});
    const double dy = std::max({b.lower.y - p.y, 0., p.y - b.upper.y});
    const double dz = std::max({b.lower.z - p.z, 0., p.z - b.upper.z});
    return dx * dx + dy * dy + dz * dz;
  }

  /// Each cell in 4 x 4 pieces, halved twice along u and twice along v.
  static constexpr int kPieceHalvings = 2;
  static constexpr size_t kPiecesPerCell = size_t(1) << (2 * kPieceHalvings);

  /// The control boxes of the pieces of every cell, grown by what the halvings may round; made once, on first use.
  template <typename Cells>
  const std::vector<freeform::Box3>& pieceBoxes(const Cells& cells) const
  {
    std::call_once(mPieces->once, [&] {
      using Cell = typename Cells::value_type;
      std::vector<freeform::Box3> out;
      out.reserve(kPiecesPerCell * cells.size());
      for (size_t c = 0; c < cells.size(); ++c) {
        const Cell& cell = cells[c];
        // the rounding of the halvings scales with the cell, not with the piece
        const freeform::Box3& whole = mBoxes[c];
        const double magnitude = std::max({std::abs(whole.lower.x), std::abs(whole.lower.y), std::abs(whole.lower.z),
                                           std::abs(whole.upper.x), std::abs(whole.upper.y), std::abs(whole.upper.z)});
        const double rounding =
          64. * std::numeric_limits<double>::epsilon() * (1. + magnitude) * (2 + 2 * kPieceHalvings);
        std::vector<Cell> pieces{cell};
        for (int axis = 0; axis < 2; ++axis) {
          for (int halving = 0; halving < kPieceHalvings; ++halving) {
            std::vector<Cell> halves;
            for (Cell piece : pieces) {
              Cell upper;
              freeform::halveInPlace(piece, axis, upper);
              halves.push_back(piece);
              halves.push_back(upper);
            }
            pieces.swap(halves);
          }
        }
        for (const Cell& piece : pieces) {
          freeform::Box3 box = freeform::controlBounds(piece);
          box.lower = {box.lower.x - rounding, box.lower.y - rounding, box.lower.z - rounding};
          box.upper = {box.upper.x + rounding, box.upper.y + rounding, box.upper.z + rounding};
          out.push_back(box);
        }
      }
      mPieces->boxes = std::move(out);
    });
    return mPieces->boxes;
  }

  /// Whether the ray meets a box grown by \a pad within [t0, t1].
  static bool rayMeetsBox(const freeform::Vec& o, const freeform::Vec& d, double t0, double t1,
                          const freeform::Box3& b, double pad)
  {
    const double oo[3] = {o.x, o.y, o.z}, dd[3] = {d.x, d.y, d.z};
    const double lo[3] = {b.lower.x - pad, b.lower.y - pad, b.lower.z - pad};
    const double hi[3] = {b.upper.x + pad, b.upper.y + pad, b.upper.z + pad};
    for (int k = 0; k < 3; ++k) {
      if (dd[k] == 0.) {
        if (oo[k] < lo[k] || oo[k] > hi[k]) {
          return false;
        }
        continue;
      }
      double a = (lo[k] - oo[k]) / dd[k], c = (hi[k] - oo[k]) / dd[k];
      if (a > c) {
        std::swap(a, c);
      }
      t0 = std::max(t0, a);
      t1 = std::min(t1, c);
    }
    return t0 <= t1;
  }

  /// rayMeetsBox for a direction given by its finite componentwise inverse \a inverse.
  static bool rayMeetsBoxInverse(const freeform::Vec& o, const freeform::Vec& inverse, double t0, double t1,
                                 const freeform::Box3& b, double pad)
  {
    const double ax = (b.lower.x - pad - o.x) * inverse.x, cx = (b.upper.x + pad - o.x) * inverse.x;
    const double ay = (b.lower.y - pad - o.y) * inverse.y, cy = (b.upper.y + pad - o.y) * inverse.y;
    const double az = (b.lower.z - pad - o.z) * inverse.z, cz = (b.upper.z + pad - o.z) * inverse.z;
    t0 = std::max(std::max(t0, std::min(ax, cx)), std::max(std::min(ay, cy), std::min(az, cz)));
    t1 = std::min(std::min(t1, std::max(ax, cx)), std::min(std::max(ay, cy), std::max(az, cz)));
    return t0 <= t1;
  }

  /// Whether the line through \a o along \a d passes within a leaf capsule of edge strip \a k's tree.
  bool rayNearStrip(uint32_t k, const freeform::Vec& o, const freeform::Vec& d, double inverseLengthSq) const
  {
    uint32_t stack[kStripTreeDepth + 2];
    int top = 0;
    stack[top++] = mStripRoots[k];
    while (top > 0) {
      const freeform::StripNode& n = mStripNodes[stack[--top]];
      // p + s g, s in [0, 1], is the segment's offset from the line, across it
      const freeform::Vec w = n.a - o;
      const freeform::Vec p = w - d * (hepcad::dot(w, d) * inverseLengthSq);
      const freeform::Vec g = n.d - d * (hepcad::dot(n.d, d) * inverseLengthSq);
      const double pp = hepcad::dot(p, p), pg = hepcad::dot(p, g), gg = hepcad::dot(g, g);
      // the nearest offset is at s = 0, at s = 1, or between: compared with rr without a division
      const bool near = pg >= 0. ? pp <= n.rr : (-pg >= gg ? pp + 2. * pg + gg <= n.rr : (pp - n.rr) * gg <= pg * pg);
      if (!near) {
        continue;
      }
      if (n.child == 0) {
        return true;
      }
      stack[top++] = n.child;
      stack[top++] = n.child + 1;
    }
    return false;
  }

  void boundaryToleranceChanged() override { buildEdgeStrips(); }

  /// The deepest level of a strip's capsule tree.
  static constexpr int kStripTreeDepth = 5;

  /// The capsule tree of an edge strip running along its cell parameter \a axis (0 for u, 1 for v).
  template <class Cell>
  void buildStripTree(const Cell& strip, int axis)
  {
    // the capsule of the stretch [a0, a1] along the axis; returns its radius and length
    const auto capsule = [&](double a0, double a1, freeform::StripNode& node) {
      const Cell piece =
        axis == 0 ? freeform::extract(strip, a0, a1, 0., 1.) : freeform::extract(strip, 0., 1., a0, a1);
      node.a = (axis == 0 ? freeform::evaluate(piece, 0., 0.5) : freeform::evaluate(piece, 0.5, 0.)).point;
      node.d = (axis == 0 ? freeform::evaluate(piece, 1., 0.5) : freeform::evaluate(piece, 0.5, 1.)).point - node.a;
      const double dd = hepcad::dot(node.d, node.d);
      double far = 0.;
      for (int i = 0; i <= piece.degreeU; ++i) {
        for (int j = 0; j <= piece.degreeV; ++j) {
          const freeform::Vec w = freeform::controlPoint(piece, i, j) - node.a;
          const double s = dd > 0. ? std::clamp(hepcad::dot(w, node.d) / dd, 0., 1.) : 0.;
          const freeform::Vec x = w - node.d * s;
          far = std::max(far, hepcad::dot(x, x));
        }
      }
      const double r = std::sqrt(far) * (1. + 1.e-9) + kTolerance;
      node.rr = r * r;
      return std::pair<double, double>{r, std::sqrt(dd)};
    };
    struct Stretch {
      uint32_t node;
      double a0, a1;
      int depth;
    };
    std::vector<Stretch> todo{{static_cast<uint32_t>(mStripNodes.size()), 0., 1., 0}};
    mStripRoots.push_back(todo.back().node);
    mStripNodes.emplace_back();
    while (!todo.empty()) {
      const Stretch t = todo.back();
      todo.pop_back();
      freeform::StripNode node;
      const auto [r, length] = capsule(t.a0, t.a1, node);
      // halved until about as thin as the strip, or thin against its length
      if (t.depth < kStripTreeDepth && r > 3. * mBoundaryTolerance + kTolerance && r > 0.01 * length) {
        node.child = static_cast<uint32_t>(mStripNodes.size());
        mStripNodes.emplace_back();
        mStripNodes.emplace_back();
        const double middle = 0.5 * (t.a0 + t.a1);
        todo.push_back({node.child, t.a0, middle, t.depth + 1});
        todo.push_back({node.child + 1, middle, t.a1, t.depth + 1});
      }
      mStripNodes[t.node] = node;
    }
  }

  /// The crossings of edge strip \a k with the ray.
  freeform::CellResult solveStrip(uint32_t k, const freeform::RayQuery& ray) const
  {
    return mPatch.wide() ? freeform::solveCell(mSolver, mStripWideCells[k], ray)
                         : freeform::solveCell(mSolver, mStripCells[k], ray);
  }

  /// The edge strips of the cells on the patch boundary: where the trim's band reaches past the parameter domain, the
  /// support surface continued by twice the band, so that a crossing there is a band hit and not lost.
  void buildEdgeStrips()
  {
    mStripCells.clear();
    mStripWideCells.clear();
    mStripRects.clear();
    mStripBoxes.clear();
    mStripNodes.clear();
    mStripRoots.clear();
    mStripBegin.assign(mPatch.cellCount() + 1, 0);
    if (!(mBoundaryTolerance > kTolerance) || mPatch.cellCount() == 0) {
      return; // no band or no patch yet
    }
    const auto& rects = mPatch.rects();
    const double uLow = mPatch.breaksU().front(), uHigh = mPatch.breaksU().back();
    const double vLow = mPatch.breaksV().front(), vHigh = mPatch.breaksV().back();
    const double width = 2. * mBoundaryTolerance;
    // a patch closed across a direction continues on its other side, so it gets no strips across it
    const auto closed = [&](int axis) {
      for (int k = 0; k <= 8; ++k) {
        const double u = uLow + (uHigh - uLow) * k / 8., v = vLow + (vHigh - vLow) * k / 8.;
        const freeform::Vec a = axis == 0 ? mPatch.at(uLow, v).point : mPatch.at(u, vLow).point;
        const freeform::Vec b = axis == 0 ? mPatch.at(uHigh, v).point : mPatch.at(u, vHigh).point;
        if (hepcad::dot(a - b, a - b) > mBoundaryTolerance * mBoundaryTolerance) {
          return false;
        }
      }
      return true;
    };
    const bool closedU = closed(0), closedV = closed(1);
    mPatch.visitCells([&](const auto& cells) {
      using Cell = std::decay_t<decltype(cells[0])>;
      std::vector<Cell> strips;
      for (size_t c = 0; c < cells.size(); ++c) {
        mStripBegin[c] = static_cast<uint32_t>(mStripRects.size());
        const Cell& cell = cells[c];
        const freeform::ParamRect& r = rects[c];
        // the cell parameter that continues the surface by the width across the side at s (axis 0) or t = edge
        const auto reach = [&](int axis, double edge) {
          double slowest = std::numeric_limits<double>::infinity(), fastest = 0., extent = 0.;
          freeform::Vec first{};
          for (int k = 0; k <= 4; ++k) {
            const double along = 0.25 * k;
            const freeform::SurfacePoint e =
              axis == 0 ? freeform::evaluate(cell, edge, along) : freeform::evaluate(cell, along, edge);
            first = k == 0 ? e.point : first;
            extent = std::max(extent, std::sqrt(hepcad::dot(e.point - first, e.point - first)));
            const double speed = std::sqrt(hepcad::dot(axis == 0 ? e.du : e.dv, axis == 0 ? e.du : e.dv));
            slowest = std::min(slowest, speed);
            fastest = std::max(fastest, speed);
          }
          // an edge collapsed to a pole continues into the surface on its other side: no strip
          if (extent <= mBoundaryTolerance) {
            return 0.;
          }
          const double speed = std::max(slowest, 0.1 * fastest);
          return speed > 0. && std::isfinite(speed) ? std::min(width / speed, 0.25) : 0.;
        };
        const double left = r.u0 == uLow && !closedU ? reach(0, 0.) : 0.;
        const double right = r.u1 == uHigh && !closedU ? reach(0, 1.) : 0.;
        const double below = r.v0 == vLow && !closedV ? reach(1, 0.) : 0.;
        const double above = r.v1 == vHigh && !closedV ? reach(1, 1.) : 0.;
        const double du = r.u1 - r.u0, dv = r.v1 - r.v0;
        // a strip runs along cell parameter axis (0 for u, 1 for v)
        const auto add = [&](double s0, double s1, double t0, double t1, int axis) {
          if (!(s1 > s0) || !(t1 > t0)) {
            return;
          }
          const freeform::ParamRect face{r.u0 + s0 * du, r.u0 + s1 * du, r.v0 + t0 * dv, r.v0 + t1 * dv};
          if (rectBeyondTrim(face.u0, face.u1, face.v0, face.v1)) {
            return;
          }
          // widened to hold the strip first, since a restriction ending at 0 cannot be split at its end
          const double su = std::min(s0, 0.), eu = std::max(s1, 1.), sv = std::min(t0, 0.), ev = std::max(t1, 1.);
          const Cell strip = freeform::extract(freeform::extract(cell, su, eu, sv, ev), (s0 - su) / (eu - su),
                                               (s1 - su) / (eu - su), (t0 - sv) / (ev - sv), (t1 - sv) / (ev - sv));
          if (freeform::isValid(strip)) {
            strips.push_back(strip);
            mStripRects.push_back(face);
            mStripBoxes.push_back(freeform::controlBounds(strip));
            buildStripTree(strip, axis);
          }
        };
        add(-left, 0., 0., 1., 1);
        add(1., 1. + right, 0., 1., 1);
        // the strips across v also cover the corners
        add(-left, 1. + right, -below, 0., 0);
        add(-left, 1. + right, 1., 1. + above, 0);
      }
      mStripBegin[cells.size()] = static_cast<uint32_t>(mStripRects.size());
      if constexpr (std::is_same_v<Cell, freeform::WideBezierCell>) {
        mStripWideCells = std::move(strips);
      } else {
        mStripCells = std::move(strips);
      }
    });
  }

  freeform::BSplinePatch mPatch;
  std::vector<freeform::CellReduction> mReduction; ///< per cell, empty when no cell is reducible
  std::vector<freeform::BezierCell> mStripCells;   ///< the edge strips, narrow
  std::vector<freeform::WideBezierCell> mStripWideCells; ///< or wide
  std::vector<freeform::ParamRect> mStripRects;    ///< each strip's face rectangle, past the domain
  std::vector<freeform::Box3> mStripBoxes;         ///< each strip's control box
  std::vector<freeform::StripNode> mStripNodes;    ///< the strips' capsule trees
  std::vector<uint32_t> mStripRoots;               ///< each strip's root node
  std::vector<uint32_t> mStripBegin;               ///< the strips of cell c are [mStripBegin[c], mStripBegin[c + 1])
  std::vector<freeform::Box3> mBoxes;
  /// The piece boxes of projectOn, made once and shared by copies.
  struct PieceBoxes {
    std::once_flag once;
    std::vector<freeform::Box3> boxes;
  };
  std::shared_ptr<PieceBoxes> mPieces = std::make_shared<PieceBoxes>();
  CurveWire mTrimOuter;
  std::vector<CurveWire> mTrimInner;
  double mSign = 1.;
  double mCapacity = 0.;
  double mLengthScale = 1.;
  freeform::CellSolverKind mSolver = freeform::CellSolverKind::Krawczyk;
};

} // namespace hepcad::surface

#endif
