// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The Bézier cells under each mesh triangle of a free-form face, with a certified distance bound per triangle.
#ifndef HEPCAD_CORE_FREEFORM_TRIANGLECOVER_H
#define HEPCAD_CORE_FREEFORM_TRIANGLECOVER_H

#include "hepcad/core/MeshKernels.h"
#include "hepcad/core/freeform/BezierCell.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <unordered_map>
#include <vector>

namespace hepcad::freeform
{

/// One mesh triangle of the face.
struct CoverTriangle {
  Vec a, b, c;
};

/// How finely the cells are cut.
struct CoverOptions {
  double target = 0.;   ///< a piece is assigned to a triangle when all its control points lie within this, cm
  int maxHalvings = 24; ///< halvings per side of a cell before a piece that is still unassigned falls back
  /// A piece whose control box has a diagonal below this times the target is not halved again.
  double smallest = 0.25;
  long maxPieces = 1L << 16; ///< pieces per cell; a cell that needs more becomes one fallback box, its control box
  int maxFallback = 32;      ///< fallback pieces per cell; a cell with more becomes one fallback box

  /// Whether the piece over the cell parameters [s0, s1] x [t0, t1] of cell \a cell lies wholly beyond the face and
  /// its trim band, so that no hit of it counts; such a piece is dropped. Unset: no piece is.
  std::function<bool(uint32_t cell, double s0, double s1, double t0, double t1)> beyondFace;
};

/// A piece of a cell that no triangle bounds within the target: its control box.
struct FallbackBox {
  uint32_t cell = 0;
  Box3 box;
};

/// Per triangle its epsilon and its cells (CSR), and the fallback boxes.
struct TriangleCover {
  std::vector<double> epsilon;  ///< per triangle: every point of its pieces lies within this of it, cm
  std::vector<uint32_t> offset; ///< per triangle and one past the last: its cells are cells[offset[t], offset[t+1])
  std::vector<uint32_t> cells;  ///< cell indices, sorted and unique per triangle
  std::vector<FallbackBox> fallback;
  long pieces = 0;  ///< pieces assigned to a triangle
  long dropped = 0; ///< pieces dropped as beyond the face
};

namespace detail
{
/// Triangles binned by their boxes grown by the target, on a uniform grid of at most 64 bins per axis.
class TriangleGrid
{
 public:
  TriangleGrid(const std::vector<CoverTriangle>& triangles, double grow) : mTriangles(triangles)
  {
    mLower = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
              std::numeric_limits<double>::max()};
    Vec upper{-mLower.x, -mLower.y, -mLower.z};
    double meanEdge = 0.;
    mBoxes.reserve(triangles.size());
    for (const auto& t : triangles) {
      Box3 b{{std::min({t.a.x, t.b.x, t.c.x}) - grow, std::min({t.a.y, t.b.y, t.c.y}) - grow,
              std::min({t.a.z, t.b.z, t.c.z}) - grow},
             {std::max({t.a.x, t.b.x, t.c.x}) + grow, std::max({t.a.y, t.b.y, t.c.y}) + grow,
              std::max({t.a.z, t.b.z, t.c.z}) + grow}};
      mBoxes.push_back(b);
      mLower = {std::min(mLower.x, b.lower.x), std::min(mLower.y, b.lower.y), std::min(mLower.z, b.lower.z)};
      upper = {std::max(upper.x, b.upper.x), std::max(upper.y, b.upper.y), std::max(upper.z, b.upper.z)};
      meanEdge += std::max({b.upper.x - b.lower.x, b.upper.y - b.lower.y, b.upper.z - b.lower.z});
    }
    if (triangles.empty()) {
      return;
    }
    meanEdge /= double(triangles.size());
    const double extent[3] = {upper.x - mLower.x, upper.y - mLower.y, upper.z - mLower.z};
    for (int k = 0; k < 3; ++k) {
      mCount[k] = std::clamp(int(extent[k] / std::max(meanEdge, 1e-300)) + 1, 1, 64);
      mStep[k] = std::max(extent[k] / mCount[k], 1e-300);
    }
    for (size_t t = 0; t < mBoxes.size(); ++t) {
      int lo[3], hi[3];
      range(mBoxes[t], lo, hi);
      for (int i = lo[0]; i <= hi[0]; ++i) {
        for (int j = lo[1]; j <= hi[1]; ++j) {
          for (int k = lo[2]; k <= hi[2]; ++k) {
            mBins[key(i, j, k)].push_back(uint32_t(t));
          }
        }
      }
    }
  }

  /// The triangles whose grown box meets \a box, each once.
  void query(const Box3& box, std::vector<uint32_t>& out)
  {
    out.clear();
    if (mBoxes.empty()) {
      return;
    }
    ++mEpoch;
    mStamp.resize(mBoxes.size(), 0);
    int lo[3], hi[3];
    range(box, lo, hi);
    for (int i = lo[0]; i <= hi[0]; ++i) {
      for (int j = lo[1]; j <= hi[1]; ++j) {
        for (int k = lo[2]; k <= hi[2]; ++k) {
          const auto found = mBins.find(key(i, j, k));
          if (found == mBins.end()) {
            continue;
          }
          for (uint32_t t : found->second) {
            const Box3& b = mBoxes[t];
            if (mStamp[t] == mEpoch || b.lower.x > box.upper.x || b.upper.x < box.lower.x ||
                b.lower.y > box.upper.y || b.upper.y < box.lower.y || b.lower.z > box.upper.z ||
                b.upper.z < box.lower.z) {
              continue;
            }
            mStamp[t] = mEpoch;
            out.push_back(t);
          }
        }
      }
    }
  }

 private:
  void range(const Box3& b, int* lo, int* hi) const
  {
    const double l[3] = {b.lower.x - mLower.x, b.lower.y - mLower.y, b.lower.z - mLower.z};
    const double u[3] = {b.upper.x - mLower.x, b.upper.y - mLower.y, b.upper.z - mLower.z};
    // clamped in double before the cast, so that a box far beyond the grid (or not finite) cannot overflow the int
    auto bin = [&](double x, int k) { return int(std::fmin(std::fmax(std::floor(x / mStep[k]), 0.), mCount[k] - 1.)); };
    for (int k = 0; k < 3; ++k) {
      lo[k] = bin(l[k], k);
      hi[k] = bin(u[k], k);
    }
  }
  uint64_t key(int i, int j, int k) const { return (uint64_t(i) * 64 + uint64_t(j)) * 64 + uint64_t(k); }

  const std::vector<CoverTriangle>& mTriangles;
  std::vector<Box3> mBoxes;
  Vec mLower{};
  int mCount[3] = {1, 1, 1};
  double mStep[3] = {1., 1., 1.};
  std::unordered_map<uint64_t, std::vector<uint32_t>> mBins;
  std::vector<uint64_t> mStamp;
  uint64_t mEpoch = 0;
};

/// The length of a piece's control net along u (axis 0) or v, the longest row.
template <int O>
inline double netLength(const BezierCellT<O>& c, int axis)
{
  double longest = 0.;
  const int rows = axis == 0 ? c.degreeV : c.degreeU;
  const int steps = axis == 0 ? c.degreeU : c.degreeV;
  for (int r = 0; r <= rows; ++r) {
    double length = 0.;
    for (int s = 0; s < steps; ++s) {
      const Vec d = axis == 0 ? controlPoint(c, s + 1, r) - controlPoint(c, s, r)
                              : controlPoint(c, r, s + 1) - controlPoint(c, r, s);
      length += std::sqrt(hepcad::dot(d, d));
    }
    longest = std::max(longest, length);
  }
  return longest;
}
} // namespace detail

/// Cuts each cell into pieces until every piece has a triangle within options.target of all its control points, and
/// assigns it to the triangle with the smallest such bound; a piece still unassigned after options.maxHalvings
/// halvings per side, or once it is smaller than options.smallest times the target, becomes a fallback box, and one
/// that options.beyondFace puts beyond the face is dropped. A rational piece with
/// positive weights lies in the hull of its control points and the distance to a triangle is convex, so every point
/// of a piece lies within its bound of its triangle; the bounds and boxes are widened by the rounding of the halvings.
template <int O>
inline TriangleCover coverCells(const std::vector<BezierCellT<O>>& cells, const std::vector<CoverTriangle>& triangles,
                                const CoverOptions& options)
{
  TriangleCover out;
  out.epsilon.assign(triangles.size(), 0.);
  std::vector<std::vector<uint32_t>> lists(triangles.size());
  detail::TriangleGrid grid(triangles, options.target);
  struct Piece {
    BezierCellT<O> cell;
    int halvingsU = 0;
    int halvingsV = 0;
    double s0 = 0., s1 = 1., t0 = 0., t1 = 1.; ///< the piece's rectangle in the cell's parameters
  };
  std::vector<Piece> stack;
  std::vector<uint32_t> candidates;
  Vec points[O * O];
  std::vector<uint32_t> assigned;
  std::vector<double> assignedBound;
  std::vector<FallbackBox> fallback;
  for (size_t c = 0; c < cells.size(); ++c) {
    stack.clear();
    stack.push_back({cells[c], 0, 0});
    assigned.clear();
    assignedBound.clear();
    fallback.clear();
    long processed = 0;
    long dropped = 0;
    bool wholeCell = false;
    while (!stack.empty()) {
      if (++processed > options.maxPieces || int(fallback.size()) > options.maxFallback) {
        wholeCell = true;
        break;
      }
      Piece piece = stack.back();
      stack.pop_back();
      if (options.beyondFace && options.beyondFace(uint32_t(c), piece.s0, piece.s1, piece.t0, piece.t1)) {
        ++dropped;
        continue;
      }
      const BezierCellT<O>& cell = piece.cell;
      int count = 0;
      double magnitude = 0.;
      for (int i = 0; i <= cell.degreeU; ++i) {
        for (int j = 0; j <= cell.degreeV; ++j) {
          points[count] = controlPoint(cell, i, j);
          magnitude = std::max({magnitude, std::abs(points[count].x), std::abs(points[count].y),
                                std::abs(points[count].z)});
          ++count;
        }
      }
      // what the halvings, the division by the weights and the distance may have lost
      const double rounding =
        64. * std::numeric_limits<double>::epsilon() * (1. + magnitude) * (2 + piece.halvingsU + piece.halvingsV);
      Box3 box = controlBounds(cell);
      box.lower = {box.lower.x - rounding, box.lower.y - rounding, box.lower.z - rounding};
      box.upper = {box.upper.x + rounding, box.upper.y + rounding, box.upper.z + rounding};
      grid.query(box, candidates);
      double best = std::numeric_limits<double>::infinity();
      uint32_t bestTriangle = 0;
      for (uint32_t t : candidates) {
        const CoverTriangle& tri = triangles[t];
        double worstSq = 0.;
        const double bestSq = best * best;
        for (int k = 0; k < count && worstSq < bestSq; ++k) {
          worstSq = std::max(worstSq, hepcad::mesh::detail::pointTriangleDistSq(points[k], tri.a, tri.b, tri.c));
        }
        if (worstSq < bestSq || (worstSq == bestSq && t < bestTriangle)) {
          best = std::sqrt(worstSq);
          bestTriangle = t;
        }
      }
      best += rounding;
      if (best <= options.target) {
        assigned.push_back(bestTriangle);
        assignedBound.push_back(best);
        continue;
      }
      const bool canU = piece.halvingsU < options.maxHalvings, canV = piece.halvingsV < options.maxHalvings;
      const Vec diagonal = box.upper - box.lower;
      // without a triangle near, only the beyond test can still drop part of the piece
      if ((!canU && !canV) || std::sqrt(hepcad::dot(diagonal, diagonal)) < options.smallest * options.target ||
          (candidates.empty() && !options.beyondFace)) {
        fallback.push_back({uint32_t(c), box});
        continue;
      }
      const int axis = !canV || (canU && detail::netLength(cell, 0) >= detail::netLength(cell, 1)) ? 0 : 1;
      Piece upper = piece;
      halveInPlace(piece.cell, axis, upper.cell);
      if (axis == 0) {
        ++piece.halvingsU;
        ++upper.halvingsU;
        piece.s1 = upper.s0 = 0.5 * (piece.s0 + piece.s1);
      } else {
        ++piece.halvingsV;
        ++upper.halvingsV;
        piece.t1 = upper.t0 = 0.5 * (piece.t0 + piece.t1);
      }
      stack.push_back(piece);
      stack.push_back(upper);
    }
    if (wholeCell) {
      // certification gave up on this cell: its control box, as the exact solid's cover
      out.fallback.push_back({uint32_t(c), controlBounds(cells[c])});
      continue;
    }
    for (size_t k = 0; k < assigned.size(); ++k) {
      out.epsilon[assigned[k]] = std::max(out.epsilon[assigned[k]], assignedBound[k]);
      lists[assigned[k]].push_back(uint32_t(c));
    }
    out.pieces += long(assigned.size());
    out.dropped += dropped;
    out.fallback.insert(out.fallback.end(), fallback.begin(), fallback.end());
  }
  out.offset.assign(1, 0);
  for (auto& list : lists) {
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
    out.cells.insert(out.cells.end(), list.begin(), list.end());
    out.offset.push_back(uint32_t(out.cells.size()));
  }
  return out;
}

} // namespace hepcad::freeform

#endif
