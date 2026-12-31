// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Triangle pairs of a mesh that intersect each other, found through a BVH; no dependency on the hybrid solid.
#ifndef HEPCAD_CORE_MESHCROSSINGS_H
#define HEPCAD_CORE_MESHCROSSINGS_H

#include "hepcad/core/Acceleration.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace hepcad::meshcheck
{

using Point = std::array<double, 3>;
using Triangle = std::array<int, 3>;

namespace detail
{
inline Point sub(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline double dot(const Point& a, const Point& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline Point cross(const Point& a, const Point& b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/// Sign of the volume of (a, b, c, d): which side of the plane abc the point d lies on, 0 on it.
inline int orient(const Point& a, const Point& b, const Point& c, const Point& d)
{
  const double volume = dot(cross(sub(b, a), sub(c, a)), sub(d, a));
  return (volume > 0.) - (volume < 0.);
}

/// Sign of the area of (a, b, c) in 2D.
inline int orient2(const std::array<double, 2>& a, const std::array<double, 2>& b, const std::array<double, 2>& c)
{
  const double area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
  return (area > 0.) - (area < 0.);
}

/// Whether segments ab and cd meet in 2D, touching included.
inline bool segments2(const std::array<double, 2>& a, const std::array<double, 2>& b, const std::array<double, 2>& c,
                      const std::array<double, 2>& d)
{
  const int k1 = orient2(a, b, c), k2 = orient2(a, b, d), k3 = orient2(c, d, a), k4 = orient2(c, d, b);
  if (k1 * k2 < 0 && k3 * k4 < 0) {
    return true;
  }
  auto onSegment = [](const std::array<double, 2>& p, const std::array<double, 2>& q, const std::array<double, 2>& r) {
    return std::min(p[0], q[0]) <= r[0] && r[0] <= std::max(p[0], q[0]) && std::min(p[1], q[1]) <= r[1] &&
           r[1] <= std::max(p[1], q[1]);
  };
  return (k1 == 0 && onSegment(a, b, c)) || (k2 == 0 && onSegment(a, b, d)) || (k3 == 0 && onSegment(c, d, a)) ||
         (k4 == 0 && onSegment(c, d, b));
}

/// Whether point p lies in triangle abc in 2D, borders included.
inline bool inside2(const std::array<double, 2>& p, const std::array<double, 2>& a, const std::array<double, 2>& b,
                    const std::array<double, 2>& c)
{
  const int s1 = orient2(a, b, p), s2 = orient2(b, c, p), s3 = orient2(c, a, p);
  return (s1 >= 0 && s2 >= 0 && s3 >= 0) || (s1 <= 0 && s2 <= 0 && s3 <= 0);
}

/// Two coplanar triangles, projected on the plane where their normal is largest: whether they overlap.
inline bool coplanarOverlap(const Point* a, const Point* b)
{
  const Point n = cross(sub(a[1], a[0]), sub(a[2], a[0]));
  int drop = 0;
  for (int k = 1; k < 3; ++k) {
    if (std::abs(n[k]) > std::abs(n[drop])) {
      drop = k;
    }
  }
  const int u = (drop + 1) % 3, v = (drop + 2) % 3;
  std::array<std::array<double, 2>, 3> p, q;
  for (int k = 0; k < 3; ++k) {
    p[k] = {a[k][u], a[k][v]};
    q[k] = {b[k][u], b[k][v]};
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      if (segments2(p[i], p[(i + 1) % 3], q[j], q[(j + 1) % 3])) {
        return true;
      }
    }
  }
  return inside2(p[0], q[0], q[1], q[2]) || inside2(q[0], p[0], p[1], p[2]);
}

/// Whether segment pq meets triangle abc, which is not coplanar with it; touching included.
inline bool segmentTriangle(const Point& p, const Point& q, const Point& a, const Point& b, const Point& c)
{
  const int sp = orient(a, b, c, p), sq = orient(a, b, c, q);
  if (sp * sq > 0 || (sp == 0 && sq == 0)) {
    return false;
  }
  const int s1 = orient(p, q, a, b), s2 = orient(p, q, b, c), s3 = orient(p, q, c, a);
  return (s1 >= 0 && s2 >= 0 && s3 >= 0) || (s1 <= 0 && s2 <= 0 && s3 <= 0);
}
} // namespace detail

/// Whether triangles a and b intersect, touching included; orientation tests in double, coplanar pairs in 2D.
inline bool trianglesIntersect(const Point* a, const Point* b)
{
  // separated by the plane of either: all corners of one strictly on one side of the other
  int above = 0, below = 0;
  for (int k = 0; k < 3; ++k) {
    const int s = detail::orient(a[0], a[1], a[2], b[k]);
    above += s > 0;
    below += s < 0;
  }
  if (above == 3 || below == 3) {
    return false;
  }
  if (above == 0 && below == 0) {
    return detail::coplanarOverlap(a, b);
  }
  for (int k = 0; k < 3; ++k) {
    if (detail::segmentTriangle(a[k], a[(k + 1) % 3], b[0], b[1], b[2]) ||
        detail::segmentTriangle(b[k], b[(k + 1) % 3], a[0], a[1], a[2])) {
      return true;
    }
  }
  return false;
}

/// How findCrossings picks the pairs it tests.
struct CrossingSearch {
  bool samePositionShares = false; ///< a corner position shared, as in a triangle soup, counts as a shared vertex
  bool boxesOverlap = false;       ///< test only pairs whose own boxes overlap, not every pair of a BVH leaf
};

/// The pairs (i < j) of triangles that intersect. Pairs sharing a vertex index are not tested: in a welded mesh they
/// touch by construction. A box-overlap walk of a BVH over the triangles finds the candidates. Without
/// search.boxesOverlap every pair of a leaf the walk reaches is tested, so nearly coplanar slivers apart from each
/// other can count by the rounding of the orientation tests.
inline std::vector<std::pair<int, int>> findCrossings(const std::vector<Point>& vertices,
                                                      const std::vector<Triangle>& triangles, CrossingSearch search = {})
{
  std::vector<std::pair<int, int>> crossings;
  if (triangles.empty()) {
    return crossings;
  }
  // the vertex each index stands for: itself, or the first vertex at its position
  std::vector<int> corner(vertices.size());
  std::map<Point, int> first;
  for (size_t v = 0; v < vertices.size(); ++v) {
    corner[v] = search.samePositionShares ? first.try_emplace(vertices[v], int(v)).first->second : int(v);
  }
  std::vector<bvh2::BBox> boxes;
  std::vector<bvh2::Vec3f> centers;
  boxes.reserve(triangles.size());
  for (const auto& t : triangles) {
    bvh2::BBox box;
    for (int k = 0; k < 3; ++k) {
      double lower = std::numeric_limits<double>::max(), upper = -std::numeric_limits<double>::max();
      for (int corner : t) {
        lower = std::min(lower, vertices[corner][k]);
        upper = std::max(upper, vertices[corner][k]);
      }
      box.min[k] = std::nextafterf(float(lower), -std::numeric_limits<float>::infinity());
      box.max[k] = std::nextafterf(float(upper), std::numeric_limits<float>::infinity());
    }
    boxes.push_back(box);
    centers.push_back(box.get_center());
  }
  const accel::Bvh2Backend tree(boxes, centers);
  const auto& bvh = tree.bvh();
  std::vector<size_t> stack;
  for (size_t i = 0; i < triangles.size(); ++i) {
    const bvh2::BBox& query = boxes[i];
    const Point a[3] = {vertices[triangles[i][0]], vertices[triangles[i][1]], vertices[triangles[i][2]]};
    stack.assign(1, 0);
    while (!stack.empty()) {
      const auto& node = bvh.nodes[stack.back()];
      stack.pop_back();
      const auto box = node.get_bbox();
      bool overlap = true;
      for (int k = 0; k < 3; ++k) {
        overlap = overlap && box.min[k] <= query.max[k] && query.min[k] <= box.max[k];
      }
      if (!overlap) {
        continue;
      }
      if (node.is_leaf()) {
        for (size_t index = node.index.first_id(); index < node.index.first_id() + node.index.prim_count(); ++index) {
          const size_t j = bvh.prim_ids[index];
          if (j <= i) {
            continue;
          }
          if (search.boxesOverlap) {
            const bvh2::BBox& other = boxes[j];
            bool apart = false;
            for (int k = 0; k < 3; ++k) {
              apart = apart || other.min[k] > query.max[k] || query.min[k] > other.max[k];
            }
            if (apart) {
              continue;
            }
          }
          const auto& ti = triangles[i];
          const auto& tj = triangles[j];
          bool shared = false;
          for (int p : ti) {
            const int c = corner[p];
            shared = shared || c == corner[tj[0]] || c == corner[tj[1]] || c == corner[tj[2]];
          }
          const Point b[3] = {vertices[tj[0]], vertices[tj[1]], vertices[tj[2]]};
          if (!shared && trianglesIntersect(a, b)) {
            crossings.emplace_back(int(i), int(j));
          }
        }
      } else {
        stack.push_back(node.index.first_id());
        stack.push_back(node.index.first_id() + 1);
      }
    }
  }
  return crossings;
}

} // namespace hepcad::meshcheck

#endif
