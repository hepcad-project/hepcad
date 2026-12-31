// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The acceleration interface: the three traversals every kernel walk is made of, over a bvh v2 backend.
#ifndef HEPCAD_CORE_ACCELERATION_H
#define HEPCAD_CORE_ACCELERATION_H

#include "hepcad/core/Bvh2Extra.h"
#include "hepcad/core/ThreadLocal.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace hepcad::accel
{

/// How a backend is built: at most this many primitives per leaf, 0 for the builder's default.
struct BuildOptions {
  size_t maxLeafSize = 0;
};

/// A BVH over primitive boxes, built once with bvh v2's high-quality builder; primitives are their box's index.
class Bvh2Backend
{
 public:
  Bvh2Backend() = default;
  Bvh2Backend(const std::vector<bvh2::BBox>& boxes, const std::vector<bvh2::Vec3f>& centers, BuildOptions options = {})
  {
    if (boxes.empty()) {
      return;
    }
    typename bvh::v2::DefaultBuilder<bvh2::Node>::Config config;
    config.quality = bvh::v2::DefaultBuilder<bvh2::Node>::Quality::High;
    if (options.maxLeafSize > 0) {
      config.max_leaf_size = options.maxLeafSize;
    }
    mBvh = bvh::v2::DefaultBuilder<bvh2::Node>::build(boxes, centers, config);
  }

  bool empty() const { return mBvh.nodes.empty(); }
  bvh2::BBox rootBox() const { return mBvh.get_root().get_bbox(); }
  const bvh2::Bvh& bvh() const { return mBvh; }

 private:
  bvh2::Bvh mBvh;
};

namespace detail
{
template <typename S>
struct SafetyItem {
  size_t node;
  S lowerBoundSq;
};

/// Per-thread stacks, one per traversal kind, so that traversals of different kinds may nest.
inline thread_local bvh::v2::GrowingStack<bvh2::Bvh::Index> gRayStack;
inline thread_local std::vector<size_t> gContainingStack;
template <typename S>
std::vector<SafetyItem<S>>& safetyStack()
{
  static thread_local std::vector<SafetyItem<S>> stack;
  return stack;
}
} // namespace detail

/// Where a BVH stores its boxes: relative to \a centre, each grown by \a pad on top of its own pad. With E the largest
/// coordinate in the frame, a point rounds to float by at most ulp(E)/2 per axis, and a unit direction rounded to
/// float drifts by at most 2^-24 sqrt(3) per unit over at most the diagonal 2 sqrt(3) E of the box; with bvh v2's
/// robust traversal that is below 16 E 2^-24, which is the pad.
struct Frame {
  double centre[3] = {0., 0., 0.};
  double pad = 0.;
};

/// The frame of boxes whose union spans [lower, upper]: its centre, and the rounding pad of its extent.
inline Frame frameOf(const double* lower, const double* upper)
{
  Frame frame;
  double extent = 0.;
  for (int k = 0; k < 3; ++k) {
    frame.centre[k] = 0.5 * (lower[k] + upper[k]);
    extent = std::max({extent, std::abs(upper[k] - frame.centre[k]), std::abs(lower[k] - frame.centre[k])});
  }
  frame.pad = 16. * extent * std::ldexp(1., -24);
  return frame;
}

/// A float box around [lower, upper] in \a frame, grown by \a pad and the frame's pad and rounded outward.
inline bvh2::BBox framedBox(const Frame& frame, const double* lower, const double* upper, double pad)
{
  bvh2::BBox box;
  for (int k = 0; k < 3; ++k) {
    box.min[k] = std::nextafterf(static_cast<float>(lower[k] - frame.centre[k] - pad - frame.pad),
                                 -std::numeric_limits<float>::infinity());
    box.max[k] = std::nextafterf(static_cast<float>(upper[k] - frame.centre[k] + pad + frame.pad),
                                 std::numeric_limits<float>::infinity());
  }
  return box;
}

/// A ray as a float walk sees it: in the frame, advanced in double to the frame's pad before the root box, so that
/// neither the distance of the origin nor its offset from the world origin costs precision. A parameter t of the
/// caller's ray is t - advance on the walk. The framed origin, the entry and the start each carry a double rounding
/// of about |framed| 2^-53, which the frame's pad does not hold once the origin is some 10^10 frame extents away; the
/// advance stops 4 |framed|_1 2^-53 earlier as well, so the start never passes a box's entry.
struct FramedRay {
  double start[3] = {0., 0., 0.};
  double advance = 0.;
  bool misses = false; ///< the line misses the root box
};

inline FramedRay frameRay(const Frame& frame, const bvh2::BBox& root, const double* origin, const double* direction)
{
  FramedRay ray;
  double framed[3];
  bool inside = true;
  for (int k = 0; k < 3; ++k) {
    framed[k] = origin[k] - frame.centre[k];
    inside = inside && framed[k] >= root.min[k] && framed[k] <= root.max[k];
  }
  // a start in the root box is not advanced, which spares the slab test
  if (inside) {
    for (int k = 0; k < 3; ++k) {
      ray.start[k] = framed[k];
    }
    return ray;
  }
  double enter = -std::numeric_limits<double>::infinity();
  double leave = std::numeric_limits<double>::infinity();
  for (int k = 0; k < 3; ++k) {
    const double lower = root.min[k];
    const double upper = root.max[k];
    if (direction[k] == 0.) {
      ray.misses = ray.misses || framed[k] < lower || framed[k] > upper;
      continue;
    }
    const double ta = (lower - framed[k]) / direction[k];
    const double tb = (upper - framed[k]) / direction[k];
    enter = std::max(enter, std::min(ta, tb));
    leave = std::min(leave, std::max(ta, tb));
  }
  ray.misses = ray.misses || enter > leave;
  const double rounding = 4. * std::ldexp(std::abs(framed[0]) + std::abs(framed[1]) + std::abs(framed[2]), -53);
  ray.advance = ray.misses ? 0. : std::max(0., enter - frame.pad - rounding);
  for (int k = 0; k < 3; ++k) {
    ray.start[k] = framed[k] + direction[k] * ray.advance;
  }
  return ray;
}

/// The parameter at which the line origin + t direction enters the box centre +- half, in double; -1 if it misses.
inline double boxEntry(const double* centre, const double* half, const double* origin, const double* direction)
{
  double enter = -std::numeric_limits<double>::infinity();
  double leave = std::numeric_limits<double>::infinity();
  for (int k = 0; k < 3; ++k) {
    const double lower = centre[k] - half[k] - origin[k];
    const double upper = centre[k] + half[k] - origin[k];
    if (direction[k] == 0.) {
      if (lower > 0. || upper < 0.) {
        return -1.;
      }
      continue;
    }
    const double ta = lower / direction[k];
    const double tb = upper / direction[k];
    enter = std::max(enter, std::min(ta, tb));
    leave = std::min(leave, std::max(ta, tb));
  }
  return enter <= leave ? enter : -1.;
}

/// A bound t of the caller's ray as the walk's float tmax, rounded up; infinite bounds stay the float maximum.
inline float walkBound(const FramedRay& ray, double t)
{
  // raised by a float epsilon (and the smallest float) before rounding to nearest, so never below t - advance
  const double shifted = std::max(0., t - ray.advance);
  const double raised =
    shifted + shifted * std::numeric_limits<float>::epsilon() + std::numeric_limits<float>::denorm_min();
  return raised < static_cast<double>(std::numeric_limits<float>::max()) ? static_cast<float>(raised)
                                                                         : std::numeric_limits<float>::max();
}

/// Visit the primitives whose boxes the ray meets in [tmin, tmax], in bvh v2's robust traversal order. The visitor,
/// called as visitor(primitive, tmax) with the ray's own tmax, may lower it: the traversal reads it at every node.
template <typename Visitor>
void visitRay(const Bvh2Backend& backend, const double* origin, const double* direction, float tmin, float& tmax,
              Visitor&& visitor)
{
  if (backend.empty()) {
    return;
  }
  const auto& bvh = backend.bvh();
  bvh2::Ray ray(bvh2::Vec3f(origin[0], origin[1], origin[2]), bvh2::Vec3f(direction[0], direction[1], direction[2]),
                tmin, tmax);
  static constexpr bool kRobustTraversal = true;
  auto& stack = boundThreadLocal(detail::gRayStack);
  stack.elems.clear();
  bvh.template intersect<false, kRobustTraversal>(ray, bvh.get_root().index, stack, [&](size_t begin, size_t end) {
    for (size_t index = begin; index < end; ++index) {
      visitor(static_cast<size_t>(bvh.prim_ids[index]), ray.tmax);
    }
    return false;
  });
  tmax = ray.tmax;
}

/// Visit the primitives whose boxes hold the point, borders included; stop and return true when the visitor does.
template <typename Visitor>
bool visitContaining(const Bvh2Backend& backend, const double* point, Visitor&& visitor)
{
  if (backend.empty()) {
    return false;
  }
  const auto& bvh = backend.bvh();
  const bvh2::Vec3f testPoint(point[0], point[1], point[2]);
  auto& stack = boundThreadLocal(detail::gContainingStack);
  stack.clear();
  stack.push_back(0);
  while (!stack.empty()) {
    const auto& node = bvh.nodes[stack.back()];
    stack.pop_back();
    if (!bvh::v2::extra::contains(node.get_bbox(), testPoint)) {
      continue;
    }
    if (node.is_leaf()) {
      const auto begin = node.index.first_id();
      const auto end = begin + node.index.prim_count();
      for (auto index = begin; index < end; ++index) {
        if (visitor(static_cast<size_t>(bvh.prim_ids[index]))) {
          return true;
        }
      }
    } else {
      const auto firstChild = node.index.first_id();
      for (size_t child : {size_t(firstChild), size_t(firstChild + 1)}) {
        if (child < bvh.nodes.size()) {
          stack.push_back(child);
        }
      }
    }
  }
  return false;
}

/// Depth-first descent for point queries, nearer child first, after VecGeom's VisitPointSafetyBoxes. The visitor owns
/// the bound: lowerBoundSq(box) bounds a box from below, prunedAtPop and prunedAtPush skip a node, folds(lowerBound)
/// lets an approximate query take a box's bound instead of opening it, and leaf(primitive) handles one primitive.
template <typename S, typename Visitor>
void visitPointSafety(const Bvh2Backend& backend, S rootLowerBoundSq, Visitor& visitor)
{
  if (backend.empty()) {
    return;
  }
  const auto& bvh = backend.bvh();
  const auto& nodes = bvh.nodes;
  auto& stack = boundThreadLocal(detail::safetyStack<S>());
  stack.clear();
  stack.push_back({0, rootLowerBoundSq});
  while (!stack.empty()) {
    const detail::SafetyItem<S> item = stack.back();
    stack.pop_back();
    if (visitor.prunedAtPop(item.lowerBoundSq)) {
      continue;
    }
    const auto& node = nodes[item.node];
    if (node.is_leaf()) {
      const auto begin = node.index.first_id();
      const auto end = begin + node.index.prim_count();
      for (auto index = begin; index < end; ++index) {
        visitor.leaf(static_cast<size_t>(bvh.prim_ids[index]));
      }
      continue;
    }
    const size_t left = node.index.first_id();
    const size_t right = left + 1;
    const bool hasLeft = left < nodes.size();
    const bool hasRight = right < nodes.size();
    const S leftSq = hasLeft ? visitor.lowerBoundSq(nodes[left].get_bbox()) : std::numeric_limits<S>::max();
    const S rightSq = hasRight ? visitor.lowerBoundSq(nodes[right].get_bbox()) : std::numeric_limits<S>::max();
    // both decided on the bound before either folds
    bool openLeft = hasLeft && !visitor.prunedAtPush(leftSq);
    bool openRight = hasRight && !visitor.prunedAtPush(rightSq);
    if (openLeft && visitor.folds(leftSq)) {
      openLeft = false;
    }
    if (openRight && visitor.folds(rightSq)) {
      openRight = false;
    }
    // the nearer child goes on top, the left one on a tie
    if (rightSq < leftSq) {
      if (openLeft) {
        stack.push_back({left, leftSq});
      }
      if (openRight) {
        stack.push_back({right, rightSq});
      }
    } else {
      if (openRight) {
        stack.push_back({right, rightSq});
      }
      if (openLeft) {
        stack.push_back({left, leftSq});
      }
    }
  }
}

} // namespace hepcad::accel

#endif
