// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Navigation kernels of a triangle mesh: ray distances, containment, safety and normal on MeshData.
#ifndef HEPCAD_CORE_MESHKERNELS_H
#define HEPCAD_CORE_MESHKERNELS_H

#include "hepcad/core/Acceleration.h"
#include "hepcad/core/Bvh2Extra.h"
#include "hepcad/core/MeshData.h"
#include "hepcad/core/PointClass.h"
#include "hepcad/core/ThreadLocal.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace hepcad::mesh
{

/// Moeller-Trumbore distance from o along d to triangle v0 v1 v2; infinity if missed or not beyond rayEps.
inline double rayTriangle(const Vec3<double>& o, const Vec3<double>& d, const Vec3<double>& v0, const Vec3<double>& v1,
                          const Vec3<double>& v2, double rayEps)
{
  constexpr double EPS = 1e-8;
  const double INF = std::numeric_limits<double>::infinity();
  const Vec3<double> e1 = v1 - v0;
  const Vec3<double> e2 = v2 - v0;
  const auto p = cross(d, e2);
  const auto det = dot(e1, p);
  if (std::abs(det) <= EPS) {
    return INF;
  }
  const Vec3<double> tvec = o - v0;
  const auto invDet = 1.0 / det;
  const auto u = dot(tvec, p) * invDet;
  if (u < 0.0 || u > 1.0) {
    return INF;
  }
  const auto q = cross(tvec, e1);
  const auto v = dot(d, q) * invDet;
  if (v < 0.0 || u + v > 1.0) {
    return INF;
  }
  const auto t = dot(e2, q) * invDet;
  return (t > rayEps) ? t : INF;
}

/// rayTriangle for counting crossings: a triangle is missed only when the ray runs in its plane, however small it is.
inline double rayTriangleCounted(const Vec3<double>& o, const Vec3<double>& d, const Vec3<double>& v0,
                                 const Vec3<double>& v1, const Vec3<double>& v2, double rayEps)
{
  constexpr double kParallel = 1e-14;
  const double INF = std::numeric_limits<double>::infinity();
  const Vec3<double> e1 = v1 - v0;
  const Vec3<double> e2 = v2 - v0;
  const auto p = cross(d, e2);
  const auto det = dot(e1, p);
  if (std::abs(det) <= kParallel * std::sqrt(dot(e1, e1) * dot(e2, e2))) {
    return INF;
  }
  const Vec3<double> tvec = o - v0;
  const auto invDet = 1.0 / det;
  const auto u = dot(tvec, p) * invDet;
  if (u < 0.0 || u > 1.0) {
    return INF;
  }
  const auto q = cross(tvec, e1);
  const auto v = dot(d, q) * invDet;
  if (v < 0.0 || u + v > 1.0) {
    return INF;
  }
  const auto t = dot(e2, q) * invDet;
  return (t > rayEps) ? t : INF;
}

/// Inside the box over the vertices, borders included, as TGeoBBox::Contains.
inline bool boxContains(const MeshData& m, const double* p)
{
  return !(std::abs(p[2] - m.origin[2]) > m.half[2] || std::abs(p[0] - m.origin[0]) > m.half[0] ||
           std::abs(p[1] - m.origin[1]) > m.half[1]);
}

namespace detail
{

/// Squared distance from p to triangle abc (Ericson, Real-Time Collision Detection, 5.1.5).
template <typename T>
T pointTriangleDistSq(const Vec3<T>& p, const Vec3<T>& a, const Vec3<T>& b, const Vec3<T>& c)
{
  Vec3<T> ab = b - a;
  Vec3<T> ac = c - a;
  Vec3<T> ap = p - a;

  auto d1 = dot(ab, ap);
  auto d2 = dot(ac, ap);
  if (d1 <= T(0.0) && d2 <= T(0.0)) {
    return dot(ap, ap);
  }

  Vec3<T> bp = p - b;
  auto d3 = dot(ab, bp);
  auto d4 = dot(ac, bp);
  if (d3 >= T(0.0) && d4 <= d3) {
    return dot(bp, bp);
  }

  T vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
    T v = d1 / (d1 - d3);
    Vec3<T> proj = {a.x + v * ab.x, a.y + v * ab.y, a.z + v * ab.z};
    Vec3<T> d = p - proj;
    return dot(d, d);
  }

  Vec3<T> cp = p - c;
  T d5 = dot(ab, cp);
  T d6 = dot(ac, cp);
  if (d6 >= T(0.0f) && d5 <= d6) {
    return dot(cp, cp);
  }

  T vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
    T w = d2 / (d2 - d6);
    Vec3<T> proj = {a.x + w * ac.x, a.y + w * ac.y, a.z + w * ac.z};
    Vec3<T> d = p - proj;
    return dot(d, d);
  }

  T va = d3 * d6 - d5 * d4;
  if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
    T w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    Vec3<T> proj = {b.x + w * (c.x - b.x), b.y + w * (c.y - b.y), b.z + w * (c.z - b.z)};
    Vec3<T> d = p - proj;
    return dot(d, d);
  }

  T denom = T(1.0f) / (va + vb + vc);
  T v = vb * denom;
  T w = vc * denom;
  Vec3<T> proj = {a.x + ab.x * v + ac.x * w, a.y + ab.y * v + ac.y * w, a.z + ab.z * v + ac.z * w};
  Vec3<T> d = p - proj;
  return dot(d, d);
}

/// The origin the facets are intersected from: as advancedOrigin of the surface kernels, a ray starting more than
/// twice the box's half-diagonal R short of its closest approach to the box centre starts where it enters the box
/// (R short of the closest approach if it misses it).
struct AdvancedOrigin {
  Vec3<double> origin;
  double advance = 0.;
};

inline AdvancedOrigin advancedOrigin(const MeshData& m, const Vec3<double>& o, const Vec3<double>& d)
{
  const double ahead = (m.origin[0] - o.x) * d.x + (m.origin[1] - o.y) * d.y + (m.origin[2] - o.z) * d.z;
  if (!(ahead > 2. * m.radius) || m.radius <= 0.) {
    return {o, 0.};
  }
  const double from[3] = {o.x, o.y, o.z};
  const double along[3] = {d.x, d.y, d.z};
  const double entry = accel::boxEntry(m.origin, m.half, from, along);
  const double advance = entry > 0. ? entry : ahead - m.radius;
  return {{o.x + d.x * advance, o.y + d.y * advance, o.z + d.z * advance}, advance};
}

/// A ray walk of the mesh, in its BVH's frame from the ray advanced to the root box, on the backend that serves its
/// ray queries; the visitor lowers the walk's tmax to a parameter t of the caller's ray with accel::walkBound.
template <typename Visitor>
void visitMeshRay(const MeshData& m, const accel::FramedRay& walk, const double* direction, float& tmax,
                  Visitor&& visitor)
{
  if (walk.misses) {
    return;
  }
#ifdef HEPCAD_HAS_EMBREE
  if (m.embree) {
    accel::visitRay(*m.embree, walk.start, direction, 0.f, tmax, visitor);
    return;
  }
#endif
  accel::visitRay(m.accel, walk.start, direction, 0.f, tmax, visitor);
}

/// A containment walk of the mesh, with the point in its BVH's frame, on the backend that serves its containment
/// queries.
template <typename Visitor>
bool visitMeshContaining(const MeshData& m, const double* point, Visitor&& visitor)
{
  const double framed[3] = {point[0] - m.frame.centre[0], point[1] - m.frame.centre[1], point[2] - m.frame.centre[2]};
#ifdef HEPCAD_HAS_EMBREE
  if (m.embree && m.options.embreeContaining) {
    return accel::visitContaining(*m.embree, framed, visitor);
  }
#endif
  return accel::visitContaining(m.accel, framed, visitor);
}

/// The squared distance in double from \a framed, a point in the BVH's frame, to a box of it.
inline double boxDistanceSq(const bvh2::BBox& box, const Vec3<double>& framed)
{
  const double coordinates[3] = {framed.x, framed.y, framed.z};
  double distanceSq = 0.;
  for (int k = 0; k < 3; ++k) {
    const double gap = std::max({static_cast<double>(box.min[k]) - coordinates[k], 0.,
                                 coordinates[k] - static_cast<double>(box.max[k])});
    distanceSq += gap * gap;
  }
  return distanceSq;
}

/// Visit the facets whose boxes lie within sqrt(\a reachSq) of the point, in double, until the visitor returns true.
template <typename Visitor>
bool visitMeshWithin(const MeshData& m, const double* point, double reachSq, Visitor&& visitor)
{
  if (m.accel.empty()) {
    return false;
  }
  const Vec3<double> framed{point[0] - m.frame.centre[0], point[1] - m.frame.centre[1], point[2] - m.frame.centre[2]};
  const auto& bvh = m.accel.bvh();
  auto& stack = boundThreadLocal(accel::detail::gContainingStack);
  stack.clear();
  stack.push_back(0);
  while (!stack.empty()) {
    const auto& node = bvh.nodes[stack.back()];
    stack.pop_back();
    if (boxDistanceSq(node.get_bbox(), framed) > reachSq) {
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
      const size_t firstChild = node.index.first_id();
      for (size_t child : {firstChild, firstChild + 1}) {
        if (child < bvh.nodes.size()) {
          stack.push_back(child);
        }
      }
    }
  }
  return false;
}

/// The mesh's safety descent: double box bounds against a float bound, so a facet nearer in float than the bound
/// is always opened; a facet is opened when its box is strictly nearer than the bound.
template <bool approximate, bool returnFace>
struct FacetSafetyVisitor {
  const MeshData& m;
  const Vec3<double> p;
  const Vec3<double> framed; ///< p in the BVH's frame
  const float thresholdSq;
  float boundSq;
  int closest = -1;

  double lowerBoundSq(const bvh2::BBox& box) const { return boxDistanceSq(box, framed); }
  bool prunedAtPop(double lowerBound) const { return lowerBound > boundSq; }
  bool prunedAtPush(double lowerBound) const { return !(lowerBound < boundSq); }
  bool folds(double lowerBound)
  {
    if constexpr (approximate) {
      if (lowerBound > thresholdSq) {
        boundSq = std::min(boundSq, static_cast<float>(lowerBound));
        return true;
      }
    }
    return false;
  }
  void leaf(size_t objectid)
  {
    const auto& t = m.triangles[objectid];
    const float thissafetySQ = pointTriangleDistSq(p, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]);
    if (thissafetySQ < boundSq) {
      boundSq = thissafetySQ;
      if (returnFace) {
        closest = static_cast<int>(objectid);
      }
    }
  }
};

/// A facet hit along a ray: its distance and +1 when left, -1 when entered.
struct SignedHit {
  double t;
  int sign;
};
inline thread_local std::vector<SignedHit> gSignedHits;

/// Hits closer than this to the first of a group cross the surface together.
constexpr double kWindingGroupWindow = 1.e-9;
/// A start on the other side of the surface by less than this, as after a caller's pull-back, crosses it first.
constexpr double kWindingSurfaceSkip = 1.e-7;

/// On a mesh whose triangles cross, the distance to where the winding number along the ray first rises above zero
/// (\a entering) or falls to zero, from all hits ahead grouped by distance; false when the start's own winding
/// number says it is on the other side, where the first facet entered or left answers as before.
template <bool entering>
bool windingCrossing(const MeshData& m, const double* point, const double* dir, double& distance)
{
  const Vec3<double> dir_v{dir[0], dir[1], dir[2]};
  const AdvancedOrigin start = advancedOrigin(m, {point[0], point[1], point[2]}, dir_v);
  const accel::FramedRay walk = accel::frameRay(m.frame, m.accel.rootBox(), point, dir);
  auto& hits = boundThreadLocal(gSignedHits);
  hits.clear();
  float tmax = std::numeric_limits<float>::max();
  visitMeshRay(m, walk, dir, tmax, [&](size_t objectid, float&) {
    const auto& t = m.triangles[objectid];
    const double d = rayTriangleCounted(start.origin, dir_v, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]],
                                        -start.advance);
    if (d != std::numeric_limits<double>::infinity()) {
      hits.push_back({d, dot(m.normals[objectid], dir_v) > 0. ? 1 : -1});
    }
  });
  std::sort(hits.begin(), hits.end(), [](const SignedHit& a, const SignedHit& b) { return a.t < b.t; });
  int winding = 0;
  for (const auto& hit : hits) {
    winding += hit.sign;
  }
  // the hits of one group, from first to its end, and the winding number past them
  auto group = [&](size_t first, int& change) {
    size_t end = first;
    for (change = 0; end < hits.size() && hits[end].t <= hits[first].t + kWindingGroupWindow; ++end) {
      change += hits[end].sign;
    }
    return end;
  };
  auto startSide = [&](int w) { return entering ? w <= 0 : w > 0; };
  size_t first = 0;
  while (!startSide(winding) && first < hits.size() && start.advance + hits[first].t <= kWindingSurfaceSkip) {
    int change = 0;
    first = group(first, change);
    winding -= change;
  }
  if (!startSide(winding)) {
    return false;
  }
  distance = start.advance + kBig;
  while (first < hits.size()) {
    int change = 0;
    const size_t end = group(first, change);
    if (!startSide(winding - change)) {
      distance = start.advance + hits[first].t;
      return true;
    }
    winding -= change;
    first = end;
  }
  return true;
}

} // namespace detail

/// Distance along d from an outside point p to the first facet entered, or kBig. On a mesh whose triangles cross,
/// the first place where its winding number becomes positive.
inline double distanceToIn(const MeshData& m, const double* point, const double* dir, double stepmax)
{
  double local_step = kBig;
  if (m.triangles.empty()) {
    return local_step;
  }

  // quick checks against the top node, in its frame
  const auto topnode_bbox = m.accel.rootBox();
  for (int k = 0; k < 3; ++k) {
    const double framed = point[k] - m.frame.centre[k];
    if (topnode_bbox.min[k] - framed > stepmax || framed - topnode_bbox.max[k] > stepmax) {
      return kBig;
    }
  }

  double crossing = kBig;
  if (m.crossingPairs > 0 && detail::windingCrossing<true>(m, point, dir, crossing)) {
    return crossing;
  }

  // facet distances are from the advanced origin; lowering the walk's tmax on a hit prunes the rest of it
  const Vec3<double> dir_v{dir[0], dir[1], dir[2]};
  const detail::AdvancedOrigin start = detail::advancedOrigin(m, {point[0], point[1], point[2]}, dir_v);
  const accel::FramedRay walk = accel::frameRay(m.frame, topnode_bbox, point, dir);
  float tmax = std::numeric_limits<float>::max();
  detail::visitMeshRay(m, walk, dir, tmax, [&](size_t objectid, float& rayTmax) {
    // coming from outside, the dot product with the outward normal must not be positive
    if (dot(m.normals[objectid], dir_v) > 0.) {
      return;
    }
    const auto& t = m.triangles[objectid];
    const auto thisdist = rayTriangle(start.origin, dir_v, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]],
                                      -start.advance);
    if (thisdist < local_step) {
      local_step = thisdist;
      rayTmax = std::min(rayTmax, accel::walkBound(walk, start.advance + local_step + m.frame.pad));
    }
  });
  return start.advance + local_step;
}

/// Distance along d from an inside point p to the first facet left, or kBig. On a mesh whose triangles cross, the
/// first place where its winding number falls to zero. With \a normal, the outward normal of the facet left, or zero
/// where none is known.
inline double distanceToOut(const MeshData& m, const double* point, const double* dir, double* normal = nullptr)
{
  double local_step = kBig;
  if (normal != nullptr) {
    normal[0] = normal[1] = normal[2] = 0.;
  }
  if (m.triangles.empty()) {
    return local_step;
  }
  if (m.crossingPairs > 0 && detail::windingCrossing<false>(m, point, dir, local_step)) {
    return local_step;
  }
  size_t facet = m.triangles.size();
  const Vec3<double> dir_v{dir[0], dir[1], dir[2]};
  const detail::AdvancedOrigin start = detail::advancedOrigin(m, {point[0], point[1], point[2]}, dir_v);
  const accel::FramedRay walk = accel::frameRay(m.frame, m.accel.rootBox(), point, dir);
  float tmax = std::numeric_limits<float>::max();
  detail::visitMeshRay(m, walk, dir, tmax, [&](size_t objectid, float& rayTmax) {
    // only exiting facets: the dot product with the outward normal must be positive
    if (dot(m.normals[objectid], dir_v) <= 0.) {
      return;
    }
    const auto& t = m.triangles[objectid];
    const double dist = rayTriangle(start.origin, dir_v, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]],
                                    -start.advance);
    if (dist < local_step) {
      local_step = dist;
      facet = objectid;
      rayTmax = std::min(rayTmax, accel::walkBound(walk, start.advance + local_step + m.frame.pad));
    }
  });
  if (normal != nullptr && facet < m.triangles.size()) {
    normal[0] = m.normals[facet].x;
    normal[1] = m.normals[facet].y;
    normal[2] = m.normals[facet].z;
  }
  return start.advance + local_step;
}

/// Diagnostics of contains, per thread: directions tried after the first, points left to parity, and points of a
/// crossing mesh whose winding number was voted on over all directions.
inline thread_local long long gContainsRetryCount = 0;
inline thread_local long long gContainsFallbackCount = 0;
inline thread_local long long gContainsWindingVoteCount = 0;

/// Inside by the parity of crossings along a fixed skew direction; the fallback of contains.
inline bool containsByParity(const MeshData& m, const double* point)
{
  if (m.triangles.empty() || !boxContains(m, point)) {
    return false;
  }
  const double test_dir[3] = {1.0, 1.41421356237, 1.73205080757};
  const Vec3<double> dir_v{test_dir[0], test_dir[1], test_dir[2]};
  const Vec3<double> p{point[0], point[1], point[2]};
  float tmax = std::numeric_limits<float>::max();
  size_t crossings = 0;
  // the point is in the box, so its own origin is as good as any advanced one
  const accel::FramedRay walk = accel::frameRay(m.frame, m.accel.rootBox(), point, test_dir);
  detail::visitMeshRay(m, walk, test_dir, tmax, [&](size_t objectid, float&) {
    const auto& t = m.triangles[objectid];
    if (rayTriangle(p, dir_v, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], 0.) !=
        std::numeric_limits<double>::infinity()) {
      ++crossings;
    }
  });
  return crossings & 1;
}

namespace detail
{

enum class FirstHit { Outside, Inside, Undecided };

/// Hits closer than this to the nearest one count as the same hit.
constexpr double kFirstHitTieWindow = 1.e-9;
/// A hit whose |cos| with the facet normal is below this grazes the facet.
constexpr double kFirstHitGrazeCosine = 1.e-12;

/// The unit directions of the first-hit test, skew to the axes and to each other.
inline const std::array<std::array<double, 3>, 3>& firstHitDirections()
{
  static const std::array<std::array<double, 3>, 3> directions = [] {
    std::array<std::array<double, 3>, 3> raw = {{{1.0, 1.41421356237, 1.73205080757},
                                                 {-0.6123, 0.3015, 0.7311},
                                                 {0.5527, -0.7421, 0.3793}}};
    for (auto& d : raw) {
      const double norm = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
      for (double& c : d) {
        c /= norm;
      }
    }
    return raw;
  }();
  return directions;
}

/// Inside if the nearest facet along \a direction is left, outside if it is entered or none is met; undecided on
/// a tie of opposite orientations or a grazing hit. Flattened: GCC otherwise keeps the visitor out of line.
[[gnu::flatten]] inline FirstHit firstHitAlong(const MeshData& m, const double* point, const double* direction)
{
  const Vec3<double> p{point[0], point[1], point[2]};
  const Vec3<double> dir_v{direction[0], direction[1], direction[2]};
  double best = kBig;
  bool exiting = false;
  bool undecided = false;
  float tmax = std::numeric_limits<float>::max();
  // the point is in the box, so its own origin is as good as any advanced one
  const accel::FramedRay walk = accel::frameRay(m.frame, m.accel.rootBox(), point, direction);
  detail::visitMeshRay(m, walk, direction, tmax, [&](size_t objectid, float& rayTmax) {
    const auto& t = m.triangles[objectid];
    const double distance = rayTriangle(p, dir_v, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], 0.);
    if (distance == std::numeric_limits<double>::infinity() || distance > best + kFirstHitTieWindow) {
      return;
    }
    const double cosine = dot(m.normals[objectid], dir_v);
    const bool out = cosine > 0.;
    const bool grazing = std::abs(cosine) < kFirstHitGrazeCosine;
    if (distance < best - kFirstHitTieWindow) {
      best = distance;
      exiting = out;
      undecided = grazing;
    } else {
      best = std::min(best, distance);
      undecided = undecided || grazing || out != exiting;
    }
    // the tie window stays open behind the nearest hit
    rayTmax = std::min(rayTmax, accel::walkBound(walk, best + kFirstHitTieWindow + m.frame.pad));
  });
  if (best == kBig) {
    return FirstHit::Outside;
  }
  if (undecided) {
    return FirstHit::Undecided;
  }
  return exiting ? FirstHit::Inside : FirstHit::Outside;
}

/// Exits less entries of the ray, which is the winding number of a closed oriented mesh about the point, with the
/// first-hit answer of the same ray.
struct Winding {
  int winding = 0;
  FirstHit nearest = FirstHit::Outside;
};

/// The winding number along \a direction from every facet hit, and the nearest hit as firstHitAlong decides it.
[[gnu::flatten]] inline Winding windingAlong(const MeshData& m, const double* point, const double* direction)
{
  const Vec3<double> p{point[0], point[1], point[2]};
  const Vec3<double> dir_v{direction[0], direction[1], direction[2]};
  Winding answer;
  double best = kBig;
  bool exiting = false;
  bool undecided = false;
  float tmax = std::numeric_limits<float>::max();
  // the point is in the box, so its own origin is as good as any advanced one
  const accel::FramedRay walk = accel::frameRay(m.frame, m.accel.rootBox(), point, direction);
  detail::visitMeshRay(m, walk, direction, tmax, [&](size_t objectid, float&) {
    const auto& t = m.triangles[objectid];
    const double distance = rayTriangleCounted(p, dir_v, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]], 0.);
    if (distance == std::numeric_limits<double>::infinity()) {
      return;
    }
    const double cosine = dot(m.normals[objectid], dir_v);
    const bool out = cosine > 0.;
    answer.winding += out ? 1 : -1;
    if (distance > best + kFirstHitTieWindow) {
      return;
    }
    const bool grazing = std::abs(cosine) < kFirstHitGrazeCosine;
    if (distance < best - kFirstHitTieWindow) {
      best = distance;
      exiting = out;
      undecided = grazing;
    } else {
      best = std::min(best, distance);
      undecided = undecided || grazing || out != exiting;
    }
  });
  answer.nearest = best == kBig ? FirstHit::Outside
                   : undecided  ? FirstHit::Undecided
                   : exiting    ? FirstHit::Inside
                                : FirstHit::Outside;
  return answer;
}

} // namespace detail

/// Inside by a positive winding number, for meshes whose triangles cross: along the first direction when its
/// nearest hit agrees, else by the majority of the three directions.
inline bool containsByWinding(const MeshData& m, const double* point)
{
  if (m.triangles.empty() || !boxContains(m, point)) {
    return false;
  }
  const auto& directions = detail::firstHitDirections();
  const detail::Winding first = detail::windingAlong(m, point, directions[0].data());
  const bool inside = first.winding > 0;
  if (first.nearest != detail::FirstHit::Undecided && (first.nearest == detail::FirstHit::Inside) == inside) {
    return inside;
  }
  ++gContainsWindingVoteCount;
  int votes = inside;
  for (size_t k = 1; k < directions.size(); ++k) {
    votes += detail::windingAlong(m, point, directions[k].data()).winding > 0;
  }
  return 2 * votes > int(directions.size());
}

/// Inside by the nearest facet hit along up to three directions, after geant4-dev's G4TessellatedSolid; parity
/// decides when all three are undecided. Right only on a mesh whose triangles do not cross.
inline bool containsByFirstHit(const MeshData& m, const double* point)
{
  if (m.triangles.empty() || !boxContains(m, point)) {
    return false;
  }
  const auto& directions = detail::firstHitDirections();
  for (size_t k = 0; k < directions.size(); ++k) {
    if (k > 0) {
      ++gContainsRetryCount;
    }
    const auto answer = detail::firstHitAlong(m, point, directions[k].data());
    if (answer != detail::FirstHit::Undecided) {
      return answer == detail::FirstHit::Inside;
    }
  }
  ++gContainsFallbackCount;
  return containsByParity(m, point);
}

/// Inside by the first hit, or by the winding number on a mesh whose triangles cross.
inline bool contains(const MeshData& m, const double* point)
{
  return m.crossingPairs > 0 ? containsByWinding(m, point) : containsByFirstHit(m, point);
}

/// Surface if a facet lies within tolerance, else inside or outside by parity.
inline PointClass classify(const MeshData& m, const double* point, double tolerance)
{
  if (m.triangles.empty()) {
    return PointClass::Outside;
  }
  const Vec3<double> p{point[0], point[1], point[2]};
  const double toleranceSq = tolerance * tolerance;
  auto within = [&](size_t objectid) {
    const auto& t = m.triangles[objectid];
    return detail::pointTriangleDistSq(p, m.vertices[t[0]], m.vertices[t[1]], m.vertices[t[2]]) <= toleranceSq;
  };
  // the facet boxes are padded by boxPad and the frame's pad, so up to that tolerance a facet near the point sits in
  // a leaf whose box holds the point; a larger tolerance walks every box within it
  const bool onFacet = tolerance <= static_cast<double>(m.options.boxPad) + m.frame.pad
                         ? detail::visitMeshContaining(m, point, within)
                         : detail::visitMeshWithin(m, point, toleranceSq, within);
  if (onFacet) {
    return PointClass::Surface;
  }
  return contains(m, point) ? PointClass::Inside : PointClass::Outside;
}

/// The safety search, after VecGeom's TessellatedImplementation::VisitPointSafetyBoxes: depth first, nearer child
/// first, with a squared bound that only shrinks. The facet boxes are padded, so in float a box is never further away
/// than a facet inside it. With \a approximate a box further away than approxThreshold is not opened; its distance
/// enters the bound instead, which keeps the answer a lower bound. Outside the root box \a useTopBox answers with the
/// distance to that box.
template <bool approximate, bool returnFace = false>
inline double safety(const MeshData& m, const double* point, bool useTopBox, int* closest_facet_id = nullptr)
{
  if (returnFace) {
    *closest_facet_id = -1;
  }
  if (m.triangles.empty()) {
    return 0.;
  }
  const float kThresholdSq = float(m.options.approxThreshold * m.options.approxThreshold);
  const bvh2::Vec3f testpoint(point[0], point[1], point[2]);
  // the boxes are in the BVH's frame; moving the point there in double errs far below their rounding pad
  const Vec3<double> framed{point[0] - m.frame.centre[0], point[1] - m.frame.centre[1], point[2] - m.frame.centre[2]};

  const double topSq = detail::boxDistanceSq(m.accel.rootBox(), framed);
  if (useTopBox && topSq > (approximate ? kThresholdSq : 0.f)) {
    return std::sqrt(topSq);
  }

  // the nearest anchor vertex bounds the answer from above; a little slack keeps its own facet below the bound
  float boundSq = std::numeric_limits<float>::max();
  if (m.useAnchors) {
    for (int k = 0; k < kAnchors; ++k) {
      const float dx = m.anchorX[k] - testpoint[0];
      const float dy = m.anchorY[k] - testpoint[1];
      const float dz = m.anchorZ[k] - testpoint[2];
      boundSq = std::min(boundSq, dx * dx + dy * dy + dz * dz);
    }
    boundSq = boundSq * 1.0001f + 1.e-12f;
  }

  detail::FacetSafetyVisitor<approximate, returnFace> visitor{m, {point[0], point[1], point[2]}, framed, kThresholdSq,
                                                              boundSq};
  accel::visitPointSafety(m.accel, topSq, visitor);
  if (returnFace) {
    *closest_facet_id = visitor.closest;
  }
  return std::nextafter(std::sqrt(visitor.boundSq), 0.0f);
}

/// The outward normal of the nearest facet, turned to point along dir; (1, 0, 0) if there is none.
inline void normal(const MeshData& m, const double* point, const double* dir, double* norm)
{
  int closest_face_id = -1;
  safety<false, true>(m, point, false, &closest_face_id);
  if (closest_face_id < 0) {
    norm[0] = 1.;
    norm[1] = 0.;
    norm[2] = 0.;
    return;
  }
  const auto& n = m.normals[closest_face_id];
  norm[0] = n.x;
  norm[1] = n.y;
  norm[2] = n.z;
  if (norm[0] * dir[0] + norm[1] * dir[1] + norm[2] * dir[2] < 0) {
    norm[0] = -norm[0];
    norm[1] = -norm[1];
    norm[2] = -norm[2];
  }
}

/// Volume by the divergence theorem over the triangles.
inline double capacity(const MeshData& m)
{
  double vol = 0.0;
  for (const auto& t : m.triangles) {
    const auto& a = m.vertices[t[0]];
    const auto& b = m.vertices[t[1]];
    const auto& c = m.vertices[t[2]];
    vol += a.x * (b.y * c.z - b.z * c.y) + b.x * (c.y * a.z - c.z * a.y) + c.x * (a.y * b.z - a.z * b.y);
  }
  return vol / 6.0;
}

} // namespace hepcad::mesh

#endif
