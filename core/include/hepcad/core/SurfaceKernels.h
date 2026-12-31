// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Navigation over one exact surface solid's data: containment by parity, ray distances, safeties and normals.
#ifndef HEPCAD_CORE_SURFACEKERNELS_H
#define HEPCAD_CORE_SURFACEKERNELS_H

#include "hepcad/core/Acceleration.h"
#include "hepcad/core/Bvh2Extra.h"
#include "hepcad/core/PointClass.h"
#include "hepcad/core/SurfaceData.h"
#include "hepcad/core/ThreadLocal.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <tuple>
#include <vector>

namespace hepcad::surface
{

/// Below this distance (cm) the approximate safety is exact; beyond it, it may stop at a box of the BVH.
constexpr double kSafetyApproxThreshold = 0.03;

/// Ray tmax tightening in the BVH distance queries; it never changes an answer. Process-wide, not thread safe.
inline bool gRayTMaxPruning = true;
/// Per-thread count of surfaces handed to the BVH leaf callback by the distance queries.
inline thread_local long long gRayCandidateCount = 0;
/// Containment of a reliable solid by its nearest crossing; off, parity decides. Process-wide, not thread safe.
inline bool gFirstHitContainment = true;
/// Diagnostics of the first-hit containment, per thread: points it decided, directions tried after the first, points left to parity.
inline thread_local long long gContainsFirstHitCount = 0;
inline thread_local long long gContainsRetryCount = 0;
inline thread_local long long gContainsFallbackCount = 0;
/// Per-thread count of surfaces handed to distanceSqToPatch by the safety and normal queries.
inline thread_local long long gSafetyCandidateCount = 0;
/// Test-only: prune on the distance to the box centre, which bounds nothing.
inline bool gSafetyBoundUnsound = false;

namespace detail
{

/// The arbitrary skew test direction of the parity containment: off every symmetry, normalized so hit distances are lengths.
inline const Vec3& containsTestDirection()
{
  static const Vec3 direction = normalized({1., 1.41421356237, 1.73205080757});
  return direction;
}

/// The re-shoot vote's directions: five golden-angle spiral directions, well separated and off every axis and symmetry plane.
inline const std::array<Vec3, 5>& reshootDirections()
{
  static const std::array<Vec3, 5> directions = [] {
    std::array<Vec3, 5> spiral{};
    for (int index = 0; index < 5; ++index) {
      const double cosTheta = 1. - 2. * (index + 0.5) / 5.;
      const double sinTheta = std::sqrt(1. - cosTheta * cosTheta);
      const double phi = 2.399963229728653 * index; // golden angle
      spiral[index] = normalized({sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta});
    }
    return spiral;
  }();
  return directions;
}

// Per-thread backing store of SurfaceVisitMarker, one stamp per surface index plus the epoch the
// live marker stamps with; see the class below.
inline thread_local std::vector<unsigned long long> gSurfaceVisitStamps;
inline thread_local unsigned long long gSurfaceVisitEpoch = 0;

/// Per-query dedup of the surfaces a traversal hands on, epoch-stamped over a thread_local array.
/// Traversals never nest, so one stamp array per thread is enough.
class SurfaceVisitMarker
{
 public:
  explicit SurfaceVisitMarker(size_t surfaceCount)
    : mStamps(boundThreadLocal(gSurfaceVisitStamps)), mEpoch(++gSurfaceVisitEpoch)
  {
    if (mStamps.size() < surfaceCount) {
      mStamps.resize(surfaceCount, 0);
    }
  }

  /// True exactly once per surface index and marker lifetime.
  bool firstVisit(size_t index)
  {
    if (mStamps[index] == mEpoch) {
      return false;
    }
    mStamps[index] = mEpoch;
    return true;
  }

 private:
  /// bound once per query rather than looked up per visit, which is the hot path
  std::vector<unsigned long long>& mStamps;
  unsigned long long mEpoch;
};

/// Squared distance from \a point to a node box, shrunk by (1 - 1e-12) so it never exceeds the distance to a patch inside.
/// \a unsoundBound is gSafetyBoundUnsound, read once per query by the caller.
inline double boxDistanceSq(const bvh2::BBox& box, const Vec3& point, bool unsoundBound)
{
  const double coordinates[3] = {point.xCoord, point.yCoord, point.zCoord};
  double distanceSq = 0.;
  for (int dimension = 0; dimension < 3; ++dimension) {
    const double lower = static_cast<double>(box.min[dimension]);
    const double upper = static_cast<double>(box.max[dimension]);
    const double value = coordinates[dimension];
    if (value < lower) {
      distanceSq += (lower - value) * (lower - value);
    } else if (value > upper) {
      distanceSq += (value - upper) * (value - upper);
    }
  }
  if (unsoundBound) {
    // The negative control: the distance to the box centre bounds nothing.
    double centreDistanceSq = 0.;
    for (int dimension = 0; dimension < 3; ++dimension) {
      const double centre =
        0.5 * (static_cast<double>(box.min[dimension]) + static_cast<double>(box.max[dimension]));
      const double gap = coordinates[dimension] - centre;
      centreDistanceSq += gap * gap;
    }
    return centreDistanceSq;
  }
  return distanceSq * (1. - 1.e-12);
}

/// Convert a double ray bound to float, rounding up so the float bound is never below the double one.
inline bvh2::Scalar truncateRoundUp(double bound)
{
  const double clamped = std::min(bound, static_cast<double>(std::numeric_limits<bvh2::Scalar>::max()));
  const double biased = clamped + std::numeric_limits<bvh2::Scalar>::epsilon() * std::abs(clamped);
  return static_cast<bvh2::Scalar>(biased);
}

/// Lower ray parameter of the distance queries: just behind the origin, so a point on a face sees its t = 0 crossing.
constexpr double kDistanceRayTolerance = -kRayTolerance;

/// Twice the half-width of the window sameIntersection() treats as one intersection at \a distance.
inline double clusterMargin(double distance)
{
  return 2. * kIntersectionTolerance * std::max(1., std::abs(distance));
}

/// What a band check makes of a crossing all of whose hits lie in trim boundary bands.
enum class BandVerdict { Keep,
                         Drop,
                         Redo };

/// The band check that keeps every crossing.
struct KeepBandCrossings {
  template <typename CrossesBack>
  BandVerdict operator()(double, double, CrossesBack&&) const
  {
    return BandVerdict::Keep;
  }
};

/// Whether the next non-tangential cluster of the sorted \a hits from \a first crosses opposite to \a sense.
inline bool nextCrossingIsOpposite(const std::vector<RayHit>& hits, size_t first, const Vec3& rayDirection,
                                   CrossingSense sense)
{
  while (first < hits.size()) {
    bool entering = false;
    bool exiting = false;
    size_t end = first;
    while (end < hits.size() && (end == first || sameIntersection(hits[end].distance, hits[first].distance))) {
      const CrossingSense hitSense = crossingSense(hits[end], rayDirection);
      entering = entering || hitSense == CrossingSense::Entering;
      exiting = exiting || hitSense == CrossingSense::Exiting;
      ++end;
    }
    if (entering != exiting) {
      return entering != (sense == CrossingSense::Entering);
    }
    first = end;
  }
  return false;
}

/// Distance to the nearest genuine entering or exiting crossing in \a hits, or kBig; \a grazedFirst reports a graze on the way.
/// The hits' distances are from an origin \a advance along the ray, which the answer adds back. \a normal, if given,
/// receives the crossing's patch normal, which points along the ray at an exit and against it at an entry.
/// \a bandCheck judges a crossing made only of trim-band hits; Redo sets \a grazedFirst to repeat a pruned query.
template <bool wantEntering, typename BandCheck = KeepBandCrossings>
double nearestCrossingInHits(std::vector<RayHit>& hits, const Vec3& rayDirection, bool& grazedFirst,
                             double advance = 0., Vec3* normal = nullptr, BandCheck&& bandCheck = {})
{
  constexpr CrossingSense wanted = wantEntering ? CrossingSense::Entering : CrossingSense::Exiting;
  double distance = kBig;
  grazedFirst = false;
  if (normal != nullptr) {
    *normal = {0., 0., 0.};
  }
  forEachCrossingCluster(hits, rayDirection, [&](size_t firstIndex, size_t endIndex, CrossingSense sense) {
    if (sense == CrossingSense::Tangential) {
      grazedFirst = true;
      return true;
    }
    if (sense != wanted) {
      return true;
    }
    if (std::all_of(hits.begin() + static_cast<std::ptrdiff_t>(firstIndex),
                    hits.begin() + static_cast<std::ptrdiff_t>(endIndex),
                    [](const RayHit& hit) { return hit.onTrimBoundary; })) {
      const double next = endIndex < hits.size() ? advance + hits[endIndex].distance : kBig;
      const BandVerdict verdict = bandCheck(std::max(0., advance + hits[firstIndex].distance), next,
                                            [&] { return nextCrossingIsOpposite(hits, endIndex, rayDirection, wanted); });
      if (verdict == BandVerdict::Redo) {
        grazedFirst = true;
        return false;
      }
      if (verdict == BandVerdict::Drop) {
        return true;
      }
    }
    // clusters come in increasing distance, so the first match is the answer; a crossing is never negative
    distance = std::max(0., advance + hits[firstIndex].distance);
    if (normal != nullptr) {
      *normal = hits[firstIndex].normal;
    }
    return false;
  });
  return distance;
}

/// A free-form graze mark met by a distance query: the undecided stretch [low, high] from the caller's origin. A band
/// mark, a hit outside its trim but in the band, has the ray's slope through the band, so its probes can leave it.
struct GrazeMark {
  double low = 0.;
  double high = 0.;
  double slope = 0.; ///< |normal . direction| of a band mark, else 0
};

/// Remove the hits from \a first on that lie outside their trim: they mark a ray, they are never crossings. The graze
/// marks among them go to \a marks, if given, with distances from an origin \a advance along the ray; so do, as band
/// marks, the band hits that cross in the \a sense asked along \a direction, if given, since a gap between faces may
/// hide the crossing they mark.
inline void dropOutsideTrimHits(std::vector<RayHit>& hits, size_t first, std::vector<GrazeMark>* marks = nullptr,
                                double advance = 0., const Vec3* direction = nullptr,
                                CrossingSense sense = CrossingSense::Tangential)
{
  hits.erase(std::remove_if(hits.begin() + static_cast<std::ptrdiff_t>(first), hits.end(),
                            [&](const RayHit& hit) {
                              if (marks != nullptr && hit.grazeWidth > 0.f) {
                                marks->push_back({advance + hit.distance, advance + hit.distance + hit.grazeWidth});
                              } else if (marks != nullptr && direction != nullptr && hit.outsideTrim &&
                                         crossingSense(hit, *direction) == sense) {
                                marks->push_back({advance + hit.distance, advance + hit.distance,
                                                  std::abs(dot(hit.normal, *direction))});
                              }
                              return hit.outsideTrim;
                            }),
             hits.end());
}

} // namespace detail

inline PointClass classify(const SurfaceData& data, const double* point);

namespace detail
{
/// The check of a crossing made only of trim-band hits against the ray's next crossing and the classify past it.
template <bool wantEntering>
auto bandCrossingCheck(const SurfaceData& data, const Vec3& origin, const Vec3& direction, double stepmax,
                       bool complete)
{
  return [&data, origin, direction, stepmax, complete](double at, double next, auto&& crossesBack) {
    if (!complete) {
      return BandVerdict::Redo;
    }
    if (crossesBack()) {
      return BandVerdict::Keep;
    }
    constexpr PointClass nearSide = wantEntering ? PointClass::Outside : PointClass::Inside;
    constexpr PointClass farSide = wantEntering ? PointClass::Inside : PointClass::Outside;
    const double limit = std::min({next, stepmax, at + 2. * data.radius});
    double band = kTolerance;
    for (const auto& surface : data.surfaces) {
      band = std::max(band, surface->boundaryTolerance());
    }
    bool nearSeen = false;
    double step = std::max(clusterMargin(at), 10. * kTolerance);
    for (; at + step < limit; step *= 10.) {
      const Vec3 probe = origin + direction * (at + step);
      const double point[3] = {probe.xCoord, probe.yCoord, probe.zCoord};
      const PointClass where = classify(data, point);
      if (where == farSide) {
        return BandVerdict::Keep;
      }
      nearSeen = nearSeen || (where == nearSide && step > band);
    }
    // a grazing ray may still be in the band at the last step: one probe half way to the limit
    if (!nearSeen && 0.5 * (limit - at) > 0.1 * step && 0.5 * (limit - at) > band) {
      const Vec3 probe = origin + direction * (0.5 * (at + limit));
      const double point[3] = {probe.xCoord, probe.yCoord, probe.zCoord};
      const PointClass where = classify(data, point);
      nearSeen = where == nearSide;
    }
    return nearSeen ? BandVerdict::Drop : BandVerdict::Keep;
  };
}

/// The nearest crossing of the wanted sense in the graze marks below \a distance and \a stepmax, else \a distance.
/// A mark is a crossing only when the solid's classify is on the start side before its stretch and on the other side
/// after it, both probes stepped out of the surface band; the change of side is then bisected.
template <bool wantEntering>
double resolveGrazeMarks(const SurfaceData& data, double distance, const Vec3& origin, const Vec3& direction,
                         double stepmax, std::vector<GrazeMark>& marks)
{
  std::sort(marks.begin(), marks.end(), [](const GrazeMark& a, const GrazeMark& b) {
    return std::tie(a.low, a.high, a.slope) < std::tie(b.low, b.high, b.slope);
  });
  const PointClass start = wantEntering ? PointClass::Outside : PointClass::Inside;
  const PointClass beyond = wantEntering ? PointClass::Inside : PointClass::Outside;
  const auto where = [&](double t) {
    const Vec3 p = origin + direction * t;
    const double q[3] = {p.xCoord, p.yCoord, p.zCoord};
    return classify(data, q);
  };
  const double reach = std::min(distance, stepmax);
  double band = 0.;
  for (size_t index = 0; index < marks.size(); ++index) {
    const GrazeMark& mark = marks[index];
    if (mark.low >= reach) {
      break;
    }
    if (mark.high < 0.) {
      continue;
    }
    // on the last mark below reach, a far probe at or past the answer can only return the answer
    const bool lastMark = index + 1 == marks.size() || marks[index + 1].low >= reach;
    const double pad = std::max(clusterMargin(mark.high), 10. * kTolerance);
    // a band mark's probes may step across the whole band along the ray; at a certified crossing it adds nothing
    double outTo = 1e4 * pad;
    if (mark.slope > 0.) {
      if (mark.high + pad >= distance) {
        continue;
      }
      if (band == 0.) {
        for (const auto& surface : data.surfaces) {
          band = std::max(band, surface->boundaryTolerance());
        }
      }
      outTo = std::max(outTo, 20. * band / std::max(mark.slope, 1e-2));
    }
    // probes before and after the stretch, stepped out of the surface band, which is the model tolerance wide
    // a band mark is checked only ahead of the origin, whose own side is not known
    const PointClass atOrigin = mark.slope > 0. ? PointClass::Surface : start;
    // the far side first: a mark whose far side is not the other side needs no near probe
    double high = mark.high + pad;
    if (lastMark && high >= distance) {
      return distance;
    }
    PointClass after = where(high);
    for (double step = 10. * pad; step < outTo && after == PointClass::Surface; step *= 10.) {
      high = mark.high + step;
      if (lastMark && high >= distance) {
        return distance;
      }
      after = where(high);
    }
    if (after != beyond) {
      continue; // no change of side across the stretch, or not the one asked for: the certified answer stands
    }
    double low = mark.low - pad;
    PointClass before = low > 0. ? where(low) : atOrigin;
    for (double step = 10. * pad; step < outTo && before == PointClass::Surface; step *= 10.) {
      low = mark.low - step;
      before = low > 0. ? where(low) : atOrigin;
    }
    if (before != start) {
      continue;
    }
    // a band mark's other side must hold for twice the band along the ray, so that a sliver between faces is no crossing
    if (mark.slope > 0. && high + 2. * band / std::max(mark.slope, 1e-2) < reach &&
        where(high + 2. * band / std::max(mark.slope, 1e-2)) != beyond) {
      continue;
    }
    if (distance <= high) {
      return distance; // the certified crossing lies in the window and is the better answer
    }
    // the band along the ray: its first point off the start side, and its last point before the other side
    low = std::max(low, 0.);
    double first = high;
    for (double a = low, b = high; b - a > kTolerance;) {
      const double middle = 0.5 * (a + b);
      (where(middle) == start ? a : b) = middle;
      first = b;
    }
    double last = first;
    for (double a = first, b = high; b - a > kTolerance;) {
      const double middle = 0.5 * (a + b);
      (where(middle) == beyond ? b : a) = middle;
      last = a;
    }
    // a band cut by the origin: its near edge; a narrow site in the band: its centre; else the band's middle
    const double centre = 0.5 * (mark.low + mark.high);
    const bool narrow = mark.high - mark.low <= 2. * pad;
    const double crossing = first <= low + kTolerance                             ? first
                            : narrow && centre >= first && centre <= last ? centre
                                                                          : 0.5 * (first + last);
    return crossing <= reach ? crossing : distance;
  }
  return distance;
}

/// resolveGrazeMarks, with \a normal, if given, kept only where the crossing found among the hits still answers.
template <bool wantEntering>
double resolvedWithNormal(const SurfaceData& data, double distance, const Vec3& origin, const Vec3& direction,
                          double stepmax, std::vector<GrazeMark>& marks, Vec3* normal)
{
  const double resolved = resolveGrazeMarks<wantEntering>(data, distance, origin, direction, stepmax, marks);
  if (normal != nullptr && resolved != distance) {
    *normal = {0., 0., 0.};
  }
  return resolved;
}

/// Ray parity of a full intersection list (sorts in place); a mixed-sense cluster is a graze and counts even.
inline bool oddCrossingParity(std::vector<RayHit>& hits, const Vec3& rayDirection)
{
  int crossings = 0;
  forEachCrossingCluster(hits, rayDirection, [&](size_t, size_t, CrossingSense sense) {
    if (sense != CrossingSense::Tangential) {
      ++crossings;
    }
    return true;
  });
  return (crossings & 1) != 0;
}

/// The squared distance to the nearest safety anchor, inflated by a hair: an upper bound on the exact answer.
/// It prunes only nodes that cannot win, so the value and index stay the loop's; infinity without anchors.
inline double anchorSeedDistanceSq(const SurfaceData& data, const Vec3& point)
{
  double bestDistanceSq = std::numeric_limits<double>::infinity();
  for (const auto& anchor : data.safetyAnchors) {
    bestDistanceSq = std::min(bestDistanceSq, normSq(point - anchor));
  }
  if (!std::isfinite(bestDistanceSq)) {
    return bestDistanceSq;
  }
  // the relative term dominates the roundings, the absolute one the anchors' on-patch tolerance
  const double inflated = std::sqrt(bestDistanceSq) * (1. + 1.e-12) + 1.e-10;
  return inflated * inflated;
}

} // namespace detail

namespace detail
{
/// A ray walk over the cover boxes, from the framed ray \a walk, on the backend that serves this solid's ray queries.
/// The visitor lowers the walk's float tmax to a parameter t of the caller's ray with accel::walkBound(walk, t).
template <typename Visitor>
void visitSurfaceRay(const SurfaceData& data, const accel::FramedRay& walk, const double* direction, float& tmax,
                     Visitor&& visitor)
{
  if (walk.misses) {
    return;
  }
#ifdef HEPCAD_HAS_EMBREE
  if (data.embree) {
    accel::visitRay(*data.embree, walk.start, direction, 0.f, tmax, visitor);
    return;
  }
#endif
  accel::visitRay(data.accel, walk.start, direction, 0.f, tmax, visitor);
}

/// A containment walk over the cover boxes, with the point in the BVH's frame, on the backend that serves this
/// solid's containment queries.
template <typename Visitor>
bool visitSurfaceContaining(const SurfaceData& data, const double* point, Visitor&& visitor)
{
  const double framed[3] = {point[0] - data.frame.centre[0], point[1] - data.frame.centre[1],
                            point[2] - data.frame.centre[2]};
#ifdef HEPCAD_HAS_EMBREE
  if (data.embree && data.options.embreeContaining) {
    return accel::visitContaining(*data.embree, framed, visitor);
  }
#endif
  return accel::visitContaining(data.accel, framed, visitor);
}

/// How far along the caller's ray a walk must go to keep the whole cluster of a hit \a best from the advanced origin.
inline double clusterReach(const SurfaceData& data, double advance, double best)
{
  return advance + best + clusterMargin(best) + data.frame.pad;
}
} // namespace detail

/// Visit every surface one of whose cover-box leaves is traversed by the (unbounded) ray,
/// each exactly once however many of its boxes the ray crosses.
template <typename SurfaceVisitor>
void visitRayCandidates(const SurfaceData& data, const Vec3& rayOrigin, const Vec3& rayDirection,
                        SurfaceVisitor&& visitor)
{
  const double origin[3] = {rayOrigin.xCoord, rayOrigin.yCoord, rayOrigin.zCoord};
  const double direction[3] = {rayDirection.xCoord, rayDirection.yCoord, rayDirection.zCoord};
  float tmax = std::numeric_limits<bvh2::Scalar>::max();
  detail::SurfaceVisitMarker marker(data.surfaces.size());
  const accel::FramedRay walk = detail::framedRay(data, origin, direction);
  detail::visitSurfaceRay(data, walk, direction, tmax, [&](size_t primitive, float&) {
    const size_t surfaceIndex = static_cast<size_t>(data.primitiveSurface[primitive]);
    if (marker.firstVisit(surfaceIndex)) {
      visitor(*data.surfaces[surfaceIndex]);
    }
  });
}

namespace detail
{

/// Distance to the nearest entering (\a wantEntering) or exiting crossing within \a stepmax, else kBig.
/// The patches are intersected from advancedOrigin(); the walk's bound shrinks to past the best candidate's cluster.
/// \a normal, if given, receives the crossing's patch normal, or zero where a graze mark decided or nothing was hit.
template <bool wantEntering>
double nearestCrossing(const SurfaceData& data, const Vec3& rayOrigin, const Vec3& rayDirection, double stepmax,
                       Vec3* normal = nullptr)
{
  static thread_local std::vector<RayHit> collectedHitsStore;
  auto& collectedHits = boundThreadLocal(collectedHitsStore);
  std::vector<GrazeMark> grazes;
  constexpr CrossingSense wanted = wantEntering ? CrossingSense::Entering : CrossingSense::Exiting;

  // Hits are classified with their neighbours, since a graze crosses nothing. If pruning stopped at a candidate
  // that turns out to be a graze, redo the query without pruning: both passes must return the same number.
  long long candidates = 0;
  const double origin[3] = {rayOrigin.xCoord, rayOrigin.yCoord, rayOrigin.zCoord};
  const double direction[3] = {rayDirection.xCoord, rayDirection.yCoord, rayDirection.zCoord};
  // hit distances are from the advanced origin, so stepmax is shortened by the advance
  const AdvancedOrigin start = advancedOrigin(data, rayOrigin, rayDirection);
  const double reach = stepmax - start.advance;
  const accel::FramedRay walk = framedRay(data, origin, direction);
  for (int attempt = 0; attempt < 2; ++attempt) {
    const bool pruning = gRayTMaxPruning && attempt == 0;
    collectedHits.clear();
    grazes.clear();

    double bestCandidate = kBig;
    float tmax = accel::walkBound(walk, stepmax);
    SurfaceVisitMarker marker(data.surfaces.size());
    detail::visitSurfaceRay(data, walk, direction, tmax, [&](size_t primitive, float& rayTmax) {
      const size_t surfaceIndex = static_cast<size_t>(data.primitiveSurface[primitive]);
      if (!marker.firstVisit(surfaceIndex)) {
        return;
      }
      const BoundedSurface& surface = *data.surfaces[surfaceIndex];
      ++candidates;
      // the per-surface bound keeps a margin past the candidate, so its cluster partners are never cut
      const double bound = pruning ? std::min(reach, bestCandidate + clusterMargin(bestCandidate)) : reach;
      const size_t firstNewHit = collectedHits.size();
      surface.appendIntersections(start.origin, rayDirection, kDistanceRayTolerance - start.advance, bound,
                                  collectedHits);
      dropOutsideTrimHits(collectedHits, firstNewHit, &grazes, start.advance, &rayDirection, wanted);
      for (size_t hitIndex = firstNewHit; hitIndex < collectedHits.size(); ++hitIndex) {
        const RayHit& hit = collectedHits[hitIndex];
        if (crossingSense(hit, rayDirection) == wanted && hit.distance < bestCandidate) {
          bestCandidate = hit.distance;
        }
      }
      // a lowered tmax prunes the rest of the traversal
      if (pruning && bestCandidate < reach) {
        rayTmax = std::min(rayTmax, accel::walkBound(walk, clusterReach(data, start.advance, bestCandidate)));
      }
    });

    bool grazedFirst = false;
    const double distance =
      nearestCrossingInHits<wantEntering>(collectedHits, rayDirection, grazedFirst, start.advance, normal,
                                          bandCrossingCheck<wantEntering>(data, rayOrigin, rayDirection, stepmax, !pruning));
    if (!pruning || !grazedFirst) {
      gRayCandidateCount += candidates;
      return grazes.empty() ? distance : resolvedWithNormal<wantEntering>(data, distance, rayOrigin, rayDirection,
                                                                         stepmax, grazes, normal);
    }
  }
  gRayCandidateCount += candidates;
  return kBig; // unreachable: the second attempt never prunes
}

/// Same query without the BVH: visit every surface. Oracle and baseline for nearestCrossing.
template <bool wantEntering>
double nearestCrossingLoop(const SurfaceData& data, const Vec3& rayOrigin, const Vec3& rayDirection, double stepmax)
{
  static thread_local std::vector<RayHit> collectedLoopHitsStore;
  auto& collectedLoopHits = boundThreadLocal(collectedLoopHitsStore);
  std::vector<GrazeMark> grazes;

  // No pruning at all here: this is the oracle the accelerated query is checked against, so it
  // trades the shrinking upper bound for having every hit in hand and needing no retry.
  collectedLoopHits.clear();
  const AdvancedOrigin start = advancedOrigin(data, rayOrigin, rayDirection);
  for (const auto& surface : data.surfaces) {
    surface->appendIntersections(start.origin, rayDirection, kDistanceRayTolerance - start.advance,
                                 stepmax - start.advance, collectedLoopHits);
  }
  dropOutsideTrimHits(collectedLoopHits, 0, &grazes, start.advance, &rayDirection,
                      wantEntering ? CrossingSense::Entering : CrossingSense::Exiting);
  bool grazedFirst = false;
  const double distance =
    nearestCrossingInHits<wantEntering>(collectedLoopHits, rayDirection, grazedFirst, start.advance, nullptr,
                                        bandCrossingCheck<wantEntering>(data, rayOrigin, rayDirection, stepmax, true));
  return grazes.empty() ? distance
                        : resolveGrazeMarks<wantEntering>(data, distance, rayOrigin, rayDirection, stepmax, grazes);
}

/// Parity of the ray's crossings with the surface set, through the BVH or the loop; \a ambiguous reports a trim-band tie-break.
inline bool parityAlong(const SurfaceData& data, const Vec3& point, const Vec3& direction, bool useBVH,
                        bool* ambiguous = nullptr)
{
  // reused across calls so containment allocates nothing on the hot path; the capacity is paid
  // once per thread. Distinct from the distance queries' buffers, which are their own.
  static thread_local std::vector<RayHit> parityHitsStore;
  auto& parityHits = boundThreadLocal(parityHitsStore);
  parityHits.clear();
  const AdvancedOrigin start = advancedOrigin(data, point, direction);
  if (useBVH) {
    visitRayCandidates(data, point, direction, [&](const BoundedSurface& surface) {
      surface.appendIntersections(start.origin, direction, kRayTolerance - start.advance, kBig, parityHits);
    });
  } else {
    for (const auto& surface : data.surfaces) {
      surface->appendIntersections(start.origin, direction, kRayTolerance - start.advance, kBig, parityHits);
    }
  }
  if (ambiguous != nullptr) {
    *ambiguous = std::any_of(parityHits.begin(), parityHits.end(),
                             [](const RayHit& hit) { return hit.onTrimBoundary; });
  }
  dropOutsideTrimHits(parityHits, 0);
  return oddCrossingParity(parityHits, direction);
}

/// Containment by majority vote over reshootDirections() for a solid that is not a closed 2-manifold; stops at a majority.
/// \a allTiedOnBoundary reports that no direction's parity rested on the geometry alone.
inline bool containsByVote(const SurfaceData& data, const Vec3& point, bool useBVH, bool* allTiedOnBoundary = nullptr)
{
  constexpr int kMajority = 3; // of the five directions
  int inside = 0;              // shots whose parity rests on no trim-boundary tie-break
  int outside = 0;
  int insideOnBoundary = 0; // and shots that do, counted apart
  int outsideOnBoundary = 0;
  for (const auto& direction : reshootDirections()) {
    bool ambiguous = false;
    const bool answer = parityAlong(data, point, direction, useBVH, &ambiguous);
    if (ambiguous) {
      answer ? ++insideOnBoundary : ++outsideOnBoundary;
    } else {
      answer ? ++inside : ++outside;
    }
    if (inside >= kMajority || outside >= kMajority) {
      break;
    }
  }
  if (allTiedOnBoundary != nullptr) {
    *allTiedOnBoundary = (inside == outside);
  }
  // Decide among the shots that rest on the geometry unless they tie; a genuine tie counts all five.
  if (inside != outside) {
    return inside > outside;
  }
  return (inside + insideOnBoundary) > (outside + outsideOnBoundary);
}

/// Containment of a point off every patch: one parity shot if Reliable, unless it rests on a tie-break; else a vote.
inline bool containsByParity(const SurfaceData& data, const Vec3& point, bool useBVH)
{
  if (data.reliable) {
    bool ambiguous = false;
    const bool answer = parityAlong(data, point, containsTestDirection(), useBVH, &ambiguous);
    if (!ambiguous) {
      return answer;
    }
    // This shot crossed a patch within its own trim accuracy, so its parity rests on a tie-break
    // rather than on the geometry. Re-aim: the sliver belongs to the ray, not to the point.
    return containsByVote(data, point, useBVH);
  }
  return containsByVote(data, point, useBVH);
}

enum class FirstHit { Outside,
                      Inside,
                      Undecided };

/// Inside if the nearest crossing along \a direction leaves the solid, outside if it enters or none is met;
/// undecided on a graze, a tie of opposite senses or a hit in a trim boundary band. Flattened: GCC otherwise keeps the visitor out of line.
[[gnu::flatten]] inline FirstHit firstHitAlong(const SurfaceData& data, const Vec3& point, const Vec3& direction)
{
  static thread_local std::vector<RayHit> firstHitsStore;
  auto& firstHits = boundThreadLocal(firstHitsStore);
  firstHits.clear();
  const double origin[3] = {point.xCoord, point.yCoord, point.zCoord};
  const double rayDirection[3] = {direction.xCoord, direction.yCoord, direction.zCoord};
  const AdvancedOrigin start = advancedOrigin(data, point, direction);
  double nearest = kBig;
  float tmax = std::numeric_limits<float>::max();
  SurfaceVisitMarker marker(data.surfaces.size());
  const accel::FramedRay walk = framedRay(data, origin, rayDirection);
  visitSurfaceRay(data, walk, rayDirection, tmax, [&](size_t primitive, float& rayTmax) {
    const size_t surfaceIndex = static_cast<size_t>(data.primitiveSurface[primitive]);
    if (!marker.firstVisit(surfaceIndex)) {
      return;
    }
    // the bounds keep a margin past the nearest hit, so its cluster partners are never cut
    const double margin = clusterMargin(nearest);
    const size_t firstNewHit = firstHits.size();
    data.surfaces[surfaceIndex]->appendIntersections(start.origin, direction, kRayTolerance - start.advance,
                                                     std::min(kBig, nearest + margin), firstHits);
    for (size_t hitIndex = firstNewHit; hitIndex < firstHits.size(); ++hitIndex) {
      nearest = std::min(nearest, firstHits[hitIndex].distance);
    }
    if (nearest < kBig) {
      rayTmax = std::min(rayTmax, accel::walkBound(walk, clusterReach(data, start.advance, nearest)));
    }
  });
  if (firstHits.empty()) {
    return FirstHit::Outside;
  }
  FirstHit answer = FirstHit::Undecided;
  forEachCrossingCluster(firstHits, direction, [&](size_t firstIndex, size_t endIndex, CrossingSense sense) {
    const bool onBand = std::any_of(firstHits.begin() + firstIndex, firstHits.begin() + endIndex,
                                    [](const RayHit& hit) { return hit.onTrimBoundary; });
    if (!onBand && sense != CrossingSense::Tangential) {
      answer = sense == CrossingSense::Exiting ? FirstHit::Inside : FirstHit::Outside;
    }
    return false;
  });
  return answer;
}

/// Containment of a reliable solid by the nearest crossing along up to three directions; parity decides when all are undecided.
inline bool containsByFirstHit(const SurfaceData& data, const Vec3& point)
{
  const auto& reshoot = reshootDirections();
  const std::array<const Vec3*, 3> directions = {&containsTestDirection(), &reshoot[0], &reshoot[1]};
  for (size_t k = 0; k < directions.size(); ++k) {
    if (k > 0) {
      ++gContainsRetryCount;
    }
    const FirstHit answer = firstHitAlong(data, point, *directions[k]);
    if (answer != FirstHit::Undecided) {
      ++gContainsFirstHitCount;
      return answer == FirstHit::Inside;
    }
  }
  ++gContainsFallbackCount;
  return containsByParity(data, point, true);
}

/// Visit every surface whose widened leaf box holds the point, until the visitor returns true.
template <typename SurfaceVisitor>
bool visitPointCandidates(const SurfaceData& data, const Vec3& point, SurfaceVisitor&& visitor)
{
  const double testPoint[3] = {point.xCoord, point.yCoord, point.zCoord};
  SurfaceVisitMarker marker(data.surfaces.size());
  return detail::visitSurfaceContaining(data, testPoint, [&](size_t primitive) {
    const size_t surfaceIndex = static_cast<size_t>(data.primitiveSurface[primitive]);
    return marker.firstVisit(surfaceIndex) && visitor(*data.surfaces[surfaceIndex]);
  });
}

/// The brute-force nearest patch and its index; the lowest index wins an exact tie, which the normal relies on.
inline double nearestPatchDistanceSqLoop(const SurfaceData& data, const Vec3& point, size_t* closestIndex)
{
  double bestDistanceSq = std::numeric_limits<double>::infinity();
  size_t bestIndex = data.surfaces.size();
  for (size_t index = 0; index < data.surfaces.size(); ++index) {
    const double patchDistanceSq = data.surfaces[index]->distanceSqToPatch(point);
    if (patchDistanceSq < bestDistanceSq) {
      bestDistanceSq = patchDistanceSq;
      bestIndex = index;
    }
  }
  if (closestIndex != nullptr) {
    *closestIndex = bestIndex;
  }
  return bestDistanceSq;
}

/// The surface's safety descent: double bounds, one pruning rule at pop and push, strict when the index is tracked.
template <bool TrackIndex, bool Approximate>
struct PatchSafetyVisitor {
  const SurfaceData& data;
  const Vec3& point;
  const Vec3 framed; ///< the point in the BVH's frame
  const bool unsound;
  SurfaceVisitMarker& marker;
  double bestDistanceSq;
  size_t bestIndex;
  long long candidates = 0;

  double lowerBoundSq(const bvh2::BBox& box) const { return boxDistanceSq(box, framed, unsound); }
  bool pruned(double lowerBound) const
  {
    return TrackIndex ? lowerBound > bestDistanceSq : lowerBound >= bestDistanceSq;
  }
  bool prunedAtPop(double lowerBound) const { return pruned(lowerBound); }
  bool prunedAtPush(double lowerBound) const { return pruned(lowerBound); }
  bool folds(double lowerBound)
  {
    if constexpr (Approximate) {
      constexpr double kThresholdSq = kSafetyApproxThreshold * kSafetyApproxThreshold;
      if (lowerBound > kThresholdSq) {
        bestDistanceSq = std::min(bestDistanceSq, lowerBound);
        return true;
      }
    }
    return false;
  }
  void leaf(size_t primitive)
  {
    const size_t surfaceIndex = static_cast<size_t>(data.primitiveSurface[primitive]);
    if (!marker.firstVisit(surfaceIndex)) {
      return;
    }
    ++candidates;
    const double patchDistanceSq = data.surfaces[surfaceIndex]->distanceSqToPatch(point);
    if (patchDistanceSq < bestDistanceSq) {
      bestDistanceSq = patchDistanceSq;
      bestIndex = surfaceIndex;
    } else if (TrackIndex && patchDistanceSq == bestDistanceSq && surfaceIndex < bestIndex) {
      bestIndex = surfaceIndex;
    }
  }
};

/// Same answer as nearestPatchDistanceSqLoop through the BVH: an ordered descent with a running best.
/// Box and patch distances both err downward, so the safety can only be too small; \a TrackIndex keeps ties for the normal.
/// With \a Approximate a box further away than kSafetyApproxThreshold is not opened and its distance enters the
/// best instead, as in VecGeom's tessellated solid: still a lower bound, exact near the surface, no index.
template <bool TrackIndex, bool Approximate = false>
double nearestPatchDistanceSq(const SurfaceData& data, const Vec3& point, size_t* closestIndex)
{
  if (data.accel.empty()) {
    return nearestPatchDistanceSqLoop(data, point, closestIndex);
  }

  // Seed the running best with the anchor distance; it never displaces the true winner (see anchorSeedDistanceSq).
  SurfaceVisitMarker marker(data.surfaces.size());
  const bool unsound = gSafetyBoundUnsound;
  constexpr double kThresholdSq = kSafetyApproxThreshold * kSafetyApproxThreshold;
  // the boxes are in the BVH's frame; moving the point there in double errs far below their rounding pad
  const Vec3 framed{point.xCoord - data.frame.centre[0], point.yCoord - data.frame.centre[1],
                    point.zCoord - data.frame.centre[2]};
  const double rootBound = boxDistanceSq(data.accel.rootBox(), framed, unsound);
  if (Approximate && rootBound > kThresholdSq) {
    return rootBound;
  }
  PatchSafetyVisitor<TrackIndex, Approximate> visitor{
    data, point, framed, unsound, marker, anchorSeedDistanceSq(data, point), data.surfaces.size()};
  accel::visitPointSafety(data.accel, rootBound, visitor);
  gSafetyCandidateCount += visitor.candidates;
  if (closestIndex != nullptr) {
    *closestIndex = visitor.bestIndex;
  }
  return visitor.bestDistanceSq;
}

inline Vec3 toVec3(const double* point)
{
  return {point[0], point[1], point[2]};
}

} // namespace detail

/// Where \a point is: on the boundary if within kTolerance of a patch, else inside or outside by parity.
inline PointClass classify(const SurfaceData& data, const double* point)
{
  if (data.surfaces.empty()) {
    return PointClass::Outside;
  }

  const Vec3 testPoint = detail::toVec3(point);
  if (data.accel.empty()) {
    // Before the data is finished there is no BVH and no bounding box, so this fallback must come before the box check.
    for (const auto& surface : data.surfaces) {
      if (surface->containsPointOnSurface(testPoint)) {
        return PointClass::Surface;
      }
    }
    return detail::containsByParity(data, testPoint, false) ? PointClass::Inside : PointClass::Outside;
  }

  if (std::abs(testPoint.xCoord - data.origin[0]) > data.half[0] + kTolerance ||
      std::abs(testPoint.yCoord - data.origin[1]) > data.half[1] + kTolerance ||
      std::abs(testPoint.zCoord - data.origin[2]) > data.half[2] + kTolerance) {
    return PointClass::Outside;
  }

  // boundary policy: a point within tolerance of any surface patch is on the boundary
  if (detail::visitPointCandidates(
        data, testPoint, [&](const BoundedSurface& surface) { return surface.containsPointOnSurface(testPoint); })) {
    return PointClass::Surface;
  }

  const bool inside = gFirstHitContainment && data.reliable && data.outwardOriented
                        ? detail::containsByFirstHit(data, testPoint)
                                                            : detail::containsByParity(data, testPoint, true);
  return inside ? PointClass::Inside : PointClass::Outside;
}

/// Containment without the BVH: on a patch, or inside by parity over every surface.
inline bool containsLoop(const SurfaceData& data, const double* point)
{
  if (data.surfaces.empty()) {
    return false;
  }

  const Vec3 testPoint = detail::toVec3(point);
  for (const auto& surface : data.surfaces) {
    if (surface->containsPointOnSurface(testPoint)) {
      return true;
    }
  }

  return detail::containsByParity(data, testPoint, false);
}

/// The parity answer for one explicit \a direction, bypassing the re-shoot policy.
inline bool containsAlongDirection(const SurfaceData& data, const double* point, const double* direction)
{
  if (data.surfaces.empty()) {
    return false;
  }
  const Vec3 testPoint = detail::toVec3(point);
  for (const auto& surface : data.surfaces) {
    if (surface->containsPointOnSurface(testPoint)) {
      return true;
    }
  }
  return detail::parityAlong(data, testPoint, normalized(detail::toVec3(direction)), !data.accel.empty());
}

/// The ray distance without the BVH to the nearest entering crossing within \a stepmax, else kBig.
inline double distanceToInLoop(const SurfaceData& data, const double* point, const double* dir, double stepmax)
{
  if (data.surfaces.empty()) {
    return kBig;
  }
  return detail::nearestCrossingLoop<true>(data, detail::toVec3(point), detail::toVec3(dir), stepmax);
}

/// The ray distance without the BVH to the nearest exiting crossing within \a stepmax, else kBig.
namespace detail
{
inline double exitThroughCrack(const SurfaceData& data, const Vec3& origin, const Vec3& direction, double stepmax);
} // namespace detail

inline double distanceToOutLoop(const SurfaceData& data, const double* point, const double* dir, double stepmax)
{
  if (data.surfaces.empty()) {
    return kBig;
  }
  const double distance = detail::nearestCrossingLoop<false>(data, detail::toVec3(point), detail::toVec3(dir), stepmax);
  return distance < kBig ? distance : detail::exitThroughCrack(data, detail::toVec3(point), detail::toVec3(dir), stepmax);
}

/// The ray distance to the nearest entering crossing within \a stepmax, else kBig.
inline double distanceToIn(const SurfaceData& data, const double* point, const double* dir, double stepmax)
{
  if (data.surfaces.empty()) {
    return kBig;
  }
  if (data.accel.empty()) {
    // before the data is finished there is no acceleration structure yet; stay usable via the plain loop
    return distanceToInLoop(data, point, dir, stepmax);
  }

  // cheap reject: a per-axis gap to the bounding box beyond stepmax means no reachable crossing
  for (int dimension = 0; dimension < 3; ++dimension) {
    const double lower = data.origin[dimension] - data.half[dimension];
    const double upper = data.origin[dimension] + data.half[dimension];
    if (lower - point[dimension] > stepmax + kBVHBoxTolerance ||
        point[dimension] - upper > stepmax + kBVHBoxTolerance) {
      return kBig;
    }
  }

  return detail::nearestCrossing<true>(data, detail::toVec3(point), detail::toVec3(dir), stepmax);
}

namespace detail
{
/// The exit of a ray from a point not outside that met no exiting crossing, so it leaves through a crack between faces
/// wider than their band, or never runs inside past its first probe: the first point classify puts outside,
/// marching to the bounding sphere, bisected back to the edge of the outside; kBig when there is none within \a stepmax.
inline double exitThroughCrack(const SurfaceData& data, const Vec3& origin, const Vec3& direction, double stepmax)
{
  if (data.accel.empty() || !(data.radius > 0.)) {
    return kBig;
  }
  const auto where = [&](double t) {
    const Vec3 p = origin + direction * t;
    const double q[3] = {p.xCoord, p.yCoord, p.zCoord};
    return classify(data, q);
  };
  const auto outside = [&](double t) { return where(t) == PointClass::Outside; };
  // only to an end that is outside: else the answer stands (an exit beyond stepmax, say)
  const Vec3 centre{data.origin[0], data.origin[1], data.origin[2]};
  const double far = std::min(stepmax, std::max(0., dot(centre - origin, direction)) + 1.01 * data.radius);
  if (!outside(far)) {
    return kBig;
  }
  constexpr int kSteps = 1000;
  double inside = 0.;
  bool insideSeen = false;
  for (int k = 1; k <= kSteps; ++k) {
    const double t = far * k / kSteps;
    const PointClass at = where(t);
    if (at == PointClass::Outside) {
      if (!insideSeen) {
        // an inside stretch shorter than the grid step: probed from the start, by tens
        for (double probe = std::max(clusterMargin(0.), 10. * kTolerance); probe < t; probe *= 10.) {
          if (where(probe) == PointClass::Inside) {
            inside = probe;
            insideSeen = true;
            break;
          }
        }
      }
      // from an outside start that never runs inside there is no exit to find
      if (!insideSeen && where(0.) == PointClass::Outside) {
        return kBig;
      }
      double a = inside, b = t;
      while (b - a > kIntersectionTolerance) {
        const double middle = 0.5 * (a + b);
        (outside(middle) ? b : a) = middle;
      }
      return b;
    }
    inside = t;
    insideSeen = insideSeen || at == PointClass::Inside;
  }
  return kBig;
}
} // namespace detail

/// The ray distance to the nearest exiting crossing within \a stepmax, else kBig; through a crack when no face is crossed.
/// With \a normal, the exit's patch normal, pointing out of the solid, or zero where none is known.
inline double distanceToOut(const SurfaceData& data, const double* point, const double* dir, double stepmax,
                            double* normal = nullptr)
{
  Vec3 exitNormal{0., 0., 0.};
  double distance = kBig;
  if (!data.surfaces.empty()) {
    // no bounding-box reject here: the point is inside by contract, so the box is always reachable
    distance = data.accel.empty() ? distanceToOutLoop(data, point, dir, stepmax)
                                  : detail::nearestCrossing<false>(data, detail::toVec3(point), detail::toVec3(dir),
                                                                   stepmax, normal != nullptr ? &exitNormal : nullptr);
    if (distance >= kBig) {
      distance = detail::exitThroughCrack(data, detail::toVec3(point), detail::toVec3(dir), stepmax);
    }
  }
  if (normal != nullptr) {
    normal[0] = exitNormal.xCoord;
    normal[1] = exitNormal.yCoord;
    normal[2] = exitNormal.zCoord;
  }
  return distance;
}

/// The distance to the nearest patch, rounded down by one ulp so that it is never too large; \a approximate stops early far away.
inline double safety(const SurfaceData& data, const double* point, bool approximate)
{
  if (data.surfaces.empty()) {
    return kBig;
  }
  const double bestDistanceSq = approximate
                                  ? detail::nearestPatchDistanceSq<false, true>(data, detail::toVec3(point), nullptr)
                                  : detail::nearestPatchDistanceSq<false>(data, detail::toVec3(point), nullptr);
  return std::nextafter(std::sqrt(bestDistanceSq), 0.);
}

/// The safety without the BVH: the oracle the traversal must match bit for bit.
inline double safetyLoop(const SurfaceData& data, const double* point)
{
  if (data.surfaces.empty()) {
    return kBig;
  }
  const double bestDistanceSq = detail::nearestPatchDistanceSqLoop(data, detail::toVec3(point), nullptr);
  return std::nextafter(std::sqrt(bestDistanceSq), 0.);
}

/// The index of the nearest patch, or the surface count without surfaces.
inline size_t nearestSurface(const SurfaceData& data, const Vec3& point, bool useLoop = false)
{
  size_t closestIndex = data.surfaces.size();
  if (useLoop) {
    detail::nearestPatchDistanceSqLoop(data, point, &closestIndex);
  } else if (!data.surfaces.empty()) {
    detail::nearestPatchDistanceSq<true>(data, point, &closestIndex);
  }
  return closestIndex;
}

/// The outward normal of the nearest patch, turned along \a dir when given; (1, 0, 0) without surfaces.
inline void normal(const SurfaceData& data, const double* point, const double* dir, double* norm, bool useLoop = false)
{
  const Vec3 testPoint = detail::toVec3(point);
  const size_t closestIndex = nearestSurface(data, testPoint, useLoop);
  if (closestIndex >= data.surfaces.size()) {
    norm[0] = 1.;
    norm[1] = 0.;
    norm[2] = 0.;
    return;
  }

  Vec3 outward = data.surfaces[closestIndex]->normalAt(testPoint);
  if (dir != nullptr) {
    const Vec3 direction = detail::toVec3(dir);
    if (dot(outward, direction) < 0.) {
      outward = outward * -1.;
    }
  }
  norm[0] = outward.xCoord;
  norm[1] = outward.yCoord;
  norm[2] = outward.zCoord;
}

/// The sign that turns \a norm at the surface point \a point outward, from the solid's \a classifyAt on both sides.
/// The probes start beyond the surface band \a band (free-form faces have the model tolerance) and step ten times
/// further until the two sides differ; the same class on both sides means a wall or slot was straddled. Without a
/// decision \a norm is kept.
template <class Classify>
double outwardSign(const double* point, const double* norm, Classify&& classifyAt, double band = 0.)
{
  constexpr double kNormalProbe = 1.e-6, kNormalProbeLimit = 1.e-2;
  for (double step = std::max(kNormalProbe, 2. * band); step <= kNormalProbeLimit; step *= 10.) {
    const double ahead[3] = {point[0] + step * norm[0], point[1] + step * norm[1], point[2] + step * norm[2]};
    const double behind[3] = {point[0] - step * norm[0], point[1] - step * norm[1], point[2] - step * norm[2]};
    const PointClass front = classifyAt(ahead), back = classifyAt(behind);
    if (front != back) {
      return front == PointClass::Outside || back == PointClass::Inside ? 1. : -1.;
    }
  }
  return 1.;
}

/// The outward normal at a surface point: the nearest patch's own normal, its sign checked by \a classifyAt, the
/// solid's containment, beyond that patch's surface band. The check stays even on an outward-oriented solid, since
/// a converted part can carry coincident faces of opposite orientation.
template <class Classify>
void outwardNormal(const SurfaceData& data, const double* point, double* norm, Classify&& classifyAt)
{
  const Vec3 testPoint = detail::toVec3(point);
  const size_t closestIndex = nearestSurface(data, testPoint);
  if (closestIndex >= data.surfaces.size()) {
    norm[0] = 1.;
    norm[1] = 0.;
    norm[2] = 0.;
    return;
  }
  const BoundedSurface& surface = *data.surfaces[closestIndex];
  const Vec3 n = surface.normalAt(testPoint);
  norm[0] = n.xCoord;
  norm[1] = n.yCoord;
  norm[2] = n.zCoord;
  const double sign = outwardSign(point, norm, classifyAt, surface.boundaryTolerance());
  for (int k = 0; k < 3; ++k) {
    norm[k] *= sign;
  }
}

/// The enclosed volume by the divergence theorem over every patch.
inline double capacity(const SurfaceData& data)
{
  double volume = 0.;
  for (const auto& surface : data.surfaces) {
    volume += surface->capacityContribution();
  }
  return std::abs(volume);
}

/// Distinct surfaces whose cover boxes the ray traverses; -1 without a BVH.
inline int countRayCandidates(const SurfaceData& data, const double* point, const double* direction)
{
  if (data.accel.empty()) {
    return -1;
  }
  int candidates = 0;
  visitRayCandidates(data, detail::toVec3(point), detail::toVec3(direction), [&](const BoundedSurface&) { ++candidates; });
  return candidates;
}

/// Move \a point onto \a surface: Newton on the patch distance, then, when that does not end on the patch (a free-form
/// face, whose patch distance is a lower bound and zero inside its control hull), the nearest crossing of the normal line.
/// True when the result passes the patch's own on-surface test.
inline bool projectOntoPatch(const BoundedSurface& surface, Vec3& point, double tolerance)
{
  const double toleranceSq = tolerance * tolerance;
  Vec3 current = point;
  double currentDistanceSq = surface.distanceSqToPatch(current);
  for (int iteration = 0; iteration < 8 && currentDistanceSq > toleranceSq; ++iteration) {
    const double distance = std::sqrt(currentDistanceSq);
    const Vec3 normal = surface.normalAt(current);
    const Vec3 inward{current.xCoord - distance * normal.xCoord, current.yCoord - distance * normal.yCoord,
                      current.zCoord - distance * normal.zCoord};
    const Vec3 outward{current.xCoord + distance * normal.xCoord, current.yCoord + distance * normal.yCoord,
                       current.zCoord + distance * normal.zCoord};
    const double inwardDistanceSq = surface.distanceSqToPatch(inward);
    const double outwardDistanceSq = surface.distanceSqToPatch(outward);
    const double bestDistanceSq = std::min(inwardDistanceSq, outwardDistanceSq);
    // not converging: the nearest patch point lies on the trim wire, or the distance is only a bound
    if (!(bestDistanceSq < currentDistanceSq)) {
      break;
    }
    current = (inwardDistanceSq < outwardDistanceSq) ? inward : outward;
    currentDistanceSq = bestDistanceSq;
  }
  if (currentDistanceSq <= toleranceSq && surface.containsPointOnSurface(current)) {
    point = current;
    return true;
  }
  // the normal line through the patch's whole box, so that any crossing of it is found
  Vec3 lower{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::infinity()};
  Vec3 upper = lower * -1.;
  surface.conservativeBounds(lower, upper);
  const double reach = norm(upper - lower) + norm(current - (lower + upper) * 0.5);
  const Vec3 normal = surface.normalAt(current);
  static thread_local std::vector<RayHit> hitsStore;
  auto& hits = boundThreadLocal(hitsStore);
  hits.clear();
  surface.appendIntersections(current - normal * reach, normal, 0., 2. * reach, hits);
  double nearest = std::numeric_limits<double>::infinity();
  for (const auto& hit : hits) {
    if (!hit.outsideTrim && hit.grazeWidth == 0.f && std::abs(hit.distance - reach) < std::abs(nearest - reach)) {
      nearest = hit.distance;
    }
  }
  if (!std::isfinite(nearest)) {
    return false;
  }
  const Vec3 crossing = current - normal * reach + normal * nearest;
  if (!surface.containsPointOnSurface(crossing)) {
    return false;
  }
  point = crossing;
  return true;
}

} // namespace hepcad::surface

#endif
