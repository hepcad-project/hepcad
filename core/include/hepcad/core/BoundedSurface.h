// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0
/// \author Sandro Wenzel <sandro.wenzel@cern.ch>
/// \since 2026-07

/// \file BoundedSurface.h
/// \brief Analytic bounded surfaces, trim wires and closure checks: the geometry of the exact surface solid.

#ifndef HEPCAD_CORE_BOUNDEDSURFACE_H
#define HEPCAD_CORE_BOUNDEDSURFACE_H

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace hepcad::surface
{

/// \name Numerical conventions: the tolerances shared by all bounded-surface code
/// @{
inline constexpr double kTolerance = 1.e-9; ///< generic length tolerance
inline constexpr double kToleranceSq = kTolerance * kTolerance;
inline constexpr double kAreaTolerance = 1.e-18;        ///< degenerate (zero) parametric area
inline constexpr double kRayTolerance = 1.e-9;          ///< minimum positive ray parameter t
inline constexpr double kIntersectionTolerance = 1.e-7; ///< clustering of near-equal intersections
inline constexpr double kClosureQuantum = 1.e-7;        ///< vertex quantization for closure matching
/// Wire-closure tolerance, a 3D length in cm through the surface metric: the CAD extractor's endpoint precision.
inline constexpr double kWireJoinTolerance = 1.e-6;
/// The wire-join band for a model with a declared tolerance: that tolerance when looser than kWireJoinTolerance, else the floor.
inline constexpr double wireJoinToleranceFor(double modelTolerance)
{
  return modelTolerance > kWireJoinTolerance ? modelTolerance : kWireJoinTolerance;
}
/// Default chord flatness of the adaptive B-spline sampler, in parametric units; a face's band may ask for less.
inline constexpr double kBSplineFlatness = 1.e-5;
inline constexpr double kBSplineFlatnessSq = kBSplineFlatness * kBSplineFlatness;
/// The finest flatness a face's band may ask of its B-spline trims, in parametric units.
inline constexpr double kBSplineFlatnessFloor = 1.e-8;
/// The most segments a refined B-spline trim may have, in multiples of its count at kBSplineFlatness.
inline constexpr double kBSplineSegmentCap = 16.;
/// The sampler's deepest bisection of a B-spline's parameter range.
inline constexpr int kBSplineMaxDepth = 20;
/// Rim-matching distance in cm when the model states no tolerance: the extractor precision, as kWireJoinTolerance.
inline constexpr double kRimMatchTolerance = 1.e-6;

/// Margin of the bounding-box reject of distanceToIn; the BVH boxes are padded relative to the solid (accel::Frame).
inline constexpr double kBVHBoxTolerance = 1.e-3;
/// Zero threshold of solveQuarticReal's branch tests, in machine epsilons relative to the normalised terms: dimensionless.
inline constexpr double kQuarticEpsilon = 32. * 2.220446049250313e-16;
/// Largest error of the constant term of Ferrari's factors on the normalised quartic before the roots are bracketed instead.
inline constexpr double kQuarticFactorTolerance = 1.e-12;
/// Largest residual of a polished root relative to the quartic's terms or its slope there: dimensionless.
inline constexpr double kQuarticResidualTolerance = 1.e-12;
/// @}

/// A 2D point/vector in a surface's parametric (u, v) domain.
struct Vec2 {
  double uCoord = 0.;
  double vCoord = 0.;
};

/// A 3D point/vector in the solid's local frame.
struct Vec3 {
  double xCoord = 0.;
  double yCoord = 0.;
  double zCoord = 0.;
};

inline Vec3 operator+(const Vec3& firstVector, const Vec3& secondVector)
{
  return {firstVector.xCoord + secondVector.xCoord, firstVector.yCoord + secondVector.yCoord,
          firstVector.zCoord + secondVector.zCoord};
}

inline Vec3 operator-(const Vec3& firstVector, const Vec3& secondVector)
{
  return {firstVector.xCoord - secondVector.xCoord, firstVector.yCoord - secondVector.yCoord,
          firstVector.zCoord - secondVector.zCoord};
}

inline Vec3 operator*(const Vec3& vector, double scale)
{
  return {vector.xCoord * scale, vector.yCoord * scale, vector.zCoord * scale};
}

inline Vec3 operator*(double scale, const Vec3& vector)
{
  return vector * scale;
}

inline Vec2 operator-(const Vec2& firstPoint, const Vec2& secondPoint)
{
  return {firstPoint.uCoord - secondPoint.uCoord, firstPoint.vCoord - secondPoint.vCoord};
}

/// The 3D length squared of parametric displacement \a delta under the first fundamental form (\a gUU, \a gUV, \a gVV).
inline double parametricLengthSq(double gUU, double gUV, double gVV, const Vec2& delta)
{
  return gUU * delta.uCoord * delta.uCoord + 2. * gUV * delta.uCoord * delta.vCoord +
         gVV * delta.vCoord * delta.vCoord;
}

/// How a wire converts a parametric separation into a 3D length: the owning surface's first fundamental form, or the identity.
struct ParametricMetric {
  using Evaluate = void (*)(const void* context, const Vec2& uv, double& gUU, double& gUV, double& gVV);

  Evaluate evaluate = nullptr;
  const void* context = nullptr;

  /// The 3D length squared spanned by the parametric displacement \a delta starting at \a uv.
  double lengthSq(const Vec2& uv, const Vec2& delta) const
  {
    if (evaluate == nullptr) {
      return delta.uCoord * delta.uCoord + delta.vCoord * delta.vCoord;
    }
    double gUU = 1.;
    double gUV = 0.;
    double gVV = 1.;
    evaluate(context, uv, gUU, gUV, gVV);
    return parametricLengthSq(gUU, gUV, gVV, delta);
  }

  /// The 3D distance squared between two nearby parametric points, with the form evaluated at \a from.
  double distanceSq(const Vec2& from, const Vec2& to) const { return lengthSq(from, to - from); }

  /// The largest 3D length a unit parametric displacement spans at \a uv: the square root of the larger eigenvalue.
  double maxScale(const Vec2& uv) const
  {
    if (evaluate == nullptr) {
      return 1.;
    }
    double gUU = 1.;
    double gUV = 0.;
    double gVV = 1.;
    evaluate(context, uv, gUU, gUV, gVV);
    const double trace = gUU + gVV;
    const double determinant = gUU * gVV - gUV * gUV;
    // the eigenvalues of a symmetric 2x2 form, guarded against a slightly negative discriminant
    const double discriminant = std::max(0., trace * trace - 4. * determinant);
    return std::sqrt(std::max(0., 0.5 * (trace + std::sqrt(discriminant))));
  }
};

/// A ParametricMetric that defers to \a surface, which must outlive it. Every use here is a
/// surface building its own wires inside initialize(), so that holds by construction.
template <typename Surface>
inline ParametricMetric parametricMetricOf(const Surface& surface)
{
  return {[](const void* context, const Vec2& uv, double& gUU, double& gUV, double& gVV) {
            static_cast<const Surface*>(context)->parametricMetric(uv, gUU, gUV, gVV);
          },
          &surface};
}

inline double dot(const Vec3& firstVector, const Vec3& secondVector)
{
  return firstVector.xCoord * secondVector.xCoord + firstVector.yCoord * secondVector.yCoord +
         firstVector.zCoord * secondVector.zCoord;
}

inline Vec3 cross(const Vec3& firstVector, const Vec3& secondVector)
{
  return {firstVector.yCoord * secondVector.zCoord - firstVector.zCoord * secondVector.yCoord,
          firstVector.zCoord * secondVector.xCoord - firstVector.xCoord * secondVector.zCoord,
          firstVector.xCoord * secondVector.yCoord - firstVector.yCoord * secondVector.xCoord};
}

inline double normSq(const Vec3& vector)
{
  return dot(vector, vector);
}

inline double norm(const Vec3& vector)
{
  return std::sqrt(normSq(vector));
}

inline Vec3 normalized(const Vec3& vector)
{
  const double vectorNorm = norm(vector);
  if (vectorNorm <= kTolerance) {
    return {};
  }
  return vector * (1. / vectorNorm);
}

inline double component(const Vec3& vector, int dimension)
{
  if (dimension == 0) {
    return vector.xCoord;
  }
  if (dimension == 1) {
    return vector.yCoord;
  }
  return vector.zCoord;
}

inline void assignComponent(Vec3& vector, int dimension, double value)
{
  if (dimension == 0) {
    vector.xCoord = value;
  } else if (dimension == 1) {
    vector.yCoord = value;
  } else {
    vector.zCoord = value;
  }
}

inline bool finite(const Vec2& point)
{
  return std::isfinite(point.uCoord) && std::isfinite(point.vCoord);
}

inline bool finite(const Vec3& point)
{
  return std::isfinite(point.xCoord) && std::isfinite(point.yCoord) && std::isfinite(point.zCoord);
}

inline double distanceSq(const Vec2& firstPoint, const Vec2& secondPoint)
{
  const double deltaU = firstPoint.uCoord - secondPoint.uCoord;
  const double deltaV = firstPoint.vCoord - secondPoint.vCoord;
  return deltaU * deltaU + deltaV * deltaV;
}

inline double distanceSq(const Vec3& firstPoint, const Vec3& secondPoint)
{
  return normSq(firstPoint - secondPoint);
}

inline double cross2D(const Vec2& firstVector, const Vec2& secondVector)
{
  return firstVector.uCoord * secondVector.vCoord - firstVector.vCoord * secondVector.uCoord;
}

inline double pointSegmentDistanceSq(const Vec2& point, const Vec2& segmentStart, const Vec2& segmentEnd)
{
  const Vec2 segmentVector = segmentEnd - segmentStart;
  const double segmentLengthSq = segmentVector.uCoord * segmentVector.uCoord + segmentVector.vCoord * segmentVector.vCoord;
  if (segmentLengthSq <= kToleranceSq) {
    return distanceSq(point, segmentStart);
  }
  const double pointProjection = ((point.uCoord - segmentStart.uCoord) * segmentVector.uCoord +
                                  (point.vCoord - segmentStart.vCoord) * segmentVector.vCoord) /
                                 segmentLengthSq;
  const double clampedProjection = std::max(0., std::min(1., pointProjection));
  const Vec2 closestPoint{segmentStart.uCoord + clampedProjection * segmentVector.uCoord,
                          segmentStart.vCoord + clampedProjection * segmentVector.vCoord};
  return distanceSq(point, closestPoint);
}

inline double pointSegmentDistanceSq(const Vec3& point, const Vec3& segmentStart, const Vec3& segmentEnd)
{
  const Vec3 segmentVector = segmentEnd - segmentStart;
  const double segmentLengthSq = normSq(segmentVector);
  if (segmentLengthSq <= kToleranceSq) {
    return distanceSq(point, segmentStart);
  }
  const double pointProjection = dot(point - segmentStart, segmentVector) / segmentLengthSq;
  const double clampedProjection = std::max(0., std::min(1., pointProjection));
  const Vec3 closestPoint = segmentStart + segmentVector * clampedProjection;
  return distanceSq(point, closestPoint);
}

/// \name First fundamental forms by surface family, shared by the surfaces and the sidecar reader
/// @{

/// Plane: the frame axes carry the domain's units and need be neither unit nor orthogonal, which
/// makes this the only family with a cross term.
inline void planeParametricMetric(const Vec3& axisU, const Vec3& axisV, double& gUU, double& gUV, double& gVV)
{
  gUU = dot(axisU, axisU);
  gUV = dot(axisU, axisV);
  gVV = dot(axisV, axisV);
}

/// Cylinder, (u, v) = (phi[rad], h[cm]).
inline void cylinderParametricMetric(double radius, double& gUU, double& gUV, double& gVV)
{
  gUU = radius * radius;
  gUV = 0.;
  gVV = 1.;
}

/// Cone, (u, v) = (phi[rad], h[cm]). \a radiusAtHeight is r(v), which reaches zero at an apex;
/// a step in h also walks along the slope, hence gVV > 1.
inline void coneParametricMetric(double radiusAtHeight, double slope, double& gUU, double& gUV, double& gVV)
{
  gUU = radiusAtHeight * radiusAtHeight;
  gUV = 0.;
  gVV = 1. + slope * slope;
}

/// Sphere, (u, v) = (phi[rad], theta[rad]). The azimuthal scale is the radius of the parallel at
/// \a theta, so it vanishes at either pole.
inline void sphereParametricMetric(double radius, double theta, double& gUU, double& gUV, double& gVV)
{
  const double parallelRadius = radius * std::sin(theta);
  gUU = parallelRadius * parallelRadius;
  gUV = 0.;
  gVV = radius * radius;
}

/// Torus, (u, v) = (phiRing[rad], phiTube[rad]). The ring scale runs from R - r to R + r.
inline void torusParametricMetric(double majorRadius, double minorRadius, double phiTube, double& gUU, double& gUV,
                                  double& gVV)
{
  const double ringRadius = majorRadius + minorRadius * std::cos(phiTube);
  gUU = ringRadius * ringRadius;
  gUV = 0.;
  gVV = minorRadius * minorRadius;
}
/// @}

inline bool sameIntersection(double firstDistance, double secondDistance)
{
  return std::abs(firstDistance - secondDistance) <=
         kIntersectionTolerance * std::max(1., std::max(std::abs(firstDistance), std::abs(secondDistance)));
}

/// One ray/surface intersection: the ray parameter and the outward normal; a quadric patch can give several per ray.
struct RayHit {
  double distance = 0.;
  Vec3 normal;
  /// The hit lies within the trim's on-boundary band, so its inside/outside side is a tie-break, not data.
  bool onTrimBoundary = false;
  /// The hit lies outside the trim but within the band: it marks the ray as ambiguous and is never a crossing.
  bool outsideTrim = false;
  /// Nonzero for a free-form graze mark: the length of the undecided stretch that starts at distance.
  float grazeWidth = 0.f;
};

/// One straight line segment of a polygon wire, in a surface's parametric (u, v) domain.
struct SurfaceEdge {
  Vec2 start;
  Vec2 end;

  Vec2 direction() const { return end - start; }

  double lengthSq() const
  {
    const Vec2 delta = end - start;
    return delta.uCoord * delta.uCoord + delta.vCoord * delta.vCoord;
  }

  bool degenerate() const { return lengthSq() <= kToleranceSq; }

  /// Squared distance from a parametric point to this edge.
  double distanceSq(const Vec2& point) const { return pointSegmentDistanceSq(point, start, end); }

  /// Closest point on this edge to \a point. Returns the projected point and its clamped
  /// parameter \a parameter in [0, 1] (0 at start, 1 at end). Degenerate edges return start.
  Vec2 closestPoint(const Vec2& point, double& parameter) const
  {
    const Vec2 segmentVector = end - start;
    const double segmentLengthSq = segmentVector.uCoord * segmentVector.uCoord +
                                   segmentVector.vCoord * segmentVector.vCoord;
    if (segmentLengthSq <= kToleranceSq) {
      parameter = 0.;
      return start;
    }
    const double projection = ((point.uCoord - start.uCoord) * segmentVector.uCoord +
                               (point.vCoord - start.vCoord) * segmentVector.vCoord) /
                              segmentLengthSq;
    parameter = std::max(0., std::min(1., projection));
    return {start.uCoord + parameter * segmentVector.uCoord, start.vCoord + parameter * segmentVector.vCoord};
  }

  /// Accumulate the edge endpoints into a parametric axis-aligned bounding box.
  void extendBounds(Vec2& lower, Vec2& upper) const
  {
    lower.uCoord = std::min({lower.uCoord, start.uCoord, end.uCoord});
    lower.vCoord = std::min({lower.vCoord, start.vCoord, end.vCoord});
    upper.uCoord = std::max({upper.uCoord, start.uCoord, end.uCoord});
    upper.vCoord = std::max({upper.vCoord, start.vCoord, end.vCoord});
  }
};

/// Classification of a parametric point against a closed wire.
enum class WireClassification { Outside,
                                Boundary,
                                Inside };

/// The role a wire plays for a bounded surface. Outer wires bound the material, inner wires
/// (holes) subtract from it. The role fixes the expected winding relative to the surface normal.
enum class WireRole { Outer,
                      Inner };

/// Outcome of wire construction / validation. Valid and Reversed are both usable results;
/// Reversed additionally signals that the orientation had to be normalized (a logged repair).
enum class WireStatus {
  Valid,            ///< well-formed and already correctly oriented
  Reversed,         ///< well-formed but re-oriented to match its role (simple, logged repair)
  NonFinite,        ///< a vertex/edge contained a non-finite coordinate
  Open,             ///< an explicit edge list did not form a closed loop
  TooFewVertices,   ///< fewer than three distinct vertices after cleanup
  DegenerateVertex, ///< a non-adjacent vertex coincided (self-touching / pinched loop)
  ZeroArea          ///< the loop encloses no area
};

/// Human-readable description of a wire status, for logging.
inline const char* wireStatusMessage(WireStatus status)
{
  switch (status) {
    case WireStatus::Valid:
      return "valid";
    case WireStatus::Reversed:
      return "orientation normalized to match wire role";
    case WireStatus::NonFinite:
      return "wire contains a non-finite vertex";
    case WireStatus::Open:
      return "wire edges do not form a closed loop";
    case WireStatus::TooFewVertices:
      return "wire needs at least three distinct vertices";
    case WireStatus::DegenerateVertex:
      return "wire has a coincident (pinched) vertex";
    case WireStatus::ZeroArea:
      return "wire has zero area";
  }
  return "unknown wire status";
}

/// The length \a length as a parametric separation at \a uv: the floor of every trim's on-boundary band.
inline double trimLengthFloor(const ParametricMetric& metric, const Vec2& uv, double length = kTolerance)
{
  const double scale = metric.maxScale(uv);
  return scale > kTolerance ? length / scale : 0.;
}

/// One closed, oriented polygon loop in a surface's parametric domain: outer loops wind counter-clockwise, holes clockwise.
struct SurfaceWire {
  std::vector<Vec2> vertices;
  WireRole role = WireRole::Outer;

  /// For each stored segment its input segment, or -1 once a vertex was dropped; sidecar v3 edge identities key on it.
  std::vector<int> sourceEdge;

  int edgeCount() const { return static_cast<int>(vertices.size()); }

  /// The stored segment that came from input segment \a inputIndex, or -1 if there is none.
  int storedIndexOfSource(int inputIndex) const
  {
    for (size_t index = 0; index < sourceEdge.size(); ++index) {
      if (sourceEdge[index] == inputIndex) {
        return static_cast<int>(index);
      }
    }
    return -1;
  }

  SurfaceEdge edge(int index) const
  {
    const int count = edgeCount();
    return {vertices[index % count], vertices[(index + 1) % count]};
  }

  /// Build and validate the wire from an implicitly closed vertex ring; \a metric turns separations into 3D lengths.
  bool initialize(const std::vector<Vec2>& inputVertices, WireRole wireRole, WireStatus& status,
                  const ParametricMetric& metric = {})
  {
    role = wireRole;
    vertices.clear();
    vertices.reserve(inputVertices.size());
    bool droppedAVertex = false;

    for (const auto& vertex : inputVertices) {
      if (!finite(vertex)) {
        status = WireStatus::NonFinite;
        return false;
      }
      if (vertices.empty() || metric.distanceSq(vertices.back(), vertex) > kToleranceSq) {
        vertices.push_back(vertex);
      } else {
        droppedAVertex = true;
      }
    }

    // drop an explicit closing duplicate (first == last)
    if (vertices.size() > 1 && metric.distanceSq(vertices.front(), vertices.back()) <= kToleranceSq) {
      vertices.pop_back();
      droppedAVertex = true;
    }

    if (vertices.size() < 3) {
      status = WireStatus::TooFewVertices;
      return false;
    }

    // reject self-touching loops (non-adjacent coincident vertices)
    for (size_t firstIndex = 0; firstIndex < vertices.size(); ++firstIndex) {
      for (size_t secondIndex = firstIndex + 1; secondIndex < vertices.size(); ++secondIndex) {
        if (metric.distanceSq(vertices[firstIndex], vertices[secondIndex]) <= kToleranceSq) {
          status = WireStatus::DegenerateVertex;
          return false;
        }
      }
    }

    const double area = signedArea();
    if (std::abs(area) <= kAreaTolerance) {
      status = WireStatus::ZeroArea;
      return false;
    }

    // segment i is input segment i unless a vertex was dropped; then it is unknown
    const int storedCount = static_cast<int>(vertices.size());
    sourceEdge.assign(static_cast<size_t>(storedCount), -1);
    if (!droppedAVertex) {
      for (int index = 0; index < storedCount; ++index) {
        sourceEdge[static_cast<size_t>(index)] = index;
      }
    }

    // outer wires must wind CCW (positive area), inner wires CW (negative area)
    const bool wantPositiveArea = (role == WireRole::Outer);
    if ((area > 0.) != wantPositiveArea) {
      std::reverse(vertices.begin(), vertices.end());
      // reversing the ring maps old vertex k to new index n-1-k, so new segment j spans old
      // vertices n-1-j and n-2-j, i.e. it is old segment n-2-j traversed backwards
      std::vector<int> reversedSource(static_cast<size_t>(storedCount), -1);
      for (int index = 0; index < storedCount; ++index) {
        reversedSource[static_cast<size_t>(index)] =
          sourceEdge[static_cast<size_t>((storedCount - 2 - index % storedCount + 2 * storedCount) % storedCount)];
      }
      sourceEdge.swap(reversedSource);
      status = WireStatus::Reversed;
      return true;
    }

    status = WireStatus::Valid;
    return true;
  }

  /// Build and validate the wire from an ordered edge list, joining within \a joinTolerance through \a metric, as CurveWire does.
  bool initializeFromEdges(const std::vector<SurfaceEdge>& edges, WireRole wireRole, WireStatus& status,
                           const ParametricMetric& metric = {}, double joinTolerance = kWireJoinTolerance)
  {
    if (edges.size() < 3) {
      status = WireStatus::TooFewVertices;
      return false;
    }
    for (size_t edgeIndex = 0; edgeIndex < edges.size(); ++edgeIndex) {
      if (!finite(edges[edgeIndex].start) || !finite(edges[edgeIndex].end)) {
        status = WireStatus::NonFinite;
        return false;
      }
      const Vec2& nextStart = edges[(edgeIndex + 1) % edges.size()].start;
      if (metric.distanceSq(edges[edgeIndex].end, nextStart) > joinTolerance * joinTolerance) {
        status = WireStatus::Open;
        return false;
      }
    }

    std::vector<Vec2> ringVertices;
    ringVertices.reserve(edges.size());
    for (const auto& singleEdge : edges) {
      ringVertices.push_back(singleEdge.start);
    }
    return initialize(ringVertices, wireRole, status, metric);
  }

  double signedArea() const
  {
    double area = 0.;
    for (size_t vertexIndex = 0; vertexIndex < vertices.size(); ++vertexIndex) {
      const auto& currentVertex = vertices[vertexIndex];
      const auto& nextVertex = vertices[(vertexIndex + 1) % vertices.size()];
      area += currentVertex.uCoord * nextVertex.vCoord - nextVertex.uCoord * currentVertex.vCoord;
    }
    return 0.5 * area;
  }

  /// Accumulate this wire's vertices into a parametric axis-aligned bounding box. This is
  /// independent of any concrete surface so cylinders, spheres and cones can reuse it.
  void parametricBounds(Vec2& lower, Vec2& upper) const
  {
    for (const auto& vertex : vertices) {
      lower.uCoord = std::min(lower.uCoord, vertex.uCoord);
      lower.vCoord = std::min(lower.vCoord, vertex.vCoord);
      upper.uCoord = std::max(upper.uCoord, vertex.uCoord);
      upper.vCoord = std::max(upper.vCoord, vertex.vCoord);
    }
  }

  /// The de-duplicated vertex ring, closed back to its first vertex.
  std::vector<Vec2> sampledBoundary() const
  {
    std::vector<Vec2> samples;
    if (vertices.empty()) {
      return samples;
    }
    samples.reserve(vertices.size() + 1);
    samples.insert(samples.end(), vertices.begin(), vertices.end());
    samples.push_back(vertices.front());
    return samples;
  }

  /// Classify against the polygon with an on-boundary half-width of \a band, in parametric units.
  WireClassification classify(const Vec2& point, double band) const
  {
    const double bandSq = band * band;
    bool inside = false;
    for (size_t vertexIndex = 0; vertexIndex < vertices.size(); ++vertexIndex) {
      const auto& segmentStart = vertices[vertexIndex];
      const auto& segmentEnd = vertices[(vertexIndex + 1) % vertices.size()];
      if (pointSegmentDistanceSq(point, segmentStart, segmentEnd) <= bandSq) {
        return WireClassification::Boundary;
      }
      const bool crossesScanline = (segmentStart.vCoord > point.vCoord) != (segmentEnd.vCoord > point.vCoord);
      if (crossesScanline) {
        const double intersectionU = segmentStart.uCoord + (point.vCoord - segmentStart.vCoord) *
                                                             (segmentEnd.uCoord - segmentStart.uCoord) /
                                                             (segmentEnd.vCoord - segmentStart.vCoord);
        if (point.uCoord < intersectionU) {
          inside = !inside;
        }
      }
    }
    return inside ? WireClassification::Inside : WireClassification::Outside;
  }

  /// \a metric sizes the band only: a polygon is exact, so its band is the length floor.
  WireClassification classify(const Vec2& point, const ParametricMetric& metric = {}) const
  {
    return classify(point, trimLengthFloor(metric, point));
  }
};

inline bool pointInTriangle(const Vec2& point, const Vec2& firstVertex, const Vec2& secondVertex,
                            const Vec2& thirdVertex)
{
  const double firstCross = cross2D(secondVertex - firstVertex, point - firstVertex);
  const double secondCross = cross2D(thirdVertex - secondVertex, point - secondVertex);
  const double thirdCross = cross2D(firstVertex - thirdVertex, point - thirdVertex);
  return firstCross >= -kTolerance && secondCross >= -kTolerance && thirdCross >= -kTolerance;
}

/// The vertices of a ring of indices into \a points in a grid over their bounding box, to answer "does any remaining
/// vertex lie in this triangle" without testing them all. The answer is the one pointInTriangle gives over all
/// remaining vertices. An index may occur more than once in the ring, as at the two ends of a hole's bridge; it
/// stays in the grid until each occurrence is removed.
class WireVertexGrid
{
 public:
  WireVertexGrid(const std::vector<Vec2>& points, const std::vector<int>& ring) : mPoints(points), mAlive(points.size(), 0)
  {
    Vec2 upper = points[ring.front()];
    mLower = upper;
    for (const int index : ring) {
      const Vec2& vertex = points[index];
      mLower = {std::min(mLower.uCoord, vertex.uCoord), std::min(mLower.vCoord, vertex.vCoord)};
      upper = {std::max(upper.uCoord, vertex.uCoord), std::max(upper.vCoord, vertex.vCoord)};
    }
    const double extentU = std::max(upper.uCoord - mLower.uCoord, kTolerance);
    const double extentV = std::max(upper.vCoord - mLower.vCoord, kTolerance);
    // square cells, about one per vertex
    mCellSize = std::max(std::sqrt(extentU * extentV / static_cast<double>(ring.size())), 1.e-3 * std::max(extentU, extentV));
    mCountU = static_cast<int>(extentU / mCellSize) + 1;
    mCountV = static_cast<int>(extentV / mCellSize) + 1;
    mCells.resize(static_cast<size_t>(mCountU) * mCountV);
    for (const int index : ring) {
      if (mAlive[static_cast<size_t>(index)]++ == 0) {
        mCells[cellOf(points[index])].push_back(index);
      }
    }
  }

  void remove(int vertexIndex) { --mAlive[static_cast<size_t>(vertexIndex)]; }

  /// Whether a remaining vertex other than the three corners passes pointInTriangle for the counter-clockwise triangle a, b, c.
  /// \a remaining is scanned in full when the grid cannot narrow the search.
  bool anyVertexInTriangle(int a, int b, int c, const std::vector<int>& remaining) const
  {
    const Vec2& va = mPoints[a];
    const Vec2& vb = mPoints[b];
    const Vec2& vc = mPoints[c];
    auto test = [&](int candidate) {
      return candidate != a && candidate != b && candidate != c && pointInTriangle(mPoints[candidate], va, vb, vc);
    };
    auto scanAll = [&] {
      for (int candidate : remaining) {
        if (test(candidate)) {
          return true;
        }
      }
      return false;
    };

    // pointInTriangle accepts a point if it is at most kTolerance behind each edge, measured as a cross product.
    // That region is the triangle of the three edge lines moved outwards; its corners bound the cells to visit.
    const Vec2 corners[3] = {va, vb, vc};
    double lowU = std::numeric_limits<double>::infinity(), lowV = lowU, highU = -lowU, highV = -lowU;
    for (int corner = 0; corner < 3; ++corner) {
      // the two edges that meet at this corner: the one arriving and the one leaving
      const Vec2& from = corners[(corner + 2) % 3];
      const Vec2& at = corners[corner];
      const Vec2& to = corners[(corner + 1) % 3];
      const Vec2 arriving = at - from;
      const Vec2 leaving = to - at;
      const double determinant = cross2D(arriving, leaving);
      if (!(determinant > 0.)) {
        return scanAll();
      }
      // The point p with cross(arriving, p - from) = -kTolerance and cross(leaving, p - at) = -kTolerance:
      // with p - at = x * arriving + y * leaving the two equations give y = -kTolerance / determinant and x = -y.
      const double scale = kTolerance / determinant;
      const Vec2 moved{at.uCoord + scale * (arriving.uCoord - leaving.uCoord), at.vCoord + scale * (arriving.vCoord - leaving.vCoord)};
      if (!std::isfinite(moved.uCoord) || !std::isfinite(moved.vCoord)) {
        return scanAll();
      }
      lowU = std::min(lowU, moved.uCoord);
      highU = std::max(highU, moved.uCoord);
      lowV = std::min(lowV, moved.vCoord);
      highV = std::max(highV, moved.vCoord);
    }
    const double slack = 1.e-9 * mCellSize + kTolerance;
    const int firstU = clampU((lowU - slack - mLower.uCoord) / mCellSize);
    const int lastU = clampU((highU + slack - mLower.uCoord) / mCellSize);
    const int firstV = clampV((lowV - slack - mLower.vCoord) / mCellSize);
    const int lastV = clampV((highV + slack - mLower.vCoord) / mCellSize);
    if (static_cast<size_t>(lastU - firstU + 1) * static_cast<size_t>(lastV - firstV + 1) > remaining.size()) {
      return scanAll(); // more cells than vertices left
    }
    for (int cellU = firstU; cellU <= lastU; ++cellU) {
      for (int cellV = firstV; cellV <= lastV; ++cellV) {
        for (int candidate : mCells[static_cast<size_t>(cellU) * mCountV + cellV]) {
          if (mAlive[static_cast<size_t>(candidate)] != 0 && test(candidate)) {
            return true;
          }
        }
      }
    }
    return false;
  }

 private:
  int clampU(double cell) const { return std::clamp(static_cast<int>(std::floor(cell)), 0, mCountU - 1); }
  int clampV(double cell) const { return std::clamp(static_cast<int>(std::floor(cell)), 0, mCountV - 1); }
  size_t cellOf(const Vec2& vertex) const
  {
    return static_cast<size_t>(clampU((vertex.uCoord - mLower.uCoord) / mCellSize)) * mCountV +
           clampV((vertex.vCoord - mLower.vCoord) / mCellSize);
  }

  const std::vector<Vec2>& mPoints;
  std::vector<int> mAlive; ///< per point: its occurrences left in the ring
  std::vector<std::vector<int>> mCells;
  Vec2 mLower{0., 0.};
  double mCellSize = 1.;
  int mCountU = 1;
  int mCountV = 1;
};

/// Signed area of the ring of indices \a ring into \a points; positive when it winds counter-clockwise.
inline double ringSignedArea(const std::vector<Vec2>& points, const std::vector<int>& ring)
{
  double area = 0.;
  for (size_t position = 0; position < ring.size(); ++position) {
    const Vec2& current = points[ring[position]];
    const Vec2& next = points[ring[(position + 1) % ring.size()]];
    area += current.uCoord * next.vCoord - next.uCoord * current.vCoord;
  }
  return 0.5 * area;
}

/// The indices \a first .. \a first + \a count - 1 as a ring wound as \a counterClockwise asks.
inline std::vector<int> orientedRing(const std::vector<Vec2>& points, int first, int count, bool counterClockwise)
{
  std::vector<int> ring(static_cast<size_t>(count));
  std::iota(ring.begin(), ring.end(), first);
  if ((ringSignedArea(points, ring) >= 0.) != counterClockwise) {
    std::reverse(ring.begin(), ring.end());
  }
  return ring;
}

/// Whether \a direction leaves ring corner \a vertex into the material, which lies left of \a previous -> \a vertex -> \a next.
inline bool leavesIntoMaterial(const Vec2& previous, const Vec2& vertex, const Vec2& next, const Vec2& direction)
{
  const Vec2 toPrevious = previous - vertex;
  const Vec2 toNext = next - vertex;
  if (cross2D(vertex - previous, next - vertex) > 0.) {
    return cross2D(toNext, direction) > 0. && cross2D(direction, toPrevious) > 0.;
  }
  return !(cross2D(toPrevious, direction) >= 0. && cross2D(direction, toNext) >= 0.);
}

/// Whether segments \a firstStart - \a firstEnd and \a secondStart - \a secondEnd cross or touch within kTolerance.
inline bool segmentsTouch(const Vec2& firstStart, const Vec2& firstEnd, const Vec2& secondStart, const Vec2& secondEnd)
{
  const double secondStartSide = cross2D(firstEnd - firstStart, secondStart - firstStart);
  const double secondEndSide = cross2D(firstEnd - firstStart, secondEnd - firstStart);
  const double firstStartSide = cross2D(secondEnd - secondStart, firstStart - secondStart);
  const double firstEndSide = cross2D(secondEnd - secondStart, firstEnd - secondStart);
  if (secondStartSide * secondEndSide < 0. && firstStartSide * firstEndSide < 0.) {
    return true;
  }
  return pointSegmentDistanceSq(secondStart, firstStart, firstEnd) <= kToleranceSq ||
         pointSegmentDistanceSq(secondEnd, firstStart, firstEnd) <= kToleranceSq ||
         pointSegmentDistanceSq(firstStart, secondStart, secondEnd) <= kToleranceSq ||
         pointSegmentDistanceSq(firstEnd, secondStart, secondEnd) <= kToleranceSq;
}

/// The ring of \a outer with each hole bridged in at its nearest visible vertex, indexing \a points, which gets all loops.
/// A hole that touches the outer loop or another hole is left out, so the face is drawn with that hole filled.
inline std::vector<int> bridgeHoles(const std::vector<Vec2>& outer, const std::vector<std::vector<Vec2>>& holeLoops,
                                    std::vector<Vec2>& points)
{
  points = outer;
  std::vector<int> ring = orientedRing(points, 0, static_cast<int>(outer.size()), true);
  std::vector<std::vector<int>> holes;
  for (const auto& loop : holeLoops) {
    if (loop.size() >= 3) {
      const int first = static_cast<int>(points.size());
      points.insert(points.end(), loop.begin(), loop.end());
      holes.push_back(orientedRing(points, first, static_cast<int>(loop.size()), false));
    }
  }
  // whether an edge of loop a touches an edge of loop b; edges whose padded boxes are apart are skipped
  auto loopsTouch = [&](const std::vector<int>& a, const std::vector<int>& b) {
    for (size_t i = 0; i < a.size(); ++i) {
      const Vec2& a0 = points[a[i]];
      const Vec2& a1 = points[a[(i + 1) % a.size()]];
      const double aLowU = std::min(a0.uCoord, a1.uCoord) - kTolerance, aHighU = std::max(a0.uCoord, a1.uCoord) + kTolerance;
      const double aLowV = std::min(a0.vCoord, a1.vCoord) - kTolerance, aHighV = std::max(a0.vCoord, a1.vCoord) + kTolerance;
      for (size_t j = 0; j < b.size(); ++j) {
        const Vec2& b0 = points[b[j]];
        const Vec2& b1 = points[b[(j + 1) % b.size()]];
        if (std::max(b0.uCoord, b1.uCoord) < aLowU || std::min(b0.uCoord, b1.uCoord) > aHighU ||
            std::max(b0.vCoord, b1.vCoord) < aLowV || std::min(b0.vCoord, b1.vCoord) > aHighV) {
          continue;
        }
        if (segmentsTouch(a0, a1, b0, b1)) {
          return true;
        }
      }
    }
    return false;
  };
  std::vector<std::pair<double, std::vector<int>>> separate; // the holes that touch nothing, by their largest u
  for (size_t holeIndex = 0; holeIndex < holes.size(); ++holeIndex) {
    bool touches = loopsTouch(holes[holeIndex], ring);
    for (size_t otherIndex = 0; otherIndex < holes.size() && !touches; ++otherIndex) {
      touches = otherIndex != holeIndex && loopsTouch(holes[holeIndex], holes[otherIndex]);
    }
    if (!touches) {
      double largestU = -std::numeric_limits<double>::infinity();
      for (int index : holes[holeIndex]) {
        largestU = std::max(largestU, points[index].uCoord);
      }
      separate.emplace_back(largestU, std::move(holes[holeIndex]));
    }
  }
  // the rightmost hole first, the usual order for bridging holes
  std::stable_sort(separate.begin(), separate.end(), [](const auto& first, const auto& second) { return first.first > second.first; });
  holes.clear();
  for (auto& entry : separate) {
    holes.push_back(std::move(entry.second));
  }

  // whether the bridge from hole index holeVertex to ring index ringVertex crosses an edge of the ring or a pending hole
  auto bridgeIsClear = [&](int holeVertex, int ringVertex, size_t firstPendingHole) {
    auto crossesLoop = [&](const std::vector<int>& loop) {
      for (size_t position = 0; position < loop.size(); ++position) {
        const int edgeStart = loop[position];
        const int edgeEnd = loop[(position + 1) % loop.size()];
        if (edgeStart == holeVertex || edgeEnd == holeVertex || edgeStart == ringVertex || edgeEnd == ringVertex) {
          continue;
        }
        if (segmentsTouch(points[holeVertex], points[ringVertex], points[edgeStart], points[edgeEnd])) {
          return true;
        }
      }
      return false;
    };
    if (crossesLoop(ring)) {
      return false;
    }
    for (size_t holeIndex = firstPendingHole; holeIndex < holes.size(); ++holeIndex) {
      if (crossesLoop(holes[holeIndex])) {
        return false;
      }
    }
    return true;
  };

  for (size_t holeIndex = 0; holeIndex < holes.size(); ++holeIndex) {
    const auto& hole = holes[holeIndex];
    const size_t holeCount = hole.size();
    // try the hole's vertices from the rightmost, and for each the ring vertices from the nearest
    std::vector<size_t> holeOrder(holeCount);
    std::iota(holeOrder.begin(), holeOrder.end(), size_t{0});
    std::stable_sort(holeOrder.begin(), holeOrder.end(),
                     [&](size_t first, size_t second) { return points[hole[first]].uCoord > points[hole[second]].uCoord; });
    bool bridged = false;
    for (size_t holePosition : holeOrder) {
      const int holeVertex = hole[holePosition];
      const Vec2& holePoint = points[holeVertex];
      const Vec2& holePrevious = points[hole[(holePosition + holeCount - 1) % holeCount]];
      const Vec2& holeNext = points[hole[(holePosition + 1) % holeCount]];
      const size_t ringCount = ring.size();
      std::vector<size_t> ringOrder(ringCount);
      std::iota(ringOrder.begin(), ringOrder.end(), size_t{0});
      std::stable_sort(ringOrder.begin(), ringOrder.end(), [&](size_t first, size_t second) {
        return distanceSq(points[ring[first]], holePoint) < distanceSq(points[ring[second]], holePoint);
      });
      for (size_t ringPosition : ringOrder) {
        const int ringVertex = ring[ringPosition];
        const Vec2& ringPoint = points[ringVertex];
        if (distanceSq(ringPoint, holePoint) <= kToleranceSq ||
            !leavesIntoMaterial(points[ring[(ringPosition + ringCount - 1) % ringCount]], ringPoint,
                                points[ring[(ringPosition + 1) % ringCount]], holePoint - ringPoint) ||
            !leavesIntoMaterial(holePrevious, holePoint, holeNext, ringPoint - holePoint) ||
            !bridgeIsClear(holeVertex, ringVertex, holeIndex)) {
          continue;
        }
        // ring up to the bridge vertex, the whole hole from the bridge back to it, then the bridge vertex again
        std::vector<int> splice;
        splice.reserve(holeCount + 2);
        for (size_t step = 0; step <= holeCount; ++step) {
          splice.push_back(hole[(holePosition + step) % holeCount]);
        }
        splice.push_back(ringVertex);
        ring.insert(ring.begin() + static_cast<std::ptrdiff_t>(ringPosition) + 1, splice.begin(), splice.end());
        bridged = true;
        break;
      }
      if (bridged) {
        break;
      }
    }
  }
  return ring;
}

/// Ear-clipping triangulation of a counter-clockwise ring of indices into \a points, clipping the first ear found;
/// an index may repeat, as at the two ends of a hole's bridge.
inline std::vector<std::array<int, 3>> triangulateRing(const std::vector<Vec2>& points, std::vector<int> remainingIndices)
{
  if (remainingIndices.size() < 3) {
    return {};
  }
  WireVertexGrid grid(points, remainingIndices);

  std::vector<std::array<int, 3>> triangles;
  const size_t ringCount = remainingIndices.size();
  size_t guardCounter = 0;
  while (remainingIndices.size() > 3 && guardCounter++ < ringCount * ringCount) {
    bool clippedEar = false;
    for (size_t indexPosition = 0; indexPosition < remainingIndices.size(); ++indexPosition) {
      const int previousIndex = remainingIndices[(indexPosition + remainingIndices.size() - 1) % remainingIndices.size()];
      const int currentIndex = remainingIndices[indexPosition];
      const int nextIndex = remainingIndices[(indexPosition + 1) % remainingIndices.size()];

      const auto& previousVertex = points[previousIndex];
      const auto& currentVertex = points[currentIndex];
      const auto& nextVertex = points[nextIndex];
      if (cross2D(currentVertex - previousVertex, nextVertex - currentVertex) <= kTolerance) {
        continue;
      }

      if (grid.anyVertexInTriangle(previousIndex, currentIndex, nextIndex, remainingIndices)) {
        continue;
      }

      triangles.push_back({previousIndex, currentIndex, nextIndex});
      grid.remove(currentIndex);
      remainingIndices.erase(remainingIndices.begin() + indexPosition);
      clippedEar = true;
      break;
    }

    if (!clippedEar) {
      break;
    }
  }

  if (remainingIndices.size() == 3) {
    triangles.push_back({remainingIndices[0], remainingIndices[1], remainingIndices[2]});
  }
  return triangles;
}

/// Ear-clipping triangulation of a simple (non-self-intersecting) parametric wire.
inline std::vector<std::array<int, 3>> triangulateSimpleWire(const SurfaceWire& wire)
{
  return triangulateRing(wire.vertices, orientedRing(wire.vertices, 0, static_cast<int>(wire.vertices.size()), true));
}

/// Whether \a triangles cover the area enclosed by \a ring.
inline bool coversRing(const std::vector<Vec2>& points, const std::vector<int>& ring,
                       const std::vector<std::array<int, 3>>& triangles)
{
  double area = 0.;
  for (const auto& triangle : triangles) {
    area += 0.5 * cross2D(points[triangle[1]] - points[triangle[0]], points[triangle[2]] - points[triangle[0]]);
  }
  const double ringArea = ringSignedArea(points, ring);
  return std::abs(area - ringArea) <= 1.e-6 * std::abs(ringArea);
}

/// \name Angular constants for parametric arc curves
/// @{
inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kTwoPi = 2. * kPi;
inline constexpr double kHalfPi = 0.5 * kPi;
/// Chords per full-circle arc for display and rims, shared by all surfaces so shared rims match; divisible by 4.
inline constexpr int kArcSamples = 24;
/// @}

/// Angular tolerance equivalent to a kTolerance arc length at the given radius.
inline double angularTolerance(double radius)
{
  return kTolerance / std::max(radius, kTolerance);
}

/// Widest angular span of one cover box: pi/4, eight boxes per full turn.
inline constexpr double kCoverChunkAngle = kPi / 4.;

/// The number of kCoverChunkAngle chunks covering an angular span: at least one, and never more
/// than a full turn takes, since a sweep may overshoot 2pi by a rounding hair.
inline int coverChunkCount(double span)
{
  constexpr int fullTurnChunks = static_cast<int>(kTwoPi / kCoverChunkAngle); // eight
  return std::max(1, std::min(fullTurnChunks, static_cast<int>(std::ceil(span / kCoverChunkAngle))));
}

/// Exact range of a cos(t) + b sin(t) over [t0, t1], at most a turn: the endpoint values, widened to the amplitude at a crest.
inline void sinusoidRange(double a, double b, double t0, double t1, double& minimum, double& maximum)
{
  const double atStart = a * std::cos(t0) + b * std::sin(t0);
  const double atEnd = a * std::cos(t1) + b * std::sin(t1);
  minimum = std::min(atStart, atEnd);
  maximum = std::max(atStart, atEnd);
  const double amplitude = std::hypot(a, b);
  const double crest = std::atan2(b, a);
  // shifted into [t0, t0 + 2pi), where a span of at most a full turn makes "<= t1" exactly the
  // test for falling inside the interval
  const double crestInRange = crest - kTwoPi * std::floor((crest - t0) / kTwoPi);
  if (crestInRange <= t1) {
    maximum = amplitude;
  }
  const double trough = crest + kPi;
  const double troughInRange = trough - kTwoPi * std::floor((trough - t0) / kTwoPi);
  if (troughInRange <= t1) {
    minimum = -amplitude;
  }
}

/// One end of sinusoidRange, for the doubly swept covers of the sphere and the torus.
/// @{
inline double sinusoidMinimum(double a, double b, double t0, double t1)
{
  double minimum = 0.;
  double maximum = 0.;
  sinusoidRange(a, b, t0, t1, minimum, maximum);
  return minimum;
}

inline double sinusoidMaximum(double a, double b, double t0, double t1)
{
  double minimum = 0.;
  double maximum = 0.;
  sinusoidRange(a, b, t0, t1, minimum, maximum);
  return maximum;
}
/// @}

/// True if \a angle lies within the angular range [start, start + sweep] (sweep in (0, 2pi]),
/// allowing \a tolerance on both ends and treating a >= 2pi sweep as the full circle.
inline bool angleInSweepRange(double angle, double start, double sweep, double tolerance)
{
  if (sweep >= kTwoPi - kTolerance) {
    return true;
  }
  double delta = angle - start;
  delta -= kTwoPi * std::floor(delta / kTwoPi); // wrap into [0, 2pi)
  return delta <= sweep + tolerance || delta >= kTwoPi - tolerance;
}

/// One coordinate of a parametric window: accepted to its tolerance, within its band, and within the band of an end.
struct WindowCoordinate {
  bool accepted = true;
  bool inBand = true;
  bool nearEnd = false;
};

/// \a value against [lower, upper], accepted to \a tolerance; \a band is the boundary band.
[[gnu::always_inline]] inline WindowCoordinate windowCoordinate(double value, double lower, double upper,
                                                                double tolerance, double band)
{
  return {value >= lower - tolerance && value <= upper + tolerance, value >= lower - band && value <= upper + band,
          value <= lower + band || value >= upper - band};
}

/// \a angle against the sweep from \a start, as angleInSweepRange accepts it; a full turn has no ends.
[[gnu::always_inline]] inline WindowCoordinate sweepCoordinate(double angle, double start, double sweep,
                                                               double tolerance, double band)
{
  if (sweep >= kTwoPi - kTolerance) {
    return {};
  }
  double delta = angle - start;
  delta -= kTwoPi * std::floor(delta / kTwoPi); // wrap into [0, 2pi)
  return {delta <= sweep + tolerance || delta >= kTwoPi - tolerance, delta <= sweep + band || delta >= kTwoPi - band,
          delta <= band || delta >= sweep - band};
}

/// A window of two coordinates accepts what both accept; \a boundary reports an accepted point near an end,
/// \a outsideTrim a rejected one within the band of both.
[[gnu::always_inline]] inline bool acceptWindow(const WindowCoordinate& first, const WindowCoordinate& second,
                                                bool* boundary, bool* outsideTrim)
{
  const bool accepted = first.accepted && second.accepted;
  if (boundary != nullptr) {
    *boundary = accepted && (first.nearEnd || second.nearEnd);
  }
  if (outsideTrim != nullptr) {
    *outsideTrim = !accepted && first.inBand && second.inBand;
  }
  return accepted;
}

/// A circular arc about the origin of a plane, with its end directions precomputed for distances without trigonometry.
struct WindowArc {
  double radius = 0.;
  double sweep = kTwoPi;
  double startX = 1.;
  double startY = 0.;
  double endX = 1.;
  double endY = 0.;

  WindowArc() = default;
  WindowArc(double arcRadius, double start, double arcSweep)
    : radius(arcRadius), sweep(arcSweep), startX(std::cos(start)), startY(std::sin(start)),
      endX(std::cos(start + arcSweep)), endY(std::sin(start + arcSweep))
  {
  }

  /// True if the direction (x, y) lies in the arc's angular range; the null direction lies in every range.
  bool spans(double x, double y) const
  {
    if (sweep >= kTwoPi - kTolerance) {
      return true;
    }
    const double fromStart = startX * y - startY * x;
    const double toEnd = x * endY - y * endX;
    return sweep <= kPi ? (fromStart >= 0. && toEnd >= 0.) : (fromStart >= 0. || toEnd >= 0.);
  }

  /// Squared distance from the point at in-plane (x, y) and height z: the circle's nearest point if on the arc, else the nearer end.
  double distanceSq(double x, double y, double z) const
  {
    if (spans(x, y)) {
      const double radial = std::hypot(x, y) - radius;
      return radial * radial + z * z;
    }
    const double startDistanceSq = (x - radius * startX) * (x - radius * startX) + (y - radius * startY) * (y - radius * startY);
    const double endDistanceSq = (x - radius * endX) * (x - radius * endX) + (y - radius * endY) * (y - radius * endY);
    return std::min(startDistanceSq, endDistanceSq) + z * z;
  }
};

/// The \a n-point Gauss-Legendre nodes and weights on [-1, 1], by Newton iteration on P_n.
inline void gaussLegendre(int n, std::vector<double>& nodes, std::vector<double>& weights)
{
  nodes.assign(std::max(n, 1), 0.);
  weights.assign(std::max(n, 1), 0.);
  if (n < 1) {
    return;
  }
  for (int i = 0; i < n; ++i) {
    double root = std::cos(kPi * (i + 0.75) / (n + 0.5)); // asymptotic initial guess
    double derivative = 1.;
    for (int iteration = 0; iteration < 100; ++iteration) {
      double previous = 1.;
      double current = root;
      for (int degreeIndex = 2; degreeIndex <= n; ++degreeIndex) {
        const double next = ((2 * degreeIndex - 1) * root * current - (degreeIndex - 1) * previous) / degreeIndex;
        previous = current;
        current = next;
      }
      derivative = n * (root * current - previous) / (root * root - 1.);
      const double delta = current / derivative;
      root -= delta;
      if (std::abs(delta) < 1.e-15) {
        break;
      }
    }
    nodes[i] = root;
    weights[i] = 2. / ((1. - root * root) * derivative * derivative);
  }
}

/// Fill \a roots with the real roots of w^3 + P w + Q = 0 and return their count: Cardano, or the trigonometric form for three.
/// The branch is chosen by the sign of P, not by a tolerance, so every input is covered.
inline int solveDepressedCubic(double coeffP, double coeffQ, std::array<double, 3>& roots)
{
  const double discriminant = coeffQ * coeffQ / 4. + coeffP * coeffP * coeffP / 27.;
  if (!(coeffP < 0.) || discriminant > 0.) {
    const double sqrtDiscriminant = std::sqrt(std::max(0., discriminant));
    roots[0] = std::cbrt(-0.5 * coeffQ + sqrtDiscriminant) + std::cbrt(-0.5 * coeffQ - sqrtDiscriminant);
    return 1;
  }
  // three real roots: coeffP < 0 here, so the trigonometric form is well defined
  const double magnitude = 2. * std::sqrt(-coeffP / 3.);
  const double cosineArgument = std::max(-1., std::min(1., 3. * coeffQ / (coeffP * magnitude)));
  const double baseAngle = std::acos(cosineArgument);
  for (int branch = 0; branch < 3; ++branch) {
    roots[branch] = magnitude * std::cos((baseAngle - kTwoPi * branch) / 3.);
  }
  return 3;
}

/// Which of solveQuarticReal's branches produced its roots, for the tests.
enum class QuarticBranch {
  NotAQuartic, ///< the leading coefficient vanishes; no roots are produced
  Biquadratic, ///< the depressed quartic's odd term is zero, so y^4 + p y^2 + r = 0 is solved directly
  Resolvent,   ///< Ferrari's general branch, through the resolvent cubic
  Bracketed    ///< Ferrari's factors or roots failed their check, so each root was bracketed between critical points
};

/// Sort a few values in place by insertion, which GCC 14 does not misread as out of bounds as it does std::sort.
inline void sortFew(double* values, int count)
{
  for (int sorted = 1; sorted < count; ++sorted) {
    for (int at = sorted; at > 0 && values[at] < values[at - 1]; --at) {
      std::swap(values[at], values[at - 1]);
    }
  }
}

/// The real roots of a quartic: at most four, held inline.
struct QuarticRoots {
  std::array<double, 4> value{};
  int count = 0;
  void push_back(double root)
  {
    assert(count < 4 && "QuarticRoots holds at most four roots");
    if (count < 4) {
      value[count++] = root;
    }
  }
  double* begin() { return value.data(); }
  double* end() { return value.data() + count; }
  const double* begin() const { return value.data(); }
  const double* end() const { return value.data() + count; }
  size_t size() const { return static_cast<size_t>(count); }
  bool empty() const { return count == 0; }
  double operator[](size_t index) const { return value[index]; }
};

/// A root of \a function in [lower, upper], whose ends it takes with opposite signs: Newton inside the bracket, else bisection.
template <typename Function, typename Derivative>
double refineBracketedRoot(const Function& function, const Derivative& derivative, double lower, double upper,
                           double valueAtLower)
{
  double point = 0.5 * (lower + upper);
  double step = upper - lower;
  double previousStep = step;
  for (int iteration = 0; iteration < 200; ++iteration) {
    const double value = function(point);
    if (value == 0.) {
      return point;
    }
    if ((value < 0.) == (valueAtLower < 0.)) {
      lower = point;
      valueAtLower = value;
    } else {
      upper = point;
    }
    const double middle = 0.5 * (lower + upper);
    if (!(middle > lower && middle < upper)) {
      return point; // the bracket is two adjacent doubles
    }
    const double newtonStep = value / derivative(point);
    double next = point - newtonStep;
    // bisect when Newton leaves the bracket or its step is not half the last one (rtsafe)
    previousStep = step;
    if (!(next > lower && next < upper) || std::abs(2. * newtonStep) > std::abs(previousStep)) {
      next = middle;
      step = 0.5 * (upper - lower);
    } else {
      step = newtonStep;
    }
    if (next == point) {
      return point;
    }
    point = next;
  }
  return point;
}

/// Real roots of the monic y^4 + b y^3 + c y^2 + d y + e whose roots lie in |y| < 2: each sign change between critical points, refined.
/// A run of critical points where the quartic is exactly zero is one multiple root: an equal pair, or one root if the sign changes.
[[gnu::noinline, gnu::cold]] inline void bracketQuarticRoots(double coeffB, double coeffC, double coeffD, double coeffE,
                                                             QuarticRoots& roots)
{
  constexpr double kReach = 4.; // beyond the root bound 2, so the quartic is positive at both ends
  const auto quartic = [&](double y) { return (((y + coeffB) * y + coeffC) * y + coeffD) * y + coeffE; };
  const auto slope = [&](double y) { return ((4. * y + 3. * coeffB) * y + 2. * coeffC) * y + coeffD; };
  const auto curvature = [&](double y) { return (12. * y + 6. * coeffB) * y + 2. * coeffC; };
  // the slope's monotone pieces end at the inflections, the roots of 12 y^2 + 6 b y + 2 c
  std::array<double, 4> slopeEnds{-kReach, kReach, kReach, kReach};
  int slopeEndCount = 2;
  const double inflectionDiscriminant = 36. * coeffB * coeffB - 96. * coeffC;
  if (inflectionDiscriminant > 0.) {
    const double root = std::sqrt(inflectionDiscriminant);
    const double far = -(6. * coeffB + (coeffB >= 0. ? root : -root)) / 24.;
    const double near = far != 0. ? 2. * coeffC / (12. * far) : 0.;
    slopeEnds[1] = std::max(-kReach, std::min(far, near));
    slopeEnds[2] = std::min(kReach, std::max(far, near));
    slopeEndCount = 4;
  }
  // the critical points: a root of the slope on each piece where it changes sign
  std::array<double, 5> ends{-kReach, 0., 0., 0., 0.};
  int endCount = 1;
  for (int piece = 0; piece + 1 < slopeEndCount; ++piece) {
    const double lower = slopeEnds[piece], upper = slopeEnds[piece + 1];
    const double atLower = slope(lower), atUpper = slope(upper);
    if (atLower == 0.) {
      if (lower > ends[endCount - 1]) {
        ends[endCount++] = lower;
      }
    } else if ((atLower < 0.) != (atUpper < 0.) && atUpper != 0.) {
      ends[endCount++] = refineBracketedRoot(slope, curvature, lower, upper, atLower);
    }
  }
  ends[endCount++] = kReach;
  // the roots: a sign change of the quartic on each monotone piece; a run of exact zeros at critical points is one root,
  // given twice if the quartic has the same sign on both sides, so there are at most four and always an even number
  double atLower = quartic(ends[0]); // positive: -kReach is beyond the root bound
  for (int piece = 0; piece + 1 < endCount;) {
    const double upper = ends[piece + 1];
    const double atUpper = quartic(upper);
    if (atUpper == 0.) {
      int after = piece + 2; // the first end past the run; the quartic is positive at kReach, which ends every run
      double atAfter = quartic(ends[after]);
      while (atAfter == 0.) {
        atAfter = quartic(ends[++after]);
      }
      roots.push_back(upper);
      if ((atLower < 0.) == (atAfter < 0.)) {
        roots.push_back(upper);
      }
      atLower = atAfter;
      piece = after;
      continue;
    }
    if ((atLower < 0.) != (atUpper < 0.)) {
      roots.push_back(refineBracketedRoot(quartic, slope, ends[piece], upper, atLower));
    }
    atLower = atUpper;
    ++piece;
  }
}

/// Real roots of a4 x^4 + a3 x^3 + a2 x^2 + a1 x + a0 = 0 (a4 != 0) by Ferrari's method and Newton polishing; a tangential root is a near-equal pair.
/// The root variable is first rescaled by a power of two, exactly, so all branch tests are dimensionless; \a takenBranch reports the branch.
/// If Ferrari's factors are not the quartic to kQuarticFactorTolerance, or a polished root leaves a residual, the roots are bracketed instead.
inline QuarticRoots solveQuarticReal(double a4, double a3, double a2, double a1, double a0,
                                     QuarticBranch* takenBranch = nullptr)
{
  const auto note = [takenBranch](QuarticBranch branch) {
    if (takenBranch) {
      *takenBranch = branch;
    }
  };
  note(QuarticBranch::NotAQuartic);
  QuarticRoots roots;
  // A genuine quartic needs only a non-zero leading coefficient. There is no scale to compare it
  // against -- the normalisation below handles any coefficient ratio -- so the test is exact.
  if (!(std::abs(a4) > 0.)) {
    return roots; // the torus caller guarantees a4 = |dir|^4 > 0
  }
  // monic x^4 + b x^3 + c x^2 + d x + e
  double coeffB = a3 / a4, coeffC = a2 / a4, coeffD = a1 / a4, coeffE = a0 / a4;
  if (!std::isfinite(coeffB) || !std::isfinite(coeffC) || !std::isfinite(coeffD) || !std::isfinite(coeffE)) {
    return roots; // a4 is denormal-small next to the rest, or an input was not finite
  }
  // Cauchy root bound rounded up to a power of two, so x = scale * y is exact; x^4 = 0 keeps scale = 1
  const double rootBound = std::max({std::abs(coeffB), std::sqrt(std::abs(coeffC)),
                                     std::cbrt(std::abs(coeffD)), std::sqrt(std::sqrt(std::abs(coeffE)))});
  int boundExponent = 0;
  std::frexp(rootBound, &boundExponent);
  const double scale = std::ldexp(1., boundExponent);
  coeffB /= scale;
  coeffC /= scale * scale;
  coeffD /= scale * scale * scale;
  coeffE /= scale * scale * scale * scale;

  // depress with y = z - b/4: z^4 + p z^2 + q z + r
  const double termP = coeffC - 3. * coeffB * coeffB / 8.;
  const double termQ = coeffD - coeffB * coeffC / 2. + coeffB * coeffB * coeffB / 8.;
  const double termR =
    coeffE - coeffB * coeffD / 4. + coeffB * coeffB * coeffC / 16. - 3. * coeffB * coeffB * coeffB * coeffB / 256.;
  const double shift = -coeffB / 4.;

  auto addQuadraticRoots = [&](double quadB, double quadC) {
    const double discriminant = quadB * quadB - 4. * quadC;
    if (discriminant < 0.) {
      return; // complex pair
    }
    const double sqrtDiscriminant = std::sqrt(discriminant);
    roots.push_back(shift + 0.5 * (-quadB - sqrtDiscriminant));
    roots.push_back(shift + 0.5 * (-quadB + sqrtDiscriminant));
  };

  auto addBiquadraticRoots = [&]() {
    // biquadratic z^4 + p z^2 + r = 0
    const double discriminant = termP * termP - 4. * termR;
    if (discriminant < 0.) {
      return;
    }
    const double sqrtDiscriminant = std::sqrt(discriminant);
    for (const double zSquared : {0.5 * (-termP + sqrtDiscriminant), 0.5 * (-termP - sqrtDiscriminant)}) {
      if (zSquared >= 0.) {
        const double z = std::sqrt(zSquared);
        roots.push_back(shift + z);
        roots.push_back(shift - z);
      }
    }
  };

  // the largest coefficient error of the factorisation Ferrari's roots come from
  double factorError = 0.;
  // q is zero to the precision of its terms, which normalisation bounds by 1: kQuarticEpsilon over the whole quartic, not over q's terms
  bool biquadratic = std::abs(termQ) <= kQuarticEpsilon;
  if (!biquadratic) {
    note(QuarticBranch::Resolvent);
    // resolvent cubic m^3 + p m^2 + (p^2/4 - r) m - q^2/8 = 0; its largest real root is > 0
    const double cubicA2 = termP;
    const double cubicA1 = termP * termP / 4. - termR;
    const double cubicA0 = -termQ * termQ / 8.;
    const double cubicP = cubicA1 - cubicA2 * cubicA2 / 3.;
    const double cubicQ = 2. * cubicA2 * cubicA2 * cubicA2 / 27. - cubicA2 * cubicA1 / 3. + cubicA0;
    std::array<double, 3> cubicRoots;
    const int cubicCount = solveDepressedCubic(cubicP, cubicQ, cubicRoots);
    double resolvent = 0.;
    for (int index = 0; index < cubicCount; ++index) {
      resolvent = std::max(resolvent, cubicRoots[index] - cubicA2 / 3.);
    }
    // a resolvent below the resolution of its cubic is noise; then the biquadratic branch is the better-conditioned answer
    const double resolventScale = std::max({std::abs(cubicA2), std::sqrt(std::abs(cubicA1)),
                                            std::cbrt(std::abs(cubicA0))});
    if (resolvent > kQuarticEpsilon * resolventScale) {
      const double sqrtTwoResolvent = std::sqrt(2. * resolvent);
      const double linearTerm = sqrtTwoResolvent * termQ / (4. * resolvent);
      const double firstConstant = termP / 2. + resolvent + linearTerm;
      const double secondConstant = termP / 2. + resolvent - linearTerm;
      addQuadraticRoots(-sqrtTwoResolvent, firstConstant);
      addQuadraticRoots(sqrtTwoResolvent, secondConstant);
      // (z^2 - s z + c1)(z^2 + s z + c2) against z^4 + p z^2 + q z + r: the z^2 and z terms agree by construction,
      // the constant term carries the resolvent's error
      factorError = std::abs(firstConstant * secondConstant - termR);
    } else {
      biquadratic = true;
    }
  }
  if (biquadratic) {
    note(QuarticBranch::Biquadratic);
    addBiquadraticRoots();
    factorError = std::abs(termQ); // the odd term the biquadratic drops
  }
  const auto bracketed = [&]() {
    note(QuarticBranch::Bracketed);
    roots = QuarticRoots{};
    bracketQuarticRoots(coeffB, coeffC, coeffD, coeffE, roots);
    for (double& root : roots) {
      root *= scale; // exact: scale is a power of two
    }
    return roots;
  };
  if (!(factorError <= kQuarticFactorTolerance)) {
    return bracketed();
  }

  // Newton polish against the monic quartic; a step longer than the Cauchy bound 2, or non-finite, is rejected
  auto quartic = [&](double x) { return (((x + coeffB) * x + coeffC) * x + coeffD) * x + coeffE; };
  auto quarticDerivative = [&](double x) { return ((4. * x + 3. * coeffB) * x + 2. * coeffC) * x + coeffD; };
  for (double& root : roots) {
    for (int iteration = 0; iteration < 2; ++iteration) {
      const double step = quartic(root) / quarticDerivative(root);
      if (std::isfinite(step) && std::abs(step) <= 2.) {
        root -= step;
      }
    }
  }
  // each returned root's residual must be small against the quartic's terms, or its next Newton step small against
  // the root bound 2, else the roots are bracketed
  for (const double root : roots) {
    const double size = std::abs(root);
    const double terms =
      (((size + std::abs(coeffB)) * size + std::abs(coeffC)) * size + std::abs(coeffD)) * size + std::abs(coeffE);
    if (!(std::abs(quartic(root)) <= kQuarticResidualTolerance * std::max(terms, std::abs(quarticDerivative(root))))) {
      return bracketed();
    }
  }
  for (double& root : roots) {
    root *= scale; // exact: scale is a power of two
  }
  return roots;
}

/// \name Trim chunk boxes (design note, archived: freeform-cell-solver)
/// @{
#ifndef HEPCAD_TRIM_CHUNK_SEGMENTS
#define HEPCAD_TRIM_CHUNK_SEGMENTS 16
#endif
/// Polyline segments per chunk box of a B-spline trim: the tuning knob of the culled walk.
inline constexpr int kTrimChunkSegments = HEPCAD_TRIM_CHUNK_SEGMENTS;
/// Relative slack of a box margin on the band, covering the rounding of sqrt(bandSq) and of the distance test.
inline constexpr double kTrimBandSlack = 1.e-9;
/// Slack of a box margin per unit of coordinate magnitude, covering the rounding of the segment arithmetic.
inline constexpr double kTrimBoxSlack = 1.e-13;

/// An axis-aligned box in (u, v); empty until a point is included.
struct TrimBox {
  double uMin = std::numeric_limits<double>::infinity();
  double uMax = -std::numeric_limits<double>::infinity();
  double vMin = std::numeric_limits<double>::infinity();
  double vMax = -std::numeric_limits<double>::infinity();

  void include(const Vec2& point)
  {
    uMin = std::min(uMin, point.uCoord);
    uMax = std::max(uMax, point.uCoord);
    vMin = std::min(vMin, point.vCoord);
    vMax = std::max(vMax, point.vCoord);
  }

  /// The largest coordinate magnitude in the box.
  double scale() const { return std::max({std::abs(uMin), std::abs(uMax), std::abs(vMin), std::abs(vMax)}); }
};

/// A point against a box grown by a margin: Near (walk it), Clear (no band, no crossing) or Right (the box lies right).
enum class TrimBoxSide { Near,
                         Clear,
                         Right };

/// Where \a point lies against \a box grown by \a margin; a non-finite point or margin is Near.
inline TrimBoxSide trimBoxSide(const TrimBox& box, const Vec2& point, double margin)
{
  if (point.uCoord > box.uMax + margin) {
    return TrimBoxSide::Clear;
  }
  if (point.vCoord < box.vMin - margin || point.vCoord > box.vMax + margin) {
    return TrimBoxSide::Clear;
  }
  if (point.uCoord < box.uMin - margin) {
    return TrimBoxSide::Right;
  }
  return TrimBoxSide::Near;
}

/// The margin that makes a box test conservative for band sqrt(\a bandSq) at \a point, for coordinates up to \a scale.
/// Proof: a walk's candidate point and crossing u are within 7u * scale of the segment's box (u = 2^-53, monotone
/// rounding of |v - s.v| <= |e.v - s.v|), the 1e-13 term exceeds that and the comparison's rounding, and the 1e-9 term
/// covers the rounding of sqrt(bandSq) and of the squared distance; so beyond the grown box no segment is within the
/// band and every straddling segment's crossing lies on the box's side of the point (design note, archived:
/// freeform-cell-solver). The arcs' term is in CurveWire::boxMargin.
inline double trimBoxMargin(double bandSq, const Vec2& point, double scale)
{
  return std::sqrt(bandSq) * (1. + kTrimBandSlack) +
         kTrimBoxSlack * (scale + std::abs(point.uCoord) + std::abs(point.vCoord));
}
/// @}

/// Kind of a 2D trimmed boundary curve.
enum class CurveKind { Line,   ///< straight line segment
                       Arc,    ///< circular arc
                       BSpline ///< clamped (rational) B-spline curve
};

/// One trimmed boundary curve in a surface's (u, v) domain: a line segment, a circular arc or a clamped (rational) B-spline.
struct Curve2D {
  CurveKind kind = CurveKind::Line;
  Vec2 lineStart;         ///< line: start point (unused for arcs)
  Vec2 lineEnd;           ///< line: end point (unused for arcs)
  Vec2 center;            ///< arc: circle centre (unused for lines)
  double radius = 0.;     ///< arc: circle radius
  double startAngle = 0.; ///< arc: start angle [rad]
  double endAngle = 0.;   ///< arc: end angle [rad] (sweep = endAngle - startAngle)

  /// \name B-spline data (kind == BSpline): poles, optional weights and a clamped knot vector; the curve parameter runs on [0, 1]. @{
  int degree = 0;
  std::vector<Vec2> poles;
  std::vector<double> weights;
  std::vector<double> knots;
  /// The flattened on-curve polyline, both ends included; CurveWire::initialize fills it and reversing clears it.
  mutable std::vector<Vec2> bsplineCache;
  /// Vertex box of each run of kTrimChunkSegments segments of the polyline, filled with it.
  mutable std::vector<TrimBox> bsplineChunks;
  /// Vertex box of the whole polyline, filled with it.
  mutable TrimBox bsplineBox;
  /// Chord flatness of the polyline, in parametric units: kBSplineFlatness unless the face's band asks for less.
  double chordFlatness = kBSplineFlatness;
  /// The widest chord deviation where the sampler hit its depth limit, filled with the polyline; 0 when it never did.
  mutable double depthResidue = 0.;
  /// The curve parameter of each polyline vertex, filled with it.
  mutable std::vector<double> bsplineParams;
  /// @}

  /// \name Loop-canonical endpoints: the seam vertices the curve's neighbours agree on, substituted at the polyline's ends
  /// @{
  Vec2 canonicalStart;
  Vec2 canonicalEnd;
  bool hasCanonicalEndpoints = false;

  void setCanonicalEndpoints(const Vec2& start, const Vec2& end)
  {
    canonicalStart = start;
    canonicalEnd = end;
    hasCanonicalEndpoints = true;
    bsplineCache.clear(); // the polyline carries them, so it has to be rebuilt
  }

  /// Where this curve begins and ends as far as the loop is concerned: the canonical seam vertex
  /// when a wire has fixed one, and the curve's own endpoint when it stands alone.
  Vec2 loopStart() const { return hasCanonicalEndpoints ? canonicalStart : startPoint(); }
  Vec2 loopEnd() const { return hasCanonicalEndpoints ? canonicalEnd : endPoint(); }
  /// @}

  static Curve2D makeLine(const Vec2& start, const Vec2& end)
  {
    Curve2D curve;
    curve.kind = CurveKind::Line;
    curve.lineStart = start;
    curve.lineEnd = end;
    return curve;
  }

  static Curve2D makeArc(const Vec2& arcCenter, double arcRadius, double arcStartAngle, double arcEndAngle)
  {
    Curve2D curve;
    curve.kind = CurveKind::Arc;
    curve.center = arcCenter;
    curve.radius = arcRadius;
    curve.startAngle = arcStartAngle;
    curve.endAngle = arcEndAngle;
    return curve;
  }

  /// Full circle as one arc curve (counter-clockwise unless \a clockwise is set).
  static Curve2D makeCircle(const Vec2& arcCenter, double arcRadius, bool clockwise = false)
  {
    return makeArc(arcCenter, arcRadius, 0., clockwise ? -kTwoPi : kTwoPi);
  }

  /// Clamped (rational) B-spline curve of degree \a splineDegree. \a splineWeights may be empty
  /// for a non-rational curve; \a splineKnots must be the clamped flat knot vector.
  static Curve2D makeBSpline(int splineDegree, std::vector<Vec2> splinePoles,
                             std::vector<double> splineWeights, std::vector<double> splineKnots)
  {
    Curve2D curve;
    curve.kind = CurveKind::BSpline;
    curve.degree = splineDegree;
    curve.poles = std::move(splinePoles);
    curve.weights = std::move(splineWeights);
    curve.knots = std::move(splineKnots);
    return curve;
  }

  bool isArc() const { return kind == CurveKind::Arc; }
  bool isBSpline() const { return kind == CurveKind::BSpline; }

  double sweep() const { return endAngle - startAngle; }

  /// \name B-spline evaluation helpers (kind == BSpline)
  /// @{
  double bsplineT0() const { return knots[degree]; }
  double bsplineT1() const { return knots[poles.size()]; }

  /// True when the knot vector is clamped, so the curve interpolates its first and last pole.
  bool bsplineIsClamped() const
  {
    const size_t lastKnot = knots.size() - 1;
    for (int offset = 1; offset <= degree; ++offset) {
      if (std::abs(knots[offset] - knots[0]) > kTolerance ||
          std::abs(knots[lastKnot - offset] - knots[lastKnot]) > kTolerance) {
        return false;
      }
    }
    return true;
  }

  /// True if the curve carries non-unit weights (a rational B-spline).
  bool bsplineRational() const
  {
    for (double weight : weights) {
      if (std::abs(weight - 1.) > kTolerance) {
        return true;
      }
    }
    return false;
  }

  /// Knot span index of parameter \a knotValue for the clamped knot vector.
  int bsplineSpan(double knotValue) const
  {
    const int lastPole = static_cast<int>(poles.size()) - 1;
    if (knotValue >= knots[lastPole + 1]) {
      return lastPole;
    }
    if (knotValue <= knots[degree]) {
      return degree;
    }
    int low = degree;
    int high = lastPole + 1;
    int mid = (low + high) / 2;
    while (knotValue < knots[mid] || knotValue >= knots[mid + 1]) {
      if (knotValue < knots[mid]) {
        high = mid;
      } else {
        low = mid;
      }
      mid = (low + high) / 2;
    }
    return mid;
  }

  /// Non-zero degree-p basis functions and first derivatives at \a knotValue in \a span (The NURBS Book, DersBasisFuns).
  void bsplineBasis(int span, double knotValue, std::vector<double>& basis,
                    std::vector<double>& basisDeriv) const
  {
    const int p = degree;
    std::vector<std::vector<double>> ndu(p + 1, std::vector<double>(p + 1, 0.));
    std::vector<double> left(p + 1, 0.);
    std::vector<double> right(p + 1, 0.);
    ndu[0][0] = 1.;
    for (int j = 1; j <= p; ++j) {
      left[j] = knotValue - knots[span + 1 - j];
      right[j] = knots[span + j] - knotValue;
      double saved = 0.;
      for (int r = 0; r < j; ++r) {
        ndu[j][r] = right[r + 1] + left[j - r];
        const double temp = ndu[r][j - 1] / ndu[j][r];
        ndu[r][j] = saved + right[r + 1] * temp;
        saved = left[j - r] * temp;
      }
      ndu[j][j] = saved;
    }
    basis.assign(p + 1, 0.);
    basisDeriv.assign(p + 1, 0.);
    for (int j = 0; j <= p; ++j) {
      basis[j] = ndu[j][p];
    }
    // first derivative (specialization of DersBasisFuns for the k = 1 term)
    for (int r = 0; r <= p; ++r) {
      double d = 0.;
      const int pk = p - 1;
      if (r >= 1) {
        d += (1. / ndu[pk + 1][r - 1]) * ndu[r - 1][pk];
      }
      if (r <= pk) {
        d += (-1. / ndu[pk + 1][r]) * ndu[r][pk];
      }
      basisDeriv[r] = d * p;
    }
  }

  /// Evaluate the (rational) B-spline point \a pointOut and its knot-parameter derivative
  /// \a derivativeOut at knot parameter \a knotValue.
  void bsplineEval(double knotValue, Vec2& pointOut, Vec2& derivativeOut) const
  {
    const int p = degree;
    const int span = bsplineSpan(knotValue);
    std::vector<double> basis;
    std::vector<double> basisDeriv;
    bsplineBasis(span, knotValue, basis, basisDeriv);
    Vec2 weightedSum{0., 0.};
    Vec2 weightedDeriv{0., 0.};
    double weightTotal = 0.;
    double weightDeriv = 0.;
    for (int j = 0; j <= p; ++j) {
      const int idx = span - p + j;
      const double weight = weights.empty() ? 1. : weights[idx];
      weightedSum.uCoord += basis[j] * weight * poles[idx].uCoord;
      weightedSum.vCoord += basis[j] * weight * poles[idx].vCoord;
      weightTotal += basis[j] * weight;
      weightedDeriv.uCoord += basisDeriv[j] * weight * poles[idx].uCoord;
      weightedDeriv.vCoord += basisDeriv[j] * weight * poles[idx].vCoord;
      weightDeriv += basisDeriv[j] * weight;
    }
    const double invWeight = (std::abs(weightTotal) > kTolerance) ? 1. / weightTotal : 0.;
    pointOut = {weightedSum.uCoord * invWeight, weightedSum.vCoord * invWeight};
    derivativeOut = {(weightedDeriv.uCoord * weightTotal - weightedSum.uCoord * weightDeriv) * invWeight * invWeight,
                     (weightedDeriv.vCoord * weightTotal - weightedSum.vCoord * weightDeriv) * invWeight * invWeight};
  }

  /// B-spline point at curve parameter \a parameter in [0, 1].
  Vec2 bsplinePointAt(double parameter) const
  {
    const double knotValue = bsplineT0() + parameter * (bsplineT1() - bsplineT0());
    Vec2 point;
    Vec2 derivative;
    bsplineEval(knotValue, point, derivative);
    return point;
  }

  /// Adaptively sample the B-spline into an on-curve polyline, subdividing until each chord is flat to sqrt(\a flatnessSq).
  void bsplineSampleInto(std::vector<Vec2>& samples, double flatnessSq = kBSplineFlatnessSq,
                         int maxDepth = kBSplineMaxDepth, double* residueSq = nullptr,
                         std::vector<double>* params = nullptr) const
  {
    const double t0 = bsplineT0();
    const double t1 = bsplineT1();
    Vec2 startPointValue;
    Vec2 endPointValue;
    Vec2 unusedDerivative;
    bsplineEval(t0, startPointValue, unusedDerivative);
    bsplineEval(t1, endPointValue, unusedDerivative);
    samples.push_back(startPointValue);
    if (params != nullptr) {
      params->push_back(t0);
    }
    bsplineSampleRecursive(t0, t1, startPointValue, endPointValue, flatnessSq, maxDepth, samples, residueSq, params);
  }

  /// Whether a knot lies strictly inside (\a lowT, \a highT); such an interval is never called flat.
  bool spansInteriorKnot(double lowT, double highT) const
  {
    // a clamped knot vector repeats its ends degree+1 times, so the interior knots are the
    // entries [degree + 1, poles.size()); a single-span (Bezier) curve has none
    const size_t firstInterior = static_cast<size_t>(degree) + 1;
    const size_t endInterior = std::min(poles.size(), knots.size());
    if (firstInterior >= endInterior) {
      return false;
    }
    const auto begin = knots.begin() + static_cast<std::ptrdiff_t>(firstInterior);
    const auto end = knots.begin() + static_cast<std::ptrdiff_t>(endInterior);
    const auto firstAbove = std::upper_bound(begin, end, lowT);
    return firstAbove != end && *firstAbove < highT;
  }

  /// Append the interior knots in (\a from, \a to), in the curve's [0, 1] parameter; none for a line or an arc.
  void appendInteriorKnots(double from, double to, std::vector<double>& breakpoints) const
  {
    if (kind != CurveKind::BSpline) {
      return;
    }
    const double t0 = bsplineT0();
    const double span = bsplineT1() - t0;
    if (!(span > 0.)) {
      return;
    }
    const size_t firstInterior = static_cast<size_t>(degree) + 1;
    const size_t endInterior = std::min(poles.size(), knots.size());
    for (size_t index = firstInterior; index < endInterior; ++index) {
      const double parameter = (knots[index] - t0) / span;
      if (parameter > from && parameter < to) {
        breakpoints.push_back(parameter);
      }
    }
  }

  /// An upper bound on how far u travels along the curve between \a from and \a to.
  double uVariation(double from, double to) const
  {
    if (kind == CurveKind::Line) {
      return std::abs(lineEnd.uCoord - lineStart.uCoord) * std::abs(to - from);
    }
    if (kind == CurveKind::BSpline) {
      // within one knot span the curve lies in the hull of its degree + 1 poles, so their u spread bounds the travel
      const double knotStart = bsplineT0();
      const double knotSpan = bsplineT1() - knotStart;
      const double knotMid = knotStart + 0.5 * (from + to) * knotSpan;
      size_t spanIndex = static_cast<size_t>(degree);
      while (spanIndex + 1 < poles.size() && spanIndex + 1 < knots.size() && knots[spanIndex + 1] <= knotMid) {
        ++spanIndex;
      }
      const size_t firstPole = spanIndex - static_cast<size_t>(degree);
      double lowU = std::numeric_limits<double>::infinity();
      double highU = -std::numeric_limits<double>::infinity();
      for (size_t index = firstPole; index <= spanIndex && index < poles.size(); ++index) {
        lowU = std::min(lowU, poles[index].uCoord);
        highU = std::max(highU, poles[index].uCoord);
      }
      return (highU >= lowU) ? (highU - lowU) : 0.;
    }
    // arc: u(angle) = center.u + radius cos(angle), so u turns exactly at angle = 0 and pi (mod
    // 2 pi). Sum the monotone runs between those turning points and the interval's own ends.
    const double angleFrom = startAngle + from * sweep();
    const double angleTo = startAngle + to * sweep();
    const double low = std::min(angleFrom, angleTo);
    const double high = std::max(angleFrom, angleTo);
    double variation = 0.;
    double previous = low;
    const double firstTurn = std::ceil(low / kPi) * kPi;
    for (double turn = firstTurn; turn < high; turn += kPi) {
      variation += std::abs(radius * (std::cos(turn) - std::cos(previous)));
      previous = turn;
    }
    return variation + std::abs(radius * (std::cos(high) - std::cos(previous)));
  }

  void bsplineSampleRecursive(double t0, double t1, const Vec2& p0, const Vec2& p1, double flatnessSq,
                              int depth, std::vector<Vec2>& samples, double* residueSq = nullptr,
                              std::vector<double>* params = nullptr) const
  {
    const double tMid = 0.5 * (t0 + t1);
    Vec2 midPoint;
    Vec2 unusedDerivative;
    bsplineEval(tMid, midPoint, unusedDerivative);
    // a degenerate (closed) chord must not end the recursion: test the distance to its single point instead
    const bool degenerateChord = surface::distanceSq(p0, p1) <= flatnessSq;
    const auto deviationSq = [&](const Vec2& point) {
      return degenerateChord ? surface::distanceSq(point, p0) : pointSegmentDistanceSq(point, p0, p1);
    };
    // Three interior probes: a single midpoint probe is blind to curves symmetric about their parameter midpoint.
    double flatness = deviationSq(midPoint);
    for (const double fraction : {0.25, 0.75}) {
      Vec2 probePoint;
      bsplineEval(t0 + (t1 - t0) * fraction, probePoint, unusedDerivative);
      flatness = std::max(flatness, deviationSq(probePoint));
    }
    if (depth <= 0 || (flatness <= flatnessSq && !spansInteriorKnot(t0, t1))) {
      if (depth <= 0 && residueSq != nullptr && flatness > flatnessSq) {
        *residueSq = std::max(*residueSq, flatness);
      }
      samples.push_back(p1);
      if (params != nullptr) {
        params->push_back(t1);
      }
      return;
    }
    bsplineSampleRecursive(t0, tMid, p0, midPoint, flatnessSq, depth - 1, samples, residueSq, params);
    bsplineSampleRecursive(tMid, t1, midPoint, p1, flatnessSq, depth - 1, samples, residueSq, params);
  }

  /// The flattened polyline in \a bsplineCache, computed here if the wire has not filled it.
  const std::vector<Vec2>& bsplineSamples() const
  {
    if (bsplineCache.empty()) {
      double residueSq = 0.;
      bsplineParams.clear();
      bsplineSampleInto(bsplineCache, chordFlatness * chordFlatness, kBSplineMaxDepth, &residueSq, &bsplineParams);
      depthResidue = std::sqrt(residueSq);
      // one canonical polyline, with the seam vertices substituted at its ends
      if (hasCanonicalEndpoints && bsplineCache.size() >= 2) {
        bsplineCache.front() = canonicalStart;
        bsplineCache.back() = canonicalEnd;
      }
      buildBSplineChunks();
    }
    return bsplineCache;
  }

  /// The chunk boxes of the polyline: chunk k holds segments [k * kTrimChunkSegments, (k + 1) * kTrimChunkSegments).
  const std::vector<TrimBox>& bsplineChunkBoxes() const
  {
    bsplineSamples();
    return bsplineChunks;
  }

  /// The vertex box of the whole polyline.
  const TrimBox& bsplineCurveBox() const
  {
    bsplineSamples();
    return bsplineBox;
  }

  /// Rebuild the chunk boxes from the polyline in \a bsplineCache.
  void buildBSplineChunks() const
  {
    bsplineChunks.clear();
    bsplineBox = TrimBox{};
    for (const auto& vertex : bsplineCache) {
      bsplineBox.include(vertex);
    }
    for (size_t first = 0; first + 1 < bsplineCache.size(); first += kTrimChunkSegments) {
      const size_t last = std::min(first + kTrimChunkSegments, bsplineCache.size() - 1);
      TrimBox box;
      for (size_t index = first; index <= last; ++index) {
        box.include(bsplineCache[index]);
      }
      bsplineChunks.push_back(box);
    }
  }
  /// @}

  /// Basic structural validity (finite data, positive radius for arcs, well-formed clamped knot
  /// vector for B-splines).
  bool valid() const
  {
    if (kind == CurveKind::Line) {
      return finite(lineStart) && finite(lineEnd);
    }
    if (kind == CurveKind::Arc) {
      return finite(center) && std::isfinite(radius) && radius > kTolerance && std::isfinite(startAngle) &&
             std::isfinite(endAngle);
    }
    // B-spline
    const int nPoles = static_cast<int>(poles.size());
    if (degree < 1 || nPoles < degree + 1) {
      return false;
    }
    if (static_cast<int>(knots.size()) != nPoles + degree + 1) {
      return false;
    }
    if (!weights.empty() && static_cast<int>(weights.size()) != nPoles) {
      return false;
    }
    for (const auto& pole : poles) {
      if (!finite(pole)) {
        return false;
      }
    }
    for (double weight : weights) {
      if (!std::isfinite(weight) || weight <= kTolerance) {
        return false;
      }
    }
    for (size_t index = 1; index < knots.size(); ++index) {
      if (!std::isfinite(knots[index]) || knots[index] < knots[index - 1] - kTolerance) {
        return false;
      }
    }
    return bsplineT1() - bsplineT0() > kTolerance;
  }

  Vec2 pointAtAngle(double angle) const
  {
    return {center.uCoord + radius * std::cos(angle), center.vCoord + radius * std::sin(angle)};
  }

  /// Point at curve parameter \a parameter in [0, 1] (0 at the start, 1 at the end).
  Vec2 pointAt(double parameter) const
  {
    if (kind == CurveKind::Line) {
      return {lineStart.uCoord + parameter * (lineEnd.uCoord - lineStart.uCoord),
              lineStart.vCoord + parameter * (lineEnd.vCoord - lineStart.vCoord)};
    }
    if (kind == CurveKind::BSpline) {
      return bsplinePointAt(parameter);
    }
    return pointAtAngle(startAngle + parameter * sweep());
  }

  Vec2 startPoint() const
  {
    if (kind == CurveKind::Line) {
      return lineStart;
    }
    if (kind == CurveKind::BSpline) {
      // a clamped knot vector interpolates its first pole exactly; anything else has to be evaluated
      return bsplineIsClamped() ? poles.front() : bsplinePointAt(0.);
    }
    return pointAtAngle(startAngle);
  }
  Vec2 endPoint() const
  {
    if (kind == CurveKind::Line) {
      return lineEnd;
    }
    if (kind == CurveKind::BSpline) {
      return bsplineIsClamped() ? poles.back() : bsplinePointAt(1.);
    }
    return pointAtAngle(endAngle);
  }

  /// dC/dt at \a parameter in [0, 1], unnormalised; tangentAt() is it normalised.
  Vec2 derivativeAt(double parameter) const
  {
    if (kind == CurveKind::Line) {
      return {lineEnd.uCoord - lineStart.uCoord, lineEnd.vCoord - lineStart.vCoord};
    }
    if (kind == CurveKind::BSpline) {
      const double span = bsplineT1() - bsplineT0();
      Vec2 point;
      Vec2 derivative;
      bsplineEval(bsplineT0() + parameter * span, point, derivative);
      return {derivative.uCoord * span, derivative.vCoord * span};
    }
    const double angle = startAngle + parameter * sweep();
    return {-radius * std::sin(angle) * sweep(), radius * std::cos(angle) * sweep()};
  }

  /// Unit tangent at parameter \a parameter, pointing in the direction of increasing parameter.
  Vec2 tangentAt(double parameter) const
  {
    if (kind == CurveKind::Line) {
      const Vec2 delta{lineEnd.uCoord - lineStart.uCoord, lineEnd.vCoord - lineStart.vCoord};
      const double length = std::sqrt(delta.uCoord * delta.uCoord + delta.vCoord * delta.vCoord);
      if (length <= kTolerance) {
        return {0., 0.};
      }
      return {delta.uCoord / length, delta.vCoord / length};
    }
    if (kind == CurveKind::BSpline) {
      // dC/dt scaled by the positive constant dt/ds, so the normalized direction is unchanged
      const double knotValue = bsplineT0() + parameter * (bsplineT1() - bsplineT0());
      Vec2 point;
      Vec2 derivative;
      bsplineEval(knotValue, point, derivative);
      const double length = std::sqrt(derivative.uCoord * derivative.uCoord + derivative.vCoord * derivative.vCoord);
      if (length <= kTolerance) {
        return {0., 0.};
      }
      return {derivative.uCoord / length, derivative.vCoord / length};
    }
    const double angle = startAngle + parameter * sweep();
    const double direction = sweep() >= 0. ? 1. : -1.;
    return {-direction * std::sin(angle), direction * std::cos(angle)};
  }

  /// True if \a angle lies within the arc's angular sweep (accounting for direction and wrap).
  bool angleInSweep(double angle) const
  {
    const double totalSweep = sweep();
    const double magnitude = std::abs(totalSweep);
    if (magnitude >= kTwoPi - kTolerance) {
      return true; // full circle
    }
    double delta = (totalSweep >= 0.) ? (angle - startAngle) : (startAngle - angle);
    delta -= kTwoPi * std::floor(delta / kTwoPi); // wrap into [0, 2pi)
    return delta <= magnitude + kTolerance;
  }

  /// Map an angle known to lie within the sweep to a clamped parameter in [0, 1].
  double angleParameter(double angle) const
  {
    const double totalSweep = sweep();
    if (std::abs(totalSweep) <= kTolerance) {
      return 0.;
    }
    double delta = (totalSweep >= 0.) ? (angle - startAngle) : (startAngle - angle);
    delta -= kTwoPi * std::floor(delta / kTwoPi);
    return std::max(0., std::min(1., delta / std::abs(totalSweep)));
  }

  /// Accumulate this curve's exact extent into a parametric axis-aligned bounding box.
  void extendBounds(Vec2& lower, Vec2& upper) const
  {
    auto include = [&](const Vec2& point) {
      lower.uCoord = std::min(lower.uCoord, point.uCoord);
      lower.vCoord = std::min(lower.vCoord, point.vCoord);
      upper.uCoord = std::max(upper.uCoord, point.uCoord);
      upper.vCoord = std::max(upper.vCoord, point.vCoord);
    };
    if (kind == CurveKind::BSpline) {
      // the control-point convex hull contains the curve, so its box is a conservative (exact
      // upper bound) parametric AABB — consistent with the BVH's conservative-box philosophy
      for (const auto& pole : poles) {
        include(pole);
      }
      return;
    }
    includeAnalyticExtremes(include);
  }

  /// As extendBounds, measured on the curve: a B-spline contributes its sampled polyline, not its pole hull.
  void extendTightBounds(Vec2& lower, Vec2& upper) const
  {
    auto include = [&](const Vec2& point) {
      lower.uCoord = std::min(lower.uCoord, point.uCoord);
      lower.vCoord = std::min(lower.vCoord, point.vCoord);
      upper.uCoord = std::max(upper.uCoord, point.uCoord);
      upper.vCoord = std::max(upper.vCoord, point.vCoord);
    };
    if (kind == CurveKind::BSpline) {
      for (const auto& sample : bsplineSamples()) {
        include(sample);
      }
      return;
    }
    includeAnalyticExtremes(include);
  }

  /// Endpoints plus an arc's axis-extreme points inside the sweep: the exact extent of a line or an arc.
  template <typename Include>
  void includeAnalyticExtremes(const Include& include) const
  {
    include(startPoint());
    include(endPoint());
    if (kind == CurveKind::Arc) {
      // include the axis-extreme points (angles 0, pi/2, pi, 3pi/2) that fall within the sweep
      const double cardinalAngles[4] = {0., kHalfPi, kPi, 3. * kHalfPi};
      for (double cardinal : cardinalAngles) {
        if (angleInSweep(cardinal)) {
          include(pointAtAngle(cardinal));
        }
      }
    }
  }

  /// Closest point on the curve to \a point, returning the clamped parameter in \a parameter.
  Vec2 closestPoint(const Vec2& point, double& parameter) const
  {
    if (kind == CurveKind::BSpline) {
      // distance to the cached polyline, accurate to the sampling flatness
      const auto& polyline = bsplineSamples();
      if (polyline.size() < 2) {
        parameter = 0.;
        return startPoint();
      }
      const int segments = static_cast<int>(polyline.size()) - 1;
      double bestDistanceSq = std::numeric_limits<double>::infinity();
      Vec2 bestPoint = polyline.front();
      double bestParameter = 0.;
      for (int index = 0; index < segments; ++index) {
        const Vec2 segmentStart = polyline[index];
        const Vec2 segmentVector = polyline[index + 1] - segmentStart;
        const double segmentLengthSq =
          segmentVector.uCoord * segmentVector.uCoord + segmentVector.vCoord * segmentVector.vCoord;
        double projection = 0.;
        if (segmentLengthSq > kToleranceSq) {
          projection = ((point.uCoord - segmentStart.uCoord) * segmentVector.uCoord +
                        (point.vCoord - segmentStart.vCoord) * segmentVector.vCoord) /
                       segmentLengthSq;
          projection = std::max(0., std::min(1., projection));
        }
        const Vec2 candidate{segmentStart.uCoord + projection * segmentVector.uCoord,
                             segmentStart.vCoord + projection * segmentVector.vCoord};
        const double candidateDistanceSq = surface::distanceSq(point, candidate);
        if (candidateDistanceSq < bestDistanceSq) {
          bestDistanceSq = candidateDistanceSq;
          bestPoint = candidate;
          bestParameter = (index + projection) / segments;
        }
      }
      parameter = bestParameter;
      return bestPoint;
    }
    if (kind == CurveKind::Line) {
      const Vec2 segment{lineEnd.uCoord - lineStart.uCoord, lineEnd.vCoord - lineStart.vCoord};
      const double lengthSq = segment.uCoord * segment.uCoord + segment.vCoord * segment.vCoord;
      if (lengthSq <= kToleranceSq) {
        parameter = 0.;
        return lineStart;
      }
      const double projection = ((point.uCoord - lineStart.uCoord) * segment.uCoord +
                                 (point.vCoord - lineStart.vCoord) * segment.vCoord) /
                                lengthSq;
      parameter = std::max(0., std::min(1., projection));
      return {lineStart.uCoord + parameter * segment.uCoord, lineStart.vCoord + parameter * segment.vCoord};
    }
    // arc: project radially onto the circle, then clamp the angle to the sweep
    const double deltaU = point.uCoord - center.uCoord;
    const double deltaV = point.vCoord - center.vCoord;
    if (deltaU * deltaU + deltaV * deltaV <= kToleranceSq) {
      parameter = 0.; // point at the centre: every arc point is equidistant
      return startPoint();
    }
    const double angle = std::atan2(deltaV, deltaU);
    if (angleInSweep(angle)) {
      parameter = angleParameter(angle);
      return pointAtAngle(angle);
    }
    const Vec2 startCandidate = startPoint();
    const Vec2 endCandidate = endPoint();
    if (surface::distanceSq(point, startCandidate) <= surface::distanceSq(point, endCandidate)) {
      parameter = 0.;
      return startCandidate;
    }
    parameter = 1.;
    return endCandidate;
  }

  /// Squared distance from \a point to the curve.
  double distanceSq(const Vec2& point) const
  {
    double parameter = 0.;
    return surface::distanceSq(point, closestPoint(point, parameter));
  }

  /// Exact contribution of this directed curve to the enclosed signed area,
  /// i.e. (1/2) * integral of (u dv - v du) along the curve (Green's theorem).
  double signedAreaContribution() const
  {
    if (kind == CurveKind::Line) {
      return 0.5 * (lineStart.uCoord * lineEnd.vCoord - lineEnd.uCoord * lineStart.vCoord);
    }
    if (kind == CurveKind::BSpline) {
      // Green's area per knot span by Gauss-Legendre: exact for a non-rational span, approximate for a rational one
      const int p = degree;
      const int order = bsplineRational() ? std::max(2 * p + 2, 8) : (p + 1);
      std::vector<double> nodes;
      std::vector<double> nodeWeights;
      gaussLegendre(order, nodes, nodeWeights);
      double area = 0.;
      const int lastSpan = static_cast<int>(poles.size()) - 1;
      for (int spanIndex = p; spanIndex <= lastSpan; ++spanIndex) {
        const double spanLow = knots[spanIndex];
        const double spanHigh = knots[spanIndex + 1];
        const double halfSpan = 0.5 * (spanHigh - spanLow);
        if (halfSpan <= kTolerance) {
          continue;
        }
        const double spanMid = 0.5 * (spanLow + spanHigh);
        for (int nodeIndex = 0; nodeIndex < order; ++nodeIndex) {
          const double knotValue = spanMid + halfSpan * nodes[nodeIndex];
          Vec2 point;
          Vec2 derivative;
          bsplineEval(knotValue, point, derivative);
          area += 0.5 * (point.uCoord * derivative.vCoord - point.vCoord * derivative.uCoord) *
                  nodeWeights[nodeIndex] * halfSpan;
        }
      }
      return area;
    }
    return 0.5 * (radius * center.uCoord * (std::sin(endAngle) - std::sin(startAngle)) -
                  radius * center.vCoord * (std::cos(endAngle) - std::cos(startAngle)) +
                  radius * radius * (endAngle - startAngle));
  }

  /// How far this curve's representation can sit from the curve, in parametric units: the flatness reached for a
  /// B-spline, else 0.
  double representationTolerance() const
  {
    return kind == CurveKind::BSpline ? std::max(chordFlatness, depthResidue) : 0.;
  }

  /// B-spline only: true if \a point is within sqrt(\a bandSq) of the polyline, else adds crossings of the parity of
  /// its rightward crossings. Walks only the chunks whose box, grown by trimBoxMargin, holds the point; a chunk right of
  /// the point adds the parity of its end points. \a walkedChunks, if given, counts the chunks walked.
  bool bsplineBandOrCrossings(const Vec2& point, double bandSq, int& crossings, size_t* walkedChunks = nullptr) const
  {
    const auto& polyline = bsplineSamples();
    if (polyline.size() < 2) {
      return surface::distanceSq(point, startPoint()) <= bandSq;
    }
    const auto endParity = [&](size_t first, size_t last) {
      return static_cast<int>((polyline[first].vCoord > point.vCoord) != (polyline[last].vCoord > point.vCoord));
    };
    const double margin = trimBoxMargin(bandSq, point, bsplineBox.scale());
    const TrimBoxSide whole = trimBoxSide(bsplineBox, point, margin);
    if (whole != TrimBoxSide::Near) {
      crossings += (whole == TrimBoxSide::Right) ? endParity(0, polyline.size() - 1) : 0;
      return false;
    }
    int found = 0;
    for (size_t chunk = 0; chunk < bsplineChunks.size(); ++chunk) {
      const size_t first = chunk * kTrimChunkSegments;
      const size_t last = std::min(first + kTrimChunkSegments, polyline.size() - 1);
      const TrimBoxSide side = trimBoxSide(bsplineChunks[chunk], point, margin);
      if (side == TrimBoxSide::Right) {
        found += endParity(first, last);
      } else if (side == TrimBoxSide::Near) {
        if (walkedChunks != nullptr) {
          ++*walkedChunks;
        }
        if (bsplineWalkSegments(polyline, first, last, point, bandSq, found)) {
          return true;
        }
      }
    }
    crossings += found;
    return false;
  }

  /// B-spline only: bsplineBandOrCrossings by a walk of every segment, adding the exact crossing count; the reference.
  bool bsplineBandOrCrossingsWalk(const Vec2& point, double bandSq, int& crossings) const
  {
    const auto& polyline = bsplineSamples();
    if (polyline.size() < 2) {
      return surface::distanceSq(point, startPoint()) <= bandSq;
    }
    int found = 0;
    if (bsplineWalkSegments(polyline, 0, polyline.size() - 1, point, bandSq, found)) {
      return true;
    }
    crossings += found;
    return false;
  }

  /// Segments [first, last) of \a polyline: true if one is within the band, else adds rightward crossings to \a found.
  /// The arithmetic of closestPoint and rightwardCrossings.
  static bool bsplineWalkSegments(const std::vector<Vec2>& polyline, size_t first, size_t last, const Vec2& point,
                                  double bandSq, int& found)
  {
    for (size_t index = first; index < last; ++index) {
      const Vec2 segmentStart = polyline[index];
      const Vec2 segmentEnd = polyline[index + 1];
      const Vec2 segmentVector = segmentEnd - segmentStart;
      const double segmentLengthSq =
        segmentVector.uCoord * segmentVector.uCoord + segmentVector.vCoord * segmentVector.vCoord;
      double projection = 0.;
      if (segmentLengthSq > kToleranceSq) {
        projection = ((point.uCoord - segmentStart.uCoord) * segmentVector.uCoord +
                      (point.vCoord - segmentStart.vCoord) * segmentVector.vCoord) /
                     segmentLengthSq;
        projection = std::max(0., std::min(1., projection));
      }
      const Vec2 candidate{segmentStart.uCoord + projection * segmentVector.uCoord,
                           segmentStart.vCoord + projection * segmentVector.vCoord};
      if (surface::distanceSq(point, candidate) <= bandSq) {
        return true;
      }
      const bool firstAbove = segmentStart.vCoord > point.vCoord;
      const bool secondAbove = segmentEnd.vCoord > point.vCoord;
      if (firstAbove != secondAbove) {
        const double intersectU =
          segmentStart.uCoord + (point.vCoord - segmentStart.vCoord) * (segmentEnd.uCoord - segmentStart.uCoord) /
                                  (segmentEnd.vCoord - segmentStart.vCoord);
        if (point.uCoord < intersectU) {
          ++found;
        }
      }
    }
    return false;
  }

  /// Rightward crossings of a horizontal ray from \a point, with the caller's canonical endpoints so that seams stay consistent.
  int rightwardCrossings(const Vec2& point, const Vec2& canonicalStart, const Vec2& canonicalEnd) const
  {
    auto segmentCrossing = [&](const Vec2& first, const Vec2& second, double exactIntersectU) {
      const bool firstAbove = first.vCoord > point.vCoord;
      const bool secondAbove = second.vCoord > point.vCoord;
      if (firstAbove == secondAbove) {
        return false;
      }
      return point.uCoord < exactIntersectU;
    };

    if (kind == CurveKind::Line) {
      const bool firstAbove = canonicalStart.vCoord > point.vCoord;
      const bool secondAbove = canonicalEnd.vCoord > point.vCoord;
      if (firstAbove == secondAbove) {
        return 0;
      }
      const double intersectU = canonicalStart.uCoord + (point.vCoord - canonicalStart.vCoord) *
                                                          (canonicalEnd.uCoord - canonicalStart.uCoord) /
                                                          (canonicalEnd.vCoord - canonicalStart.vCoord);
      return (point.uCoord < intersectU) ? 1 : 0;
    }

    if (kind == CurveKind::BSpline) {
      // the lines' half-open segment-crossing rule over the polyline, whose ends are the canonical seam vertices
      const auto& polyline = bsplineSamples();
      if (polyline.size() < 2) {
        return 0;
      }
      int crossings = 0;
      for (size_t index = 0; index + 1 < polyline.size(); ++index) {
        // No substitution here: the polyline already ends on the loop-canonical vertices (see
        // setCanonicalEndpoints), so this is the same boundary closestPoint measures against.
        const Vec2 first = polyline[index];
        const Vec2 second = polyline[index + 1];
        const bool firstAbove = first.vCoord > point.vCoord;
        const bool secondAbove = second.vCoord > point.vCoord;
        if (firstAbove == secondAbove) {
          continue;
        }
        const double intersectU =
          first.uCoord + (point.vCoord - first.vCoord) * (second.uCoord - first.uCoord) /
                           (second.vCoord - first.vCoord);
        if (point.uCoord < intersectU) {
          ++crossings;
        }
      }
      return crossings;
    }

    // split the arc into v-monotonic sub-arcs at its extreme angles, where the crossing u is exact
    const double totalSweep = sweep();
    if (std::abs(totalSweep) <= kTolerance || radius <= kTolerance) {
      return 0;
    }
    std::array<double, 8> breakParameters{};
    int breakCount = 0;
    breakParameters[breakCount++] = 0.;
    const double lowAngle = std::min(startAngle, endAngle);
    const double highAngle = std::max(startAngle, endAngle);
    const int firstK = static_cast<int>(std::floor((lowAngle - kHalfPi) / kPi)) - 1;
    const int lastK = static_cast<int>(std::ceil((highAngle - kHalfPi) / kPi)) + 1;
    for (int k = firstK; k <= lastK && breakCount < 7; ++k) {
      const double extremeAngle = kHalfPi + k * kPi;
      if (extremeAngle <= lowAngle + kTolerance || extremeAngle >= highAngle - kTolerance) {
        continue;
      }
      const double extremeParameter = (extremeAngle - startAngle) / totalSweep;
      if (extremeParameter > kTolerance && extremeParameter < 1. - kTolerance) {
        breakParameters[breakCount++] = extremeParameter;
      }
    }
    breakParameters[breakCount++] = 1.;
    sortFew(breakParameters.data(), breakCount);

    double ratio = (point.vCoord - center.vCoord) / radius;
    ratio = std::max(-1., std::min(1., ratio));
    const double cosMagnitude = std::sqrt(std::max(0., 1. - ratio * ratio));

    int crossings = 0;
    for (int index = 0; index + 1 < breakCount; ++index) {
      const Vec2 subStart = (index == 0) ? canonicalStart : pointAt(breakParameters[index]);
      const Vec2 subEnd = (index + 2 == breakCount) ? canonicalEnd : pointAt(breakParameters[index + 1]);
      const double midAngle = startAngle + 0.5 * (breakParameters[index] + breakParameters[index + 1]) * totalSweep;
      const double cosSign = std::cos(midAngle) >= 0. ? 1. : -1.;
      const double intersectU = center.uCoord + cosSign * radius * cosMagnitude;
      if (segmentCrossing(subStart, subEnd, intersectU)) {
        ++crossings;
      }
    }
    return crossings;
  }

  /// Reverse the curve's direction in place (start <-> end), keeping the same geometric image.
  void reverseInPlace()
  {
    if (hasCanonicalEndpoints) {
      std::swap(canonicalStart, canonicalEnd);
      bsplineCache.clear();
    }
    if (kind == CurveKind::Line) {
      std::swap(lineStart, lineEnd);
    } else if (kind == CurveKind::Arc) {
      std::swap(startAngle, endAngle);
    } else {
      // B-spline: reverse the poles/weights and complement the knot vector about its span so the
      // parametrization runs the other way (knots stay non-decreasing and clamped).
      std::reverse(poles.begin(), poles.end());
      if (!weights.empty()) {
        std::reverse(weights.begin(), weights.end());
      }
      const double knotSum = knots.front() + knots.back();
      std::vector<double> reversedKnots(knots.size());
      for (size_t index = 0; index < knots.size(); ++index) {
        reversedKnots[index] = knotSum - knots[knots.size() - 1 - index];
      }
      knots = std::move(reversedKnots);
      bsplineCache.clear(); // geometry order changed; recompute lazily
    }
  }
};

/// One closed, oriented boundary loop of Curve2D segments: outer loops wind counter-clockwise, holes clockwise.
struct CurveWire {
  std::vector<Curve2D> curves;
  WireRole role = WireRole::Outer;
  /// The largest representationTolerance() over the curves, updated when their polylines are built.
  double mRepresentationTolerance = 0.;

  /// \name The wire's box reject, fixed by initialize (design note, archived: freeform-cell-solver)
  /// @{
  /// Every point the classification measures or crosses against: vertices, polylines and arc extents.
  TrimBox mBox;
  bool mHasBox = false;
  /// False when a degenerate curve skips its crossings, so that a point left of the box need not be outside.
  bool mBoxRejectsLeft = false;
  /// Over the arcs: the largest radius times kTolerance, the largest radius and the largest |centre| + radius.
  double mArcAngleSlack = 0.;
  double mArcRadius = 0.;
  double mArcScale = 0.;
  /// @}

  /// For each stored curve its input index; reverse() is the only reordering, and sidecar v3 edge identities key on it.
  std::vector<int> sourceCurve;

  /// The stored curve that came from input curve \a inputIndex, or -1 if there is none.
  int storedIndexOfSource(int inputIndex) const
  {
    for (size_t index = 0; index < sourceCurve.size(); ++index) {
      if (sourceCurve[index] == inputIndex) {
        return static_cast<int>(index);
      }
    }
    return -1;
  }

  /// Build and validate the wire from an ordered closed list of curves, joining within \a joinTolerance through \a metric.
  bool initialize(const std::vector<Curve2D>& inputCurves, WireRole wireRole, WireStatus& status,
                  const ParametricMetric& metric = {}, double joinTolerance = kWireJoinTolerance)
  {
    role = wireRole;
    curves = inputCurves;
    mRepresentationTolerance = 0.;
    for (const auto& curve : curves) {
      mRepresentationTolerance = std::max(mRepresentationTolerance, curve.representationTolerance());
    }
    sourceCurve.resize(curves.size());
    for (size_t index = 0; index < curves.size(); ++index) {
      sourceCurve[index] = static_cast<int>(index);
    }

    if (curves.empty()) {
      status = WireStatus::TooFewVertices;
      return false;
    }
    for (size_t index = 0; index < curves.size(); ++index) {
      if (!curves[index].valid()) {
        status = WireStatus::NonFinite;
        return false;
      }
      const Vec2 currentEnd = curves[index].endPoint();
      const Vec2 nextStart = curves[(index + 1) % curves.size()].startPoint();
      if (metric.distanceSq(currentEnd, nextStart) > joinTolerance * joinTolerance) {
        status = WireStatus::Open;
        return false;
      }
    }

    // one vertex value per seam, given to both curves that meet there
    for (size_t index = 0; index < curves.size(); ++index) {
      curves[index].setCanonicalEndpoints(curves[index].startPoint(),
                                          curves[(index + 1) % curves.size()].startPoint());
    }

    const double area = signedArea();
    if (std::abs(area) <= kAreaTolerance) {
      status = WireStatus::ZeroArea;
      return false;
    }

    const bool wantPositiveArea = (role == WireRole::Outer);
    if ((area > 0.) != wantPositiveArea) {
      reverse();
      status = WireStatus::Reversed;
      fillBSplineCaches();
      updateRepresentationTolerance();
      buildBox();
      return true;
    }
    status = WireStatus::Valid;
    fillBSplineCaches();
    updateRepresentationTolerance();
    buildBox();
    return true;
  }

  /// The box of everything classify measures or crosses against.
  const TrimBox& uvBox() const { return mBox; }

  /// Fix the box reject from the curves and their polylines.
  void buildBox()
  {
    mBox = TrimBox{};
    mBoxRejectsLeft = true;
    mArcAngleSlack = mArcRadius = mArcScale = 0.;
    for (const auto& curve : curves) {
      mBox.include(curve.loopStart());
      mBox.include(curve.loopEnd());
      if (curve.kind == CurveKind::Line) {
        mBox.include(curve.lineStart);
        mBox.include(curve.lineEnd);
      } else if (curve.kind == CurveKind::BSpline) {
        const auto& polyline = curve.bsplineSamples();
        if (polyline.size() < 2) {
          mBox.include(curve.startPoint());
          mBoxRejectsLeft = false;
        } else {
          const TrimBox& box = curve.bsplineCurveBox();
          mBox.include({box.uMin, box.vMin});
          mBox.include({box.uMax, box.vMax});
        }
      } else {
        Vec2 lower{mBox.uMin, mBox.vMin};
        Vec2 upper{mBox.uMax, mBox.vMax};
        curve.extendTightBounds(lower, upper);
        mBox.include(lower);
        mBox.include(upper);
        mArcAngleSlack = std::max(mArcAngleSlack, curve.radius * kTolerance);
        mArcRadius = std::max(mArcRadius, curve.radius);
        mArcScale =
          std::max(mArcScale, std::abs(curve.center.uCoord) + std::abs(curve.center.vCoord) + curve.radius);
        if (std::abs(curve.sweep()) <= kTolerance || curve.radius <= kTolerance) {
          mBoxRejectsLeft = false;
        }
      }
    }
    mHasBox = !curves.empty() && std::isfinite(mBox.scale());
  }

  /// The margin of the box reject at \a point: the B-spline margin plus the arcs' bound on their crossing and closest point.
  double boxMargin(double bandSq, const Vec2& point) const
  {
    double margin = trimBoxMargin(bandSq, point, mBox.scale());
    if (mArcRadius > 0.) {
      constexpr double eps = std::numeric_limits<double>::epsilon();
      const double scale = std::abs(point.uCoord) + std::abs(point.vCoord) + mArcScale;
      margin += 4. * mArcAngleSlack + 4. * std::sqrt(16. * eps * mArcRadius * scale) + 64. * eps * scale;
    }
    return margin;
  }

  /// Fill every B-spline's polyline cache now, so that const navigation queries only read it.
  void fillBSplineCaches() const
  {
    for (const auto& curve : curves) {
      if (curve.kind == CurveKind::BSpline) {
        curve.bsplineSamples();
      }
    }
  }

  /// The largest representationTolerance() over the curves, from their current polylines.
  void updateRepresentationTolerance()
  {
    mRepresentationTolerance = 0.;
    for (const auto& curve : curves) {
      mRepresentationTolerance = std::max(mRepresentationTolerance, curve.representationTolerance());
    }
  }

  /// Resample the B-splines to \a value, never coarser than now and within the segment cap; false if the cap bound.
  bool refineFlatness(double value)
  {
    bool reached = true;
    for (auto& curve : curves) {
      if (curve.kind != CurveKind::BSpline || value >= curve.chordFlatness) {
        continue;
      }
      const double before = curve.chordFlatness;
      std::vector<Vec2> base;
      curve.bsplineSampleInto(base);
      // segments grow as the inverse square root of the flatness: ask for the ratio needed, with a margin, up to the cap
      const double factor = std::clamp(1.25 * std::sqrt(kBSplineFlatness / value), 1., kBSplineSegmentCap);
      const double cap = factor * static_cast<double>(std::max<size_t>(1, base.size() - 1));
      const double start = std::max(value, kBSplineFlatness / (factor * factor));
      for (double flatness = start;; flatness *= 2.) {
        curve.chordFlatness = std::min(flatness, before);
        curve.bsplineCache.clear();
        if (static_cast<double>(curve.bsplineSamples().size() - 1) <= cap || curve.chordFlatness == before) {
          break;
        }
      }
      reached = reached && curve.chordFlatness == value;
    }
    updateRepresentationTolerance();
    buildBox();
    return reached;
  }

  /// The widest gap between the loop's representation and its boundary, in parametric units; 0 for lines and arcs.
  double representationTolerance() const { return mRepresentationTolerance; }

  /// Reverse the loop orientation in place (order and per-curve direction).
  void reverse()
  {
    std::reverse(curves.begin(), curves.end());
    std::reverse(sourceCurve.begin(), sourceCurve.end());
    for (auto& curve : curves) {
      curve.reverseInPlace();
    }
  }

  /// True if any curve of the loop is a B-spline (whose trimmed-face capacity is only numerically
  /// integrated, so the owning surface must report capacityIsExact() == false).
  bool hasBSpline() const
  {
    for (const auto& curve : curves) {
      if (curve.kind == CurveKind::BSpline) {
        return true;
      }
    }
    return false;
  }

  /// Exact signed area enclosed by the loop (positive when counter-clockwise).
  double signedArea() const
  {
    double area = 0.;
    for (const auto& curve : curves) {
      area += curve.signedAreaContribution();
    }
    return area;
  }

  /// Add the loop's conservative extent, a B-spline's pole hull included, to a parametric bounding box.
  void parametricBounds(Vec2& lower, Vec2& upper) const
  {
    for (const auto& curve : curves) {
      curve.extendBounds(lower, upper);
    }
  }

  /// Add the loop's extent measured on the curves to a parametric bounding box; use it to reject a wire as too big.
  void tightParametricBounds(Vec2& lower, Vec2& upper) const
  {
    for (const auto& curve : curves) {
      curve.extendTightBounds(lower, upper);
    }
  }

  /// Half-width of the on-boundary band in parametric units: the larger of the length floor and the representation tolerance.
  /// A degenerate metric (a pole, an apex) leaves only the representation term.
  double boundaryBand(double lengthFloor) const { return std::max(lengthFloor, mRepresentationTolerance); }

  /// Classify a point against the loop with band floor \a lengthFloor: Boundary within the band, else the crossing parity.
  WireClassification classify(const Vec2& point, double lengthFloor) const
  {
    const double band = boundaryBand(lengthFloor);
    const double bandSq = band * band;
    if (mHasBox) {
      // beyond the grown box no curve is within the band, and the crossings are none or every one of a closed loop
      const TrimBoxSide side = trimBoxSide(mBox, point, boxMargin(bandSq, point));
      if (side == TrimBoxSide::Clear || (side == TrimBoxSide::Right && mBoxRejectsLeft)) {
        return WireClassification::Outside;
      }
    }
    // Each curve's polyline already ends on the loop-canonical seam vertices, so the half-open
    // crossing convention stays consistent across seams without any substitution here.
    int crossings = 0;
    for (const auto& curve : curves) {
      if (curve.kind == CurveKind::BSpline) {
        if (curve.bsplineBandOrCrossings(point, bandSq, crossings)) {
          return WireClassification::Boundary;
        }
      } else if (curve.distanceSq(point) <= bandSq) {
        return WireClassification::Boundary;
      } else {
        crossings += curve.rightwardCrossings(point, curve.loopStart(), curve.loopEnd());
      }
    }
    return (crossings % 2 == 1) ? WireClassification::Inside : WireClassification::Outside;
  }

  /// \a metric only sizes the on-boundary band; the winding count is topological.
  WireClassification classify(const Vec2& point, const ParametricMetric& metric = {}) const
  {
    return classify(point, trimLengthFloor(metric, point));
  }

  /// Ordered, closed boundary polyline; arcs are sampled into \a segmentsPerArc chords. This is a
  /// mesh-independent hook for visualization and tessellated fallback of curved boundaries.
  std::vector<Vec2> sampledBoundary(int segmentsPerArc = kArcSamples) const
  {
    std::vector<Vec2> samples;
    if (curves.empty()) {
      return samples;
    }
    for (const auto& curve : curves) {
      if (curve.kind == CurveKind::Line) {
        samples.push_back(curve.startPoint());
      } else if (curve.kind == CurveKind::BSpline) {
        // adaptively flatten and append every sample except the closing one (the next curve's
        // start reproduces it)
        std::vector<Vec2> curveSamples;
        curve.bsplineSampleInto(curveSamples);
        for (size_t index = 0; index + 1 < curveSamples.size(); ++index) {
          samples.push_back(curveSamples[index]);
        }
      } else {
        // chords scale with the arc's sweep, so a rim shared with a quadric wall samples identical vertices
        const int arcSteps =
          std::max(1, static_cast<int>(std::lround(segmentsPerArc * std::abs(curve.sweep()) / kTwoPi)));
        for (int step = 0; step < arcSteps; ++step) {
          samples.push_back(curve.pointAt(static_cast<double>(step) / arcSteps));
        }
      }
    }
    samples.push_back(samples.front());
    return samples;
  }
};

/// \name Curve-wire trim helpers for quadric parametric domains (u = phi, v = height or theta)
/// @{

/// Shift \a angle by whole turns to lie as close as possible to the window [uMin, uMax].
inline double unwrapAngleInto(double angle, double uMin, double uMax)
{
  const double windowCenter = 0.5 * (uMin + uMax);
  return angle - kTwoPi * std::round((angle - windowCenter) / kTwoPi);
}

/// The trim of an outer wire minus holes at \a point: outside, inside, or within \a band of a wire.
template <typename Wire>
WireClassification classifyTrimWires(const Wire& outerWire, const std::vector<Wire>& innerWires, const Vec2& point,
                                     double band)
{
  const auto outerClassification = outerWire.classify(point, band);
  if (outerClassification != WireClassification::Inside) {
    return outerClassification;
  }
  for (const auto& innerWire : innerWires) {
    const auto innerClassification = innerWire.classify(point, band);
    if (innerClassification == WireClassification::Boundary) {
      return WireClassification::Boundary;
    }
    if (innerClassification == WireClassification::Inside) {
      return WireClassification::Outside;
    }
  }
  return WireClassification::Inside;
}

/// Accept a point whose class with the boundary band is \a wide; \a strict gives its class at kTolerance, asked only
/// within the band.
/// \a boundary reports an accepted point in the band, \a outsideTrim a rejected one.
template <typename StrictClass>
bool acceptWithinBand(WireClassification wide, StrictClass&& strict, bool* boundary, bool* outsideTrim)
{
  if (boundary != nullptr) {
    *boundary = false;
  }
  if (outsideTrim != nullptr) {
    *outsideTrim = false;
  }
  if (wide != WireClassification::Boundary) {
    return wide == WireClassification::Inside;
  }
  if (strict() == WireClassification::Outside) {
    if (outsideTrim != nullptr) {
      *outsideTrim = true;
    }
    return false;
  }
  if (boundary != nullptr) {
    *boundary = true;
  }
  return true;
}

/// Whether a parametric point is in a curve-wire trim (outer loop minus holes); \a boundary reports an on-boundary hit.
/// The trim accepts to kTolerance; \a outsideTrim reports a point outside it but within \a bandLength.
inline bool curveTrimContains(const CurveWire& outerWire, const std::vector<CurveWire>& innerWires,
                              const Vec2& point, bool* boundary = nullptr,
                              const ParametricMetric& metric = {}, double bandLength = kTolerance,
                              bool* outsideTrim = nullptr)
{
  return acceptWithinBand(
    classifyTrimWires(outerWire, innerWires, point, trimLengthFloor(metric, point, bandLength)),
    [&] { return classifyTrimWires(outerWire, innerWires, point, trimLengthFloor(metric, point)); }, boundary,
    outsideTrim);
}

/// Gauss-Legendre nodes per contour sub-interval, and the widest u span one sub-interval covers.
inline constexpr int kContourQuadratureOrder = 20;
inline constexpr double kContourMaxSpanU = 0.25 * kPi;

/// Integrate F(u, v) dv along one directed curve of a trim wire, from \a from to \a to in the
/// curve's own [0, 1] parameter.
template <typename Antiderivative>
double contourIntegralAlongCurve(const Curve2D& curve, const Antiderivative& antiderivative, double from,
                                 double to)
{
  static thread_local std::vector<double> nodes;
  static thread_local std::vector<double> weights;
  if (static_cast<int>(nodes.size()) != kContourQuadratureOrder) {
    gaussLegendre(kContourQuadratureOrder, nodes, weights);
  }
  // split at the interior knots, then into pieces whose u travel is at most kContourMaxSpanU
  static thread_local std::vector<double> breakpoints;
  breakpoints.clear();
  breakpoints.push_back(from);
  curve.appendInteriorKnots(std::min(from, to), std::max(from, to), breakpoints);
  std::sort(breakpoints.begin() + 1, breakpoints.end(),
            [forward = (to >= from)](double first, double second) { return forward ? first < second : first > second; });
  breakpoints.push_back(to);

  double total = 0.;
  for (size_t segment = 0; segment + 1 < breakpoints.size(); ++segment) {
    const double segmentFrom = breakpoints[segment];
    const double segmentTo = breakpoints[segment + 1];
    if (segmentFrom == segmentTo) {
      continue;
    }
    const double travelU = curve.uVariation(std::min(segmentFrom, segmentTo), std::max(segmentFrom, segmentTo));
    const int pieces = std::max(1, static_cast<int>(std::ceil(travelU / kContourMaxSpanU)));
    for (int piece = 0; piece < pieces; ++piece) {
      const double low = segmentFrom + (segmentTo - segmentFrom) * piece / pieces;
      const double high = segmentFrom + (segmentTo - segmentFrom) * (piece + 1) / pieces;
      const double half = 0.5 * (high - low);
      const double mid = 0.5 * (high + low);
      for (int nodeIndex = 0; nodeIndex < kContourQuadratureOrder; ++nodeIndex) {
        const double parameter = mid + half * nodes[nodeIndex];
        const Vec2 point = curve.pointAt(parameter);
        const Vec2 derivative = curve.derivativeAt(parameter);
        total += weights[nodeIndex] * half * antiderivative(point.uCoord, point.vCoord) * derivative.vCoord;
      }
    }
  }
  return total;
}

/// Green's theorem over a wire-trimmed patch: the double integral of f is the contour integral of F dv, F the u-antiderivative of f; seams are bridged.
template <typename Antiderivative>
double integrateOverCurveTrimByParts(const CurveWire& outerWire, const std::vector<CurveWire>& innerWires,
                                     const Antiderivative& antiderivative)
{
  const auto loopIntegral = [&antiderivative](const CurveWire& wire) {
    double total = 0.;
    for (size_t index = 0; index < wire.curves.size(); ++index) {
      const auto& curve = wire.curves[index];
      total += contourIntegralAlongCurve(curve, antiderivative, 0., 1.);
      // seam bridge: a straight run from this curve's end to the next curve's start
      const Vec2 seamFrom = curve.endPoint();
      const Vec2 seamTo = wire.curves[(index + 1) % wire.curves.size()].startPoint();
      const double deltaV = seamTo.vCoord - seamFrom.vCoord;
      if (deltaV != 0.) {
        const Curve2D bridge = Curve2D::makeLine(seamFrom, seamTo);
        total += contourIntegralAlongCurve(bridge, antiderivative, 0., 1.);
      }
    }
    return total;
  };

  double total = loopIntegral(outerWire);
  for (const auto& innerWire : innerWires) {
    total += loopIntegral(innerWire);
  }
  return total;
}

/// Midpoint-rule integral of \a integrand over the trimmed region; kept as the independent check of the contour form.
template <typename Integrand>
double integrateOverCurveTrim(const CurveWire& outerWire, const std::vector<CurveWire>& innerWires,
                              const Integrand& integrand, int samplesPerAxis = 128)
{
  Vec2 lower{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
  Vec2 upper{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
  outerWire.parametricBounds(lower, upper);
  if (!finite(lower) || !finite(upper) || samplesPerAxis < 1) {
    return 0.;
  }
  const double stepU = (upper.uCoord - lower.uCoord) / samplesPerAxis;
  const double stepV = (upper.vCoord - lower.vCoord) / samplesPerAxis;
  const double cellArea = stepU * stepV;
  double sum = 0.;
  for (int indexU = 0; indexU < samplesPerAxis; ++indexU) {
    const double uCoord = lower.uCoord + (indexU + 0.5) * stepU;
    for (int indexV = 0; indexV < samplesPerAxis; ++indexV) {
      const double vCoord = lower.vCoord + (indexV + 0.5) * stepV;
      if (curveTrimContains(outerWire, innerWires, {uCoord, vCoord})) {
        sum += integrand(uCoord, vCoord) * cellArea;
      }
    }
  }
  return sum;
}

/// Build validated outer and inner trim wires and the outer loop's parametric bounds; rejects a trim wider than
/// \a maxSpanU in u (a turn, for the quadrics' angle).
inline bool buildCurveTrim(const std::vector<Curve2D>& outerTrim,
                           const std::vector<std::vector<Curve2D>>& innerTrims, CurveWire& outerWire,
                           std::vector<CurveWire>& innerWires, Vec2& lower, Vec2& upper,
                           std::string& errorMessage, const ParametricMetric& metric = {},
                           double joinTolerance = kWireJoinTolerance, double maxSpanU = kTwoPi)
{
  WireStatus status = WireStatus::Valid;
  if (!outerWire.initialize(outerTrim, WireRole::Outer, status, metric, joinTolerance)) {
    errorMessage = std::string("quadric outer trim wire invalid: ") + wireStatusMessage(status);
    return false;
  }
  innerWires.clear();
  innerWires.reserve(innerTrims.size());
  for (const auto& innerLoop : innerTrims) {
    CurveWire innerWire;
    WireStatus innerStatus = WireStatus::Valid;
    if (!innerWire.initialize(innerLoop, WireRole::Inner, innerStatus, metric, joinTolerance)) {
      errorMessage = std::string("quadric inner trim wire invalid: ") + wireStatusMessage(innerStatus);
      return false;
    }
    innerWires.push_back(std::move(innerWire));
  }
  lower = {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
  upper = {-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
  outerWire.parametricBounds(lower, upper);
  if (!finite(lower) || !finite(upper)) {
    errorMessage = "quadric trim wire has non-finite parametric bounds";
    return false;
  }
  if (upper.uCoord - lower.uCoord > maxSpanU + kTolerance) {
    // the pole hull can overshoot the curve; re-measure on the curves before refusing
    Vec2 tightLower{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    Vec2 tightUpper{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    outerWire.tightParametricBounds(tightLower, tightUpper);
    if (!finite(tightLower) || !finite(tightUpper) || tightUpper.uCoord - tightLower.uCoord > maxSpanU + kTolerance) {
      errorMessage = "quadric trim wire spans more than a full turn in phi";
      return false;
    }
    // the wire is admissible; keep the tight box, since the conservative one is not a valid
    // parametric window for a periodic coordinate once it exceeds a full turn
    lower = tightLower;
    upper = tightUpper;
    // the curves stray up to the polylines' flatness past their vertices, and a finer resampling reaches there
    const double pad = outerWire.representationTolerance();
    const double padU = std::clamp(0.5 * (maxSpanU - (upper.uCoord - lower.uCoord)), 0., pad);
    lower = {lower.uCoord - padU, lower.vCoord - pad};
    upper = {upper.uCoord + padU, upper.vCoord + pad};
  }
  return true;
}

/// Sub-sample a curve-wire loop so its u span is chorded at \a segmentsPerTurn per turn, matching neighbouring rims.
inline std::vector<Vec2> sampleCurveWireByU(const CurveWire& wire, int segmentsPerTurn = kArcSamples)
{
  std::vector<Vec2> samples;
  for (const auto& curve : wire.curves) {
    if (curve.kind == CurveKind::BSpline) {
      // adaptively flatten in the parameter domain; append every sample except the closing one
      std::vector<Vec2> curveSamples;
      curve.bsplineSampleInto(curveSamples);
      for (size_t index = 0; index + 1 < curveSamples.size(); ++index) {
        samples.push_back(curveSamples[index]);
      }
      continue;
    }
    Vec2 lower{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    Vec2 upper{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    curve.extendBounds(lower, upper);
    const double uSpan = upper.uCoord - lower.uCoord;
    int steps = std::max(1, static_cast<int>(std::lround(segmentsPerTurn * uSpan / kTwoPi)));
    if (curve.kind == CurveKind::Arc) {
      steps = std::max(steps, static_cast<int>(std::lround(segmentsPerTurn * std::abs(curve.sweep()) / kTwoPi)));
      steps = std::max(steps, 1);
    }
    for (int step = 0; step < steps; ++step) {
      samples.push_back(curve.pointAt(static_cast<double>(step) / steps));
    }
  }
  return samples;
}

/// Ear-clipping of a counter-clockwise ring into \a uvPoints that clips the ear with the shortest 3D diagonal first,
/// so a strip is not fanned from one corner; \a points are the 3D images of \a uvPoints.
inline std::vector<std::array<int, 3>> triangulateRingByShortestChord(const std::vector<Vec2>& uvPoints,
                                                                      const std::vector<Vec3>& points,
                                                                      std::vector<int> remainingIndices)
{
  if (remainingIndices.size() < 3) {
    return {};
  }
  const std::vector<int> ring = remainingIndices;
  WireVertexGrid grid(uvPoints, remainingIndices);

  // the 3D diagonal of the ear at a position, or infinity when it is not an ear (the tests of triangulateRing);
  // convex[position] records whether the corner is convex, which only a clip next to it can change
  const double notAnEar = std::numeric_limits<double>::infinity();
  std::vector<char> convex(remainingIndices.size(), 0);
  auto earChord = [&](size_t indexPosition) {
    const size_t count = remainingIndices.size();
    const int previousIndex = remainingIndices[(indexPosition + count - 1) % count];
    const int currentIndex = remainingIndices[indexPosition];
    const int nextIndex = remainingIndices[(indexPosition + 1) % count];
    convex[indexPosition] = cross2D(uvPoints[currentIndex] - uvPoints[previousIndex], uvPoints[nextIndex] - uvPoints[currentIndex]) > kTolerance;
    if (!convex[indexPosition] || grid.anyVertexInTriangle(previousIndex, currentIndex, nextIndex, remainingIndices)) {
      return notAnEar;
    }
    return norm(points[nextIndex] - points[previousIndex]);
  };

  std::vector<double> chords(remainingIndices.size());
  for (size_t indexPosition = 0; indexPosition < remainingIndices.size(); ++indexPosition) {
    chords[indexPosition] = earChord(indexPosition);
  }

  std::vector<std::array<int, 3>> triangles;
  while (remainingIndices.size() > 3) {
    // the shortest diagonal wins; ties go to the lowest position
    size_t bestPosition = remainingIndices.size();
    double bestChord = notAnEar;
    for (size_t indexPosition = 0; indexPosition < remainingIndices.size(); ++indexPosition) {
      if (chords[indexPosition] < bestChord) {
        bestChord = chords[indexPosition];
        bestPosition = indexPosition;
      }
    }
    if (bestPosition == remainingIndices.size()) {
      return triangulateRing(uvPoints, ring); // near-collinear runs can block every ear in this order
    }

    const size_t count = remainingIndices.size();
    const int previousIndex = remainingIndices[(bestPosition + count - 1) % count];
    const int clippedIndex = remainingIndices[bestPosition];
    const int nextIndex = remainingIndices[(bestPosition + 1) % count];
    triangles.push_back({previousIndex, clippedIndex, nextIndex});
    grid.remove(clippedIndex);
    remainingIndices.erase(remainingIndices.begin() + static_cast<std::ptrdiff_t>(bestPosition));
    chords.erase(chords.begin() + static_cast<std::ptrdiff_t>(bestPosition));
    convex.erase(convex.begin() + static_cast<std::ptrdiff_t>(bestPosition));

    // the two neighbours change shape; any other convex non-ear can only change if the clipped vertex lay in its triangle
    const size_t newCount = remainingIndices.size();
    const size_t beforePosition = (bestPosition + newCount - 1) % newCount;
    const size_t afterPosition = bestPosition % newCount;
    for (size_t indexPosition = 0; indexPosition < newCount; ++indexPosition) {
      if (indexPosition == beforePosition || indexPosition == afterPosition) {
        chords[indexPosition] = earChord(indexPosition);
      } else if (convex[indexPosition] && chords[indexPosition] == notAnEar) {
        const auto& previousVertex = uvPoints[remainingIndices[(indexPosition + newCount - 1) % newCount]];
        const auto& currentVertex = uvPoints[remainingIndices[indexPosition]];
        const auto& nextVertex = uvPoints[remainingIndices[(indexPosition + 1) % newCount]];
        if (pointInTriangle(uvPoints[clippedIndex], previousVertex, currentVertex, nextVertex)) {
          chords[indexPosition] = earChord(indexPosition);
        }
      }
    }
  }

  if (remainingIndices.size() == 3) {
    triangles.push_back({remainingIndices[0], remainingIndices[1], remainingIndices[2]});
  }
  return triangles;
}

/// Append the display triangulation of a face from its uv loops: holes bridged in, ear-clipped by \a clip, mapped by \a map.
template <typename Map, typename Clip>
void appendBridgedMesh(const std::vector<Vec2>& outer, const std::vector<std::vector<Vec2>>& holes, const Map& map,
                       const Clip& clip, std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles)
{
  if (outer.size() < 3) {
    return;
  }
  std::vector<Vec2> uvPoints;
  const auto ring = bridgeHoles(outer, holes, uvPoints);
  const int firstVertexIndex = static_cast<int>(vertices.size());
  for (const auto& point : uvPoints) {
    vertices.push_back(map(point));
  }
  const std::vector<Vec3> points(vertices.begin() + firstVertexIndex, vertices.end());
  auto localTriangles = clip(uvPoints, points, ring);
  if (!coversRing(uvPoints, ring, localTriangles)) { // a stalled clip: draw the outer loop alone, holes filled
    localTriangles = clip(uvPoints, points, orientedRing(uvPoints, 0, static_cast<int>(outer.size()), true));
  }
  for (const auto& triangle : localTriangles) {
    triangles.push_back({firstVertexIndex + triangle[0], firstVertexIndex + triangle[1], firstVertexIndex + triangle[2]});
  }
}

/// The first-ear clipper in the signature appendBridgedMesh takes.
inline std::vector<std::array<int, 3>> clipFirstEar(const std::vector<Vec2>& uvPoints, const std::vector<Vec3>&,
                                                    std::vector<int> ring)
{
  return triangulateRing(uvPoints, std::move(ring));
}

/// Append the display triangulation of a wire-trimmed patch: the sampled loops, clipped by shortest chord.
template <typename MapUV>
void appendCurveTrimMesh(const CurveWire& outerWire, const std::vector<CurveWire>& innerWires, const MapUV& mapUV,
                         std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles)
{
  std::vector<std::vector<Vec2>> holes;
  holes.reserve(innerWires.size());
  for (const auto& innerWire : innerWires) {
    holes.push_back(sampleCurveWireByU(innerWire));
  }
  appendBridgedMesh(sampleCurveWireByU(outerWire), holes, [&](const Vec2& uv) { return mapUV(uv.uCoord, uv.vCoord); },
                    triangulateRingByShortestChord, vertices, triangles);
}

/// Append the directed 3D boundary edges of a wire-trimmed quadric patch; a negative \a orientationSign reverses them.
template <typename MapUV>
void appendCurveTrimEdges(const CurveWire& outerWire, const std::vector<CurveWire>& innerWires,
                          const MapUV& mapUV, double orientationSign,
                          std::vector<std::pair<Vec3, Vec3>>& edges)
{
  auto appendLoop = [&](const CurveWire& wire) {
    const auto samples = sampleCurveWireByU(wire);
    const size_t sampleCount = samples.size();
    for (size_t sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
      const Vec2& current = samples[sampleIndex];
      const Vec2& next = samples[(sampleIndex + 1) % sampleCount];
      const Vec3 edgeStart = mapUV(current.uCoord, current.vCoord);
      const Vec3 edgeEnd = mapUV(next.uCoord, next.vCoord);
      if (orientationSign >= 0.) {
        edges.emplace_back(edgeStart, edgeEnd);
      } else {
        edges.emplace_back(edgeEnd, edgeStart);
      }
    }
  };
  appendLoop(outerWire);
  for (const auto& innerWire : innerWires) {
    appendLoop(innerWire);
  }
}

/// Samples per trim curve when measuring a shared edge's deviation; it never enters a verdict.
inline constexpr int kSharedEdgeSamples = 33;

/// Sample input curve \a index of a curve-wire trim into 3D through \a mapUV at \a count points uniform in its
/// parameter, both ends included; false when out of range or not traceable.
template <typename MapUV>
bool sampleTrimCurveOfCurveWires(const CurveWire& outerWire, const std::vector<CurveWire>& innerWires,
                                 size_t index, const MapUV& mapUV, int count, std::vector<Vec3>& samples)
{
  const CurveWire* wire = nullptr;
  size_t local = index;
  if (local < outerWire.curves.size()) {
    wire = &outerWire;
  } else {
    local -= outerWire.curves.size();
    for (const auto& innerWire : innerWires) {
      if (local < innerWire.curves.size()) {
        wire = &innerWire;
        break;
      }
      local -= innerWire.curves.size();
    }
  }
  if (wire == nullptr) {
    return false;
  }
  const int stored = wire->storedIndexOfSource(static_cast<int>(local));
  if (stored < 0) {
    return false;
  }
  const Curve2D& curve = wire->curves[static_cast<size_t>(stored)];
  count = std::max(count, 2);
  samples.clear();
  samples.reserve(static_cast<size_t>(count));
  for (int step = 0; step < count; ++step) {
    const Vec2 uv = curve.pointAt(static_cast<double>(step) / (count - 1));
    samples.push_back(mapUV(uv.uCoord, uv.vCoord));
  }
  return true;
}

/// The same for a polygon (vertex-ring) trim, whose curves are all straight segments.
template <typename MapUV>
bool sampleTrimCurveOfSurfaceWires(const SurfaceWire& outerWire, const std::vector<SurfaceWire>& innerWires,
                                   size_t index, const MapUV& mapUV, std::vector<Vec3>& samples)
{
  const SurfaceWire* wire = nullptr;
  size_t local = index;
  if (local < outerWire.vertices.size()) {
    wire = &outerWire;
  } else {
    local -= outerWire.vertices.size();
    for (const auto& innerWire : innerWires) {
      if (local < innerWire.vertices.size()) {
        wire = &innerWire;
        break;
      }
      local -= innerWire.vertices.size();
    }
  }
  if (wire == nullptr) {
    return false;
  }
  const int stored = wire->storedIndexOfSource(static_cast<int>(local));
  if (stored < 0) {
    return false;
  }
  const SurfaceEdge segment = wire->edge(stored);
  samples.clear();
  samples.push_back(mapUV(segment.start.uCoord, segment.start.vCoord));
  samples.push_back(mapUV(segment.end.uCoord, segment.end.vCoord));
  return true;
}
/// @}

/// One trim loop of one face as an ordered 3D polyline, compared with other faces' rims as a curve.
struct SurfaceRim {
  int surfaceIndex = -1;    ///< index of the owning face in the solid's surface list
  bool closed = false;      ///< the polyline returns to its own first point
  std::vector<Vec3> points; ///< consecutive samples; a closed rim does not repeat the first point
};

/// Chain a face's directed chords into rims by matching endpoints within kTolerance, appending them to \a rims.
inline void assembleRims(const std::vector<std::pair<Vec3, Vec3>>& edges, std::vector<SurfaceRim>& rims)
{
  if (edges.empty()) {
    return;
  }
  auto quantize = [](double value) { return static_cast<int64_t>(std::llround(value / kTolerance)); };
  using VertexKey = std::tuple<int64_t, int64_t, int64_t>;
  auto keyOf = [&](const Vec3& point) {
    return VertexKey{quantize(point.xCoord), quantize(point.yCoord), quantize(point.zCoord)};
  };

  // cancel reversed duplicate chords (a self-closing seam) before chaining, keyed by their shared midpoint
  std::vector<bool> consumed(edges.size(), false);
  std::map<VertexKey, std::vector<size_t>> edgesByMidpoint;
  for (size_t edgeIndex = 0; edgeIndex < edges.size(); ++edgeIndex) {
    const Vec3 midpoint = (edges[edgeIndex].first + edges[edgeIndex].second) * 0.5;
    const auto [xKey, yKey, zKey] = keyOf(midpoint);
    bool cancelled = false;
    for (int64_t dx = -1; dx <= 1 && !cancelled; ++dx) {
      for (int64_t dy = -1; dy <= 1 && !cancelled; ++dy) {
        for (int64_t dz = -1; dz <= 1 && !cancelled; ++dz) {
          const auto found = edgesByMidpoint.find(VertexKey{xKey + dx, yKey + dy, zKey + dz});
          if (found == edgesByMidpoint.end()) {
            continue;
          }
          for (const size_t candidate : found->second) {
            if (consumed[candidate] ||
                distanceSq(edges[candidate].first, edges[edgeIndex].second) > kToleranceSq ||
                distanceSq(edges[candidate].second, edges[edgeIndex].first) > kToleranceSq) {
              continue;
            }
            consumed[candidate] = true;
            consumed[edgeIndex] = true;
            cancelled = true;
            break;
          }
        }
      }
    }
    if (!cancelled) {
      edgesByMidpoint[keyOf(midpoint)].push_back(edgeIndex);
    }
  }

  std::map<VertexKey, std::vector<size_t>> edgesByStart;
  for (size_t edgeIndex = 0; edgeIndex < edges.size(); ++edgeIndex) {
    if (!consumed[edgeIndex]) {
      edgesByStart[keyOf(edges[edgeIndex].first)].push_back(edgeIndex);
    }
  }

  // A vertex can land either side of a lattice boundary, so probe the 27 neighbouring cells and
  // accept the first unused chord whose start really is within kTolerance.
  auto findSuccessor = [&](const Vec3& point) -> long long {
    const auto [xKey, yKey, zKey] = keyOf(point);
    for (int64_t dx = -1; dx <= 1; ++dx) {
      for (int64_t dy = -1; dy <= 1; ++dy) {
        for (int64_t dz = -1; dz <= 1; ++dz) {
          const auto found = edgesByStart.find(VertexKey{xKey + dx, yKey + dy, zKey + dz});
          if (found == edgesByStart.end()) {
            continue;
          }
          for (const size_t candidate : found->second) {
            if (!consumed[candidate] && distanceSq(edges[candidate].first, point) <= kToleranceSq) {
              return static_cast<long long>(candidate);
            }
          }
        }
      }
    }
    return -1;
  };

  for (size_t seed = 0; seed < edges.size(); ++seed) {
    if (consumed[seed]) {
      continue;
    }
    consumed[seed] = true;
    SurfaceRim rim;
    rim.points.push_back(edges[seed].first);
    rim.points.push_back(edges[seed].second);
    while (true) {
      if (distanceSq(rim.points.back(), rim.points.front()) <= kToleranceSq) {
        rim.closed = true;
        rim.points.pop_back(); // a closed rim does not repeat its first point
        break;
      }
      const long long next = findSuccessor(rim.points.back());
      if (next < 0) {
        break; // an open chain: the face's boundary is not a set of closed loops
      }
      consumed[static_cast<size_t>(next)] = true;
      rim.points.push_back(edges[static_cast<size_t>(next)].second);
    }
    if (rim.points.size() >= 2) {
      rims.push_back(std::move(rim));
    }
  }
}

/// Abstract analytic surface patch: one support surface plus its trim, with the kernels the navigation needs.
class BoundedSurface
{
 public:
  virtual ~BoundedSurface() = default;

  /// \name Boundary edge identity (sidecar v3): the source edges bounding this face; empty means not stated
  /// @{
  struct BoundaryEdgeRef {
    uint32_t edgeId = 0;     ///< index into the model's edge table; identity, not a coordinate
    bool reversed = false;   ///< this face runs against the edge's own direction
    bool degenerate = false; ///< a cone apex / sphere pole: one point, no length, no partner
    /// Whether trim curve \a i exists to sample for edge \a i; false for a parametric-rectangle trim.
    bool anchored = false;
  };

  void setBoundaryEdges(std::vector<BoundaryEdgeRef> refs) { mBoundaryEdges = std::move(refs); }
  const std::vector<BoundaryEdgeRef>& boundaryEdges() const { return mBoundaryEdges; }

  /// The half-width in cm of the trim's on-boundary band: the model tolerance, at least kTolerance.
  void setBoundaryTolerance(double length)
  {
    mBoundaryTolerance = std::max(kTolerance, length);
    mBoundaryScale = mBoundaryTolerance / kTolerance;
    fitTrimToBand();
    boundaryToleranceChanged();
  }
  double boundaryTolerance() const { return mBoundaryTolerance; }

  /// Whether a SurfaceData was built on this band; that data's boxes are padded for it, so it must not change.
  bool boundaryStamped() const { return mBoundaryStamped; }
  void stampBoundary() { mBoundaryStamped = true; }

  /// How far beyond its cover boxes the trim still accepts a hit, in cm: twice the larger of the boundary band and
  /// the trim curves' representation tolerance in 3D. The BVHs pad each cover box by it.
  double trimReach() const { return 2. * std::max(mBoundaryTolerance, trimRepresentationLength()); }

  /// The trim curves' representation tolerance as a 3D length; 0 for trims tested exactly.
  virtual double trimRepresentationLength() const { return 0.; }

  /// Sample trim curve \a index into 3D at \a count points uniform in its parameter, in construction order; a
  /// straight segment of a polygon trim gives its two ends. False when this face has no such curve.
  virtual bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const
  {
    (void)index;
    (void)samples;
    (void)count;
    return false;
  }
  /// @}

  /// Accumulate a conservative axis-aligned bounding box of the trimmed patch.
  virtual void conservativeBounds(Vec3& lower, Vec3& upper) const = 0;

  /// One axis-aligned cover box of the sub-patch BVH, as a (lower corner, upper corner) pair.
  using CoverBox = std::pair<Vec3, Vec3>;

  /// Append cover boxes whose union holds the trimmed patch and every point that can realise distanceSqToPatch.
  /// Spheres and tori realise on their whole surface, so they cover it all; the default is conservativeBounds().
  virtual void appendCoverBoxes(std::vector<CoverBox>& boxes) const
  {
    // conservativeBounds only accumulates, so the corners start beyond any geometry
    constexpr double kBig = std::numeric_limits<double>::max();
    CoverBox box{Vec3{kBig, kBig, kBig}, Vec3{-kBig, -kBig, -kBig}};
    conservativeBounds(box.first, box.second);
    boxes.push_back(box);
  }

  /// True if the 3D point lies on the trimmed patch within tolerance.
  virtual bool containsPointOnSurface(const Vec3& point) const = 0;

  /// Append every hit of the ray with the trimmed patch in [minDistance, maxDistance], with the outward normal; no tangential grazes.
  virtual void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance,
                                   double maxDistance, std::vector<RayHit>& hits) const = 0;

  /// Squared distance from a 3D point to the trimmed patch (used for Safety).
  virtual double distanceSqToPatch(const Vec3& point) const = 0;

  /// Outward-oriented normal at (or nearest to) the given point.
  virtual Vec3 normalAt(const Vec3& point) const = 0;

  /// The first fundamental form at \a uv, turning parametric displacements into 3D lengths; it varies over the domain and gUU vanishes at poles.
  virtual void parametricMetric(const Vec2& uv, double& gUU, double& gUV, double& gVV) const = 0;

  /// The 3D length squared spanned by a parametric displacement \a delta starting at \a uv.
  double parametricLengthSqAt(const Vec2& uv, const Vec2& delta) const
  {
    double gUU = 0.;
    double gUV = 0.;
    double gVV = 0.;
    parametricMetric(uv, gUU, gUV, gVV);
    return parametricLengthSq(gUU, gUV, gVV, delta);
  }

  /// Signed divergence-theorem contribution to the enclosed volume.
  virtual double capacityContribution() const = 0;

  /// Whether capacityContribution() is analytically exact for this surface.
  virtual bool capacityIsExact() const = 0;

  /// Area of the trimmed patch, cm^2; negative when the class cannot tell.
  virtual double surfaceArea() const { return -1.; }

  /// Append this patch's visualization triangulation (navigation must never depend on it).
  virtual void appendDisplayMesh(std::vector<Vec3>& vertices,
                                 std::vector<std::array<int, 3>>& triangles) const = 0;

  /// Append the 3D directed boundary edges of the patch, for solid-closure validation.
  virtual void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const = 0;

  /// Append the trim boundary as rims, one polyline per loop; the default chains appendDirectedEdges().
  virtual void appendRims(std::vector<SurfaceRim>& rims) const
  {
    std::vector<std::pair<Vec3, Vec3>> edges;
    appendDirectedEdges(edges);
    assembleRims(edges, rims);
  }

 protected:
  /// How many times kTolerance the boundary band is: scales the angular tolerances of the windows.
  double boundaryScale() const { return mBoundaryScale; }
  /// Called when the boundary band is set, for faces that size data by it.
  virtual void boundaryToleranceChanged() {}
  /// Multiply the B-spline trims' flatness by \a factor; false where the floor or the segment cap bound.
  virtual bool scaleTrimFlatness(double factor)
  {
    (void)factor;
    return true;
  }

  /// Refine the B-spline trims until their 3D representation length is at most half the band.
  void fitTrimToBand()
  {
    const double length = trimRepresentationLength();
    const double target = 0.5 * mBoundaryTolerance;
    if (length > target) {
      scaleTrimFlatness(target / length);
    }
  }

  std::vector<BoundaryEdgeRef> mBoundaryEdges;
  double mBoundaryTolerance = kTolerance;
  double mBoundaryScale = 1.;
  bool mBoundaryStamped = false;
};

/// The largest representation tolerance of a trim's wires, in their parametric units.
inline double wiresRepresentationTolerance(const CurveWire& outer, const std::vector<CurveWire>& inner)
{
  double tolerance = outer.representationTolerance();
  for (const auto& wire : inner) {
    tolerance = std::max(tolerance, wire.representationTolerance());
  }
  return tolerance;
}

/// The largest anisotropy of a face's metric the 3D trim band looks through; beyond it the band narrows.
inline constexpr double kTrimBandAnisotropy = 100.;
/// The golden-section steps that find the nearest point of a trim curve, a bracket shrunk 0.618^40 = 4e-9 times.
inline constexpr int kTrimGoldenSteps = 40;

/// Whether \a point, whose foot on the face's support has parameters \a uv, lies within \a band in 3D of a trim
/// curve, measured on the curve itself; \a pointAt maps parameters to the support. Only chords within the band's
/// parametric reach whose nearest point is within twice the band are refined.
template <typename PointAt>
inline bool trimCurveWithinBand(const CurveWire& outer, const std::vector<CurveWire>& inner, const Vec2& uv,
                                const ParametricMetric& metric, double band, const Vec3& point, PointAt&& pointAt)
{
  double gUU = 1.;
  double gUV = 0.;
  double gVV = 1.;
  if (metric.evaluate != nullptr) {
    metric.evaluate(metric.context, uv, gUU, gUV, gVV);
  }
  const double trace = gUU + gVV;
  const double root = std::sqrt(std::max(0., trace * trace - 4. * (gUU * gVV - gUV * gUV)));
  const double maxScale = std::sqrt(std::max(0., 0.5 * (trace + root)));
  const double scale = std::max(std::sqrt(std::max(0., 0.5 * (trace - root))), maxScale / kTrimBandAnisotropy);
  if (scale <= kTolerance) {
    return false;
  }
  const double reach = band / scale;
  const double bandSq = band * band;
  const auto near = [&](const TrimBox& box) {
    return uv.uCoord >= box.uMin - reach && uv.uCoord <= box.uMax + reach && uv.vCoord >= box.vMin - reach &&
           uv.vCoord <= box.vMax + reach;
  };
  // the smallest 3D distance from point to the curve c(t), t in [low, high], by golden section from a local bracket
  const auto exact = [&](auto&& c, double low, double high) {
    const auto f = [&](double t) { return normSq(pointAt(c(t)) - point); };
    constexpr double ratio = 0.6180339887498949;
    double x1 = high - ratio * (high - low);
    double x2 = low + ratio * (high - low);
    double f1 = f(x1);
    double f2 = f(x2);
    for (int step = 0; step < kTrimGoldenSteps && std::min(f1, f2) > bandSq; ++step) {
      if (f1 < f2) {
        high = x2;
        x2 = x1;
        f2 = f1;
        x1 = high - ratio * (high - low);
        f1 = f(x1);
      } else {
        low = x1;
        x1 = x2;
        f1 = f2;
        x2 = low + ratio * (high - low);
        f2 = f(x2);
      }
    }
    return std::min({f1, f2, f(low), f(high)}) <= bandSq;
  };
  // the nearest point of a chord under the metric at uv, as a fraction of the chord, and whether it is a candidate
  const auto chord = [&](const Vec2& a, const Vec2& b, double& along) {
    const double du = b.uCoord - a.uCoord, dv = b.vCoord - a.vCoord;
    const double pu = uv.uCoord - a.uCoord, pv = uv.vCoord - a.vCoord;
    const double length = gUU * du * du + 2. * gUV * du * dv + gVV * dv * dv;
    along = std::clamp(length > 0. ? (gUU * pu * du + gUV * (pu * dv + pv * du) + gVV * pv * dv) / length : 0., 0., 1.);
    return normSq(pointAt({a.uCoord + along * du, a.vCoord + along * dv}) - point) <= 4. * bandSq;
  };
  const auto wire = [&](const CurveWire& w) {
    if (w.mHasBox && !near(w.mBox)) {
      return false;
    }
    for (const auto& curve : w.curves) {
      if (curve.kind == CurveKind::Line) {
        double along = 0.;
        const double span = std::sqrt(distanceSq(curve.lineStart, curve.lineEnd));
        const double width = span > 0. ? std::min(1., 2. * reach / span) : 1.;
        if (chord(curve.lineStart, curve.lineEnd, along) &&
            exact([&](double t) { return curve.pointAt(t); }, std::max(0., along - width), std::min(1., along + width))) {
          return true;
        }
      } else if (curve.kind == CurveKind::BSpline) {
        const auto& polyline = curve.bsplineSamples();
        const auto& params = curve.bsplineParams;
        for (size_t chunk = 0; chunk < curve.bsplineChunks.size(); ++chunk) {
          if (!near(curve.bsplineChunks[chunk])) {
            continue;
          }
          const size_t first = chunk * kTrimChunkSegments;
          const size_t last = std::min(first + kTrimChunkSegments, polyline.size() - 1);
          for (size_t index = first; index < last; ++index) {
            double along = 0.;
            if (!chord(polyline[index], polyline[index + 1], along)) {
              continue;
            }
            // the curve between the neighbouring vertices holds the nearest point of this chord's stretch
            const double low = params[index > 0 ? index - 1 : 0];
            const double high = params[std::min(index + 2, params.size() - 1)];
            const auto curvePoint = [&](double t) {
              Vec2 value, unused;
              curve.bsplineEval(t, value, unused);
              return value;
            };
            if (exact(curvePoint, low, high)) {
              return true;
            }
          }
        }
      } else {
        // an arc: from its point at the angle of uv, clamped to the arc
        const double low = std::min(curve.startAngle, curve.endAngle);
        const double high = std::max(curve.startAngle, curve.endAngle);
        const double angle = unwrapAngleInto(
          std::atan2(uv.vCoord - curve.center.vCoord, uv.uCoord - curve.center.uCoord), low, high);
        const double sweep = curve.sweep();
        const double t = std::abs(sweep) > 0. ? std::clamp((angle - curve.startAngle) / sweep, 0., 1.) : 0.;
        const double width = curve.radius * std::abs(sweep) > 0. ? std::min(1., 2. * reach / (curve.radius * std::abs(sweep))) : 1.;
        if (normSq(pointAt(curve.pointAt(t)) - point) <= 4. * bandSq &&
            exact([&](double x) { return curve.pointAt(x); }, std::max(0., t - width), std::min(1., t + width))) {
          return true;
        }
      }
    }
    return false;
  };
  if (wire(outer)) {
    return true;
  }
  for (const auto& w : inner) {
    if (wire(w)) {
      return true;
    }
  }
  return false;
}

/// Refine a trim's wires to \a factor times their widest representation tolerance; false where the floor or cap bound.
inline bool scaleWiresFlatness(CurveWire& outer, std::vector<CurveWire>& inner, double factor)
{
  const double asked = factor * wiresRepresentationTolerance(outer, inner);
  const double value = std::max(kBSplineFlatnessFloor, asked);
  bool reached = outer.refineFlatness(value);
  for (auto& wire : inner) {
    reached = wire.refineFlatness(value) && reached;
  }
  return reached && value == asked;
}

/// The faces of one solid; shared, because every SurfaceData built from them keeps them alive.
using SurfaceList = std::vector<std::shared_ptr<BoundedSurface>>;

/// A bounded planar surface: an infinite plane frame trimmed by one outer wire and optional
/// inner (hole) wires expressed in the plane's local 2D coordinates.
class PlanarBoundedSurface final : public BoundedSurface
{
 public:
  bool initialize(const Vec3& surfaceOrigin, const Vec3& surfaceAxisU, const Vec3& surfaceAxisV,
                  const std::vector<Vec2>& outerWireVertices,
                  const std::vector<std::vector<Vec2>>& innerWireVertices, std::string& errorMessage)
  {
    if (!finite(surfaceOrigin) || !finite(surfaceAxisU) || !finite(surfaceAxisV)) {
      errorMessage = "surface frame contains a non-finite value";
      return false;
    }

    mOrigin = surfaceOrigin;
    mAxisU = surfaceAxisU;
    mAxisV = surfaceAxisV;
    const Vec3 normalVector = cross(mAxisU, mAxisV);
    mAreaScale = norm(normalVector);
    if (mAreaScale <= kTolerance) {
      errorMessage = "surface frame axes are degenerate";
      return false;
    }
    mNormal = normalVector * (1. / mAreaScale);

    mMetricUU = dot(mAxisU, mAxisU);
    mMetricUV = dot(mAxisU, mAxisV);
    mMetricVV = dot(mAxisV, mAxisV);
    const double metricDet = mMetricUU * mMetricVV - mMetricUV * mMetricUV;
    if (std::abs(metricDet) <= kToleranceSq) {
      errorMessage = "surface frame metric is singular";
      return false;
    }
    mInverseMetricDet = 1. / metricDet;

    WireStatus outerStatus = WireStatus::Valid;
    const ParametricMetric metric = parametricMetricOf(*this);
    mTrimBandPerLength = trimLengthFloor(metric, Vec2{0., 0.}, 1.);
    if (!mOuterWire.initialize(outerWireVertices, WireRole::Outer, outerStatus, metric)) {
      errorMessage = std::string("outer wire invalid: ") + wireStatusMessage(outerStatus);
      return false;
    }
    mOuterReoriented = (outerStatus == WireStatus::Reversed);

    mInnerWires.clear();
    mInnerWires.reserve(innerWireVertices.size());
    mInnerReoriented = false;
    for (const auto& innerWireInput : innerWireVertices) {
      SurfaceWire innerWire;
      WireStatus innerStatus = WireStatus::Valid;
      if (!innerWire.initialize(innerWireInput, WireRole::Inner, innerStatus, metric)) {
        errorMessage = std::string("inner wire invalid: ") + wireStatusMessage(innerStatus);
        return false;
      }
      mInnerReoriented = mInnerReoriented || (innerStatus == WireStatus::Reversed);
      mInnerWires.emplace_back(std::move(innerWire));
    }

    const auto ringOf = [this](const SurfaceWire& wire) {
      std::vector<Vec3> ring;
      ring.reserve(wire.vertices.size());
      for (const auto& vertex : wire.vertices) {
        ring.push_back(toGlobal(vertex));
      }
      return ring;
    };
    mOuterRing = ringOf(mOuterWire);
    mInnerRings.clear();
    for (const auto& innerWire : mInnerWires) {
      mInnerRings.push_back(ringOf(innerWire));
    }
    return true;
  }

  /// True if either the outer or any inner wire had to be re-oriented during initialization.
  bool wasReoriented() const { return mOuterReoriented || mInnerReoriented; }

  Vec3 toGlobal(const Vec2& point) const
  {
    return mOrigin + mAxisU * point.uCoord + mAxisV * point.vCoord;
  }

  Vec2 toLocal(const Vec3& point) const
  {
    const Vec3 relativePoint = point - mOrigin;
    const double projectionU = dot(relativePoint, mAxisU);
    const double projectionV = dot(relativePoint, mAxisV);
    return {(projectionU * mMetricVV - projectionV * mMetricUV) * mInverseMetricDet,
            (projectionV * mMetricUU - projectionU * mMetricUV) * mInverseMetricDet};
  }

  double planeDistance(const Vec3& point) const { return dot(point - mOrigin, mNormal); }

  /// The trim accepts to kTolerance; \a outsideTrim reports a point outside it but within the boundary tolerance.
  bool containsLocal(const Vec2& point, bool* boundary = nullptr, bool* outsideTrim = nullptr) const
  {
    return acceptWithinBand(
      classifyTrimWires(mOuterWire, mInnerWires, point, mTrimBandPerLength * mBoundaryTolerance),
      [&] { return classifyTrimWires(mOuterWire, mInnerWires, point, mTrimBandPerLength * kTolerance); }, boundary,
      outsideTrim);
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    if (std::abs(planeDistance(point)) > kTolerance) {
      return false;
    }
    return containsLocal(toLocal(point));
  }

  void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance,
                           double maxDistance, std::vector<RayHit>& hits) const override
  {
    const double denominator = dot(mNormal, rayDirection);
    if (std::abs(denominator) <= kTolerance) {
      return;
    }
    const double candidateDistance = dot(mOrigin - rayOrigin, mNormal) / denominator;
    if (candidateDistance < minDistance || candidateDistance > maxDistance) {
      return;
    }
    const Vec3 candidatePoint = rayOrigin + rayDirection * candidateDistance;
    bool onTrimBoundary = false;
    bool outsideTrim = false;
    if (!containsLocal(toLocal(candidatePoint), &onTrimBoundary, &outsideTrim) && !outsideTrim) {
      return;
    }
    hits.push_back({candidateDistance, mNormal, onTrimBoundary || outsideTrim, outsideTrim});
  }

  double distanceSqToEdges(const Vec3& point, const std::vector<Vec3>& ring) const
  {
    double bestDistanceSq = std::numeric_limits<double>::infinity();
    for (size_t vertexIndex = 0; vertexIndex < ring.size(); ++vertexIndex) {
      bestDistanceSq =
        std::min(bestDistanceSq, pointSegmentDistanceSq(point, ring[vertexIndex], ring[(vertexIndex + 1) % ring.size()]));
    }
    return bestDistanceSq;
  }

  double distanceSqToPatch(const Vec3& point) const override
  {
    const Vec2 projectedPoint = toLocal(point);
    if (containsLocal(projectedPoint)) {
      const double signedPlaneDistance = planeDistance(point);
      return signedPlaneDistance * signedPlaneDistance;
    }

    double bestDistanceSq = distanceSqToEdges(point, mOuterRing);
    for (const auto& innerRing : mInnerRings) {
      bestDistanceSq = std::min(bestDistanceSq, distanceSqToEdges(point, innerRing));
    }
    return bestDistanceSq;
  }

  Vec3 normalAt(const Vec3&) const override { return mNormal; }

  void conservativeBounds(Vec3& lower, Vec3& upper) const override
  {
    auto extendPoint = [&](const Vec2& surfacePoint) {
      const Vec3 globalPoint = toGlobal(surfacePoint);
      lower.xCoord = std::min(lower.xCoord, globalPoint.xCoord);
      lower.yCoord = std::min(lower.yCoord, globalPoint.yCoord);
      lower.zCoord = std::min(lower.zCoord, globalPoint.zCoord);
      upper.xCoord = std::max(upper.xCoord, globalPoint.xCoord);
      upper.yCoord = std::max(upper.yCoord, globalPoint.yCoord);
      upper.zCoord = std::max(upper.zCoord, globalPoint.zCoord);
    };

    for (const auto& vertex : mOuterWire.vertices) {
      extendPoint(vertex);
    }
    for (const auto& innerWire : mInnerWires) {
      for (const auto& vertex : innerWire.vertices) {
        extendPoint(vertex);
      }
    }
  }

  double area() const
  {
    double parametricArea = std::abs(mOuterWire.signedArea());
    for (const auto& innerWire : mInnerWires) {
      parametricArea -= std::abs(innerWire.signedArea());
    }
    return std::max(0., parametricArea) * mAreaScale;
  }

  /// Constant over the plane, with a cross term: the frame axes need be neither unit-length nor orthogonal.
  void parametricMetric(const Vec2&, double& gUU, double& gUV, double& gVV) const override
  {
    planeParametricMetric(mAxisU, mAxisV, gUU, gUV, gVV);
  }

  double capacityContribution() const override { return dot(mOrigin, mNormal) * area() / 3.; }

  double surfaceArea() const override { return area(); }

  bool capacityIsExact() const override { return true; }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    std::vector<std::vector<Vec2>> holes;
    holes.reserve(mInnerWires.size());
    for (const auto& innerWire : mInnerWires) {
      holes.push_back(innerWire.vertices);
    }
    appendBridgedMesh(mOuterWire.vertices, holes, [this](const Vec2& uv) { return toGlobal(uv); }, clipFirstEar, vertices,
                      triangles);
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    auto appendWire = [&](const SurfaceWire& wire) {
      for (size_t vertexIndex = 0; vertexIndex < wire.vertices.size(); ++vertexIndex) {
        const Vec3 edgeStart = toGlobal(wire.vertices[vertexIndex]);
        const Vec3 edgeEnd = toGlobal(wire.vertices[(vertexIndex + 1) % wire.vertices.size()]);
        edges.emplace_back(edgeStart, edgeEnd);
      }
    };
    appendWire(mOuterWire);
    for (const auto& innerWire : mInnerWires) {
      appendWire(innerWire);
    }
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const override
  {
    (void)count;
    return sampleTrimCurveOfSurfaceWires(
      mOuterWire, mInnerWires, index,
      [this](double u, double v) { return toGlobal(Vec2{u, v}); }, samples);
  }

 private:
  Vec3 mOrigin;
  Vec3 mAxisU;
  Vec3 mAxisV;
  Vec3 mNormal;
  double mMetricUU = 0.;
  double mMetricUV = 0.;
  double mMetricVV = 0.;
  double mInverseMetricDet = 0.;
  double mAreaScale = 0.;
  bool mOuterReoriented = false;
  bool mInnerReoriented = false;
  double mTrimBandPerLength = 0.; ///< the wires' band per cm of boundary tolerance; the plane's metric is constant
  SurfaceWire mOuterWire;
  std::vector<SurfaceWire> mInnerWires;
  std::vector<Vec3> mOuterRing;               ///< the outer wire's vertices in 3D
  std::vector<std::vector<Vec3>> mInnerRings; ///< the inner wires' vertices in 3D
};

/// A plane trimmed by curved (line/arc/B-spline) loops in an orthonormal frame: exact caps, disks and annuli.
class CurvedPlanarBoundedSurface final : public BoundedSurface
{
 public:
  bool initialize(const Vec3& surfaceOrigin, const Vec3& surfaceAxisU, const Vec3& surfaceAxisV,
                  const std::vector<Curve2D>& outerCurves,
                  const std::vector<std::vector<Curve2D>>& innerCurves, std::string& errorMessage,
                  double joinTolerance = kWireJoinTolerance)
  {
    if (!finite(surfaceOrigin) || !finite(surfaceAxisU) || !finite(surfaceAxisV)) {
      errorMessage = "surface frame contains a non-finite value";
      return false;
    }
    if (std::abs(norm(surfaceAxisU) - 1.) > kTolerance || std::abs(norm(surfaceAxisV) - 1.) > kTolerance ||
        std::abs(dot(surfaceAxisU, surfaceAxisV)) > kTolerance) {
      errorMessage = "curved planar surface requires orthonormal frame axes";
      return false;
    }

    mOrigin = surfaceOrigin;
    mAxisU = surfaceAxisU;
    mAxisV = surfaceAxisV;
    mNormal = cross(mAxisU, mAxisV);

    WireStatus outerStatus = WireStatus::Valid;
    const ParametricMetric metric = parametricMetricOf(*this);
    mTrimFloorPerLength = trimLengthFloor(metric, Vec2{0., 0.}, 1.);
    if (!mOuterWire.initialize(outerCurves, WireRole::Outer, outerStatus, metric, joinTolerance)) {
      errorMessage = std::string("outer wire invalid: ") + wireStatusMessage(outerStatus);
      return false;
    }
    mReoriented = (outerStatus == WireStatus::Reversed);

    mInnerWires.clear();
    mInnerWires.reserve(innerCurves.size());
    for (const auto& innerCurveLoop : innerCurves) {
      CurveWire innerWire;
      WireStatus innerStatus = WireStatus::Valid;
      if (!innerWire.initialize(innerCurveLoop, WireRole::Inner, innerStatus, metric, joinTolerance)) {
        errorMessage = std::string("inner wire invalid: ") + wireStatusMessage(innerStatus);
        return false;
      }
      mReoriented = mReoriented || (innerStatus == WireStatus::Reversed);
      mInnerWires.emplace_back(std::move(innerWire));
    }

    // A B-spline boundary makes the area (hence the capacity contribution) a numeric quadrature,
    // so flag the capacity as inexact (matching the wire-trimmed-quadric policy).
    mCapacityExact = !mOuterWire.hasBSpline();
    for (const auto& innerWire : mInnerWires) {
      mCapacityExact = mCapacityExact && !innerWire.hasBSpline();
    }
    return true;
  }

  /// True if the outer or any inner wire had to be re-oriented during initialization.
  bool wasReoriented() const { return mReoriented; }

  Vec3 toGlobal(const Vec2& point) const { return mOrigin + mAxisU * point.uCoord + mAxisV * point.vCoord; }

  Vec2 toLocal(const Vec3& point) const
  {
    const Vec3 relativePoint = point - mOrigin;
    return {dot(relativePoint, mAxisU), dot(relativePoint, mAxisV)};
  }

  double planeDistance(const Vec3& point) const { return dot(point - mOrigin, mNormal); }

  /// The trim accepts to kTolerance; \a outsideTrim reports a point outside it but within the boundary tolerance.
  bool containsLocal(const Vec2& point, bool* boundary = nullptr, bool* outsideTrim = nullptr) const
  {
    return acceptWithinBand(
      classifyTrimWires(mOuterWire, mInnerWires, point, mTrimFloorPerLength * mBoundaryTolerance),
      [&] { return classifyTrimWires(mOuterWire, mInnerWires, point, mTrimFloorPerLength * kTolerance); }, boundary,
      outsideTrim);
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    if (std::abs(planeDistance(point)) > kTolerance) {
      return false;
    }
    return containsLocal(toLocal(point));
  }

  void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance,
                           double maxDistance, std::vector<RayHit>& hits) const override
  {
    const double denominator = dot(mNormal, rayDirection);
    if (std::abs(denominator) <= kTolerance) {
      return;
    }
    const double candidateDistance = dot(mOrigin - rayOrigin, mNormal) / denominator;
    if (candidateDistance < minDistance || candidateDistance > maxDistance) {
      return;
    }
    bool onTrimBoundary = false;
    bool outsideTrim = false;
    if (!containsLocal(toLocal(rayOrigin + rayDirection * candidateDistance), &onTrimBoundary, &outsideTrim) &&
        !outsideTrim) {
      return;
    }
    hits.push_back({candidateDistance, mNormal, onTrimBoundary || outsideTrim, outsideTrim});
  }

  double distanceSqToPatch(const Vec3& point) const override
  {
    const Vec2 projectedPoint = toLocal(point);
    const double signedPlaneDistance = planeDistance(point);
    if (containsLocal(projectedPoint)) {
      return signedPlaneDistance * signedPlaneDistance;
    }

    // exact for an orthonormal frame: split into in-plane distance to the trim curves plus the
    // out-of-plane plane distance
    double bestCurveDistanceSq = std::numeric_limits<double>::infinity();
    for (const auto& curve : mOuterWire.curves) {
      bestCurveDistanceSq = std::min(bestCurveDistanceSq, curve.distanceSq(projectedPoint));
    }
    for (const auto& innerWire : mInnerWires) {
      for (const auto& curve : innerWire.curves) {
        bestCurveDistanceSq = std::min(bestCurveDistanceSq, curve.distanceSq(projectedPoint));
      }
    }
    return bestCurveDistanceSq + signedPlaneDistance * signedPlaneDistance;
  }

  Vec3 normalAt(const Vec3&) const override { return mNormal; }

  void conservativeBounds(Vec3& lower, Vec3& upper) const override
  {
    Vec2 parametricLower{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    Vec2 parametricUpper{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    mOuterWire.parametricBounds(parametricLower, parametricUpper);

    // the affine image of the parametric AABB contains the patch; its corners bound the 3D AABB
    for (const double cornerU : {parametricLower.uCoord, parametricUpper.uCoord}) {
      for (const double cornerV : {parametricLower.vCoord, parametricUpper.vCoord}) {
        const Vec3 globalCorner = toGlobal({cornerU, cornerV});
        lower.xCoord = std::min(lower.xCoord, globalCorner.xCoord);
        lower.yCoord = std::min(lower.yCoord, globalCorner.yCoord);
        lower.zCoord = std::min(lower.zCoord, globalCorner.zCoord);
        upper.xCoord = std::max(upper.xCoord, globalCorner.xCoord);
        upper.yCoord = std::max(upper.yCoord, globalCorner.yCoord);
        upper.zCoord = std::max(upper.zCoord, globalCorner.zCoord);
      }
    }
  }

  double area() const
  {
    double parametricArea = std::abs(mOuterWire.signedArea());
    for (const auto& innerWire : mInnerWires) {
      parametricArea -= std::abs(innerWire.signedArea());
    }
    return std::max(0., parametricArea);
  }

  /// The identity form: initialize() rejects a frame whose axes are not orthonormal, so (u, v)
  /// here are already lengths in centimetres. (The polygon-wire plane is the general case.)
  void parametricMetric(const Vec2&, double& gUU, double& gUV, double& gVV) const override
  {
    gUU = 1.;
    gUV = 0.;
    gVV = 1.;
  }

  double capacityContribution() const override { return dot(mOrigin, mNormal) * area() / 3.; }

  double surfaceArea() const override { return area(); }

  bool capacityIsExact() const override { return mCapacityExact; }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    // triangulate the sampled outer boundary with the sampled holes bridged in
    auto samples = mOuterWire.sampledBoundary();
    if (samples.size() < 4) {
      return;
    }
    samples.pop_back(); // drop the closing duplicate

    std::vector<std::vector<Vec2>> holes;
    holes.reserve(mInnerWires.size());
    for (const auto& innerWire : mInnerWires) {
      holes.push_back(innerWire.sampledBoundary());
      if (!holes.back().empty()) {
        holes.back().pop_back();
      }
    }
    appendBridgedMesh(samples, holes, [this](const Vec2& uv) { return toGlobal(uv); }, clipFirstEar, vertices, triangles);
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    auto appendWire = [&](const CurveWire& wire) {
      const auto samples = wire.sampledBoundary();
      for (size_t sampleIndex = 0; sampleIndex + 1 < samples.size(); ++sampleIndex) {
        edges.emplace_back(toGlobal(samples[sampleIndex]), toGlobal(samples[sampleIndex + 1]));
      }
    };
    appendWire(mOuterWire);
    for (const auto& innerWire : mInnerWires) {
      appendWire(innerWire);
    }
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const override
  {
    return sampleTrimCurveOfCurveWires(
      mOuterWire, mInnerWires, index,
      [this](double u, double v) { return toGlobal(Vec2{u, v}); }, count, samples);
  }

  /// (u, v) are lengths in cm.
  double trimRepresentationLength() const override { return wiresRepresentationTolerance(mOuterWire, mInnerWires); }
  bool scaleTrimFlatness(double factor) override { return scaleWiresFlatness(mOuterWire, mInnerWires, factor); }

 private:
  Vec3 mOrigin;
  Vec3 mAxisU;
  Vec3 mAxisV;
  Vec3 mNormal;
  bool mReoriented = false;
  bool mCapacityExact = true;
  double mTrimFloorPerLength = 0.; ///< the wires' band per cm of boundary tolerance; the plane's metric is constant
  CurveWire mOuterWire;
  std::vector<CurveWire> mInnerWires;
};

/// Cover boxes of a band of revolution between two rim circles: the phi window in chunks, each the box of its two rim arcs.
inline void appendArcBandCoverBoxes(const Vec3& center, const Vec3& axisU, const Vec3& axisV, const Vec3& axisW,
                                    double phiStart, double phiSweep, double heightMin, double heightMax,
                                    double radiusAtMin, double radiusAtMax,
                                    std::vector<BoundedSurface::CoverBox>& boxes)
{
  const int chunks = coverChunkCount(phiSweep);
  for (int chunk = 0; chunk < chunks; ++chunk) {
    const double phiLow = phiStart + phiSweep * chunk / chunks;
    const double phiHigh = phiStart + phiSweep * (chunk + 1) / chunks;
    double lower[3];
    double upper[3];
    for (int dimension = 0; dimension < 3; ++dimension) {
      double radialLow = 0.;
      double radialHigh = 0.;
      sinusoidRange(component(axisU, dimension), component(axisV, dimension), phiLow, phiHigh, radialLow, radialHigh);
      const double centerAtMin = component(center, dimension) + heightMin * component(axisW, dimension);
      const double centerAtMax = component(center, dimension) + heightMax * component(axisW, dimension);
      lower[dimension] = std::min(centerAtMin + radiusAtMin * radialLow, centerAtMax + radiusAtMax * radialLow);
      upper[dimension] = std::max(centerAtMin + radiusAtMin * radialHigh, centerAtMax + radiusAtMax * radialHigh);
    }
    boxes.push_back({Vec3{lower[0], lower[1], lower[2]}, Vec3{upper[0], upper[1], upper[2]}});
  }
}

/// A cylinder of given radius around an axis, trimmed to a (phi, h) rectangle or by curve wires; innerWall points the normal to the axis.
class CylindricalBoundedSurface final : public BoundedSurface
{
 public:
  bool initialize(const Vec3& centerPoint, const Vec3& axis, const Vec3& referenceAxisU, double radius,
                  double heightMin, double heightMax, double phiStart, double phiSweep, bool innerWall,
                  std::string& errorMessage)
  {
    if (!finite(centerPoint) || !finite(axis) || !finite(referenceAxisU) || !std::isfinite(radius) ||
        !std::isfinite(heightMin) || !std::isfinite(heightMax) || !std::isfinite(phiStart) ||
        !std::isfinite(phiSweep)) {
      errorMessage = "cylindrical surface parameter is non-finite";
      return false;
    }
    if (radius <= kTolerance) {
      errorMessage = "cylindrical surface needs a positive radius";
      return false;
    }
    if (heightMax - heightMin <= kTolerance) {
      errorMessage = "cylindrical surface needs a positive height range";
      return false;
    }
    if (phiSweep <= kTolerance || phiSweep > kTwoPi + kTolerance) {
      errorMessage = "cylindrical surface needs an angular sweep in (0, 2pi]";
      return false;
    }
    if (!makeFrame(axis, referenceAxisU, mAxisU, mAxisV, mAxisW, errorMessage)) {
      return false;
    }

    mCenter = centerPoint;
    mRadius = radius;
    mPhiTolerance = angularTolerance(mRadius);
    mHeightMin = heightMin;
    mHeightMax = heightMax;
    mPhiStart = phiStart;
    mPhiSweep = std::min(phiSweep, kTwoPi);
    mNormalSign = innerWall ? -1. : 1.;
    return true;
  }

  /// Wire-trimmed overload: the wires in the (phi[rad], h[cm]) domain decide containment; the window tightens to their bounds.
  bool initialize(const Vec3& centerPoint, const Vec3& axis, const Vec3& referenceAxisU, double radius,
                  double heightMin, double heightMax, double phiStart, double phiSweep, bool innerWall,
                  const std::vector<Curve2D>& outerTrim, const std::vector<std::vector<Curve2D>>& innerTrims,
                  std::string& errorMessage, double joinTolerance = kWireJoinTolerance)
  {
    if (!initialize(centerPoint, axis, referenceAxisU, radius, heightMin, heightMax, phiStart, phiSweep, innerWall,
                    errorMessage)) {
      return false;
    }
    Vec2 lower, upper;
    if (!buildCurveTrim(outerTrim, innerTrims, mTrimOuter, mTrimInner, lower, upper, errorMessage,
                        parametricMetricOf(*this), joinTolerance)) {
      return false;
    }
    mPhiStart = lower.uCoord;
    mPhiSweep = std::min(kTwoPi, upper.uCoord - lower.uCoord);
    mHeightMin = lower.vCoord;
    mHeightMax = upper.vCoord;
    mHasWireTrim = true;
    return true;
  }

  bool hasWireTrim() const { return mHasWireTrim; }

  /// True if the (phi, h) point lies in the trim wire (phi unwrapped into the wire window).
  bool pointInTrim(double phi, double height, bool* boundary = nullptr, bool* outsideTrim = nullptr) const
  {
    const double uCoord = unwrapAngleInto(phi, mPhiStart, mPhiStart + mPhiSweep);
    return curveTrimContains(mTrimOuter, mTrimInner, {uCoord, height}, boundary, parametricMetricOf(*this),
                             mBoundaryTolerance, outsideTrim);
  }

  /// Build an orthonormal frame (U, V, W) with W along \a axis and U the projection of
  /// \a referenceAxisU perpendicular to W. Shared by all axis-symmetric quadric surfaces.
  static bool makeFrame(const Vec3& axis, const Vec3& referenceAxisU, Vec3& axisU, Vec3& axisV, Vec3& axisW,
                        std::string& errorMessage)
  {
    if (norm(axis) <= kTolerance) {
      errorMessage = "surface axis is degenerate";
      return false;
    }
    axisW = normalized(axis);
    const Vec3 projectedU = referenceAxisU - axisW * dot(referenceAxisU, axisW);
    if (norm(projectedU) <= kTolerance) {
      errorMessage = "surface reference axis is parallel to the main axis";
      return false;
    }
    axisU = normalized(projectedU);
    axisV = cross(axisW, axisU); // gives axisU x axisV = axisW
    return true;
  }

  bool fullSweep() const { return mPhiSweep >= kTwoPi - kTolerance; }

  Vec3 toLocal(const Vec3& point) const
  {
    const Vec3 relativePoint = point - mCenter;
    return {dot(relativePoint, mAxisU), dot(relativePoint, mAxisV), dot(relativePoint, mAxisW)};
  }

  bool heightInRange(double height) const
  {
    return height >= mHeightMin - kTolerance && height <= mHeightMax + kTolerance;
  }

  bool phiInSweep(double phi) const
  {
    return angleInSweepRange(phi, mPhiStart, mPhiSweep, mPhiTolerance);
  }

  /// The window accepts to kTolerance; \a outsideTrim reports a point outside it but within the boundary tolerance.
  [[gnu::always_inline]] bool inWindow(double phi, double height, bool* boundary = nullptr,
                                       bool* outsideTrim = nullptr) const
  {
    return acceptWindow(windowCoordinate(height, mHeightMin, mHeightMax, kTolerance, mBoundaryTolerance),
                        sweepCoordinate(phi, mPhiStart, mPhiSweep, mPhiTolerance, mPhiTolerance * boundaryScale()),
                        boundary, outsideTrim);
  }

  Vec3 pointAt(double phi, double height) const
  {
    return mCenter + mAxisW * height + (mAxisU * std::cos(phi) + mAxisV * std::sin(phi)) * mRadius;
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double radialDistance = std::hypot(localPoint.xCoord, localPoint.yCoord);
    if (std::abs(radialDistance - mRadius) > kTolerance) {
      return false;
    }
    if (radialDistance <= kTolerance) {
      return !mHasWireTrim && heightInRange(localPoint.zCoord); // phi is undefined on the axis
    }
    const double phi = std::atan2(localPoint.yCoord, localPoint.xCoord);
    if (mHasWireTrim) {
      return pointInTrim(phi, localPoint.zCoord);
    }
    return inWindow(phi, localPoint.zCoord);
  }

  void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance,
                           double maxDistance, std::vector<RayHit>& hits) const override
  {
    const Vec3 localOrigin = toLocal(rayOrigin);
    const Vec3 localDirection{dot(rayDirection, mAxisU), dot(rayDirection, mAxisV), dot(rayDirection, mAxisW)};

    const double quadraticA = localDirection.xCoord * localDirection.xCoord +
                              localDirection.yCoord * localDirection.yCoord;
    if (quadraticA <= kToleranceSq) {
      return; // ray parallel to the axis: no transversal crossing of the lateral surface
    }
    const double quadraticB = 2. * (localOrigin.xCoord * localDirection.xCoord +
                                    localOrigin.yCoord * localDirection.yCoord);
    const double quadraticC = localOrigin.xCoord * localOrigin.xCoord +
                              localOrigin.yCoord * localOrigin.yCoord - mRadius * mRadius;
    const double discriminant = quadraticB * quadraticB - 4. * quadraticA * quadraticC;
    if (discriminant <= 0.) {
      return;
    }
    const double sqrtDiscriminant = std::sqrt(discriminant);
    const double firstRoot = (-quadraticB - sqrtDiscriminant) / (2. * quadraticA);
    const double secondRoot = (-quadraticB + sqrtDiscriminant) / (2. * quadraticA);
    if (sameIntersection(firstRoot, secondRoot)) {
      return; // tangential graze: report neither hit so crossing parity stays even
    }

    for (const double candidate : {firstRoot, secondRoot}) {
      if (candidate < minDistance || candidate > maxDistance) {
        continue;
      }
      const double hitU = localOrigin.xCoord + candidate * localDirection.xCoord;
      const double hitV = localOrigin.yCoord + candidate * localDirection.yCoord;
      const double hitHeight = localOrigin.zCoord + candidate * localDirection.zCoord;
      const double hitPhi = std::atan2(hitV, hitU);
      bool onTrimBoundary = false;
      bool outsideTrim = false;
      const bool accepted = mHasWireTrim ? pointInTrim(hitPhi, hitHeight, &onTrimBoundary, &outsideTrim)
                                         : inWindow(hitPhi, hitHeight, &onTrimBoundary, &outsideTrim);
      if (!accepted && !outsideTrim) {
        continue;
      }
      const double radialDistance = std::hypot(hitU, hitV);
      const Vec3 hitNormal = (mAxisU * (hitU / radialDistance) + mAxisV * (hitV / radialDistance)) * mNormalSign;
      hits.push_back({candidate, hitNormal, onTrimBoundary || outsideTrim, outsideTrim});
    }
  }

  /// Distance to the patch: exact for the parametric rectangle, a lower bound for a wire trim.
  double distanceSqToPatch(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double radialDistance = std::hypot(localPoint.xCoord, localPoint.yCoord);
    if (radialDistance <= kTolerance || phiInSweep(std::atan2(localPoint.yCoord, localPoint.xCoord))) {
      return pointSegmentDistanceSq(Vec2{radialDistance, localPoint.zCoord}, Vec2{mRadius, mHeightMin},
                                    Vec2{mRadius, mHeightMax});
    }
    const double distanceToStartSeam =
      pointSegmentDistanceSq(point, pointAt(mPhiStart, mHeightMin), pointAt(mPhiStart, mHeightMax));
    const double endPhi = mPhiStart + mPhiSweep;
    const double distanceToEndSeam =
      pointSegmentDistanceSq(point, pointAt(endPhi, mHeightMin), pointAt(endPhi, mHeightMax));
    return std::min(distanceToStartSeam, distanceToEndSeam);
  }

  Vec3 normalAt(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double radialDistance = std::hypot(localPoint.xCoord, localPoint.yCoord);
    if (radialDistance <= kTolerance) {
      return mAxisU * mNormalSign; // ill-defined on the axis; return a stable direction
    }
    return (mAxisU * (localPoint.xCoord / radialDistance) + mAxisV * (localPoint.yCoord / radialDistance)) *
           mNormalSign;
  }

  /// (u, v) = (phi[rad], h[cm]): X_phi has length r and X_h is the unit axis.
  void parametricMetric(const Vec2&, double& gUU, double& gUV, double& gVV) const override
  {
    cylinderParametricMetric(mRadius, gUU, gUV, gVV);
  }

  /// Divergence-theorem contribution over the (phi, h) rectangle; a wire trim uses the contour form, F = (s r / 3)(a sin phi - b cos phi + r phi).
  double capacityContribution() const override
  {
    if (mHasWireTrim) {
      const double centreU = dot(mCenter, mAxisU);
      const double centreV = dot(mCenter, mAxisV);
      const double factor = mNormalSign * mRadius / 3.;
      return integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phi, double) {
        return factor * (centreU * std::sin(phi) - centreV * std::cos(phi) + mRadius * phi);
      });
    }
    const double endPhi = mPhiStart + mPhiSweep;
    const double phiFactor = dot(mCenter, mAxisU) * (std::sin(endPhi) - std::sin(mPhiStart)) -
                             dot(mCenter, mAxisV) * (std::cos(endPhi) - std::cos(mPhiStart));
    const double height = mHeightMax - mHeightMin;
    return mNormalSign * mRadius * height * (phiFactor + mRadius * mPhiSweep) / 3.;
  }

  double surfaceArea() const override
  {
    if (mHasWireTrim) { // the area element R dphi dh by Green's theorem over the trim
      return std::abs(integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phi, double) { return mRadius * phi; }));
    }
    return mRadius * mPhiSweep * (mHeightMax - mHeightMin);
  }

  bool capacityIsExact() const override { return !mHasWireTrim; }

  void conservativeBounds(Vec3& lower, Vec3& upper) const override
  {
    // conservative: the AABB of the two full rim circles (partial sweeps get a larger box)
    for (const double height : {mHeightMin, mHeightMax}) {
      const Vec3 rimCenter = mCenter + mAxisW * height;
      for (int dimension = 0; dimension < 3; ++dimension) {
        const double radialExtent = mRadius * std::hypot(component(mAxisU, dimension), component(mAxisV, dimension));
        const double centerValue = component(rimCenter, dimension);
        if (dimension == 0) {
          lower.xCoord = std::min(lower.xCoord, centerValue - radialExtent);
          upper.xCoord = std::max(upper.xCoord, centerValue + radialExtent);
        } else if (dimension == 1) {
          lower.yCoord = std::min(lower.yCoord, centerValue - radialExtent);
          upper.yCoord = std::max(upper.yCoord, centerValue + radialExtent);
        } else {
          lower.zCoord = std::min(lower.zCoord, centerValue - radialExtent);
          upper.zCoord = std::max(upper.zCoord, centerValue + radialExtent);
        }
      }
    }
  }

  /// Cover boxes: the sweep window in angular chunks, which holds every point that realises distanceSqToPatch.
  void appendCoverBoxes(std::vector<CoverBox>& boxes) const override
  {
    appendArcBandCoverBoxes(mCenter, mAxisU, mAxisV, mAxisW, mPhiStart, mPhiSweep, mHeightMin, mHeightMax, mRadius,
                            mRadius, boxes);
  }

  /// Number of chord segments used for rim sampling, consistent with CurveWire::sampledBoundary
  /// so shared circular boundaries close against curved planar caps.
  int rimSegments() const
  {
    return std::max(1, static_cast<int>(std::lround(kArcSamples * mPhiSweep / kTwoPi)));
  }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    if (mHasWireTrim) {
      appendCurveTrimMesh(mTrimOuter, mTrimInner, [this](double phi, double height) { return pointAt(phi, height); }, vertices, triangles);
      return;
    }
    const int segments = rimSegments();
    const int firstVertexIndex = static_cast<int>(vertices.size());
    for (int step = 0; step <= segments; ++step) {
      const double phi = mPhiStart + mPhiSweep * step / segments;
      vertices.push_back(pointAt(phi, mHeightMin));
      vertices.push_back(pointAt(phi, mHeightMax));
    }
    for (int step = 0; step < segments; ++step) {
      const int base = firstVertexIndex + 2 * step;
      triangles.push_back({base, base + 2, base + 3});
      triangles.push_back({base, base + 3, base + 1});
    }
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    if (mHasWireTrim) {
      // the (phi, h) -> 3D map is orientation-consistent with the outward normal, so a CCW trim
      // loop yields a CCW 3D loop for an outer wall; the sign is just mNormalSign
      appendCurveTrimEdges(mTrimOuter, mTrimInner, [this](double phi, double height) { return pointAt(phi, height); }, mNormalSign, edges);
      return;
    }
    // boundary counter-clockwise seen along the outward normal, so rims shared with caps cancel
    const int segments = rimSegments();
    auto emitEdge = [&](const Vec3& edgeStart, const Vec3& edgeEnd) {
      if (mNormalSign > 0.) {
        edges.emplace_back(edgeStart, edgeEnd);
      } else {
        edges.emplace_back(edgeEnd, edgeStart);
      }
    };
    for (int step = 0; step < segments; ++step) {
      const double phi = mPhiStart + mPhiSweep * step / segments;
      const double nextPhi = mPhiStart + mPhiSweep * (step + 1) / segments;
      emitEdge(pointAt(phi, mHeightMin), pointAt(nextPhi, mHeightMin));
      emitEdge(pointAt(nextPhi, mHeightMax), pointAt(phi, mHeightMax));
    }
    if (!fullSweep()) {
      const double endPhi = mPhiStart + mPhiSweep;
      emitEdge(pointAt(endPhi, mHeightMin), pointAt(endPhi, mHeightMax));
      emitEdge(pointAt(mPhiStart, mHeightMax), pointAt(mPhiStart, mHeightMin));
    }
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const override
  {
    if (!mHasWireTrim) {
      return false; // a parametric-rectangle trim carries no per-edge curve to sample
    }
    return sampleTrimCurveOfCurveWires(mTrimOuter, mTrimInner, index, [this](double phi, double height) { return pointAt(phi, height); }, count, samples);
  }

  /// (phi, height): a radian is the radius long.
  double trimRepresentationLength() const override
  {
    return mHasWireTrim ? wiresRepresentationTolerance(mTrimOuter, mTrimInner) * std::max(1., mRadius) : 0.;
  }
  bool scaleTrimFlatness(double factor) override
  {
    return !mHasWireTrim || scaleWiresFlatness(mTrimOuter, mTrimInner, factor);
  }

 private:
  Vec3 mCenter;
  Vec3 mAxisU;
  Vec3 mAxisV;
  Vec3 mAxisW;
  double mRadius = 0.;
  double mHeightMin = 0.;
  double mHeightMax = 0.;
  double mPhiStart = 0.;
  double mPhiSweep = kTwoPi;
  double mPhiTolerance = 0.; ///< angularTolerance of the radius
  double mNormalSign = 1.;
  bool mHasWireTrim = false;
  CurveWire mTrimOuter;
  std::vector<CurveWire> mTrimInner;
};

/// A sphere of given radius trimmed to a (theta, phi) rectangle or by curve wires; innerWall points the normal to the centre.
class SphericalBoundedSurface final : public BoundedSurface
{
 public:
  bool initialize(const Vec3& center, const Vec3& polarAxis, const Vec3& referenceAxisU, double radius,
                  double thetaMin, double thetaMax, double phiStart, double phiSweep, bool innerWall,
                  std::string& errorMessage)
  {
    if (!finite(center) || !finite(polarAxis) || !finite(referenceAxisU) || !std::isfinite(radius) ||
        !std::isfinite(thetaMin) || !std::isfinite(thetaMax) || !std::isfinite(phiStart) ||
        !std::isfinite(phiSweep)) {
      errorMessage = "spherical surface parameter is non-finite";
      return false;
    }
    if (radius <= kTolerance) {
      errorMessage = "spherical surface needs a positive radius";
      return false;
    }
    if (thetaMin < -kTolerance || thetaMax > kPi + kTolerance || thetaMax - thetaMin <= kTolerance) {
      errorMessage = "spherical surface needs a polar range within [0, pi]";
      return false;
    }
    if (phiSweep <= kTolerance || phiSweep > kTwoPi + kTolerance) {
      errorMessage = "spherical surface needs an angular sweep in (0, 2pi]";
      return false;
    }
    if (!CylindricalBoundedSurface::makeFrame(polarAxis, referenceAxisU, mAxisU, mAxisV, mAxisW, errorMessage)) {
      return false;
    }

    mCenter = center;
    mRadius = radius;
    mThetaMin = std::max(0., thetaMin);
    mThetaMax = std::min(kPi, thetaMax);
    mPhiStart = phiStart;
    mPhiSweep = std::min(phiSweep, kTwoPi);
    mNormalSign = innerWall ? -1. : 1.;
    prepareWindow();
    return true;
  }

  /// Wire-trimmed overload: the wires in the (phi[rad], theta[rad]) domain decide containment; the window tightens to their bounds.
  bool initialize(const Vec3& center, const Vec3& polarAxis, const Vec3& referenceAxisU, double radius,
                  double thetaMin, double thetaMax, double phiStart, double phiSweep, bool innerWall,
                  const std::vector<Curve2D>& outerTrim, const std::vector<std::vector<Curve2D>>& innerTrims,
                  std::string& errorMessage, double joinTolerance = kWireJoinTolerance)
  {
    if (!initialize(center, polarAxis, referenceAxisU, radius, thetaMin, thetaMax, phiStart, phiSweep, innerWall,
                    errorMessage)) {
      return false;
    }
    Vec2 lower, upper;
    if (!buildCurveTrim(outerTrim, innerTrims, mTrimOuter, mTrimInner, lower, upper, errorMessage,
                        parametricMetricOf(*this), joinTolerance)) {
      return false;
    }
    mPhiStart = lower.uCoord;
    mPhiSweep = std::min(kTwoPi, upper.uCoord - lower.uCoord);
    mThetaMin = std::max(0., lower.vCoord);
    mThetaMax = std::min(kPi, upper.vCoord);
    mHasWireTrim = true;
    prepareWindow();
    return true;
  }

  bool hasWireTrim() const { return mHasWireTrim; }

  /// True if the (phi, theta) point lies in the trim wire (phi unwrapped into the wire window).
  bool pointInTrim(double phi, double theta, bool* boundary = nullptr, bool* outsideTrim = nullptr) const
  {
    const double uCoord = unwrapAngleInto(phi, mPhiStart, mPhiStart + mPhiSweep);
    return curveTrimContains(mTrimOuter, mTrimInner, {uCoord, theta}, boundary, parametricMetricOf(*this),
                             mBoundaryTolerance, outsideTrim);
  }

  bool fullSweep() const { return mPhiSweep >= kTwoPi - kTolerance; }

  Vec3 toLocal(const Vec3& point) const
  {
    const Vec3 relativePoint = point - mCenter;
    return {dot(relativePoint, mAxisU), dot(relativePoint, mAxisV), dot(relativePoint, mAxisW)};
  }

  [[gnu::always_inline]] bool directionInTrim(const Vec3& localPoint, bool* boundary = nullptr,
                                              bool* outsideTrim = nullptr) const
  {
    if (boundary != nullptr) {
      *boundary = false;
    }
    if (outsideTrim != nullptr) {
      *outsideTrim = false;
    }
    const double pointRadius = norm(localPoint);
    if (pointRadius <= kTolerance) {
      return true; // the center is angle-degenerate; every patch point is equidistant
    }
    const double thetaTolerance = angularTolerance(mRadius);
    const double theta = std::acos(std::max(-1., std::min(1., localPoint.zCoord / pointRadius)));
    const double transverseDistance = std::hypot(localPoint.xCoord, localPoint.yCoord);
    if (mHasWireTrim) {
      if (transverseDistance <= kTolerance) {
        // on the polar axis phi is degenerate; accept by the wire's theta (v) range
        return theta >= mThetaMin - thetaTolerance && theta <= mThetaMax + thetaTolerance;
      }
      return pointInTrim(std::atan2(localPoint.yCoord, localPoint.xCoord), theta, boundary, outsideTrim);
    }
    const double band = thetaTolerance * boundaryScale();
    const WindowCoordinate inTheta = windowCoordinate(theta, mThetaMin, mThetaMax, thetaTolerance, band);
    if (!inTheta.inBand || transverseDistance <= kTolerance) { // on the polar axis phi is degenerate
      return acceptWindow(inTheta, {}, boundary, outsideTrim);
    }
    return acceptWindow(inTheta,
                        sweepCoordinate(std::atan2(localPoint.yCoord, localPoint.xCoord), mPhiStart, mPhiSweep,
                                        thetaTolerance, band),
                        boundary, outsideTrim);
  }

  Vec3 pointAt(double theta, double phi) const
  {
    const double sinTheta = std::sin(theta);
    return mCenter + (mAxisU * (sinTheta * std::cos(phi)) + mAxisV * (sinTheta * std::sin(phi)) +
                      mAxisW * std::cos(theta)) *
                       mRadius;
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    if (std::abs(norm(localPoint) - mRadius) > kTolerance) {
      return false;
    }
    return directionInTrim(localPoint);
  }

  void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance,
                           double maxDistance, std::vector<RayHit>& hits) const override
  {
    const Vec3 relativeOrigin = rayOrigin - mCenter;
    const double quadraticA = normSq(rayDirection);
    if (quadraticA <= kToleranceSq) {
      return;
    }
    const double quadraticB = 2. * dot(relativeOrigin, rayDirection);
    const double quadraticC = normSq(relativeOrigin) - mRadius * mRadius;
    const double discriminant = quadraticB * quadraticB - 4. * quadraticA * quadraticC;
    if (discriminant <= 0.) {
      return;
    }
    const double sqrtDiscriminant = std::sqrt(discriminant);
    const double firstRoot = (-quadraticB - sqrtDiscriminant) / (2. * quadraticA);
    const double secondRoot = (-quadraticB + sqrtDiscriminant) / (2. * quadraticA);
    if (sameIntersection(firstRoot, secondRoot)) {
      return; // tangential graze
    }

    for (const double candidate : {firstRoot, secondRoot}) {
      if (candidate < minDistance || candidate > maxDistance) {
        continue;
      }
      const Vec3 localHit = toLocal(rayOrigin + rayDirection * candidate);
      bool onTrimBoundary = false;
      bool outsideTrim = false;
      if (!directionInTrim(localHit, &onTrimBoundary, &outsideTrim) && !outsideTrim) {
        continue;
      }
      hits.push_back({candidate,
                      (mAxisU * localHit.xCoord + mAxisV * localHit.yCoord + mAxisW * localHit.zCoord) *
                        (mNormalSign / mRadius),
                      onTrimBoundary || outsideTrim, outsideTrim});
    }
  }

  /// True unless the window is the whole sphere, which keeps its closed-form distance and full cover.
  bool windowed() const { return !(fullSweep() && mThetaMin <= kTolerance && mThetaMax >= kPi - kTolerance); }

  /// Distance to the patch: exact for the (theta, phi) window, a lower bound for a wire trim.
  double distanceSqToPatch(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double pointRadius = norm(localPoint);
    if (!windowed()) {
      const double radialOffset = pointRadius - mRadius;
      return radialOffset * radialOffset;
    }
    double best = std::numeric_limits<double>::infinity();
    // inside: the radial projection, the only interior minimum; at the centre every patch point is equally near
    if (localPoint.zCoord <= pointRadius * mCosThetaMin && localPoint.zCoord >= pointRadius * mCosThetaMax &&
        mPhiWindow.spans(localPoint.xCoord, localPoint.yCoord)) {
      const double radialOffset = pointRadius - mRadius;
      best = radialOffset * radialOffset;
    }
    // the boundary: two latitude arcs and two meridian arcs, the latter measured from the equator towards the pole
    for (int side = 0; side < 2; ++side) {
      best = std::min(best, mLatitudeArcs[side].distanceSq(localPoint.xCoord, localPoint.yCoord,
                                                            localPoint.zCoord - mLatitudeHeights[side]));
      const double cosine = mMeridianDirections[side][0];
      const double sine = mMeridianDirections[side][1];
      best = std::min(best, mMeridianArc.distanceSq(localPoint.xCoord * cosine + localPoint.yCoord * sine, localPoint.zCoord,
                                                    localPoint.yCoord * cosine - localPoint.xCoord * sine));
    }
    return best;
  }

  Vec3 normalAt(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double pointRadius = norm(localPoint);
    if (pointRadius <= kTolerance) {
      return mAxisW * mNormalSign; // ill-defined at the center; return a stable direction
    }
    return (mAxisU * localPoint.xCoord + mAxisV * localPoint.yCoord + mAxisW * localPoint.zCoord) *
           (mNormalSign / pointRadius);
  }

  /// (u, v) = (phi[rad], theta[rad]); gUU vanishes at either pole.
  void parametricMetric(const Vec2& uv, double& gUU, double& gUV, double& gVV) const override
  {
    sphereParametricMetric(mRadius, uv.vCoord, gUU, gUV, gVV);
  }

  /// Divergence-theorem contribution over the (theta, phi) rectangle; a wire trim uses the contour form in (phi, theta).
  double capacityContribution() const override
  {
    if (mHasWireTrim) {
      const double centreU = dot(mCenter, mAxisU);
      const double centreV = dot(mCenter, mAxisV);
      const double centreW = dot(mCenter, mAxisW);
      const double factor = mNormalSign * mRadius * mRadius / 3.;
      return integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phi, double theta) {
        const double sinTheta = std::sin(theta);
        return factor * sinTheta *
               (sinTheta * (centreU * std::sin(phi) - centreV * std::cos(phi)) +
                (centreW * std::cos(theta) + mRadius) * phi);
      });
    }
    const double endPhi = mPhiStart + mPhiSweep;
    const double phiFactor = dot(mCenter, mAxisU) * (std::sin(endPhi) - std::sin(mPhiStart)) -
                             dot(mCenter, mAxisV) * (std::cos(endPhi) - std::cos(mPhiStart));
    const double thetaIntegralSinSq =
      0.5 * ((mThetaMax - std::sin(mThetaMax) * std::cos(mThetaMax)) -
             (mThetaMin - std::sin(mThetaMin) * std::cos(mThetaMin)));
    const double thetaIntegralSinCos =
      0.5 * (std::sin(mThetaMax) * std::sin(mThetaMax) - std::sin(mThetaMin) * std::sin(mThetaMin));
    const double thetaIntegralSin = std::cos(mThetaMin) - std::cos(mThetaMax);
    return mNormalSign * mRadius * mRadius *
           (phiFactor * thetaIntegralSinSq + dot(mCenter, mAxisW) * mPhiSweep * thetaIntegralSinCos +
            mRadius * mPhiSweep * thetaIntegralSin) /
           3.;
  }

  double surfaceArea() const override
  {
    if (mHasWireTrim) { // the area element R^2 sin(theta) dphi dtheta by Green's theorem over the trim
      return std::abs(integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phi, double theta) {
        return mRadius * mRadius * std::sin(theta) * phi;
      }));
    }
    return mRadius * mRadius * mPhiSweep * (mCosThetaMin - mCosThetaMax);
  }

  bool capacityIsExact() const override { return !mHasWireTrim; }

  void conservativeBounds(Vec3& lower, Vec3& upper) const override
  {
    lower.xCoord = std::min(lower.xCoord, mCenter.xCoord - mRadius);
    lower.yCoord = std::min(lower.yCoord, mCenter.yCoord - mRadius);
    lower.zCoord = std::min(lower.zCoord, mCenter.zCoord - mRadius);
    upper.xCoord = std::max(upper.xCoord, mCenter.xCoord + mRadius);
    upper.yCoord = std::max(upper.yCoord, mCenter.yCoord + mRadius);
    upper.zCoord = std::max(upper.zCoord, mCenter.zCoord + mRadius);
  }

  /// Cover boxes: the (theta, phi) window in chunks, where the distance is realised.
  void appendCoverBoxes(std::vector<CoverBox>& boxes) const override
  {
    // a whole turn starts at zero, so a whole sphere keeps the chunks it always had
    const double thetaStart = windowed() ? mThetaMin : 0.;
    const double thetaSpan = windowed() ? mThetaMax - mThetaMin : kPi;
    const bool phiWindow = windowed() && !fullSweep();
    const double phiStart = phiWindow ? mPhiStart : 0.;
    const double phiSpan = phiWindow ? mPhiSweep : kTwoPi;
    const int thetaChunks = coverChunkCount(thetaSpan);
    const int phiChunks = coverChunkCount(phiSpan);
    for (int thetaChunk = 0; thetaChunk < thetaChunks; ++thetaChunk) {
      const double thetaLow = thetaStart + thetaSpan * thetaChunk / thetaChunks;
      const double thetaHigh = thetaStart + thetaSpan * (thetaChunk + 1) / thetaChunks;
      for (int phiChunk = 0; phiChunk < phiChunks; ++phiChunk) {
        const double phiLow = phiStart + phiSpan * phiChunk / phiChunks;
        const double phiHigh = phiStart + phiSpan * (phiChunk + 1) / phiChunks;
        double lower[3] = {};
        double upper[3] = {};
        for (int dimension = 0; dimension < 3; ++dimension) {
          double inPlaneLow = 0.;
          double inPlaneHigh = 0.;
          sinusoidRange(component(mAxisU, dimension), component(mAxisV, dimension), phiLow, phiHigh, inPlaneLow,
                        inPlaneHigh);
          // sin(theta) >= 0 on [0, pi], so the chunk extremes are the theta sinusoid at s's own extremes
          const double axisComponent = component(mAxisW, dimension);
          const double high = sinusoidMaximum(axisComponent, inPlaneHigh, thetaLow, thetaHigh);
          const double low = sinusoidMinimum(axisComponent, inPlaneLow, thetaLow, thetaHigh);
          lower[dimension] = component(mCenter, dimension) + mRadius * low;
          upper[dimension] = component(mCenter, dimension) + mRadius * high;
        }
        boxes.push_back({Vec3{lower[0], lower[1], lower[2]}, Vec3{upper[0], upper[1], upper[2]}});
      }
    }
  }

  int phiSegments() const
  {
    return std::max(1, static_cast<int>(std::lround(kArcSamples * mPhiSweep / kTwoPi)));
  }

  int thetaSegments() const
  {
    return std::max(1, static_cast<int>(std::lround(kArcSamples * (mThetaMax - mThetaMin) / kTwoPi)));
  }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    if (mHasWireTrim) {
      appendCurveTrimMesh(mTrimOuter, mTrimInner, [this](double phi, double theta) { return pointAt(theta, phi); }, vertices, triangles);
      return;
    }
    const int phiSteps = phiSegments();
    const int thetaSteps = thetaSegments();
    const int firstVertexIndex = static_cast<int>(vertices.size());
    for (int thetaStep = 0; thetaStep <= thetaSteps; ++thetaStep) {
      const double theta = mThetaMin + (mThetaMax - mThetaMin) * thetaStep / thetaSteps;
      for (int phiStep = 0; phiStep <= phiSteps; ++phiStep) {
        vertices.push_back(pointAt(theta, mPhiStart + mPhiSweep * phiStep / phiSteps));
      }
    }
    const int rowLength = phiSteps + 1;
    for (int thetaStep = 0; thetaStep < thetaSteps; ++thetaStep) {
      for (int phiStep = 0; phiStep < phiSteps; ++phiStep) {
        const int base = firstVertexIndex + thetaStep * rowLength + phiStep;
        triangles.push_back({base, base + 1, base + rowLength + 1});
        triangles.push_back({base, base + rowLength + 1, base + rowLength});
      }
    }
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    if (mHasWireTrim) {
      // the (phi, theta) -> 3D map is orientation-*reversed* relative to the outward normal
      // (X_phi x X_theta points inward), so the sign is -mNormalSign
      appendCurveTrimEdges(mTrimOuter, mTrimInner, [this](double phi, double theta) { return pointAt(theta, phi); }, -mNormalSign, edges);
      return;
    }
    // boundary of the (theta, phi) rectangle, traversed counter-clockwise for an outer wall;
    // pole rims are degenerate points and full-sweep phi seams cancel, so both are skipped
    auto emitEdge = [&](const Vec3& edgeStart, const Vec3& edgeEnd) {
      if (mNormalSign > 0.) {
        edges.emplace_back(edgeStart, edgeEnd);
      } else {
        edges.emplace_back(edgeEnd, edgeStart);
      }
    };
    const double thetaTolerance = angularTolerance(mRadius);
    const int phiSteps = phiSegments();
    const double endPhi = mPhiStart + mPhiSweep;
    if (mThetaMin > thetaTolerance) {
      for (int step = 0; step < phiSteps; ++step) {
        const double phi = mPhiStart + mPhiSweep * step / phiSteps;
        const double nextPhi = mPhiStart + mPhiSweep * (step + 1) / phiSteps;
        emitEdge(pointAt(mThetaMin, nextPhi), pointAt(mThetaMin, phi)); // -phi at the small-theta rim
      }
    }
    if (mThetaMax < kPi - thetaTolerance) {
      for (int step = 0; step < phiSteps; ++step) {
        const double phi = mPhiStart + mPhiSweep * step / phiSteps;
        const double nextPhi = mPhiStart + mPhiSweep * (step + 1) / phiSteps;
        emitEdge(pointAt(mThetaMax, phi), pointAt(mThetaMax, nextPhi)); // +phi at the large-theta rim
      }
    }
    if (!fullSweep()) {
      const int thetaSteps = thetaSegments();
      for (int step = 0; step < thetaSteps; ++step) {
        const double theta = mThetaMin + (mThetaMax - mThetaMin) * step / thetaSteps;
        const double nextTheta = mThetaMin + (mThetaMax - mThetaMin) * (step + 1) / thetaSteps;
        emitEdge(pointAt(theta, mPhiStart), pointAt(nextTheta, mPhiStart)); // +theta at phiStart
        emitEdge(pointAt(nextTheta, endPhi), pointAt(theta, endPhi));       // -theta at phiEnd
      }
    }
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const override
  {
    if (!mHasWireTrim) {
      return false; // a parametric-rectangle trim carries no per-edge curve to sample
    }
    return sampleTrimCurveOfCurveWires(mTrimOuter, mTrimInner, index, [this](double phi, double theta) { return pointAt(theta, phi); }, count, samples);
  }

  /// (phi, theta): a radian is at most the radius long.
  double trimRepresentationLength() const override
  {
    return mHasWireTrim ? wiresRepresentationTolerance(mTrimOuter, mTrimInner) * mRadius : 0.;
  }
  bool scaleTrimFlatness(double factor) override
  {
    return !mHasWireTrim || scaleWiresFlatness(mTrimOuter, mTrimInner, factor);
  }

 private:
  Vec3 mCenter;
  Vec3 mAxisU;
  Vec3 mAxisV;
  Vec3 mAxisW;
  double mRadius = 0.;
  double mThetaMin = 0.;
  double mThetaMax = kPi;
  double mPhiStart = 0.;
  double mPhiSweep = kTwoPi;
  double mNormalSign = 1.;
  bool mHasWireTrim = false;
  // the window distance's constants, set by prepareWindow
  double mCosThetaMin = 1.;
  double mCosThetaMax = -1.;
  WindowArc mPhiWindow;
  WindowArc mLatitudeArcs[2];
  double mLatitudeHeights[2] = {0., 0.};
  WindowArc mMeridianArc;
  double mMeridianDirections[2][2] = {{1., 0.}, {1., 0.}};

  void prepareWindow()
  {
    mCosThetaMin = std::cos(mThetaMin);
    mCosThetaMax = std::cos(mThetaMax);
    mPhiWindow = WindowArc(1., mPhiStart, mPhiSweep);
    const double latitudes[2] = {mThetaMin, mThetaMax};
    const double meridians[2] = {mPhiStart, mPhiStart + mPhiSweep};
    for (int side = 0; side < 2; ++side) {
      mLatitudeArcs[side] = WindowArc(mRadius * std::sin(latitudes[side]), mPhiStart, mPhiSweep);
      mLatitudeHeights[side] = mRadius * std::cos(latitudes[side]);
      mMeridianDirections[side][0] = std::cos(meridians[side]);
      mMeridianDirections[side][1] = std::sin(meridians[side]);
    }
    mMeridianArc = WindowArc(mRadius, kHalfPi - mThetaMax, mThetaMax - mThetaMin);
  }
  CurveWire mTrimOuter;
  std::vector<CurveWire> mTrimInner;
};

/// A cone whose radius varies linearly with height, trimmed as the cylinder; one radius may be zero (an apex) and slope 0 is a cylinder.
class ConicalBoundedSurface final : public BoundedSurface
{
 public:
  bool initialize(const Vec3& centerPoint, const Vec3& axis, const Vec3& referenceAxisU, double radiusAtMin,
                  double radiusAtMax, double heightMin, double heightMax, double phiStart, double phiSweep,
                  bool innerWall, std::string& errorMessage)
  {
    if (!finite(centerPoint) || !finite(axis) || !finite(referenceAxisU) || !std::isfinite(radiusAtMin) ||
        !std::isfinite(radiusAtMax) || !std::isfinite(heightMin) || !std::isfinite(heightMax) ||
        !std::isfinite(phiStart) || !std::isfinite(phiSweep)) {
      errorMessage = "conical surface parameter is non-finite";
      return false;
    }
    if (radiusAtMin < -kTolerance || radiusAtMax < -kTolerance ||
        std::max(radiusAtMin, radiusAtMax) <= kTolerance) {
      errorMessage = "conical surface needs non-negative radii, at least one positive";
      return false;
    }
    if (heightMax - heightMin <= kTolerance) {
      errorMessage = "conical surface needs a positive height range";
      return false;
    }
    if (phiSweep <= kTolerance || phiSweep > kTwoPi + kTolerance) {
      errorMessage = "conical surface needs an angular sweep in (0, 2pi]";
      return false;
    }
    if (!CylindricalBoundedSurface::makeFrame(axis, referenceAxisU, mAxisU, mAxisV, mAxisW, errorMessage)) {
      return false;
    }

    mCenter = centerPoint;
    mHeightMin = heightMin;
    mHeightMax = heightMax;
    mSlope = (radiusAtMax - radiusAtMin) / (heightMax - heightMin);
    mRadius0 = radiusAtMin - mSlope * heightMin; // radius at h = 0 of the linear law
    mPhiStart = phiStart;
    mPhiSweep = std::min(phiSweep, kTwoPi);
    mNormalSign = innerWall ? -1. : 1.;
    mPhiTolerance = angularTolerance(meanRadius());
    return true;
  }

  /// Wire-trimmed overload: the scalar radii pin r(h); the wires in the (phi[rad], h[cm]) domain decide containment.
  bool initialize(const Vec3& centerPoint, const Vec3& axis, const Vec3& referenceAxisU, double radiusAtMin,
                  double radiusAtMax, double heightMin, double heightMax, double phiStart, double phiSweep,
                  bool innerWall, const std::vector<Curve2D>& outerTrim,
                  const std::vector<std::vector<Curve2D>>& innerTrims, std::string& errorMessage,
                  double joinTolerance = kWireJoinTolerance)
  {
    if (!initialize(centerPoint, axis, referenceAxisU, radiusAtMin, radiusAtMax, heightMin, heightMax, phiStart,
                    phiSweep, innerWall, errorMessage)) {
      return false;
    }
    Vec2 lower, upper;
    if (!buildCurveTrim(outerTrim, innerTrims, mTrimOuter, mTrimInner, lower, upper, errorMessage,
                        parametricMetricOf(*this), joinTolerance)) {
      return false;
    }
    mPhiStart = lower.uCoord;
    mPhiSweep = std::min(kTwoPi, upper.uCoord - lower.uCoord);
    mHeightMin = lower.vCoord;
    mHeightMax = upper.vCoord;
    mPhiTolerance = angularTolerance(meanRadius());
    mHasWireTrim = true;
    return true;
  }

  bool hasWireTrim() const { return mHasWireTrim; }

  /// True if the (phi, h) point lies in the trim wire (phi unwrapped into the wire window).
  bool pointInTrim(double phi, double height, bool* boundary = nullptr, bool* outsideTrim = nullptr) const
  {
    const double uCoord = unwrapAngleInto(phi, mPhiStart, mPhiStart + mPhiSweep);
    return curveTrimContains(mTrimOuter, mTrimInner, {uCoord, height}, boundary, parametricMetricOf(*this),
                             mBoundaryTolerance, outsideTrim);
  }

  bool fullSweep() const { return mPhiSweep >= kTwoPi - kTolerance; }

  double radiusAt(double height) const { return mRadius0 + mSlope * height; }

  double meanRadius() const { return 0.5 * (radiusAt(mHeightMin) + radiusAt(mHeightMax)); }

  Vec3 toLocal(const Vec3& point) const
  {
    const Vec3 relativePoint = point - mCenter;
    return {dot(relativePoint, mAxisU), dot(relativePoint, mAxisV), dot(relativePoint, mAxisW)};
  }

  bool heightInRange(double height) const
  {
    return height >= mHeightMin - kTolerance && height <= mHeightMax + kTolerance;
  }

  bool phiInSweep(double phi) const
  {
    return angleInSweepRange(phi, mPhiStart, mPhiSweep, mPhiTolerance);
  }

  /// The window accepts to kTolerance; \a outsideTrim reports a point outside it but within the boundary tolerance.
  [[gnu::always_inline]] bool inWindow(double phi, double height, bool* boundary = nullptr,
                                       bool* outsideTrim = nullptr) const
  {
    return acceptWindow(windowCoordinate(height, mHeightMin, mHeightMax, kTolerance, mBoundaryTolerance),
                        sweepCoordinate(phi, mPhiStart, mPhiSweep, mPhiTolerance, mPhiTolerance * boundaryScale()),
                        boundary, outsideTrim);
  }

  Vec3 pointAt(double phi, double height) const
  {
    return mCenter + mAxisW * height + (mAxisU * std::cos(phi) + mAxisV * std::sin(phi)) * radiusAt(height);
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double surfaceRadius = radiusAt(localPoint.zCoord);
    const double radialDistance = std::hypot(localPoint.xCoord, localPoint.yCoord);
    // |rho - r(h)| overestimates the true surface distance by sqrt(1 + slope^2)
    if (std::abs(radialDistance - surfaceRadius) > kTolerance * std::sqrt(1. + mSlope * mSlope)) {
      return false;
    }
    if (radialDistance <= kTolerance) {
      return !mHasWireTrim && heightInRange(localPoint.zCoord); // phi is undefined near the apex
    }
    const double phi = std::atan2(localPoint.yCoord, localPoint.xCoord);
    if (mHasWireTrim) {
      return pointInTrim(phi, localPoint.zCoord);
    }
    return inWindow(phi, localPoint.zCoord);
  }

  void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance,
                           double maxDistance, std::vector<RayHit>& hits) const override
  {
    const Vec3 localOrigin = toLocal(rayOrigin);
    const Vec3 localDirection{dot(rayDirection, mAxisU), dot(rayDirection, mAxisV), dot(rayDirection, mAxisW)};

    // (ox + t dx)^2 + (oy + t dy)^2 = (radius0 + slope * (oz + t dz))^2
    const double surfaceRadiusAtOrigin = mRadius0 + mSlope * localOrigin.zCoord;
    const double quadraticA = localDirection.xCoord * localDirection.xCoord +
                              localDirection.yCoord * localDirection.yCoord -
                              mSlope * mSlope * localDirection.zCoord * localDirection.zCoord;
    const double quadraticB = 2. * (localOrigin.xCoord * localDirection.xCoord +
                                    localOrigin.yCoord * localDirection.yCoord -
                                    mSlope * localDirection.zCoord * surfaceRadiusAtOrigin);
    const double quadraticC = localOrigin.xCoord * localOrigin.xCoord +
                              localOrigin.yCoord * localOrigin.yCoord -
                              surfaceRadiusAtOrigin * surfaceRadiusAtOrigin;

    std::array<double, 2> candidates{};
    int candidateCount = 0;
    if (std::abs(quadraticA) <= kToleranceSq) {
      if (std::abs(quadraticB) <= kToleranceSq) {
        return; // ray runs along the cone surface or its asymptote: no transversal crossing
      }
      candidates[candidateCount++] = -quadraticC / quadraticB;
    } else {
      double discriminant = quadraticB * quadraticB - 4. * quadraticA * quadraticC;
      if (std::abs(discriminant) <= kDiscriminantCancellation * quadraticB * quadraticB) {
        // near the axis B^2 and 4AC agree to most digits; the same discriminant without the cancellation
        discriminant = nearAxisDiscriminant(localOrigin, localDirection, surfaceRadiusAtOrigin);
      }
      if (discriminant <= 0.) {
        // a direction inside the opening (A < 0) always crosses, so no roots means the apex to rounding; else a graze
        if (quadraticA < 0.) {
          appendApexCrossing(-0.5 * quadraticB / quadraticA, localOrigin, localDirection, minDistance, maxDistance,
                             hits);
        }
        return;
      }
      // the stable pair q / a and c / q: a is near zero for a ray nearly parallel to a generator
      const double halfQ = -0.5 * (quadraticB + std::copysign(std::sqrt(discriminant), quadraticB));
      const double firstRoot = halfQ / quadraticA;
      const double secondRoot = quadraticC / halfQ;
      // a root on the mirror nappe is no crossing, so it cannot pair with a real one into a tangency
      const auto onRealNappe = [&](double t) {
        return radiusAt(localOrigin.zCoord + t * localDirection.zCoord) >= -kTolerance;
      };
      bool firstReal = onRealNappe(firstRoot);
      bool secondReal = onRealNappe(secondRoot);
      if (firstReal && secondReal && sameIntersection(firstRoot, secondRoot)) {
        if (quadraticA >= 0.) {
          return; // tangential graze, also through the apex from outside the cone's opening
        }
        // through the apex from inside the opening: from one nappe's inside to the other's, a crossing at the apex
        appendApexCrossing(0.5 * (firstRoot + secondRoot), localOrigin, localDirection, minDistance, maxDistance, hits);
        return;
      }
      if (quadraticA < 0. && firstReal && secondReal) {
        // inside the opening one root is on each nappe; near the apex both pass the tolerance, so keep the real one
        const double firstRadius = radiusAt(localOrigin.zCoord + firstRoot * localDirection.zCoord);
        const double secondRadius = radiusAt(localOrigin.zCoord + secondRoot * localDirection.zCoord);
        (firstRadius >= secondRadius ? secondReal : firstReal) = false;
      }
      if (firstReal) {
        candidates[candidateCount++] = firstRoot;
      }
      if (secondReal) {
        candidates[candidateCount++] = secondRoot;
      }
      if (candidateCount == 2 && candidates[1] < candidates[0]) {
        std::swap(candidates[0], candidates[1]);
      }
    }

    for (int candidateIndex = 0; candidateIndex < candidateCount; ++candidateIndex) {
      const double candidate = candidates[candidateIndex];
      if (candidate < minDistance || candidate > maxDistance) {
        continue;
      }
      const double hitHeight = localOrigin.zCoord + candidate * localDirection.zCoord;
      const double hitSurfaceRadius = radiusAt(hitHeight);
      if (hitSurfaceRadius < -kTolerance) {
        continue; // mirror nappe of the infinite cone
      }
      const double hitU = localOrigin.xCoord + candidate * localDirection.xCoord;
      const double hitV = localOrigin.yCoord + candidate * localDirection.yCoord;
      const double radialDistance = std::hypot(hitU, hitV);
      if (radialDistance <= kTolerance) {
        // the apex: a crossing for a direction inside the opening, else a touch; the wall normal is undefined there
        if (quadraticA < 0.) {
          appendApexCrossing(candidate, localOrigin, localDirection, minDistance, maxDistance, hits);
        }
        continue;
      }
      const double hitPhi = std::atan2(hitV, hitU);
      bool onTrimBoundary = false;
      bool outsideTrim = false;
      const bool accepted = mHasWireTrim ? pointInTrim(hitPhi, hitHeight, &onTrimBoundary, &outsideTrim)
                                         : inWindow(hitPhi, hitHeight, &onTrimBoundary, &outsideTrim);
      if (!accepted && !outsideTrim) {
        continue;
      }
      const double normalScale = mNormalSign / std::sqrt(1. + mSlope * mSlope);
      const Vec3 hitNormal =
        (mAxisU * (hitU / radialDistance) + mAxisV * (hitV / radialDistance) - mAxisW * mSlope) * normalScale;
      hits.push_back({candidate, hitNormal, onTrimBoundary || outsideTrim, outsideTrim});
    }
  }

  /// Below this fraction of B^2 the cone's discriminant has lost its digits to cancellation.
  static constexpr double kDiscriminantCancellation = 1.e-6;

  /// The cone quadratic's discriminant B^2 - 4AC in a form without cancellation near the axis:
  /// 4 [(s dz rho^2 - r (o.d))^2 + (o x d)^2 (r^2 - rho^2)] / rho^2, with r the cone radius at the origin's height.
  double nearAxisDiscriminant(const Vec3& origin, const Vec3& direction, double radiusAtOrigin) const
  {
    const double rhoSq = origin.xCoord * origin.xCoord + origin.yCoord * origin.yCoord;
    const double transverseSq = direction.xCoord * direction.xCoord + direction.yCoord * direction.yCoord;
    if (rhoSq == 0.) {
      return 4. * radiusAtOrigin * radiusAtOrigin * transverseSq;
    }
    const double along = origin.xCoord * direction.xCoord + origin.yCoord * direction.yCoord;
    const double across = origin.xCoord * direction.yCoord - origin.yCoord * direction.xCoord;
    const double first = mSlope * direction.zCoord * rhoSq - radiusAtOrigin * along;
    return 4. * (first * first + across * across * (radiusAtOrigin * radiusAtOrigin - rhoSq)) / rhoSq;
  }

  /// A crossing at the apex, at \a distance: its normal is the axial part of the cone's normal there.
  void appendApexCrossing(double distance, const Vec3& origin, const Vec3& direction, double minDistance,
                          double maxDistance, std::vector<RayHit>& hits) const
  {
    const double height = origin.zCoord + distance * direction.zCoord;
    if (distance < minDistance || distance > maxDistance || mHasWireTrim || !heightInRange(height)) {
      return;
    }
    // phi is undefined at the apex, so on a partial window the hit is on the trim's boundary
    const Vec3 normal = mAxisW * (mSlope > 0. ? -mNormalSign : mNormalSign);
    hits.push_back({distance, normal, !fullSweep(), false});
  }

  /// Distance to the patch: exact for the parametric rectangle, a lower bound for a wire trim.
  double distanceSqToPatch(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double radialDistance = std::hypot(localPoint.xCoord, localPoint.yCoord);
    if (radialDistance <= kTolerance || phiInSweep(std::atan2(localPoint.yCoord, localPoint.xCoord))) {
      return pointSegmentDistanceSq(Vec2{radialDistance, localPoint.zCoord},
                                    Vec2{radiusAt(mHeightMin), mHeightMin}, Vec2{radiusAt(mHeightMax), mHeightMax});
    }
    const double endPhi = mPhiStart + mPhiSweep;
    const double distanceToStartSeam =
      pointSegmentDistanceSq(point, pointAt(mPhiStart, mHeightMin), pointAt(mPhiStart, mHeightMax));
    const double distanceToEndSeam =
      pointSegmentDistanceSq(point, pointAt(endPhi, mHeightMin), pointAt(endPhi, mHeightMax));
    return std::min(distanceToStartSeam, distanceToEndSeam);
  }

  Vec3 normalAt(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double radialDistance = std::hypot(localPoint.xCoord, localPoint.yCoord);
    const double normalScale = mNormalSign / std::sqrt(1. + mSlope * mSlope);
    if (radialDistance <= kTolerance) {
      return (mAxisU - mAxisW * mSlope) * normalScale; // ill-defined on the axis; stable fallback
    }
    return (mAxisU * (localPoint.xCoord / radialDistance) + mAxisV * (localPoint.yCoord / radialDistance) -
            mAxisW * mSlope) *
           normalScale;
  }

  /// (u, v) = (phi[rad], h[cm]): the azimuthal scale is the local radius, and a step in h spans sqrt(1 + slope^2).
  void parametricMetric(const Vec2& uv, double& gUU, double& gUV, double& gVV) const override
  {
    coneParametricMetric(radiusAt(uv.vCoord), mSlope, gUU, gUV, gVV);
  }

  /// Divergence-theorem contribution over the (phi, h) rectangle; a wire trim uses the contour form, as for the cylinder.
  double capacityContribution() const override
  {
    if (mHasWireTrim) {
      const double centreU = dot(mCenter, mAxisU);
      const double centreV = dot(mCenter, mAxisV);
      const double centreW = dot(mCenter, mAxisW);
      return integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phi, double height) {
        const double localRadius = radiusAt(height);
        return mNormalSign / 3. * localRadius *
               (centreU * std::sin(phi) - centreV * std::cos(phi) +
                (localRadius - mSlope * (centreW + height)) * phi);
      });
    }
    const double endPhi = mPhiStart + mPhiSweep;
    const double phiFactor = dot(mCenter, mAxisU) * (std::sin(endPhi) - std::sin(mPhiStart)) -
                             dot(mCenter, mAxisV) * (std::cos(endPhi) - std::cos(mPhiStart));
    const double radiusIntegral = mRadius0 * (mHeightMax - mHeightMin) +
                                  0.5 * mSlope * (mHeightMax * mHeightMax - mHeightMin * mHeightMin);
    return mNormalSign * radiusIntegral *
           (phiFactor + (mRadius0 - mSlope * dot(mCenter, mAxisW)) * mPhiSweep) / 3.;
  }

  double surfaceArea() const override
  {
    const double slant = std::sqrt(1. + mSlope * mSlope);
    if (mHasWireTrim) { // the area element r(h) sqrt(1 + slope^2) dphi dh by Green's theorem over the trim
      return std::abs(integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phi, double height) {
        return phi * (mRadius0 + mSlope * height) * slant;
      }));
    }
    const double radialIntegral = mRadius0 * (mHeightMax - mHeightMin) +
                                  0.5 * mSlope * (mHeightMax * mHeightMax - mHeightMin * mHeightMin);
    return mPhiSweep * slant * radialIntegral;
  }

  bool capacityIsExact() const override { return !mHasWireTrim; }

  void conservativeBounds(Vec3& lower, Vec3& upper) const override
  {
    for (const double height : {mHeightMin, mHeightMax}) {
      const Vec3 rimCenter = mCenter + mAxisW * height;
      const double rimRadius = std::max(0., radiusAt(height));
      for (int dimension = 0; dimension < 3; ++dimension) {
        const double radialExtent =
          rimRadius * std::hypot(component(mAxisU, dimension), component(mAxisV, dimension));
        const double centerValue = component(rimCenter, dimension);
        if (dimension == 0) {
          lower.xCoord = std::min(lower.xCoord, centerValue - radialExtent);
          upper.xCoord = std::max(upper.xCoord, centerValue + radialExtent);
        } else if (dimension == 1) {
          lower.yCoord = std::min(lower.yCoord, centerValue - radialExtent);
          upper.yCoord = std::max(upper.yCoord, centerValue + radialExtent);
        } else {
          lower.zCoord = std::min(lower.zCoord, centerValue - radialExtent);
          upper.zCoord = std::max(upper.zCoord, centerValue + radialExtent);
        }
      }
    }
  }

  /// Cover boxes: as for the cylinder, with the rim radii from the linear radius law.
  void appendCoverBoxes(std::vector<CoverBox>& boxes) const override
  {
    appendArcBandCoverBoxes(mCenter, mAxisU, mAxisV, mAxisW, mPhiStart, mPhiSweep, mHeightMin, mHeightMax,
                            std::max(0., radiusAt(mHeightMin)), std::max(0., radiusAt(mHeightMax)), boxes);
  }

  int rimSegments() const
  {
    return std::max(1, static_cast<int>(std::lround(kArcSamples * mPhiSweep / kTwoPi)));
  }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    if (mHasWireTrim) {
      appendCurveTrimMesh(mTrimOuter, mTrimInner, [this](double phi, double height) { return pointAt(phi, height); }, vertices, triangles);
      return;
    }
    const int segments = rimSegments();
    const int firstVertexIndex = static_cast<int>(vertices.size());
    for (int step = 0; step <= segments; ++step) {
      const double phi = mPhiStart + mPhiSweep * step / segments;
      vertices.push_back(pointAt(phi, mHeightMin));
      vertices.push_back(pointAt(phi, mHeightMax));
    }
    for (int step = 0; step < segments; ++step) {
      const int base = firstVertexIndex + 2 * step;
      // skip triangles that collapse at an apex rim
      if (radiusAt(mHeightMin) > kTolerance) {
        triangles.push_back({base, base + 2, base + 3});
      }
      if (radiusAt(mHeightMax) > kTolerance) {
        triangles.push_back({base, base + 3, base + 1});
      }
    }
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    if (mHasWireTrim) {
      // the (phi, h) -> 3D map is orientation-consistent with the outward normal (as for the
      // cylinder), so the sign is just mNormalSign
      appendCurveTrimEdges(mTrimOuter, mTrimInner, [this](double phi, double height) { return pointAt(phi, height); }, mNormalSign, edges);
      return;
    }
    // same boundary orientation as the cylinder; an apex rim degenerates to a point and is
    // skipped so an apex cone closes against just one cap
    const int segments = rimSegments();
    auto emitEdge = [&](const Vec3& edgeStart, const Vec3& edgeEnd) {
      if (mNormalSign > 0.) {
        edges.emplace_back(edgeStart, edgeEnd);
      } else {
        edges.emplace_back(edgeEnd, edgeStart);
      }
    };
    for (int step = 0; step < segments; ++step) {
      const double phi = mPhiStart + mPhiSweep * step / segments;
      const double nextPhi = mPhiStart + mPhiSweep * (step + 1) / segments;
      if (radiusAt(mHeightMin) > kTolerance) {
        emitEdge(pointAt(phi, mHeightMin), pointAt(nextPhi, mHeightMin));
      }
      if (radiusAt(mHeightMax) > kTolerance) {
        emitEdge(pointAt(nextPhi, mHeightMax), pointAt(phi, mHeightMax));
      }
    }
    if (!fullSweep()) {
      const double endPhi = mPhiStart + mPhiSweep;
      emitEdge(pointAt(endPhi, mHeightMin), pointAt(endPhi, mHeightMax));
      emitEdge(pointAt(mPhiStart, mHeightMax), pointAt(mPhiStart, mHeightMin));
    }
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const override
  {
    if (!mHasWireTrim) {
      return false; // a parametric-rectangle trim carries no per-edge curve to sample
    }
    return sampleTrimCurveOfCurveWires(mTrimOuter, mTrimInner, index, [this](double phi, double height) { return pointAt(phi, height); }, count, samples);
  }

  /// (phi, height): a radian is at most the largest radius long, a unit of height sqrt(1 + slope^2).
  double trimRepresentationLength() const override
  {
    if (!mHasWireTrim) {
      return 0.;
    }
    const double scale = std::max({std::sqrt(1. + mSlope * mSlope), std::abs(radiusAt(mHeightMin)),
                                   std::abs(radiusAt(mHeightMax))});
    return wiresRepresentationTolerance(mTrimOuter, mTrimInner) * scale;
  }
  bool scaleTrimFlatness(double factor) override
  {
    return !mHasWireTrim || scaleWiresFlatness(mTrimOuter, mTrimInner, factor);
  }

 private:
  Vec3 mCenter;
  Vec3 mAxisU;
  Vec3 mAxisV;
  Vec3 mAxisW;
  double mRadius0 = 0.;
  double mSlope = 0.;
  double mHeightMin = 0.;
  double mHeightMax = 0.;
  double mPhiStart = 0.;
  double mPhiSweep = kTwoPi;
  double mPhiTolerance = 0.; ///< angularTolerance of the mean radius of the final window
  double mNormalSign = 1.;
  bool mHasWireTrim = false;
  CurveWire mTrimOuter;
  std::vector<CurveWire> mTrimInner;
};

/// A torus of major radius R and minor radius r, trimmed to a (phiRing, phiTube) rectangle or by curve wires;
/// X(u, v) = centre + (U cos u + V sin u)(R + r cos v) + W r sin v, orientation-consistent with the outward normal.
class TorusBoundedSurface final : public BoundedSurface
{
 public:
  bool initialize(const Vec3& centerPoint, const Vec3& axis, const Vec3& referenceAxisU, double majorRadius,
                  double minorRadius, double phiStart, double phiSweep, double tubeStart, double tubeSweep,
                  bool innerWall, std::string& errorMessage)
  {
    if (!finite(centerPoint) || !finite(axis) || !finite(referenceAxisU) || !std::isfinite(majorRadius) ||
        !std::isfinite(minorRadius) || !std::isfinite(phiStart) || !std::isfinite(phiSweep) ||
        !std::isfinite(tubeStart) || !std::isfinite(tubeSweep)) {
      errorMessage = "toroidal surface parameter is non-finite";
      return false;
    }
    if (majorRadius <= kTolerance || minorRadius <= kTolerance) {
      errorMessage = "toroidal surface needs positive major and minor radii";
      return false;
    }
    if (majorRadius < minorRadius - 0.5 * kTolerance) {
      errorMessage = "toroidal surface is a spindle torus (major radius below minor radius), whose safety is not supported";
      return false;
    }
    if (phiSweep <= kTolerance || phiSweep > kTwoPi + kTolerance) {
      errorMessage = "toroidal surface needs a ring sweep in (0, 2pi]";
      return false;
    }
    if (tubeSweep <= kTolerance || tubeSweep > kTwoPi + kTolerance) {
      errorMessage = "toroidal surface needs a tube sweep in (0, 2pi]";
      return false;
    }
    if (!CylindricalBoundedSurface::makeFrame(axis, referenceAxisU, mAxisU, mAxisV, mAxisW, errorMessage)) {
      return false;
    }

    mCenter = centerPoint;
    mMajorRadius = majorRadius;
    mMinorRadius = minorRadius;
    mRingTolerance = angularTolerance(mMajorRadius);
    mTubeTolerance = angularTolerance(mMinorRadius);
    mPhiStart = phiStart;
    mPhiSweep = std::min(phiSweep, kTwoPi);
    mTubeStart = tubeStart;
    mTubeSweep = std::min(tubeSweep, kTwoPi);
    mNormalSign = innerWall ? -1. : 1.;
    prepareWindow();
    return true;
  }

  /// Wire-trimmed overload: the wires in the (phiRing, phiTube) domain decide containment; a trim wrapping a full turn is refused.
  bool initialize(const Vec3& centerPoint, const Vec3& axis, const Vec3& referenceAxisU, double majorRadius,
                  double minorRadius, double phiStart, double phiSweep, double tubeStart, double tubeSweep,
                  bool innerWall, const std::vector<Curve2D>& outerTrim,
                  const std::vector<std::vector<Curve2D>>& innerTrims, std::string& errorMessage,
                  double joinTolerance = kWireJoinTolerance)
  {
    if (!initialize(centerPoint, axis, referenceAxisU, majorRadius, minorRadius, phiStart, phiSweep, tubeStart,
                    tubeSweep, innerWall, errorMessage)) {
      return false;
    }
    Vec2 lower, upper;
    if (!buildCurveTrim(outerTrim, innerTrims, mTrimOuter, mTrimInner, lower, upper, errorMessage,
                        parametricMetricOf(*this), joinTolerance)) {
      return false;
    }
    if (upper.vCoord - lower.vCoord > kTwoPi + kTolerance) {
      errorMessage = "toroidal trim wire spans more than a full turn in the tube angle";
      return false;
    }
    mPhiStart = lower.uCoord;
    mPhiSweep = std::min(kTwoPi, upper.uCoord - lower.uCoord);
    mTubeStart = lower.vCoord;
    mTubeSweep = std::min(kTwoPi, upper.vCoord - lower.vCoord);
    mHasWireTrim = true;
    prepareWindow();
    return true;
  }

  bool hasWireTrim() const { return mHasWireTrim; }

  /// Whether (phiRing, phiTube) lies in the trim wire, both angles unwrapped into their windows.
  bool pointInTrim(double phiRing, double phiTube, bool* boundary = nullptr, bool* outsideTrim = nullptr) const
  {
    const double uCoord = unwrapAngleInto(phiRing, mPhiStart, mPhiStart + mPhiSweep);
    const double vCoord = unwrapAngleInto(phiTube, mTubeStart, mTubeStart + mTubeSweep);
    return curveTrimContains(mTrimOuter, mTrimInner, {uCoord, vCoord}, boundary, parametricMetricOf(*this),
                             mBoundaryTolerance, outsideTrim);
  }

  bool fullRingSweep() const { return mPhiSweep >= kTwoPi - kTolerance; }
  bool fullTubeSweep() const { return mTubeSweep >= kTwoPi - kTolerance; }

  Vec3 toLocal(const Vec3& point) const
  {
    const Vec3 relativePoint = point - mCenter;
    return {dot(relativePoint, mAxisU), dot(relativePoint, mAxisV), dot(relativePoint, mAxisW)};
  }

  bool ringInSweep(double phiRing) const
  {
    return angleInSweepRange(phiRing, mPhiStart, mPhiSweep, mRingTolerance);
  }

  bool tubeInSweep(double phiTube) const
  {
    return angleInSweepRange(phiTube, mTubeStart, mTubeSweep, mTubeTolerance);
  }

  /// The window accepts to kTolerance; \a outsideTrim reports a point outside it but within the boundary tolerance.
  [[gnu::always_inline]] bool inWindow(double phiRing, double phiTube, bool* boundary = nullptr,
                                       bool* outsideTrim = nullptr) const
  {
    const double scale = boundaryScale();
    return acceptWindow(sweepCoordinate(phiRing, mPhiStart, mPhiSweep, mRingTolerance, mRingTolerance * scale),
                        sweepCoordinate(phiTube, mTubeStart, mTubeSweep, mTubeTolerance, mTubeTolerance * scale),
                        boundary, outsideTrim);
  }

  Vec3 pointAt(double phiRing, double phiTube) const
  {
    const double ringRadius = mMajorRadius + mMinorRadius * std::cos(phiTube);
    return mCenter + (mAxisU * std::cos(phiRing) + mAxisV * std::sin(phiRing)) * ringRadius +
           mAxisW * (mMinorRadius * std::sin(phiTube));
  }

  /// Unit outward normal (pointing away from the tube spine) from a local surface point.
  Vec3 localNormal(const Vec3& localPoint) const
  {
    const double rho = std::hypot(localPoint.xCoord, localPoint.yCoord);
    if (rho <= kTolerance) {
      return mAxisW * (localPoint.zCoord >= 0. ? mNormalSign : -mNormalSign);
    }
    const double radialFactor = (rho - mMajorRadius) / rho;
    Vec3 normal{radialFactor * localPoint.xCoord, radialFactor * localPoint.yCoord, localPoint.zCoord};
    const double length = norm(normal);
    if (length <= kTolerance) {
      return mAxisU * mNormalSign;
    }
    return (mAxisU * normal.xCoord + mAxisV * normal.yCoord + mAxisW * normal.zCoord) * (mNormalSign / length);
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double rho = std::hypot(localPoint.xCoord, localPoint.yCoord);
    const double meridianDistance = std::hypot(rho - mMajorRadius, localPoint.zCoord) - mMinorRadius;
    if (std::abs(meridianDistance) > kTolerance) {
      return false;
    }
    const double phiTube = std::atan2(localPoint.zCoord, rho - mMajorRadius);
    if (rho <= kTolerance) {
      return false; // on the axis phiRing is undefined (only reachable on a horn/spindle torus)
    }
    const double phiRing = std::atan2(localPoint.yCoord, localPoint.xCoord);
    if (mHasWireTrim) {
      return pointInTrim(phiRing, phiTube);
    }
    return inWindow(phiRing, phiTube);
  }

  void appendIntersections(const Vec3& rayOrigin, const Vec3& rayDirection, double minDistance,
                           double maxDistance, std::vector<RayHit>& hits) const override
  {
    const Vec3 localOrigin = toLocal(rayOrigin);
    const Vec3 localDirection{dot(rayDirection, mAxisU), dot(rayDirection, mAxisV), dot(rayDirection, mAxisW)};

    // Torus implicit form (local): (|X|^2 + R^2 - r^2)^2 = 4 R^2 (x^2 + y^2). Substituting the ray
    // X = O + t D gives a quartic in t whose leading coefficient is |D|^4 > 0.
    const double dirDotDir = normSq(localDirection);
    if (dirDotDir <= kToleranceSq) {
      return; // degenerate direction
    }
    // from far away, solve from the entry into the torus's bounding sphere: the quartic loses digits with |O|^4
    double shift = 0.;
    Vec3 nearOrigin = localOrigin;
    double originDotOrigin = normSq(localOrigin);
    const double bound = mMajorRadius + mMinorRadius;
    if (originDotOrigin > 4. * bound * bound) {
      const double reach = bound * (1. + 1e-9) + kTolerance;
      const double along = dot(localOrigin, localDirection) / dirDotDir;
      const double offAxisSq = normSq(localOrigin - localDirection * along) * dirDotDir;
      if (offAxisSq > reach * reach * dirDotDir) {
        return; // the ray passes outside the bounding sphere
      }
      shift = std::max(0., -along - std::sqrt(reach * reach * dirDotDir - offAxisSq) / dirDotDir);
      if (shift > maxDistance) {
        return; // the sphere is entered beyond the bound
      }
      nearOrigin = localOrigin + localDirection * shift;
      originDotOrigin = normSq(nearOrigin);
    }
    const double originDotDir = dot(nearOrigin, localDirection);
    const double constantK = mMajorRadius * mMajorRadius - mMinorRadius * mMinorRadius;
    const double transverseE = localDirection.xCoord * localDirection.xCoord +
                               localDirection.yCoord * localDirection.yCoord;
    const double transverseF = nearOrigin.xCoord * localDirection.xCoord +
                               nearOrigin.yCoord * localDirection.yCoord;
    const double transverseG = nearOrigin.xCoord * nearOrigin.xCoord +
                               nearOrigin.yCoord * nearOrigin.yCoord;
    const double fourRSquared = 4. * mMajorRadius * mMajorRadius;

    const double coeff4 = dirDotDir * dirDotDir;
    const double coeff3 = 4. * dirDotDir * originDotDir;
    const double coeff2 =
      4. * originDotDir * originDotDir + 2. * dirDotDir * (originDotOrigin + constantK) - fourRSquared * transverseE;
    const double coeff1 = 4. * originDotDir * (originDotOrigin + constantK) - 2. * fourRSquared * transverseF;
    const double coeff0 = (originDotOrigin + constantK) * (originDotOrigin + constantK) - fourRSquared * transverseG;

    QuarticRoots candidates = solveQuarticReal(coeff4, coeff3, coeff2, coeff1, coeff0);
    if (candidates.empty()) {
      return;
    }
    for (double& root : candidates) {
      root += shift;
    }
    sortFew(candidates.begin(), candidates.count);

    // an even-sized cluster of near-equal roots is a tangency and is dropped; an odd one is one crossing at its mean
    size_t rootIndex = 0;
    while (rootIndex < candidates.size()) {
      size_t clusterEnd = rootIndex + 1;
      double clusterSum = candidates[rootIndex];
      while (clusterEnd < candidates.size() && sameIntersection(candidates[clusterEnd], candidates[clusterEnd - 1])) {
        clusterSum += candidates[clusterEnd];
        ++clusterEnd;
      }
      const size_t clusterSize = clusterEnd - rootIndex;
      rootIndex = clusterEnd;
      if ((clusterSize & 1u) == 0u) {
        continue; // tangential graze
      }
      const double candidate = clusterSum / static_cast<double>(clusterSize);
      if (candidate < minDistance || candidate > maxDistance) {
        continue;
      }
      const Vec3 localHit = toLocal(rayOrigin + rayDirection * candidate);
      const double rho = std::hypot(localHit.xCoord, localHit.yCoord);
      if (rho <= kTolerance) {
        continue;
      }
      const double phiTube = std::atan2(localHit.zCoord, rho - mMajorRadius);
      const double phiRing = std::atan2(localHit.yCoord, localHit.xCoord);
      bool onTrimBoundary = false;
      bool outsideTrim = false;
      const bool accepted = mHasWireTrim ? pointInTrim(phiRing, phiTube, &onTrimBoundary, &outsideTrim)
                                         : inWindow(phiRing, phiTube, &onTrimBoundary, &outsideTrim);
      if (!accepted && !outsideTrim) {
        continue;
      }
      hits.push_back({candidate, localNormal(localHit), onTrimBoundary || outsideTrim, outsideTrim});
    }
  }

  /// Distance to the patch: exact for the full torus by the meridian distance, a lower bound for a trimmed patch.
  /// True unless the torus is whole, or a spindle or horn torus: those keep the whole-torus distance and cover.
  bool windowed() const { return mMajorRadius > mMinorRadius && !(fullRingSweep() && fullTubeSweep()); }

  /// Distance to the patch: exact for the (ring, tube) window, a lower bound for a wire trim.
  double distanceSqToPatch(const Vec3& point) const override
  {
    const Vec3 localPoint = toLocal(point);
    const double rho = std::hypot(localPoint.xCoord, localPoint.yCoord);
    if (!windowed()) {
      const double meridianDistance = std::hypot(rho - mMajorRadius, localPoint.zCoord) - mMinorRadius;
      return meridianDistance * meridianDistance;
    }
    double best = std::numeric_limits<double>::infinity();
    // inside: the near and far tube points of the meridians through the point's azimuth and its opposite
    for (int side = 0; side < 2; ++side) {
      const double sign = side == 0 ? 1. : -1.;
      if (!mRingWindow.spans(sign * localPoint.xCoord, sign * localPoint.yCoord)) {
        continue;
      }
      const double radial = sign * rho - mMajorRadius;
      const double spineDistance = std::hypot(radial, localPoint.zCoord);
      if (mTubeWindow.spans(radial, localPoint.zCoord)) {
        best = std::min(best, (spineDistance - mMinorRadius) * (spineDistance - mMinorRadius));
      }
      if (mTubeWindow.spans(-radial, -localPoint.zCoord)) {
        best = std::min(best, (spineDistance + mMinorRadius) * (spineDistance + mMinorRadius));
      }
    }
    // the boundary: two ring arcs at fixed tube angle and two tube arcs in their meridian planes
    for (int side = 0; side < 2; ++side) {
      best = std::min(best, mRingArcs[side].distanceSq(localPoint.xCoord, localPoint.yCoord,
                                                        localPoint.zCoord - mRingArcHeights[side]));
      const double cosine = mRingEndDirections[side][0];
      const double sine = mRingEndDirections[side][1];
      best = std::min(best, mTubeArc.distanceSq(localPoint.xCoord * cosine + localPoint.yCoord * sine - mMajorRadius,
                                                localPoint.zCoord, localPoint.yCoord * cosine - localPoint.xCoord * sine));
    }
    return best;
  }

  Vec3 normalAt(const Vec3& point) const override { return localNormal(toLocal(point)); }

  /// (u, v) = (phiRing[rad], phiTube[rad]): the tube scale is r, the ring scale the distance from the axis.
  void parametricMetric(const Vec2& uv, double& gUU, double& gUV, double& gVV) const override
  {
    torusParametricMetric(mMajorRadius, mMinorRadius, uv.vCoord, gUU, gUV, gVV);
  }

  /// Divergence-theorem contribution over the (phiRing, phiTube) rectangle; a wire trim uses the contour form.
  double capacityContribution() const override
  {
    if (mHasWireTrim) {
      const double centreU = dot(mCenter, mAxisU);
      const double centreV = dot(mCenter, mAxisV);
      const double centreW = dot(mCenter, mAxisW);
      return integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phiRing, double phiTube) {
        const double cosTube = std::cos(phiTube);
        const double sinTube = std::sin(phiTube);
        const double rho = mMajorRadius + mMinorRadius * cosTube;
        return mNormalSign * mMinorRadius * rho / 3. *
               (cosTube * (centreU * std::sin(phiRing) - centreV * std::cos(phiRing)) +
                (centreW * sinTube + rho * cosTube + mMinorRadius * sinTube * sinTube) * phiRing);
      });
    }
    // Closed form over u in [u0, u1] (ring) and v in [v0, v1] (tube).
    const double majorR = mMajorRadius;
    const double minorR = mMinorRadius;
    const double u0 = mPhiStart, u1 = mPhiStart + mPhiSweep;
    const double v0 = mTubeStart, v1 = mTubeStart + mTubeSweep;
    const double centerU = dot(mCenter, mAxisU);
    const double centerV = dot(mCenter, mAxisV);
    const double centerW = dot(mCenter, mAxisW);
    const double deltaU = u1 - u0;
    const double deltaV = v1 - v0;
    const double sinIntegralU = std::sin(u1) - std::sin(u0);                                  // integral cos u du
    const double cosIntegralU = std::cos(u0) - std::cos(u1);                                  // integral sin u du
    const double sinIntegralV = std::sin(v1) - std::sin(v0);                                  // integral cos v dv
    const double sinFromCosV = std::cos(v0) - std::cos(v1);                                   // integral sin v dv
    const double cosSquaredV = 0.5 * deltaV + 0.25 * (std::sin(2. * v1) - std::sin(2. * v0)); // integral cos^2 v dv
    const double sinCosV = 0.25 * (std::cos(2. * v0) - std::cos(2. * v1));                    // integral sin v cos v dv

    // centre-independent part, integrated over v then multiplied by the ring span
    const double centerlessV =
      minorR * ((majorR * majorR + minorR * minorR) * sinIntegralV + majorR * minorR * deltaV +
                majorR * minorR * cosSquaredV);
    // W component of the centre offset
    const double centerWpart = minorR * (majorR * sinFromCosV + minorR * sinCosV);
    // U/V components of the centre offset (ring-angle dependent)
    const double centerUVpart =
      (centerU * sinIntegralU + centerV * cosIntegralU) * minorR * (majorR * sinIntegralV + minorR * cosSquaredV);

    const double total = deltaU * centerlessV + deltaU * centerW * centerWpart + centerUVpart;
    return mNormalSign * total / 3.;
  }

  double surfaceArea() const override
  {
    if (mHasWireTrim) { // the area element r (R + r cos(tube)) dring dtube by Green's theorem over the trim
      return std::abs(integrateOverCurveTrimByParts(mTrimOuter, mTrimInner, [&](double phiRing, double phiTube) {
        return mMinorRadius * (mMajorRadius + mMinorRadius * std::cos(phiTube)) * phiRing;
      }));
    }
    return mMinorRadius * mPhiSweep *
           (mMajorRadius * mTubeSweep + mMinorRadius * (std::sin(mTubeStart + mTubeSweep) - std::sin(mTubeStart)));
  }

  bool capacityIsExact() const override { return !mHasWireTrim; }

  void conservativeBounds(Vec3& lower, Vec3& upper) const override
  {
    // conservative: the AABB of the full torus (partial sweeps get a larger box)
    const double outerRadius = mMajorRadius + mMinorRadius;
    for (int dimension = 0; dimension < 3; ++dimension) {
      const double radialExtent = outerRadius * std::hypot(component(mAxisU, dimension), component(mAxisV, dimension)) +
                                  mMinorRadius * std::abs(component(mAxisW, dimension));
      const double centerValue = component(mCenter, dimension);
      if (dimension == 0) {
        lower.xCoord = std::min(lower.xCoord, centerValue - radialExtent);
        upper.xCoord = std::max(upper.xCoord, centerValue + radialExtent);
      } else if (dimension == 1) {
        lower.yCoord = std::min(lower.yCoord, centerValue - radialExtent);
        upper.yCoord = std::max(upper.yCoord, centerValue + radialExtent);
      } else {
        lower.zCoord = std::min(lower.zCoord, centerValue - radialExtent);
        upper.zCoord = std::max(upper.zCoord, centerValue + radialExtent);
      }
    }
  }

  /// Cover boxes: the (ring, tube) window in angular chunks, where the distance is realised; a spindle torus uses one box.
  void appendCoverBoxes(std::vector<CoverBox>& boxes) const override
  {
    if (mMajorRadius < mMinorRadius) {
      BoundedSurface::appendCoverBoxes(boxes);
      return;
    }
    // a whole turn starts at zero, so a whole torus keeps the chunks it always had
    const bool ringWindow = windowed() && !fullRingSweep();
    const bool tubeWindow = windowed() && !fullTubeSweep();
    const double ringStart = ringWindow ? mPhiStart : 0.;
    const double ringSpan = ringWindow ? mPhiSweep : kTwoPi;
    const double tubeStart = tubeWindow ? mTubeStart : 0.;
    const double tubeSpan = tubeWindow ? mTubeSweep : kTwoPi;
    const int ringChunks = coverChunkCount(ringSpan);
    const int tubeChunks = coverChunkCount(tubeSpan);
    for (int ringChunk = 0; ringChunk < ringChunks; ++ringChunk) {
      const double ringLow = ringStart + ringSpan * ringChunk / ringChunks;
      const double ringHigh = ringStart + ringSpan * (ringChunk + 1) / ringChunks;
      for (int tubeChunk = 0; tubeChunk < tubeChunks; ++tubeChunk) {
        const double tubeLow = tubeStart + tubeSpan * tubeChunk / tubeChunks;
        const double tubeHigh = tubeStart + tubeSpan * (tubeChunk + 1) / tubeChunks;
        double lower[3] = {};
        double upper[3] = {};
        for (int dimension = 0; dimension < 3; ++dimension) {
          double inPlaneLow = 0.;
          double inPlaneHigh = 0.;
          sinusoidRange(component(mAxisU, dimension), component(mAxisV, dimension), ringLow, ringHigh, inPlaneLow,
                        inPlaneHigh);
          // the coordinate is p(u) (R + r cos v) + w r sin v; with R + r cos v >= 0 it is
          // monotone in p, so each extreme is a v sinusoid taken at p's own extreme
          const double axisComponent = component(mAxisW, dimension);
          const double high = sinusoidMaximum(inPlaneHigh, axisComponent, tubeLow, tubeHigh);
          const double low = sinusoidMinimum(inPlaneLow, axisComponent, tubeLow, tubeHigh);
          lower[dimension] = component(mCenter, dimension) + inPlaneLow * mMajorRadius + mMinorRadius * low;
          upper[dimension] = component(mCenter, dimension) + inPlaneHigh * mMajorRadius + mMinorRadius * high;
        }
        boxes.push_back({Vec3{lower[0], lower[1], lower[2]}, Vec3{upper[0], upper[1], upper[2]}});
      }
    }
  }

  int ringSegments() const
  {
    return std::max(1, static_cast<int>(std::lround(kArcSamples * mPhiSweep / kTwoPi)));
  }

  int tubeSegments() const
  {
    return std::max(1, static_cast<int>(std::lround(kArcSamples * mTubeSweep / kTwoPi)));
  }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    if (mHasWireTrim) {
      appendCurveTrimMesh(mTrimOuter, mTrimInner, [this](double phiRing, double phiTube) { return pointAt(phiRing, phiTube); }, vertices, triangles);
      return;
    }
    const int ringSteps = ringSegments();
    const int tubeSteps = tubeSegments();
    const int firstVertexIndex = static_cast<int>(vertices.size());
    for (int ringStep = 0; ringStep <= ringSteps; ++ringStep) {
      const double phiRing = mPhiStart + mPhiSweep * ringStep / ringSteps;
      for (int tubeStep = 0; tubeStep <= tubeSteps; ++tubeStep) {
        vertices.push_back(pointAt(phiRing, mTubeStart + mTubeSweep * tubeStep / tubeSteps));
      }
    }
    const int rowLength = tubeSteps + 1;
    for (int ringStep = 0; ringStep < ringSteps; ++ringStep) {
      for (int tubeStep = 0; tubeStep < tubeSteps; ++tubeStep) {
        const int base = firstVertexIndex + ringStep * rowLength + tubeStep;
        triangles.push_back({base, base + rowLength, base + rowLength + 1});
        triangles.push_back({base, base + rowLength + 1, base + 1});
      }
    }
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    if (mHasWireTrim) {
      // the (phiRing, phiTube) -> 3D map is orientation-consistent with the outward normal, so
      // the sign is just mNormalSign (as for the cylinder and cone)
      appendCurveTrimEdges(mTrimOuter, mTrimInner, [this](double phiRing, double phiTube) { return pointAt(phiRing, phiTube); }, mNormalSign, edges);
      return;
    }
    // boundary of the (phiRing, phiTube) rectangle traversed counter-clockwise as seen along the
    // outward normal; a full sweep in either angle has no seam there, so it is skipped
    auto emitEdge = [&](const Vec3& edgeStart, const Vec3& edgeEnd) {
      if (mNormalSign > 0.) {
        edges.emplace_back(edgeStart, edgeEnd);
      } else {
        edges.emplace_back(edgeEnd, edgeStart);
      }
    };
    const int ringSteps = ringSegments();
    const int tubeSteps = tubeSegments();
    const double endRing = mPhiStart + mPhiSweep;
    const double endTube = mTubeStart + mTubeSweep;
    if (!fullTubeSweep()) {
      for (int step = 0; step < ringSteps; ++step) {
        const double phiRing = mPhiStart + mPhiSweep * step / ringSteps;
        const double nextRing = mPhiStart + mPhiSweep * (step + 1) / ringSteps;
        emitEdge(pointAt(phiRing, mTubeStart), pointAt(nextRing, mTubeStart)); // +phiRing at tubeStart
        emitEdge(pointAt(nextRing, endTube), pointAt(phiRing, endTube));       // -phiRing at tubeEnd
      }
    }
    if (!fullRingSweep()) {
      for (int step = 0; step < tubeSteps; ++step) {
        const double phiTube = mTubeStart + mTubeSweep * step / tubeSteps;
        const double nextTube = mTubeStart + mTubeSweep * (step + 1) / tubeSteps;
        emitEdge(pointAt(endRing, phiTube), pointAt(endRing, nextTube));     // +phiTube at ringEnd
        emitEdge(pointAt(mPhiStart, nextTube), pointAt(mPhiStart, phiTube)); // -phiTube at ringStart
      }
    }
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples, int count = kSharedEdgeSamples) const override
  {
    if (!mHasWireTrim) {
      return false; // a parametric-rectangle trim carries no per-edge curve to sample
    }
    return sampleTrimCurveOfCurveWires(mTrimOuter, mTrimInner, index, [this](double phiRing, double phiTube) { return pointAt(phiRing, phiTube); }, count, samples);
  }

  /// (phiRing, phiTube): a radian is at most the major plus the minor radius long.
  double trimRepresentationLength() const override
  {
    return mHasWireTrim ? wiresRepresentationTolerance(mTrimOuter, mTrimInner) * (mMajorRadius + mMinorRadius) : 0.;
  }
  bool scaleTrimFlatness(double factor) override
  {
    return !mHasWireTrim || scaleWiresFlatness(mTrimOuter, mTrimInner, factor);
  }

 private:
  Vec3 mCenter;
  Vec3 mAxisU;
  Vec3 mAxisV;
  Vec3 mAxisW;
  double mMajorRadius = 0.;
  double mMinorRadius = 0.;
  double mPhiStart = 0.;
  double mPhiSweep = kTwoPi;
  double mTubeStart = 0.;
  double mTubeSweep = kTwoPi;
  double mRingTolerance = 0.; ///< angularTolerance of the major radius
  double mTubeTolerance = 0.; ///< angularTolerance of the minor radius
  double mNormalSign = 1.;
  bool mHasWireTrim = false;
  // the window distance's constants, set by prepareWindow
  WindowArc mRingWindow;
  WindowArc mTubeWindow;
  WindowArc mRingArcs[2];
  double mRingArcHeights[2] = {0., 0.};
  WindowArc mTubeArc;
  double mRingEndDirections[2][2] = {{1., 0.}, {1., 0.}};

  void prepareWindow()
  {
    mRingWindow = WindowArc(1., mPhiStart, mPhiSweep);
    mTubeWindow = WindowArc(1., mTubeStart, mTubeSweep);
    const double tubes[2] = {mTubeStart, mTubeStart + mTubeSweep};
    const double rings[2] = {mPhiStart, mPhiStart + mPhiSweep};
    for (int side = 0; side < 2; ++side) {
      mRingArcs[side] = WindowArc(mMajorRadius + mMinorRadius * std::cos(tubes[side]), mPhiStart, mPhiSweep);
      mRingArcHeights[side] = mMinorRadius * std::sin(tubes[side]);
      mRingEndDirections[side][0] = std::cos(rings[side]);
      mRingEndDirections[side][1] = std::sin(rings[side]);
    }
    mTubeArc = WindowArc(mMinorRadius, mTubeStart, mTubeSweep);
  }
  CurveWire mTrimOuter;
  std::vector<CurveWire> mTrimInner;
};

/// How one rim came out of the closure measurement. The four states are exhaustive, and they are
/// exactly the four the ClosureReport rim counters tally.
enum class RimState {
  Matched = 0, ///< every chord has another face within its match band, traversed the other way
  Reversed,    ///< matched, but the partner traverses the shared curve the same way
  Boundary,    ///< some chord has no other face within its match band
  NonManifold  ///< some chord has two or more other faces within the declared tolerance
};

/// One trim loop of one face as measureRimClosure saw it, naming the rim and its worst chord.
struct RimRecord {
  int surfaceIndex = -1;      ///< the owning face's index in the solid's surface list
  int rimIndexOnSurface = -1; ///< which trim loop of that face, in the order the face emits them
  bool closed = false;        ///< the polyline returns to its own first point
  int chords = 0;
  int unmatchedChords = 0;     ///< of them, how many found no other face within their match band
  double length = 0.;          ///< summed chord length, cm
  double unmatchedLength = 0.; ///< how much of it has no other face within the match band, cm
  /// Largest distance from a chord midpoint of this rim to another face's chord, and where: how alone the loneliest chord is.
  double maxIsolation = 0.;
  Vec3 maxIsolationPoint{};
  int maxIsolationFace = -1; ///< the face owning the nearest chord there, or -1 if there was none
  RimState state = RimState::Matched;
};

/// Whether a set of bounded surfaces forms a closed, consistently oriented 2-manifold, by half-edges, rims and edge identities.
struct ClosureReport {
  bool closed = true;                ///< every boundary edge is shared by exactly two faces
  bool orientationConsistent = true; ///< shared edges are traversed in opposite directions
  int boundaryEdges = 0;             ///< edges present on only one face (e.g. a missing face)
  int nonManifoldEdges = 0;          ///< edges shared by more than two faces
  int reversedEdges = 0;             ///< edges shared by two faces in the same direction
  double signedVolume = 0.;          ///< divergence-theorem volume; positive if normals point out

  /// \name Rim-based measurement: the boundary as curves in cm, counted per rim; the verdict when there are no edge identities
  /// @{
  /// Largest distance in cm from any rim chord to the nearest chord of another face; not a seam width.
  double maxRimIsolation = 0.;
  double totalRimLength = 0.;     ///< summed length in cm of every face's trim boundary
  double unmatchedRimLength = 0.; ///< how much of it has no other face within the match band, cm
  double rimEpsilon = 0.;         ///< the declared matching tolerance, in cm
  double rimChordResolution = 0.; ///< the largest amount by which any rim polyline can sit off the
                                  ///< smooth rim it samples, in cm; the per-chord value of this is
                                  ///< what widens the match band
  int rims = 0;                   ///< total number of trim loops over all faces
  int matchedRims = 0;            ///< every chord has another face within the match band,
                                  ///< traversed the opposite way
  int reversedRims = 0;           ///< matched, but the partner traverses the shared curve the
                                  ///< same way (one face's outward normal points inward)
  int nonManifoldRims = 0;        ///< some chord has two or more other faces within rimEpsilon
  int boundaryRims = 0;           ///< some chord has no other face within the match band
  /// One entry per rim, in the order the faces were visited: the detail behind the counters above.
  /// The counters say how many rims are open; these say which, and where.
  std::vector<RimRecord> rimRecords;
  /// @}

  /// \name Closure by edge identity (sidecar v3): an edge is shared when it appears exactly twice, once each way
  /// @{
  /// True when every surface carried a boundary edge list.
  bool edgeIdentityAvailable = false;
  int edgeIncidences = 0;       ///< distinct edge identifiers seen over all faces
  int edgeSharedCount = 0;      ///< appearing exactly twice, opposite sense: a properly shared edge
  int edgeBoundaryCount = 0;    ///< appearing once: a face is missing on the other side
  int edgeNonManifoldCount = 0; ///< appearing three or more times
  int edgeReversedCount = 0;    ///< appearing exactly twice, but with the same sense
  int edgeDegenerateCount = 0;  ///< flagged degenerate (cone apex, sphere pole): excluded from the
                                ///< counts above, because a point has no second face to meet

  /// Largest Hausdorff distance between two faces' realisations of a shared edge, in cm; a measurement, not a verdict.
  double maxSharedEdgeDeviation = 0.;
  uint32_t maxSharedEdgeDeviationEdge = 0;       ///< which edge that was
  Vec3 maxSharedEdgeDeviationPoint{};            ///< and where on it
  int maxSharedEdgeDeviationFaces[2] = {-1, -1}; ///< between which two faces
  int sharedEdgesMeasured = 0;                   ///< shared edges both of whose faces could be sampled
  int sharedEdgesUnmeasured = 0;                 ///< the rest: a parametric-rectangle face names its edges but
                                                 ///< carries no curve for them, so there is nothing to compare
  /// @}
};

/// Measure the Hausdorff distance between the two faces of each shared edge into \a report; it decides nothing.
inline void measureSharedEdgeDeviation(const SurfaceList& surfaces,
                                       ClosureReport& report)
{
  // edgeId -> the (surface, slot) pairs claiming it
  std::map<uint32_t, std::vector<std::pair<int, size_t>>> claims;
  for (size_t surfaceIndex = 0; surfaceIndex < surfaces.size(); ++surfaceIndex) {
    if (surfaces[surfaceIndex] == nullptr) {
      continue;
    }
    const auto& refs = surfaces[surfaceIndex]->boundaryEdges();
    for (size_t slot = 0; slot < refs.size(); ++slot) {
      if (refs[slot].degenerate) {
        continue; // a point has no partner and no length to disagree over
      }
      // unanchored claims are collected too, so that an edge whose other side is a
      // parametric-rectangle face is counted as *unmeasured* rather than silently dropped
      claims[refs[slot].edgeId].emplace_back(static_cast<int>(surfaceIndex), slot);
    }
  }

  std::vector<Vec3> first;
  std::vector<Vec3> second;
  for (const auto& [edgeId, holders] : claims) {
    if (holders.size() != 2) {
      continue;
    }
    const auto& [firstSurface, firstSlot] = holders[0];
    const auto& [secondSurface, secondSlot] = holders[1];
    if (!surfaces[static_cast<size_t>(firstSurface)]->sampleTrimCurve(firstSlot, first) ||
        !surfaces[static_cast<size_t>(secondSurface)]->sampleTrimCurve(secondSlot, second) || first.size() < 2 ||
        second.size() < 2) {
      ++report.sharedEdgesUnmeasured;
      continue;
    }
    ++report.sharedEdgesMeasured;
    auto worstAgainst = [](const std::vector<Vec3>& probes, const std::vector<Vec3>& polyline, Vec3& where) {
      double worst = 0.;
      for (const Vec3& probe : probes) {
        double nearest = std::numeric_limits<double>::infinity();
        for (size_t segment = 0; segment + 1 < polyline.size(); ++segment) {
          nearest = std::min(nearest, pointSegmentDistanceSq(probe, polyline[segment], polyline[segment + 1]));
        }
        if (nearest > worst) {
          worst = nearest;
          where = probe;
        }
      }
      return std::sqrt(worst);
    };
    Vec3 forwardPoint{};
    Vec3 backwardPoint{};
    const double forwardWorst = worstAgainst(first, second, forwardPoint);
    const double backwardWorst = worstAgainst(second, first, backwardPoint);
    const double deviation = std::max(forwardWorst, backwardWorst);
    if (deviation > report.maxSharedEdgeDeviation) {
      report.maxSharedEdgeDeviation = deviation;
      report.maxSharedEdgeDeviationEdge = edgeId;
      report.maxSharedEdgeDeviationPoint = forwardWorst >= backwardWorst ? forwardPoint : backwardPoint;
      report.maxSharedEdgeDeviationFaces[0] = firstSurface;
      report.maxSharedEdgeDeviationFaces[1] = secondSurface;
    }
  }
}

/// Measure the face-to-face gaps of \a surfaces as curves into \a report, probing chord midpoints against other faces' chords.
inline void measureRimClosure(const SurfaceList& surfaces, double epsilon,
                              ClosureReport& report)
{
  report.rimEpsilon = epsilon;

  std::vector<SurfaceRim> rims;
  std::vector<int> rimIndexOnSurface;
  for (size_t surfaceIndex = 0; surfaceIndex < surfaces.size(); ++surfaceIndex) {
    if (surfaces[surfaceIndex] == nullptr) {
      continue;
    }
    const size_t firstNewRim = rims.size();
    surfaces[surfaceIndex]->appendRims(rims);
    for (size_t rimIndex = firstNewRim; rimIndex < rims.size(); ++rimIndex) {
      rims[rimIndex].surfaceIndex = static_cast<int>(surfaceIndex);
      rimIndexOnSurface.push_back(static_cast<int>(rimIndex - firstNewRim));
    }
  }
  report.rims = static_cast<int>(rims.size());
  if (rims.empty()) {
    return;
  }

  // Flatten to chords with each chord's sagitta: two polylines of one curve differ by it, so it widens the match band.
  // The sagitta is estimated per chord from the turn angle at smooth vertices; a corner has none.
  constexpr double kMaxSmoothTurn = 0.52; // ~30 degrees; a rim sampled at kArcSamples turns by 15
  struct Chord {
    Vec3 start;
    Vec3 end;
    int surfaceIndex;
    double resolution; ///< how far this chord can sit from the smooth rim it samples, in cm
  };
  std::vector<Chord> chords;
  std::vector<std::pair<size_t, size_t>> chordRange(rims.size()); // [first, last) chord of each rim
  for (size_t rimIndex = 0; rimIndex < rims.size(); ++rimIndex) {
    const SurfaceRim& rim = rims[rimIndex];
    chordRange[rimIndex].first = chords.size();
    const size_t pointCount = rim.points.size();
    std::vector<double> vertexSagitta(pointCount, 0.);
    const size_t interiorCount = rim.closed ? pointCount : (pointCount >= 2 ? pointCount - 2 : 0);
    for (size_t offset = 0; offset < interiorCount; ++offset) {
      const size_t middle = rim.closed ? offset : offset + 1;
      const Vec3 incoming = rim.points[middle] - rim.points[(middle + pointCount - 1) % pointCount];
      const Vec3 outgoing = rim.points[(middle + 1) % pointCount] - rim.points[middle];
      const double incomingLength = norm(incoming);
      const double outgoingLength = norm(outgoing);
      if (incomingLength <= kTolerance || outgoingLength <= kTolerance) {
        continue;
      }
      const double turn = std::acos(std::clamp(dot(incoming, outgoing) / (incomingLength * outgoingLength), -1., 1.));
      if (turn > kMaxSmoothTurn) {
        continue; // a corner of the trim, not a sample of a smooth run
      }
      vertexSagitta[middle] = 0.25 * (incomingLength + outgoingLength) * std::tan(0.25 * turn);
      report.rimChordResolution = std::max(report.rimChordResolution, vertexSagitta[middle]);
    }
    const size_t chordCount = rim.closed ? pointCount : pointCount - 1;
    for (size_t pointIndex = 0; pointIndex < chordCount; ++pointIndex) {
      const size_t nextIndex = (pointIndex + 1) % pointCount;
      chords.push_back({rim.points[pointIndex], rim.points[nextIndex], rim.surfaceIndex,
                        std::max(vertexSagitta[pointIndex], vertexSagitta[nextIndex])});
    }
    chordRange[rimIndex].second = chords.size();
  }
  if (chords.empty()) {
    return;
  }

  Vec3 lower{chords.front().start};
  Vec3 upper{chords.front().start};
  auto grow = [&](const Vec3& point) {
    lower = {std::min(lower.xCoord, point.xCoord), std::min(lower.yCoord, point.yCoord),
             std::min(lower.zCoord, point.zCoord)};
    upper = {std::max(upper.xCoord, point.xCoord), std::max(upper.yCoord, point.yCoord),
             std::max(upper.zCoord, point.zCoord)};
  };
  for (const Chord& chord : chords) {
    grow(chord.start);
    grow(chord.end);
  }
  // Two bands: shared-edge matching uses the sampling-aware band, non-manifold detection the declared tolerance alone.
  const double maxBand = epsilon + 2. * report.rimChordResolution;

  // A grid of cubic cells with its own cell count per axis, sized for about one chord per cell. A single
  // count for all three axes puts nearly every chord of a long thin part into a few cells.
  const Vec3 extent = upper - lower;
  constexpr int kMaxCellsPerAxis = 2048;
  const double longestExtent = std::max({extent.xCoord, extent.yCoord, extent.zCoord, kTolerance});
  auto cellsAlong = [&](double length, double size) {
    return std::clamp(static_cast<int>(length / size) + 1, 1, kMaxCellsPerAxis);
  };
  auto cellCount = [&](double size) {
    return static_cast<double>(cellsAlong(extent.xCoord, size)) * cellsAlong(extent.yCoord, size) *
           cellsAlong(extent.zCoord, size);
  };
  // The largest cell size that still gives about one cell per chord; the count falls as the size grows.
  const double wantedCells = static_cast<double>(std::clamp<size_t>(chords.size(), 1, size_t(1) << 21));
  double cellSize = longestExtent;
  for (int halving = 0; halving < 40 && cellCount(0.5 * cellSize) <= wantedCells; ++halving) {
    cellSize *= 0.5;
  }
  const int xCells = cellsAlong(extent.xCoord, cellSize);
  const int yCells = cellsAlong(extent.yCoord, cellSize);
  const int zCells = cellsAlong(extent.zCoord, cellSize);
  const int gridDimension = std::max({xCells, yCells, zCells});
  auto cellOf = [&](double coordinate, double origin, int count) {
    return std::clamp(static_cast<int>((coordinate - origin) / cellSize), 0, count - 1);
  };
  auto cellIndex = [&](int xCell, int yCell, int zCell) {
    return (static_cast<size_t>(xCell) * yCells + yCell) * zCells + zCell;
  };
  // Calls \a visit for every cell of a grid of cubic cells of \a size that the chord runs through, stepping from
  // cell wall to cell wall. Entering a chord into every cell of its bounding box instead would fill the grid
  // with long chords that are nowhere near.
  auto forEachCellOnChord = [&](const Chord& chord, double size, const int counts[3], auto&& visit) {
    const double from[3] = {chord.start.xCoord - lower.xCoord, chord.start.yCoord - lower.yCoord, chord.start.zCoord - lower.zCoord};
    const double to[3] = {chord.end.xCoord - lower.xCoord, chord.end.yCoord - lower.yCoord, chord.end.zCoord - lower.zCoord};
    int cell[3];
    int last[3];
    int step[3];
    double nextWall[3]; // the fraction of the chord at which it leaves the current cell along each axis
    double perCell[3];  // the fraction of the chord that spans one cell along each axis
    for (int axis = 0; axis < 3; ++axis) {
      cell[axis] = std::clamp(static_cast<int>(from[axis] / size), 0, counts[axis] - 1);
      last[axis] = std::clamp(static_cast<int>(to[axis] / size), 0, counts[axis] - 1);
      const double run = to[axis] - from[axis];
      step[axis] = run > 0. ? 1 : -1;
      if (cell[axis] == last[axis] || run == 0.) {
        nextWall[axis] = std::numeric_limits<double>::infinity();
        perCell[axis] = std::numeric_limits<double>::infinity();
      } else {
        const double wall = (cell[axis] + (run > 0. ? 1 : 0)) * size;
        nextWall[axis] = (wall - from[axis]) / run;
        perCell[axis] = size / std::abs(run);
      }
    }
    while (true) {
      visit(cell[0], cell[1], cell[2]);
      if (cell[0] == last[0] && cell[1] == last[1] && cell[2] == last[2]) {
        break;
      }
      int axis = 0;
      for (int other = 1; other < 3; ++other) {
        if (nextWall[other] < nextWall[axis]) {
          axis = other;
        }
      }
      if (cell[axis] == last[axis]) {
        break; // rounding at the far end: every remaining axis has arrived
      }
      cell[axis] += step[axis];
      nextWall[axis] = cell[axis] == last[axis] ? std::numeric_limits<double>::infinity() : nextWall[axis] + perCell[axis];
    }
  };

  // The coarse grid: dense, about one cell per chord. It finds the nearest chord however far away it is.
  std::vector<std::vector<int>> cells(static_cast<size_t>(xCells) * yCells * zCells);
  const int cellCounts[3] = {xCells, yCells, zCells};
  for (size_t chordIndex = 0; chordIndex < chords.size(); ++chordIndex) {
    forEachCellOnChord(chords[chordIndex], cellSize, cellCounts, [&](int xCell, int yCell, int zCell) {
      cells[cellIndex(xCell, yCell, zCell)].push_back(static_cast<int>(chordIndex));
    });
  }

  // The fine grid: sparse, with cells of about two chord lengths. Chords crowd along the rims, so a coarse
  // cell on a rim holds a hundred of them; almost every chord has its partner within a few fine cells.
  double summedChordLength = 0.;
  for (const Chord& chord : chords) {
    summedChordLength += norm(chord.end - chord.start);
  }
  constexpr int kFineCellsPerAxis = 1 << 20;
  const double fineSize =
    std::max({2. * summedChordLength / static_cast<double>(chords.size()), longestExtent / (kFineCellsPerAxis - 1), kTolerance});
  const int fineCounts[3] = {kFineCellsPerAxis, kFineCellsPerAxis, kFineCellsPerAxis};
  auto fineKey = [](int xCell, int yCell, int zCell) {
    return (static_cast<std::uint64_t>(xCell) << 42) | (static_cast<std::uint64_t>(yCell) << 21) | static_cast<std::uint64_t>(zCell);
  };
  auto fineCellOf = [&](double coordinate, double origin) {
    return std::clamp(static_cast<int>((coordinate - origin) / fineSize), 0, kFineCellsPerAxis - 1);
  };
  std::unordered_map<std::uint64_t, std::vector<int>> fineCells;
  fineCells.reserve(2 * chords.size());
  for (size_t chordIndex = 0; chordIndex < chords.size(); ++chordIndex) {
    forEachCellOnChord(chords[chordIndex], fineSize, fineCounts, [&](int xCell, int yCell, int zCell) {
      fineCells[fineKey(xCell, yCell, zCell)].push_back(static_cast<int>(chordIndex));
    });
  }
  // Fine shells up to this one cover the whole match band.
  const int lastFineShell = static_cast<int>(maxBand / fineSize) + 2;

  struct Match {
    double distance = std::numeric_limits<double>::infinity();
    int chordIndex = -1;
    /// Another face's chord lies within this chord's match band.
    bool withinBand = false;
    /// The distinct faces found within the declared tolerance alone. Room for three is enough:
    /// only none, one and "more than one" are distinguished, and only the last is used.
    std::array<int, 3> coincidentFaces{-1, -1, -1};
    int coincidentFaceCount = 0;
  };
  auto nearestOtherFace = [&](const Vec3& probe, int ownSurfaceIndex, double probeResolution) {
    Match match;
    auto consider = [&](int chordIndex) {
      const Chord& chord = chords[static_cast<size_t>(chordIndex)];
      if (chord.surfaceIndex == ownSurfaceIndex) {
        return;
      }
      const double distance = std::sqrt(pointSegmentDistanceSq(probe, chord.start, chord.end));
      if (distance < match.distance) {
        match.distance = distance;
        match.chordIndex = chordIndex;
      }
      if (distance <= epsilon + probeResolution + chord.resolution) {
        match.withinBand = true;
      }
      if (distance <= epsilon && match.coincidentFaceCount < static_cast<int>(match.coincidentFaces.size())) {
        for (int seen = 0; seen < match.coincidentFaceCount; ++seen) {
          if (match.coincidentFaces[static_cast<size_t>(seen)] == chord.surfaceIndex) {
            return;
          }
        }
        match.coincidentFaces[static_cast<size_t>(match.coincidentFaceCount++)] = chord.surfaceIndex;
      }
    };
    // Fine pass. Everything closer than a shell's inner distance has been seen when that shell is reached.
    // It ends as the coarse pass below does, or when the match band is covered.
    const int xFine = fineCellOf(probe.xCoord, lower.xCoord);
    const int yFine = fineCellOf(probe.yCoord, lower.yCoord);
    const int zFine = fineCellOf(probe.zCoord, lower.zCoord);
    bool settled = false;
    for (int shell = 0; shell <= lastFineShell && !settled; ++shell) {
      const double shellReach = (shell - 1) * fineSize;
      if (shell > 0 && shellReach > std::max(match.distance, epsilon) && (match.withinBand || shellReach > maxBand)) {
        settled = true;
        break;
      }
      for (int xCell = std::max(xFine - shell, 0); xCell <= std::min(xFine + shell, kFineCellsPerAxis - 1); ++xCell) {
        for (int yCell = std::max(yFine - shell, 0); yCell <= std::min(yFine + shell, kFineCellsPerAxis - 1); ++yCell) {
          const bool onShellFace = std::abs(xCell - xFine) == shell || std::abs(yCell - yFine) == shell;
          // inside the shell only the two cells at +-shell along z are new; on its faces the whole column is
          const int zStep = onShellFace || shell == 0 ? 1 : 2 * shell;
          for (int zCell = zFine - shell; zCell <= zFine + shell; zCell += zStep) {
            if (zCell < 0 || zCell >= kFineCellsPerAxis) {
              continue;
            }
            const auto found = fineCells.find(fineKey(xCell, yCell, zCell));
            if (found != fineCells.end()) {
              for (const int chordIndex : found->second) {
                consider(chordIndex);
              }
            }
          }
        }
      }
    }
    // The fine shells covered lastFineShell * fineSize, which is beyond the match band. A nearest chord within
    // that distance is final; only a chord with no other face that near needs the coarse grid.
    if (settled || match.distance <= lastFineShell * fineSize) {
      return match;
    }

    const int xCentre = cellOf(probe.xCoord, lower.xCoord, xCells);
    const int yCentre = cellOf(probe.yCoord, lower.yCoord, yCells);
    const int zCentre = cellOf(probe.zCoord, lower.zCoord, zCells);
    for (int shell = 0; shell < gridDimension; ++shell) {
      // Everything closer than this shell's inner distance has been seen. Stop once that covers the nearest hit
      // and the declared tolerance, and either a partner within the band is known or the band is covered too:
      // "within the band" can only turn true, so a partner already found needs no wider search.
      const double shellReach = (shell - 1) * cellSize;
      if (shell > 0 && shellReach > std::max(match.distance, epsilon) && (match.withinBand || shellReach > maxBand)) {
        break;
      }
      for (int xCell = xCentre - shell; xCell <= xCentre + shell; ++xCell) {
        if (xCell < 0 || xCell >= xCells) {
          continue;
        }
        for (int yCell = yCentre - shell; yCell <= yCentre + shell; ++yCell) {
          if (yCell < 0 || yCell >= yCells) {
            continue;
          }
          for (int zCell = zCentre - shell; zCell <= zCentre + shell; ++zCell) {
            if (zCell < 0 || zCell >= zCells) {
              continue;
            }
            const bool onShell = std::abs(xCell - xCentre) == shell || std::abs(yCell - yCentre) == shell ||
                                 std::abs(zCell - zCentre) == shell;
            if (!onShell) {
              continue; // interior of the shell: visited on an earlier pass
            }
            for (const int chordIndex : cells[cellIndex(xCell, yCell, zCell)]) {
              consider(chordIndex);
            }
          }
        }
      }
    }
    return match;
  };

  report.rimRecords.reserve(rims.size());
  for (size_t rimIndex = 0; rimIndex < rims.size(); ++rimIndex) {
    bool hasUnmatched = false;
    bool hasNonManifold = false;
    int sameDirectionVotes = 0;
    int oppositeDirectionVotes = 0;
    RimRecord record;
    record.surfaceIndex = rims[rimIndex].surfaceIndex;
    record.rimIndexOnSurface = rimIndexOnSurface[rimIndex];
    record.closed = rims[rimIndex].closed;
    record.chords = static_cast<int>(chordRange[rimIndex].second - chordRange[rimIndex].first);
    for (size_t chordIndex = chordRange[rimIndex].first; chordIndex < chordRange[rimIndex].second; ++chordIndex) {
      const Chord& chord = chords[chordIndex];
      const Vec3 along = chord.end - chord.start;
      const double chordLength = norm(along);
      report.totalRimLength += chordLength;
      record.length += chordLength;
      const Vec3 probe = chord.start + along * 0.5;
      const Match match = nearestOtherFace(probe, chord.surfaceIndex, chord.resolution);
      if (std::isfinite(match.distance)) {
        report.maxRimIsolation = std::max(report.maxRimIsolation, match.distance);
        if (match.distance > record.maxIsolation || record.maxIsolationFace < 0) {
          record.maxIsolation = match.distance;
          record.maxIsolationPoint = probe;
          record.maxIsolationFace = chords[static_cast<size_t>(match.chordIndex)].surfaceIndex;
        }
      }
      if (match.coincidentFaceCount > 1) {
        hasNonManifold = true;
      }
      if (!match.withinBand) {
        hasUnmatched = true;
        ++record.unmatchedChords;
        report.unmatchedRimLength += chordLength;
        record.unmatchedLength += chordLength;
        continue;
      }
      const Chord& partner = chords[static_cast<size_t>(match.chordIndex)];
      if (dot(along, partner.end - partner.start) < 0.) {
        ++oppositeDirectionVotes;
      } else {
        ++sameDirectionVotes;
      }
    }
    if (hasNonManifold) {
      ++report.nonManifoldRims;
      record.state = RimState::NonManifold;
    } else if (hasUnmatched) {
      ++report.boundaryRims;
      record.state = RimState::Boundary;
    } else if (sameDirectionVotes > oppositeDirectionVotes) {
      ++report.reversedRims;
      record.state = RimState::Reversed;
    } else {
      ++report.matchedRims;
      record.state = RimState::Matched;
    }
    report.rimRecords.push_back(record);
  }
}

/// Decide closure by counting edge identities when every surface states them: twice opposite is shared, once is open,
/// three or more is non-manifold, twice same-sense is reversed; degenerate edges are excluded.
inline void applyEdgeIdentityClosure(const SurfaceList& surfaces,
                                     ClosureReport& report)
{
  size_t surfacesPresent = 0;
  size_t surfacesStatingEdges = 0;
  for (const auto& surface : surfaces) {
    if (surface == nullptr) {
      continue;
    }
    ++surfacesPresent;
    if (!surface->boundaryEdges().empty()) {
      ++surfacesStatingEdges;
    }
  }
  if (surfacesPresent == 0 || surfacesStatingEdges != surfacesPresent) {
    return; // no edge identity, or only some of it: leave the geometric verdict alone
  }
  report.edgeIdentityAvailable = true;

  struct Incidence {
    int forward = 0;
    int reversed = 0;
    int degenerate = 0;
  };
  std::map<uint32_t, Incidence> incidences;
  // which faces own each edge, so a defect can be attributed back to a rim
  std::map<uint32_t, std::vector<int>> owners;
  for (size_t surfaceIndex = 0; surfaceIndex < surfaces.size(); ++surfaceIndex) {
    if (surfaces[surfaceIndex] == nullptr) {
      continue;
    }
    for (const auto& ref : surfaces[surfaceIndex]->boundaryEdges()) {
      Incidence& incidence = incidences[ref.edgeId];
      if (ref.degenerate) {
        ++incidence.degenerate;
      } else if (ref.reversed) {
        ++incidence.reversed;
      } else {
        ++incidence.forward;
      }
      owners[ref.edgeId].push_back(static_cast<int>(surfaceIndex));
    }
  }

  // per face, the worst identity defect any of its edges carries
  std::vector<RimState> faceState(surfaces.size(), RimState::Matched);
  auto worsen = [](RimState& state, RimState candidate) {
    // the enum is not ordered by severity, so spell the precedence out
    auto rank = [](RimState value) {
      switch (value) {
        case RimState::Matched:
          return 0;
        case RimState::Reversed:
          return 1;
        case RimState::Boundary:
          return 2;
        case RimState::NonManifold:
          return 3;
      }
      return 0;
    };
    if (rank(candidate) > rank(state)) {
      state = candidate;
    }
  };

  for (const auto& [edgeId, incidence] : incidences) {
    ++report.edgeIncidences;
    if (incidence.degenerate > 0 && incidence.forward + incidence.reversed == 0) {
      ++report.edgeDegenerateCount;
      continue;
    }
    const int total = incidence.forward + incidence.reversed;
    RimState state = RimState::Matched;
    if (total == 1) {
      ++report.edgeBoundaryCount;
      state = RimState::Boundary;
    } else if (total == 2) {
      if (incidence.forward == 1 && incidence.reversed == 1) {
        ++report.edgeSharedCount;
      } else {
        ++report.edgeReversedCount;
        state = RimState::Reversed;
      }
    } else {
      ++report.edgeNonManifoldCount;
      state = RimState::NonManifold;
    }
    if (state != RimState::Matched) {
      for (const int owner : owners[edgeId]) {
        worsen(faceState[static_cast<size_t>(owner)], state);
      }
    }
  }

  report.closed = (report.edgeBoundaryCount == 0) && (report.edgeNonManifoldCount == 0);
  report.orientationConsistent = (report.edgeReversedCount == 0);

  report.matchedRims = 0;
  report.boundaryRims = 0;
  report.nonManifoldRims = 0;
  report.reversedRims = 0;
  for (RimRecord& record : report.rimRecords) {
    const RimState state = record.surfaceIndex >= 0 && record.surfaceIndex < static_cast<int>(faceState.size())
                             ? faceState[static_cast<size_t>(record.surfaceIndex)]
                             : RimState::Matched;
    record.state = state;
    switch (state) {
      case RimState::NonManifold:
        ++report.nonManifoldRims;
        break;
      case RimState::Boundary:
        ++report.boundaryRims;
        break;
      case RimState::Reversed:
        ++report.reversedRims;
        break;
      case RimState::Matched:
        ++report.matchedRims;
        break;
    }
  }

  measureSharedEdgeDeviation(surfaces, report);
}

/// Validate closure and orientation of \a surfaces by half-edges, measure the rims, and count edge identities when present.
inline ClosureReport validateClosure(const SurfaceList& surfaces,
                                     double modelTolerance = 0.)
{
  ClosureReport report;

  auto quantize = [](double value) { return static_cast<int64_t>(std::llround(value / kClosureQuantum)); };
  using VertexKey = std::tuple<int64_t, int64_t, int64_t>;
  auto keyOf = [&](const Vec3& point) {
    return VertexKey{quantize(point.xCoord), quantize(point.yCoord), quantize(point.zCoord)};
  };

  std::vector<std::pair<Vec3, Vec3>> directedEdges;
  for (const auto& surface : surfaces) {
    if (surface != nullptr) {
      surface->appendDirectedEdges(directedEdges);
      report.signedVolume += surface->capacityContribution();
    }
  }

  // For each undirected edge, count occurrences in the forward and reverse directions.
  std::map<std::pair<VertexKey, VertexKey>, std::pair<int, int>> edgeCounts;
  for (const auto& directedEdge : directedEdges) {
    const VertexKey startKey = keyOf(directedEdge.first);
    const VertexKey endKey = keyOf(directedEdge.second);
    if (startKey == endKey) {
      continue; // degenerate edge, already flagged at wire level
    }
    const bool forward = startKey < endKey;
    const auto orderedKey = forward ? std::make_pair(startKey, endKey) : std::make_pair(endKey, startKey);
    auto& counts = edgeCounts[orderedKey];
    if (forward) {
      ++counts.first;
    } else {
      ++counts.second;
    }
  }

  for (const auto& [edgeKey, counts] : edgeCounts) {
    const int total = counts.first + counts.second;
    if (total == 1) {
      ++report.boundaryEdges; // missing neighbouring face
    } else if (total == 2) {
      if (counts.first != 1 || counts.second != 1) {
        ++report.reversedEdges; // both faces traverse the edge the same way
      }
    } else {
      ++report.nonManifoldEdges;
    }
  }

  measureRimClosure(surfaces, modelTolerance > 0. ? modelTolerance : kRimMatchTolerance, report);

  // the verdict is the rim measurement's; the chord counters only describe how faces differ
  report.closed = (report.boundaryRims == 0) && (report.nonManifoldRims == 0);
  report.orientationConsistent = (report.reversedRims == 0);

  // ... unless the surfaces state their edge identities, which then decide by counting
  applyEdgeIdentityClosure(surfaces, report);
  return report;
}

} // namespace hepcad::surface

#endif
