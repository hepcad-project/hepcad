// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0
/// \author Sandro Wenzel <sandro.wenzel@cern.ch>
/// \since 2026-07

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"

#include "hepcad/core/BoundedSurface.h"

// the third-party BVH headers plus extra kernels, shared with HEPCadTessellated
#include "hepcad/core/SurfaceKernels.h"
#include "hepcad/core/freeform/FreeFormBoundedSurface.h"

#include "TBuffer.h"
#include "TBuffer3D.h"
#include "TBuffer3DTypes.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <utility>

using namespace hepcad;
using namespace hepcad::surface;
ClassImp(HEPCadSurfaceSolid);

static_assert(HEPCadSurfaceSolid::kSafetyApproxThreshold == surface::kSafetyApproxThreshold);

namespace
{
Vec2 makeVec2(const HEPCadSurfaceSolid::Point2D& point)
{
  return {point[0], point[1]};
}

surface::Vec3 makeVec3(const HEPCadSurfaceSolid::Point3D& point)
{
  return {point[0], point[1], point[2]};
}

surface::Vec3 makeVec3(const Double_t* point)
{
  return {point[0], point[1], point[2]};
}

/// @name Persistent surface records: translation between the Add*Surface arguments and BVHSurfaceRecord
/// @{

void fillPoint3(double (&target)[3], const HEPCadSurfaceSolid::Point3D& source)
{
  target[0] = source[0];
  target[1] = source[1];
  target[2] = source[2];
}

HEPCadSurfaceSolid::Point3D makePoint3D(const double (&source)[3])
{
  return {source[0], source[1], source[2]};
}

/// The frame-and-scalars part of a record, shared by all six surface families.
BVHSurfaceRecord makeRecord(int kind, const HEPCadSurfaceSolid::Point3D& origin,
                            const HEPCadSurfaceSolid::Point3D& axisA, const HEPCadSurfaceSolid::Point3D& axisB,
                            std::vector<double> scalars, bool innerWall, bool trimmed)
{
  BVHSurfaceRecord record;
  record.kind = kind;
  fillPoint3(record.origin, origin);
  fillPoint3(record.axisA, axisA);
  fillPoint3(record.axisB, axisB);
  record.scalars = std::move(scalars);
  record.innerWall = innerWall;
  record.trimmed = trimmed;
  return record;
}

BVHSurfaceCurveRecord makeCurveRecord(const HEPCadSurfaceSolid::PlanarBoundaryCurve& curve)
{
  BVHSurfaceCurveRecord record;
  record.kind = static_cast<int>(curve.kind);
  record.lineStart[0] = curve.lineStart[0];
  record.lineStart[1] = curve.lineStart[1];
  record.lineEnd[0] = curve.lineEnd[0];
  record.lineEnd[1] = curve.lineEnd[1];
  record.center[0] = curve.center[0];
  record.center[1] = curve.center[1];
  record.radius = curve.radius;
  record.startAngle = curve.startAngle;
  record.endAngle = curve.endAngle;
  record.degree = curve.degree;
  record.poles.reserve(2 * curve.poles.size());
  for (const auto& pole : curve.poles) {
    record.poles.push_back(pole[0]);
    record.poles.push_back(pole[1]);
  }
  record.weights = curve.weights;
  record.knots = curve.knots;
  return record;
}

HEPCadSurfaceSolid::PlanarBoundaryCurve makeBoundaryCurve(const BVHSurfaceCurveRecord& record)
{
  HEPCadSurfaceSolid::PlanarBoundaryCurve curve;
  curve.kind = static_cast<HEPCadSurfaceSolid::PlanarBoundaryCurve::Kind>(record.kind);
  curve.lineStart = {record.lineStart[0], record.lineStart[1]};
  curve.lineEnd = {record.lineEnd[0], record.lineEnd[1]};
  curve.center = {record.center[0], record.center[1]};
  curve.radius = record.radius;
  curve.startAngle = record.startAngle;
  curve.endAngle = record.endAngle;
  curve.degree = record.degree;
  curve.poles.reserve(record.poles.size() / 2);
  for (size_t index = 0; index + 1 < record.poles.size(); index += 2) {
    curve.poles.push_back({record.poles[index], record.poles[index + 1]});
  }
  curve.weights = record.weights;
  curve.knots = record.knots;
  return curve;
}

/// Store an outer wire plus its holes as one flat curve list with per-wire sizes.
void storeCurveWires(BVHSurfaceRecord& record, const std::vector<HEPCadSurfaceSolid::PlanarBoundaryCurve>& outerWire,
                     const std::vector<std::vector<HEPCadSurfaceSolid::PlanarBoundaryCurve>>& innerWires)
{
  record.wireSizes.push_back(static_cast<int>(outerWire.size()));
  for (const auto& curve : outerWire) {
    record.curves.push_back(makeCurveRecord(curve));
  }
  for (const auto& innerWire : innerWires) {
    record.wireSizes.push_back(static_cast<int>(innerWire.size()));
    for (const auto& curve : innerWire) {
      record.curves.push_back(makeCurveRecord(curve));
    }
  }
}

/// The inverse of storeCurveWires. Returns false when the per-wire sizes do not add up to the
/// stored curve count, i.e. when the record is truncated or corrupt.
bool loadCurveWires(const BVHSurfaceRecord& record, std::vector<HEPCadSurfaceSolid::PlanarBoundaryCurve>& outerWire,
                    std::vector<std::vector<HEPCadSurfaceSolid::PlanarBoundaryCurve>>& innerWires)
{
  size_t consumed = 0;
  for (size_t wireIndex = 0; wireIndex < record.wireSizes.size(); ++wireIndex) {
    const int wireSize = record.wireSizes[wireIndex];
    if (wireSize < 0 || consumed + static_cast<size_t>(wireSize) > record.curves.size()) {
      return false;
    }
    auto& wire = wireIndex == 0 ? outerWire : innerWires.emplace_back();
    for (int curveIndex = 0; curveIndex < wireSize; ++curveIndex) {
      wire.push_back(makeBoundaryCurve(record.curves[consumed + curveIndex]));
    }
    consumed += static_cast<size_t>(wireSize);
  }
  return consumed == record.curves.size();
}

/// storeCurveWires/loadCurveWires for the polygon-vertex flavour of a planar surface.
void storePolygonWires(BVHSurfaceRecord& record, const std::vector<HEPCadSurfaceSolid::Point2D>& outerWire,
                       const std::vector<std::vector<HEPCadSurfaceSolid::Point2D>>& innerWires)
{
  const auto append = [&record](const std::vector<HEPCadSurfaceSolid::Point2D>& wire) {
    record.wireSizes.push_back(static_cast<int>(wire.size()));
    for (const auto& vertex : wire) {
      record.polygonPoints.push_back(vertex[0]);
      record.polygonPoints.push_back(vertex[1]);
    }
  };
  append(outerWire);
  for (const auto& innerWire : innerWires) {
    append(innerWire);
  }
}

bool loadPolygonWires(const BVHSurfaceRecord& record, std::vector<HEPCadSurfaceSolid::Point2D>& outerWire,
                      std::vector<std::vector<HEPCadSurfaceSolid::Point2D>>& innerWires)
{
  size_t consumed = 0;
  for (size_t wireIndex = 0; wireIndex < record.wireSizes.size(); ++wireIndex) {
    const int wireSize = record.wireSizes[wireIndex];
    if (wireSize < 0 || 2 * (consumed + static_cast<size_t>(wireSize)) > record.polygonPoints.size()) {
      return false;
    }
    auto& wire = wireIndex == 0 ? outerWire : innerWires.emplace_back();
    for (int vertexIndex = 0; vertexIndex < wireSize; ++vertexIndex) {
      const size_t offset = 2 * (consumed + vertexIndex);
      wire.push_back({record.polygonPoints[offset], record.polygonPoints[offset + 1]});
    }
    consumed += static_cast<size_t>(wireSize);
  }
  return 2 * consumed == record.polygonPoints.size();
}
/// @}

/// A rim's state on the solid's scale; the solid reports the worst over its rims.
HEPCadSurfaceSolid::NavigationReliability rimStateToReliability(RimState state)
{
  using Reliability = HEPCadSurfaceSolid::NavigationReliability;
  switch (state) {
    case RimState::Matched:
      return Reliability::Reliable;
    case RimState::Reversed:
      return Reliability::ReversedFaces;
    case RimState::Boundary:
      return Reliability::OpenSurfaceSet;
    case RimState::NonManifold:
      return Reliability::NonManifold;
  }
  return Reliability::Undetermined;
}
} // namespace

struct HEPCadSurfaceSolid::Impl {
  /// The faces while the solid is built, then the finished data; a new object at every CloseShape.
  std::shared_ptr<SurfaceData> data = std::make_shared<SurfaceData>();
  /// data->closure.rimRecords in the public form, built once by CloseShape so the accessor can hand out
  /// a reference. The two are the same data; only the state enum and the surface::Vec3 differ in type.
  std::vector<RimReport> rimReports;
  std::string accel; ///< asked for by SetAccel, empty for the environment

  /// True, after reporting it for \a method of \a owner, if the shape is defined and takes no more surfaces.
  bool refuseIfDefined(const HEPCadSurfaceSolid& owner, const char* method) const
  {
    if (!data->finished) {
      return false;
    }
    owner.Error(method, "Shape %s already fully defined. Not adding", owner.GetName());
    return true;
  }

  /// Append a built surface, and to \a records the record that rebuilds it.
  bool commit(std::shared_ptr<BoundedSurface> surface, BVHSurfaceRecord record,
              std::vector<BVHSurfaceRecord>& records)
  {
    records.push_back(std::move(record));
    data->surfaces.emplace_back(std::move(surface));
    return true;
  }
};

int BVHSurfaceRecord::expectedScalarCount(int recordKind)
{
  switch (recordKind) {
    case PlanarPolygon:
    case CurvedPlanar:
      return 0;
    case Cylindrical: // radius, heightMin, heightMax, phiStart, phiSweep
    case Spherical:   // radius, thetaMin, thetaMax, phiStart, phiSweep
      return 5;
    case Conical:  // radiusAtMin, radiusAtMax, heightMin, heightMax, phiStart, phiSweep
    case Toroidal: // majorRadius, minorRadius, phiStart, phiSweep, tubeStart, tubeSweep
      return 6;
    case FreeForm: // the type-6 layout, whose header states its length
      return -2;
    default:
      return -1;
  }
}

HEPCadSurfaceSolid::HEPCadSurfaceSolid() : TGeoBBox(), fImpl(new Impl)
{
}

HEPCadSurfaceSolid::HEPCadSurfaceSolid(const char* name) : TGeoBBox(name, 0., 0., 0.), fImpl(new Impl)
{
}

HEPCadSurfaceSolid::~HEPCadSurfaceSolid()
{
  delete fImpl;
}

bool HEPCadSurfaceSolid::AddPlanarSurface(const Point3D& origin, const Point3D& axisU, const Point3D& axisV,
                                         const std::vector<Point2D>& outerWire,
                                         const std::vector<std::vector<Point2D>>& innerWires)
{
  if (fImpl->refuseIfDefined(*this, "AddPlanarSurface")) {
    return false;
  }

  std::vector<Vec2> convertedOuterWire;
  convertedOuterWire.reserve(outerWire.size());
  for (const auto& vertex : outerWire) {
    convertedOuterWire.push_back(makeVec2(vertex));
  }

  std::vector<std::vector<Vec2>> convertedInnerWires;
  convertedInnerWires.reserve(innerWires.size());
  for (const auto& innerWire : innerWires) {
    auto& convertedInnerWire = convertedInnerWires.emplace_back();
    convertedInnerWire.reserve(innerWire.size());
    for (const auto& vertex : innerWire) {
      convertedInnerWire.push_back(makeVec2(vertex));
    }
  }

  auto surface = std::make_shared<PlanarBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(origin), makeVec3(axisU), makeVec3(axisV), convertedOuterWire, convertedInnerWires,
                           errorMessage)) {
    Error("AddPlanarSurface", "%s", errorMessage.c_str());
    return false;
  }
  if (surface->wasReoriented()) {
    Warning("AddPlanarSurface", "Shape %s: planar surface %d had a wire re-oriented to match its role", GetName(),
            static_cast<int>(fImpl->data->surfaces.size()));
  }

  auto record = makeRecord(BVHSurfaceRecord::PlanarPolygon, origin, axisU, axisV, {}, false, false);
  storePolygonWires(record, outerWire, innerWires);
  return fImpl->commit(std::move(surface), std::move(record), fRecords);
}

namespace
{
/// Translate a public PlanarBoundaryCurve wire into the internal Curve2D loop.
std::vector<Curve2D> makeCurveWire(const std::vector<HEPCadSurfaceSolid::PlanarBoundaryCurve>& wire)
{
  std::vector<Curve2D> curves;
  curves.reserve(wire.size());
  for (const auto& c : wire) {
    if (c.kind == HEPCadSurfaceSolid::PlanarBoundaryCurve::Arc) {
      curves.push_back(Curve2D::makeArc({c.center[0], c.center[1]}, c.radius, c.startAngle, c.endAngle));
    } else if (c.kind == HEPCadSurfaceSolid::PlanarBoundaryCurve::BSpline) {
      std::vector<Vec2> poles;
      poles.reserve(c.poles.size());
      for (const auto& pole : c.poles) {
        poles.push_back({pole[0], pole[1]});
      }
      curves.push_back(Curve2D::makeBSpline(c.degree, std::move(poles), c.weights, c.knots));
    } else {
      curves.push_back(Curve2D::makeLine({c.lineStart[0], c.lineStart[1]}, {c.lineEnd[0], c.lineEnd[1]}));
    }
  }
  return curves;
}

/// Translate public PlanarBoundaryCurve wires into internal Curve2D loops.
std::vector<std::vector<Curve2D>> makeCurveWires(
  const std::vector<std::vector<HEPCadSurfaceSolid::PlanarBoundaryCurve>>& wires)
{
  std::vector<std::vector<Curve2D>> loops;
  loops.reserve(wires.size());
  for (const auto& wire : wires) {
    loops.push_back(makeCurveWire(wire));
  }
  return loops;
}
} // namespace

bool HEPCadSurfaceSolid::AddCurvedPlanarSurface(const Point3D& origin, const Point3D& axisU, const Point3D& axisV,
                                               const std::vector<PlanarBoundaryCurve>& outerWire,
                                               const std::vector<std::vector<PlanarBoundaryCurve>>& innerWires)
{
  if (fImpl->refuseIfDefined(*this, "AddCurvedPlanarSurface")) {
    return false;
  }

  const std::vector<Curve2D> outerCurves = makeCurveWire(outerWire);
  const std::vector<std::vector<Curve2D>> innerCurves = makeCurveWires(innerWires);

  auto surface = std::make_shared<CurvedPlanarBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(origin), makeVec3(axisU), makeVec3(axisV), outerCurves, innerCurves,
                           errorMessage, wireJoinToleranceFor(fModelTolerance))) {
    Error("AddCurvedPlanarSurface", "%s", errorMessage.c_str());
    return false;
  }

  auto record = makeRecord(BVHSurfaceRecord::CurvedPlanar, origin, axisU, axisV, {}, false, false);
  storeCurveWires(record, outerWire, innerWires);
  return fImpl->commit(std::move(surface), std::move(record), fRecords);
}

bool HEPCadSurfaceSolid::AddCylindricalSurface(const Point3D& centerPoint, const Point3D& axis,
                                              const Point3D& referenceAxisU, double radius, double heightMin,
                                              double heightMax, double phiStart, double phiSweep, bool innerWall)
{
  if (fImpl->refuseIfDefined(*this, "AddCylindricalSurface")) {
    return false;
  }

  auto surface = std::make_shared<CylindricalBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(centerPoint), makeVec3(axis), makeVec3(referenceAxisU), radius, heightMin,
                           heightMax, phiStart, phiSweep, innerWall, errorMessage)) {
    Error("AddCylindricalSurface", "%s", errorMessage.c_str());
    return false;
  }

  return fImpl->commit(std::move(surface),
                       makeRecord(BVHSurfaceRecord::Cylindrical, centerPoint, axis, referenceAxisU,
                                  {radius, heightMin, heightMax, phiStart, phiSweep}, innerWall, false),
                       fRecords);
}

bool HEPCadSurfaceSolid::AddCylindricalSurface(const Point3D& centerPoint, const Point3D& axis,
                                              const Point3D& referenceAxisU, double radius, double heightMin,
                                              double heightMax, double phiStart, double phiSweep, bool innerWall,
                                              const std::vector<PlanarBoundaryCurve>& outerTrim,
                                              const std::vector<std::vector<PlanarBoundaryCurve>>& innerTrims)
{
  if (fImpl->refuseIfDefined(*this, "AddCylindricalSurface")) {
    return false;
  }

  const std::vector<Curve2D> outerCurves = makeCurveWire(outerTrim);
  const std::vector<std::vector<Curve2D>> innerCurves = makeCurveWires(innerTrims);

  auto surface = std::make_shared<CylindricalBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(centerPoint), makeVec3(axis), makeVec3(referenceAxisU), radius, heightMin,
                           heightMax, phiStart, phiSweep, innerWall, outerCurves, innerCurves, errorMessage,
                           wireJoinToleranceFor(fModelTolerance))) {
    Error("AddCylindricalSurface", "%s", errorMessage.c_str());
    return false;
  }

  auto record = makeRecord(BVHSurfaceRecord::Cylindrical, centerPoint, axis, referenceAxisU,
                           {radius, heightMin, heightMax, phiStart, phiSweep}, innerWall, true);
  storeCurveWires(record, outerTrim, innerTrims);
  return fImpl->commit(std::move(surface), std::move(record), fRecords);
}

bool HEPCadSurfaceSolid::AddSphericalSurface(const Point3D& center, const Point3D& polarAxis,
                                            const Point3D& referenceAxisU, double radius, double thetaMin,
                                            double thetaMax, double phiStart, double phiSweep, bool innerWall)
{
  if (fImpl->refuseIfDefined(*this, "AddSphericalSurface")) {
    return false;
  }

  auto surface = std::make_shared<SphericalBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(center), makeVec3(polarAxis), makeVec3(referenceAxisU), radius, thetaMin,
                           thetaMax, phiStart, phiSweep, innerWall, errorMessage)) {
    Error("AddSphericalSurface", "%s", errorMessage.c_str());
    return false;
  }

  return fImpl->commit(std::move(surface),
                       makeRecord(BVHSurfaceRecord::Spherical, center, polarAxis, referenceAxisU,
                                  {radius, thetaMin, thetaMax, phiStart, phiSweep}, innerWall, false),
                       fRecords);
}

bool HEPCadSurfaceSolid::AddSphericalSurface(const Point3D& center, const Point3D& polarAxis,
                                            const Point3D& referenceAxisU, double radius, double thetaMin,
                                            double thetaMax, double phiStart, double phiSweep, bool innerWall,
                                            const std::vector<PlanarBoundaryCurve>& outerTrim,
                                            const std::vector<std::vector<PlanarBoundaryCurve>>& innerTrims)
{
  if (fImpl->refuseIfDefined(*this, "AddSphericalSurface")) {
    return false;
  }

  const std::vector<Curve2D> outerCurves = makeCurveWire(outerTrim);
  const std::vector<std::vector<Curve2D>> innerCurves = makeCurveWires(innerTrims);

  auto surface = std::make_shared<SphericalBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(center), makeVec3(polarAxis), makeVec3(referenceAxisU), radius, thetaMin,
                           thetaMax, phiStart, phiSweep, innerWall, outerCurves, innerCurves, errorMessage,
                           wireJoinToleranceFor(fModelTolerance))) {
    Error("AddSphericalSurface", "%s", errorMessage.c_str());
    return false;
  }

  auto record = makeRecord(BVHSurfaceRecord::Spherical, center, polarAxis, referenceAxisU,
                           {radius, thetaMin, thetaMax, phiStart, phiSweep}, innerWall, true);
  storeCurveWires(record, outerTrim, innerTrims);
  return fImpl->commit(std::move(surface), std::move(record), fRecords);
}

bool HEPCadSurfaceSolid::AddConicalSurface(const Point3D& centerPoint, const Point3D& axis,
                                          const Point3D& referenceAxisU, double radiusAtMin, double radiusAtMax,
                                          double heightMin, double heightMax, double phiStart, double phiSweep,
                                          bool innerWall)
{
  if (fImpl->refuseIfDefined(*this, "AddConicalSurface")) {
    return false;
  }

  auto surface = std::make_shared<ConicalBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(centerPoint), makeVec3(axis), makeVec3(referenceAxisU), radiusAtMin,
                           radiusAtMax, heightMin, heightMax, phiStart, phiSweep, innerWall, errorMessage)) {
    Error("AddConicalSurface", "%s", errorMessage.c_str());
    return false;
  }

  return fImpl->commit(std::move(surface),
                       makeRecord(BVHSurfaceRecord::Conical, centerPoint, axis, referenceAxisU,
                                  {radiusAtMin, radiusAtMax, heightMin, heightMax, phiStart, phiSweep}, innerWall,
                                  false),
                       fRecords);
}

bool HEPCadSurfaceSolid::AddConicalSurface(const Point3D& centerPoint, const Point3D& axis,
                                          const Point3D& referenceAxisU, double radiusAtMin, double radiusAtMax,
                                          double heightMin, double heightMax, double phiStart, double phiSweep,
                                          bool innerWall, const std::vector<PlanarBoundaryCurve>& outerTrim,
                                          const std::vector<std::vector<PlanarBoundaryCurve>>& innerTrims)
{
  if (fImpl->refuseIfDefined(*this, "AddConicalSurface")) {
    return false;
  }

  const std::vector<Curve2D> outerCurves = makeCurveWire(outerTrim);
  const std::vector<std::vector<Curve2D>> innerCurves = makeCurveWires(innerTrims);

  auto surface = std::make_shared<ConicalBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(centerPoint), makeVec3(axis), makeVec3(referenceAxisU), radiusAtMin,
                           radiusAtMax, heightMin, heightMax, phiStart, phiSweep, innerWall, outerCurves,
                           innerCurves, errorMessage, wireJoinToleranceFor(fModelTolerance))) {
    Error("AddConicalSurface", "%s", errorMessage.c_str());
    return false;
  }

  auto record = makeRecord(BVHSurfaceRecord::Conical, centerPoint, axis, referenceAxisU,
                           {radiusAtMin, radiusAtMax, heightMin, heightMax, phiStart, phiSweep}, innerWall, true);
  storeCurveWires(record, outerTrim, innerTrims);
  return fImpl->commit(std::move(surface), std::move(record), fRecords);
}

bool HEPCadSurfaceSolid::AddToroidalSurface(const Point3D& centerPoint, const Point3D& axis,
                                           const Point3D& referenceAxisU, double majorRadius, double minorRadius,
                                           double phiStart, double phiSweep, double tubeStart, double tubeSweep,
                                           bool innerWall)
{
  if (fImpl->refuseIfDefined(*this, "AddToroidalSurface")) {
    return false;
  }

  auto surface = std::make_shared<TorusBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(centerPoint), makeVec3(axis), makeVec3(referenceAxisU), majorRadius, minorRadius,
                           phiStart, phiSweep, tubeStart, tubeSweep, innerWall, errorMessage)) {
    Error("AddToroidalSurface", "%s", errorMessage.c_str());
    return false;
  }

  return fImpl->commit(std::move(surface),
                       makeRecord(BVHSurfaceRecord::Toroidal, centerPoint, axis, referenceAxisU,
                                  {majorRadius, minorRadius, phiStart, phiSweep, tubeStart, tubeSweep}, innerWall,
                                  false),
                       fRecords);
}

bool HEPCadSurfaceSolid::AddToroidalSurface(const Point3D& centerPoint, const Point3D& axis,
                                           const Point3D& referenceAxisU, double majorRadius, double minorRadius,
                                           double phiStart, double phiSweep, double tubeStart, double tubeSweep,
                                           bool innerWall, const std::vector<PlanarBoundaryCurve>& outerTrim,
                                           const std::vector<std::vector<PlanarBoundaryCurve>>& innerTrims)
{
  if (fImpl->refuseIfDefined(*this, "AddToroidalSurface")) {
    return false;
  }

  const std::vector<Curve2D> outerCurves = makeCurveWire(outerTrim);
  const std::vector<std::vector<Curve2D>> innerCurves = makeCurveWires(innerTrims);

  auto surface = std::make_shared<TorusBoundedSurface>();
  std::string errorMessage;
  if (!surface->initialize(makeVec3(centerPoint), makeVec3(axis), makeVec3(referenceAxisU), majorRadius, minorRadius,
                           phiStart, phiSweep, tubeStart, tubeSweep, innerWall, outerCurves, innerCurves,
                           errorMessage, wireJoinToleranceFor(fModelTolerance))) {
    Error("AddToroidalSurface", "%s", errorMessage.c_str());
    return false;
  }

  auto record = makeRecord(BVHSurfaceRecord::Toroidal, centerPoint, axis, referenceAxisU,
                           {majorRadius, minorRadius, phiStart, phiSweep, tubeStart, tubeSweep}, innerWall, true);
  storeCurveWires(record, outerTrim, innerTrims);
  return fImpl->commit(std::move(surface), std::move(record), fRecords);
}

bool HEPCadSurfaceSolid::AddFreeFormSurface(const std::vector<double>& params,
                                           const std::vector<PlanarBoundaryCurve>& outerTrim,
                                           const std::vector<std::vector<PlanarBoundaryCurve>>& innerTrims)
{
  if (fImpl->refuseIfDefined(*this, "AddFreeFormSurface")) {
    return false;
  }
  hepcad::freeform::BSplineFaceRecord face;
  std::string errorMessage;
  if (!hepcad::freeform::unpackBSplineRecord(params.data(), params.size(), face, errorMessage)) {
    Error("AddFreeFormSurface", "%s", errorMessage.c_str());
    return false;
  }
  auto surface = std::make_shared<FreeFormBoundedSurface>();
  if (!surface->initialize(face.surface, makeCurveWire(outerTrim), makeCurveWires(innerTrims), face.reversed,
                           face.capacity, errorMessage, wireJoinToleranceFor(fModelTolerance))) {
    Error("AddFreeFormSurface", "%s", errorMessage.c_str());
    return false;
  }
  auto record = makeRecord(BVHSurfaceRecord::FreeForm, {0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}, params, false, true);
  storeCurveWires(record, outerTrim, innerTrims);
  return fImpl->commit(std::move(surface), std::move(record), fRecords);
}

void HEPCadSurfaceSolid::SetAccel(const char* name)
{
  fImpl->accel = name == nullptr ? "" : name;
}

void HEPCadSurfaceSolid::CloseShape(bool check)
{
  // An empty surface set is unknown, not closed: leave it undefined (Undetermined) and keep the streamed bounding box.
  if (fImpl->data->surfaces.empty()) {
    Error("CloseShape", "Shape %s has no bounded surfaces; it stays undefined and reports itself not navigable",
          GetName());
    return;
  }

  hepcad::surface::SurfaceBuildOptions options;
  options.accel = fImpl->accel.empty() ? hepcad::accelFromEnvironment("HEPCAD_SURFACE_ACCEL")
                                       : hepcad::accelFromName(fImpl->accel.c_str());
  fImpl->data = buildSurfaceData(fImpl->data->surfaces, fModelTolerance, options);
  ComputeBBox();

  fImpl->rimReports.clear();
  fImpl->rimReports.reserve(fImpl->data->closure.rimRecords.size());
  for (const RimRecord& record : fImpl->data->closure.rimRecords) {
    RimReport report;
    report.surface = record.surfaceIndex;
    report.rimOnSurface = record.rimIndexOnSurface;
    report.closed = record.closed;
    report.chords = record.chords;
    report.unmatchedChords = record.unmatchedChords;
    report.length = record.length;
    report.unmatchedLength = record.unmatchedLength;
    report.maxIsolation = record.maxIsolation;
    report.maxIsolationPoint = {record.maxIsolationPoint.xCoord, record.maxIsolationPoint.yCoord,
                                record.maxIsolationPoint.zCoord};
    report.maxIsolationFace = record.maxIsolationFace;
    report.state = rimStateToReliability(record.state);
    fImpl->rimReports.push_back(report);
  }

  if (check) {
    const auto& closure = fImpl->data->closure;
    // State the consequence, not only the counts.
    if (closure.edgeIdentityAvailable && closure.boundaryRims > 0) {
      // counted by edge identity, so it says a face is missing
      Error("CloseShape",
            "Shape %s is NOT a closed surface: %d of its %d source edge(s) have only one face and %d more than two, "
            "leaving %d of %d trim loop(s) open; navigation is unreliable, see GetRimReports().",
            GetName(), closure.edgeBoundaryCount, closure.edgeIncidences, closure.edgeNonManifoldCount,
            closure.boundaryRims, closure.rims);
    } else if (closure.boundaryRims > 0) {
      Error("CloseShape",
            "Shape %s is NOT a closed surface: %d of %d trim loop(s) have no neighbouring face within %g cm, leaving "
            "%g cm of %g cm of boundary open (loneliest chord %g cm); navigation is unreliable, see GetRimReports().",
            GetName(), closure.boundaryRims, closure.rims, closure.rimEpsilon, closure.unmatchedRimLength,
            closure.totalRimLength, closure.maxRimIsolation);
    }
    if (closure.nonManifoldRims > 0) {
      Error("CloseShape",
            "Shape %s is NOT a 2-manifold: %d of %d trim loop(s) run along two or more other faces; navigation is "
            "unreliable, see GetRimReports().",
            GetName(), closure.nonManifoldRims, closure.rims);
    }
    if (!closure.orientationConsistent) {
      Error("CloseShape",
            "Shape %s has %d inconsistently oriented (reversed) trim loop(s); navigation is unreliable, see "
            "GetRimReports().",
            GetName(), closure.reversedRims);
    }
    if (closure.closed && closure.signedVolume < 0.) {
      Warning("CloseShape",
              "Shape %s has inward-pointing surface normals (signed volume %g); navigation expects outward normals",
              GetName(), closure.signedVolume);
    }
  }
}

int HEPCadSurfaceSolid::GetNsurfaces() const
{
  return static_cast<int>(fImpl->data->surfaces.size());
}

bool HEPCadSurfaceSolid::IsDefined() const
{
  return fImpl->data->finished;
}

void HEPCadSurfaceSolid::SetModelTolerance(double toleranceCm)
{
  if (!(toleranceCm >= 0.) || !std::isfinite(toleranceCm)) {
    Error("SetModelTolerance", "Shape %s: ignoring a non-finite or negative model tolerance %g; it stays %g",
          GetName(), toleranceCm, fModelTolerance);
    return;
  }
  fModelTolerance = toleranceCm;
}

bool HEPCadSurfaceSolid::HasBVH() const
{
  return !fImpl->data->accel.empty();
}

bool HEPCadSurfaceSolid::GetBVHRootBounds(Point3D& lower, Point3D& upper) const
{
  if (!HasBVH()) {
    return false;
  }
  const auto rootBox = fImpl->data->accel.rootBox();
  for (int dimension = 0; dimension < 3; ++dimension) {
    lower[dimension] = rootBox.min[dimension] + fImpl->data->frame.centre[dimension];
    upper[dimension] = rootBox.max[dimension] + fImpl->data->frame.centre[dimension];
  }
  return true;
}

int HEPCadSurfaceSolid::CountBVHRayCandidates(const Point3D& point, const Point3D& direction) const
{
  return surface::countRayCandidates(*fImpl->data, point.data(), direction.data());
}

bool HEPCadSurfaceSolid::IsClosed() const
{
  return fImpl->data->finished && fImpl->data->closure.closed;
}

bool HEPCadSurfaceSolid::IsOrientationConsistent() const
{
  return fImpl->data->finished && fImpl->data->closure.orientationConsistent;
}

HEPCadSurfaceSolid::NavigationReliability HEPCadSurfaceSolid::GetNavigationReliability() const
{
  static_assert(int(NavigationReliability::Undetermined) == int(Reliability::Undetermined) &&
                int(NavigationReliability::Reliable) == int(Reliability::Reliable) &&
                int(NavigationReliability::ReversedFaces) == int(Reliability::ReversedFaces) &&
                int(NavigationReliability::OpenSurfaceSet) == int(Reliability::OpenSurfaceSet) &&
                int(NavigationReliability::NonManifold) == int(Reliability::NonManifold));
  if (!fImpl->data->finished) {
    return NavigationReliability::Undetermined;
  }
  return static_cast<NavigationReliability>(fImpl->data->reliability);
}

bool HEPCadSurfaceSolid::IsNavigable() const
{
  return GetNavigationReliability() == NavigationReliability::Reliable;
}

const char* HEPCadSurfaceSolid::GetNavigationReliabilityName(NavigationReliability reliability)
{
  switch (reliability) {
    case NavigationReliability::Undetermined:
      return "undetermined";
    case NavigationReliability::Reliable:
      return "reliable";
    case NavigationReliability::ReversedFaces:
      return "reversed-faces";
    case NavigationReliability::OpenSurfaceSet:
      return "open-surface-set";
    case NavigationReliability::NonManifold:
      return "non-manifold";
  }
  return "unknown";
}

int HEPCadSurfaceSolid::GetBoundaryEdgeCount() const
{
  return fImpl->data->closure.boundaryEdges;
}

int HEPCadSurfaceSolid::GetNonManifoldEdgeCount() const
{
  return fImpl->data->closure.nonManifoldEdges;
}

int HEPCadSurfaceSolid::GetReversedEdgeCount() const
{
  return fImpl->data->closure.reversedEdges;
}

double HEPCadSurfaceSolid::GetMaxRimIsolation() const
{
  return fImpl->data->closure.maxRimIsolation;
}

bool HEPCadSurfaceSolid::SetSurfaceBoundaryEdges(int surfaceIndex, const std::vector<unsigned int>& edgeIds,
                                                const std::vector<unsigned char>& edgeFlags)
{
  if (surfaceIndex < 0 || surfaceIndex >= static_cast<int>(fImpl->data->surfaces.size()) ||
      surfaceIndex >= static_cast<int>(fRecords.size())) {
    Error("SetSurfaceBoundaryEdges", "Shape %s: surface index %d is out of range (%d surface(s))", GetName(),
          surfaceIndex, GetNsurfaces());
    return false;
  }
  if (edgeIds.size() != edgeFlags.size()) {
    Error("SetSurfaceBoundaryEdges", "Shape %s: surface %d was given %d edge id(s) and %d flag(s)", GetName(),
          surfaceIndex, static_cast<int>(edgeIds.size()), static_cast<int>(edgeFlags.size()));
    return false;
  }
  std::vector<BoundedSurface::BoundaryEdgeRef> refs;
  refs.reserve(edgeIds.size());
  for (size_t index = 0; index < edgeIds.size(); ++index) {
    BoundedSurface::BoundaryEdgeRef ref;
    ref.edgeId = edgeIds[index];
    ref.reversed = (edgeFlags[index] & kEdgeReversed) != 0;
    ref.degenerate = (edgeFlags[index] & kEdgeDegenerate) != 0;
    ref.anchored = (edgeFlags[index] & kEdgeAnchored) != 0;
    refs.push_back(ref);
  }
  fImpl->data->surfaces[static_cast<size_t>(surfaceIndex)]->setBoundaryEdges(std::move(refs));
  fRecords[static_cast<size_t>(surfaceIndex)].boundaryEdgeIds = edgeIds;
  fRecords[static_cast<size_t>(surfaceIndex)].boundaryEdgeFlags = edgeFlags;
  return true;
}

bool HEPCadSurfaceSolid::HasEdgeIdentity() const
{
  return fImpl->data->closure.edgeIdentityAvailable;
}

int HEPCadSurfaceSolid::GetSourceEdgeCount() const
{
  return fImpl->data->closure.edgeIncidences;
}

int HEPCadSurfaceSolid::GetSharedSourceEdgeCount() const
{
  return fImpl->data->closure.edgeSharedCount;
}

int HEPCadSurfaceSolid::GetBoundarySourceEdgeCount() const
{
  return fImpl->data->closure.edgeBoundaryCount;
}

int HEPCadSurfaceSolid::GetNonManifoldSourceEdgeCount() const
{
  return fImpl->data->closure.edgeNonManifoldCount;
}

int HEPCadSurfaceSolid::GetReversedSourceEdgeCount() const
{
  return fImpl->data->closure.edgeReversedCount;
}

int HEPCadSurfaceSolid::GetDegenerateSourceEdgeCount() const
{
  return fImpl->data->closure.edgeDegenerateCount;
}

double HEPCadSurfaceSolid::GetMaxSharedEdgeDeviation() const
{
  return fImpl->data->closure.maxSharedEdgeDeviation;
}

int HEPCadSurfaceSolid::GetMeasuredSharedEdgeCount() const
{
  return fImpl->data->closure.sharedEdgesMeasured;
}

int HEPCadSurfaceSolid::GetUnmeasuredSharedEdgeCount() const
{
  return fImpl->data->closure.sharedEdgesUnmeasured;
}

double HEPCadSurfaceSolid::GetRimChordResolution() const
{
  return fImpl->data->closure.rimChordResolution;
}

double HEPCadSurfaceSolid::GetRimMatchTolerance() const
{
  return fImpl->data->closure.rimEpsilon;
}

double HEPCadSurfaceSolid::GetTotalRimLength() const
{
  return fImpl->data->closure.totalRimLength;
}

double HEPCadSurfaceSolid::GetUnmatchedRimLength() const
{
  return fImpl->data->closure.unmatchedRimLength;
}

int HEPCadSurfaceSolid::GetRimCount() const
{
  return fImpl->data->closure.rims;
}

int HEPCadSurfaceSolid::GetMatchedRimCount() const
{
  return fImpl->data->closure.matchedRims;
}

int HEPCadSurfaceSolid::GetBoundaryRimCount() const
{
  return fImpl->data->closure.boundaryRims;
}

int HEPCadSurfaceSolid::GetNonManifoldRimCount() const
{
  return fImpl->data->closure.nonManifoldRims;
}

int HEPCadSurfaceSolid::GetReversedRimCount() const
{
  return fImpl->data->closure.reversedRims;
}

const std::vector<HEPCadSurfaceSolid::RimReport>& HEPCadSurfaceSolid::GetRimReports() const
{
  return fImpl->rimReports;
}

void HEPCadSurfaceSolid::GetSurfaceCapacityContributions(std::vector<double>& contributions) const
{
  contributions.clear();
  contributions.reserve(fImpl->data->surfaces.size());
  for (const auto& surface : fImpl->data->surfaces) {
    contributions.push_back(surface == nullptr ? 0. : surface->capacityContribution());
  }
}

void HEPCadSurfaceSolid::ComputeBBox()
{
  double half[3];
  computeBounds(*fImpl->data, fOrigin, half);
  fDX = half[0];
  fDY = half[1];
  fDZ = half[2];
}

void HEPCadSurfaceSolid::GetMeshNumbers(int& nvert, int& nsegs, int& npols) const
{
  nvert = GetNmeshVertices();
  npols = static_cast<int>(fImpl->data->displayTriangles.size());
  nsegs = 3 * npols;
}

int HEPCadSurfaceSolid::GetNmeshVertices() const
{
  return static_cast<int>(fImpl->data->displayVertices.size());
}

namespace
{
/// The deterministic R2 low-discrepancy pair in [0,1)^2, so a shape's sample points depend on the shape alone.
void r2Pair(long long index, double& firstCoordinate, double& secondCoordinate)
{
  constexpr double kAlpha1 = 0.7548776662466927; // 1 / plastic number
  constexpr double kAlpha2 = 0.5698402909980532; // 1 / plastic number^2
  const double shifted = static_cast<double>(index + 1);
  firstCoordinate = std::fmod(0.5 + kAlpha1 * shifted, 1.);
  secondCoordinate = std::fmod(0.5 + kAlpha2 * shifted, 1.);
}
} // namespace

/// Newton on the patch distance along the patch normal; returns whether the point reached the surface.
bool HEPCadSurfaceSolid::ProjectOntoPatch(int surfaceIndex, double* point) const
{
  if (surfaceIndex < 0 || static_cast<size_t>(surfaceIndex) >= fImpl->data->surfaces.size()) {
    return false;
  }
  surface::Vec3 current = makeVec3(point);
  if (!hepcad::surface::projectOntoPatch(*fImpl->data->surfaces[surfaceIndex], current, kSurfacePointTolerance)) {
    return false;
  }
  point[0] = current.xCoord;
  point[1] = current.yCoord;
  point[2] = current.zCoord;
  return true;
}

Bool_t HEPCadSurfaceSolid::GetPointsOnSegments(Int_t npoints, Double_t* array) const
{
  if (array == nullptr || npoints <= 0 || fImpl->data->displayVertices.empty()) {
    return kFALSE;
  }
  const int vertexCount = static_cast<int>(fImpl->data->displayVertices.size());
  // Below the mesh size, decline so ROOT uses SetPoints(), whose vertices all lie on patches.
  if (npoints < vertexCount) {
    return kFALSE;
  }

  auto writeVertex = [&](int slot, const surface::Vec3& vertex) {
    array[3 * slot + 0] = vertex.xCoord;
    array[3 * slot + 1] = vertex.yCoord;
    array[3 * slot + 2] = vertex.zCoord;
  };

  for (int vertexIndex = 0; vertexIndex < vertexCount; ++vertexIndex) {
    writeVertex(vertexIndex, fImpl->data->displayVertices[vertexIndex]);
  }

  const int extraCount = npoints - vertexCount;
  const int triangleCount = static_cast<int>(fImpl->data->displayTriangles.size());
  if (extraCount == 0) {
    return kTRUE;
  }
  if (triangleCount == 0 || fImpl->data->displayTriangleSurface.size() != fImpl->data->displayTriangles.size()) {
    // No triangles (or a mesh built before the provenance existed): repeat vertices rather than
    // leave the tail of the buffer uninitialised, which the caller would read as coordinates.
    for (int extraIndex = 0; extraIndex < extraCount; ++extraIndex) {
      writeVertex(vertexCount + extraIndex, fImpl->data->displayVertices[extraIndex % vertexCount]);
    }
    return kTRUE;
  }

  for (int extraIndex = 0; extraIndex < extraCount; ++extraIndex) {
    // Stride over the triangles rather than walking them in order, so a request that cannot cover
    // every triangle still spreads over the whole solid instead of over its first few faces.
    const int triangleIndex =
      static_cast<int>((static_cast<long long>(extraIndex) * triangleCount) / extraCount) % triangleCount;
    const auto& triangle = fImpl->data->displayTriangles[triangleIndex];
    const surface::Vec3& cornerA = fImpl->data->displayVertices[triangle[0]];
    const surface::Vec3& cornerB = fImpl->data->displayVertices[triangle[1]];
    const surface::Vec3& cornerC = fImpl->data->displayVertices[triangle[2]];

    double firstCoordinate = 0.;
    double secondCoordinate = 0.;
    r2Pair(extraIndex, firstCoordinate, secondCoordinate);
    if (firstCoordinate + secondCoordinate > 1.) {
      firstCoordinate = 1. - firstCoordinate;
      secondCoordinate = 1. - secondCoordinate;
    }
    const double weightA = 1. - firstCoordinate - secondCoordinate;
    double candidate[3] = {weightA * cornerA.xCoord + firstCoordinate * cornerB.xCoord + secondCoordinate * cornerC.xCoord,
                           weightA * cornerA.yCoord + firstCoordinate * cornerB.yCoord + secondCoordinate * cornerC.yCoord,
                           weightA * cornerA.zCoord + firstCoordinate * cornerB.zCoord + secondCoordinate * cornerC.zCoord};

    if (!ProjectOntoPatch(fImpl->data->displayTriangleSurface[triangleIndex], candidate)) {
      // fall back to a vertex of the sampled triangle, which is on the patch
      candidate[0] = cornerA.xCoord;
      candidate[1] = cornerA.yCoord;
      candidate[2] = cornerA.zCoord;
    }
    array[3 * (vertexCount + extraIndex) + 0] = candidate[0];
    array[3 * (vertexCount + extraIndex) + 1] = candidate[1];
    array[3 * (vertexCount + extraIndex) + 2] = candidate[2];
  }
  return kTRUE;
}

TBuffer3D* HEPCadSurfaceSolid::MakeBuffer3D() const
{
  int nvert = 0;
  int nsegs = 0;
  int npols = 0;
  GetMeshNumbers(nvert, nsegs, npols);
  auto buff = new TBuffer3D(TBuffer3DTypes::kGeneric, nvert, 3 * nvert, nsegs, 3 * nsegs, npols, 6 * npols);
  if (buff != nullptr) {
    SetPoints(buff->fPnts);
    SetSegsAndPols(*buff);
  }
  return buff;
}

void HEPCadSurfaceSolid::Print(Option_t*) const
{
  std::cout << "=== BVH surface solid " << GetName() << " having " << GetNsurfaces() << " bounded surfaces\n";
  const auto reliability = GetNavigationReliability();
  std::cout << "    navigation: " << GetNavigationReliabilityName(reliability);
  if (reliability != NavigationReliability::Reliable && reliability != NavigationReliability::Undetermined) {
    std::cout << " (UNRELIABLE; boundary=" << GetBoundaryEdgeCount() << " non-manifold=" << GetNonManifoldEdgeCount()
              << " reversed=" << GetReversedEdgeCount() << ")";
  }
  std::cout << "\n    model tolerance: ";
  if (fModelTolerance > 0.) {
    std::cout << fModelTolerance << " cm (from the source model)";
  } else {
    std::cout << "not stated";
  }
  // the identity counts first: when present they are the verdict
  if (HasEdgeIdentity()) {
    std::cout << "\n    edge identity: " << GetSourceEdgeCount() << " source edge(s), shared=" << GetSharedSourceEdgeCount()
              << " boundary=" << GetBoundarySourceEdgeCount() << " non-manifold=" << GetNonManifoldSourceEdgeCount()
              << " reversed=" << GetReversedSourceEdgeCount() << " degenerate=" << GetDegenerateSourceEdgeCount()
              << "\n    shared edge deviation: max " << GetMaxSharedEdgeDeviation() << " cm over "
              << GetMeasuredSharedEdgeCount() << " measured edge(s)";
    if (GetUnmeasuredSharedEdgeCount() > 0) {
      std::cout << " (" << GetUnmeasuredSharedEdgeCount() << " not measurable: parametric-rectangle trim)";
    }
  }
  // The isolation, and the resolution that widened the band it was judged in, always together: the
  // number is how alone the loneliest chord is, not how far apart two faces are.
  if (GetRimCount() > 0) {
    std::cout << "\n    rim isolation: max " << GetMaxRimIsolation() << " cm (chord resolution "
              << GetRimChordResolution() << " cm, declared tolerance " << GetRimMatchTolerance() << " cm)"
              << "\n    rims: " << GetRimCount() << " (matched=" << GetMatchedRimCount()
              << " boundary=" << GetBoundaryRimCount() << " non-manifold=" << GetNonManifoldRimCount()
              << " reversed=" << GetReversedRimCount() << "), open " << GetUnmatchedRimLength() << " of "
              << GetTotalRimLength() << " cm";
  }
  std::cout << "\n";
}

void HEPCadSurfaceSolid::SetPoints(double* points) const
{
  int coordinateIndex = 0;
  for (const auto& vertex : fImpl->data->displayVertices) {
    points[coordinateIndex++] = vertex.xCoord;
    points[coordinateIndex++] = vertex.yCoord;
    points[coordinateIndex++] = vertex.zCoord;
  }
}

void HEPCadSurfaceSolid::SetPoints(Float_t* points) const
{
  int coordinateIndex = 0;
  for (const auto& vertex : fImpl->data->displayVertices) {
    points[coordinateIndex++] = vertex.xCoord;
    points[coordinateIndex++] = vertex.yCoord;
    points[coordinateIndex++] = vertex.zCoord;
  }
}

void HEPCadSurfaceSolid::SetSegsAndPols(TBuffer3D& buff) const
{
  const int color = GetBasicColor();
  int* segs = buff.fSegs;
  int* pols = buff.fPols;
  int segmentDataIndex = 0;
  int polygonDataIndex = 0;
  int segmentIndex = 0;
  for (const auto& triangle : fImpl->data->displayTriangles) {
    pols[polygonDataIndex++] = color;
    pols[polygonDataIndex++] = 3;
    for (int triangleEdge = 0; triangleEdge < 3; ++triangleEdge) {
      const int nextTriangleEdge = (triangleEdge + 1) % 3;
      segs[segmentDataIndex++] = color;
      segs[segmentDataIndex++] = triangle[triangleEdge];
      segs[segmentDataIndex++] = triangle[nextTriangleEdge];
      pols[polygonDataIndex + 2 - triangleEdge] = segmentIndex++;
    }
    polygonDataIndex += 3;
  }
}

const TBuffer3D& HEPCadSurfaceSolid::GetBuffer3D(int reqSections, Bool_t localFrame) const
{
  static TBuffer3D buffer(TBuffer3DTypes::kGeneric);

  FillBuffer3D(buffer, reqSections, localFrame);

  int nvert = 0;
  int nsegs = 0;
  int npols = 0;
  GetMeshNumbers(nvert, nsegs, npols);

  if (reqSections & TBuffer3D::kRawSizes) {
    if (buffer.SetRawSizes(nvert, 3 * nvert, nsegs, 3 * nsegs, npols, 6 * npols)) {
      buffer.SetSectionsValid(TBuffer3D::kRawSizes);
    }
  }
  if ((reqSections & TBuffer3D::kRaw) && buffer.SectionsValid(TBuffer3D::kRawSizes)) {
    SetPoints(buffer.fPnts);
    if (!buffer.fLocalFrame) {
      TransformPoints(buffer.fPnts, buffer.NbPnts());
    }
    SetSegsAndPols(buffer);
    buffer.SetSectionsValid(TBuffer3D::kRaw);
  }

  return buffer;
}

bool HEPCadSurfaceSolid::Contains(const Double_t* point) const
{
  return Classify(point) != hepcad::PointClass::Outside;
}

hepcad::PointClass HEPCadSurfaceSolid::Classify(const Double_t* point) const
{
  return surface::classify(*fImpl->data, point);
}

bool HEPCadSurfaceSolid::ContainsAlongDirection(const Double_t* point, const Double_t* direction) const
{
  return surface::containsAlongDirection(*fImpl->data, point, direction);
}

bool HEPCadSurfaceSolid::Contains_Loop(const Double_t* point) const
{
  return surface::containsLoop(*fImpl->data, point);
}

void HEPCadSurfaceSolid::DescribeContainsCrossings(const Point3D& point,
                                                  std::vector<ContainsCrossing>& bvhCrossings,
                                                  std::vector<ContainsCrossing>& loopCrossings) const
{
  const surface::Vec3& testDirection = surface::detail::containsTestDirection();
  const Point3D direction{testDirection.xCoord, testDirection.yCoord, testDirection.zCoord};
  DescribeContainsCrossings(point, direction, bvhCrossings, loopCrossings);
}

void HEPCadSurfaceSolid::DescribeContainsCrossings(const Point3D& point, const Point3D& direction,
                                                  std::vector<ContainsCrossing>& bvhCrossings,
                                                  std::vector<ContainsCrossing>& loopCrossings) const
{
  bvhCrossings.clear();
  loopCrossings.clear();
  const SurfaceData& data = *fImpl->data;
  if (data.surfaces.empty()) {
    return;
  }
  const surface::Vec3 testPoint = makeVec3(point.data());
  const surface::Vec3 testDirection = normalized(makeVec3(direction.data()));

  auto collect = [&](std::vector<RayHit>& hits, std::vector<ContainsCrossing>& out) {
    std::sort(hits.begin(), hits.end(),
              [](const RayHit& first, const RayHit& second) { return first.distance < second.distance; });
    out.reserve(hits.size());
    for (const auto& hit : hits) {
      out.push_back({hit.distance, dot(hit.normal, testDirection), hit.onTrimBoundary, hit.outsideTrim});
    }
  };

  std::vector<RayHit> loopHits;
  for (const auto& patch : data.surfaces) {
    patch->appendIntersections(testPoint, testDirection, kRayTolerance, surface::kBig, loopHits);
  }
  collect(loopHits, loopCrossings);

  if (!data.accel.empty()) {
    std::vector<RayHit> bvhHits;
    surface::visitRayCandidates(data, testPoint, testDirection, [&](const BoundedSurface& patch) {
      patch.appendIntersections(testPoint, testDirection, kRayTolerance, surface::kBig, bvhHits);
    });
    collect(bvhHits, bvhCrossings);
  }
}

Double_t HEPCadSurfaceSolid::DistFromOutside(const Double_t* point, const Double_t* dir, Int_t iact, Double_t stepmax,
                                            Double_t* safe) const
{
  if (iact < 3 && safe != nullptr) {
    *safe = Safety(point, kFALSE);
    if (iact == 0) {
      return TGeoShape::Big();
    }
    if (iact == 1 && stepmax < *safe) {
      return TGeoShape::Big();
    }
  }
  return surface::distanceToIn(*fImpl->data, point, dir, stepmax);
}

Double_t HEPCadSurfaceSolid::DistFromInside(const Double_t* point, const Double_t* dir, Int_t iact, Double_t stepmax,
                                           Double_t* safe) const
{
  if (iact < 3 && safe != nullptr) {
    *safe = Safety(point, kTRUE);
    if (iact == 0) {
      return TGeoShape::Big();
    }
    if (iact == 1 && stepmax < *safe) {
      return TGeoShape::Big();
    }
  }
  return surface::distanceToOut(*fImpl->data, point, dir, stepmax);
}

Double_t HEPCadSurfaceSolid::DistFromOutside_Loop(const Double_t* point, const Double_t* dir, Double_t stepmax) const
{
  return surface::distanceToInLoop(*fImpl->data, point, dir, stepmax);
}

Double_t HEPCadSurfaceSolid::DistFromInside_Loop(const Double_t* point, const Double_t* dir, Double_t stepmax) const
{
  return surface::distanceToOutLoop(*fImpl->data, point, dir, stepmax);
}

void HEPCadSurfaceSolid::SetRayTMaxPruning(bool enable)
{
  surface::gRayTMaxPruning = enable;
}

bool HEPCadSurfaceSolid::GetRayTMaxPruning()
{
  return surface::gRayTMaxPruning;
}

void HEPCadSurfaceSolid::ResetRayCandidateCounter()
{
  surface::gRayCandidateCount = 0;
}

long long HEPCadSurfaceSolid::GetRayCandidateCount()
{
  return surface::gRayCandidateCount;
}

void HEPCadSurfaceSolid::ResetSafetyCandidateCounter()
{
  surface::gSafetyCandidateCount = 0;
}

long long HEPCadSurfaceSolid::GetSafetyCandidateCount()
{
  return surface::gSafetyCandidateCount;
}

void HEPCadSurfaceSolid::SetSafetyBoundUnsoundForTest(bool enable)
{
  surface::gSafetyBoundUnsound = enable;
}

bool HEPCadSurfaceSolid::GetSafetyBoundUnsoundForTest()
{
  return surface::gSafetyBoundUnsound;
}

/// The distance to the nearest patch, rounded down by one ulp so that Safety is never too large.
Double_t HEPCadSurfaceSolid::Safety(const Double_t* point, Bool_t) const
{
  return surface::safety(*fImpl->data, point, false);
}

Double_t HEPCadSurfaceSolid::SafetyApprox(const Double_t* point) const
{
  return surface::safety(*fImpl->data, point, true);
}

Double_t HEPCadSurfaceSolid::Safety_Loop(const Double_t* point, Bool_t) const
{
  return surface::safetyLoop(*fImpl->data, point);
}

void HEPCadSurfaceSolid::ComputeNormal(const Double_t* point, const Double_t* dir, Double_t* norm) const
{
  surface::normal(*fImpl->data, point, dir, norm, false);
}

void HEPCadSurfaceSolid::ComputeNormal_Loop(const Double_t* point, const Double_t* dir, Double_t* norm) const
{
  surface::normal(*fImpl->data, point, dir, norm, true);
}

Double_t HEPCadSurfaceSolid::Capacity() const
{
  return surface::capacity(*fImpl->data);
}

std::shared_ptr<const hepcad::surface::SurfaceData> HEPCadSurfaceSolid::GetSurfaceData() const
{
  if (!fImpl->data->finished) {
    return nullptr;
  }
  return fImpl->data;
}

bool HEPCadSurfaceSolid::RebuildFromRecords()
{
  // Add*Surface refuses to run on a defined shape and re-appends to fRecords as it replays, so
  // take the records aside and start from a fresh implementation.
  std::vector<BVHSurfaceRecord> records;
  records.swap(fRecords);
  delete fImpl;
  fImpl = new Impl;
  // a solid missing a face is a different solid, so a failed record discards the whole shape
  const auto discard = [this]() {
    fRecords.clear();
    delete fImpl;
    fImpl = new Impl;
    return false;
  };

  if (records.empty()) {
    Error("RebuildFromRecords", "Shape %s carries no surface records, so it stays undefined and not navigable.",
          GetName());
    return false;
  }

  for (size_t recordIndex = 0; recordIndex < records.size(); ++recordIndex) {
    const auto& record = records[recordIndex];
    const int expectedScalars = BVHSurfaceRecord::expectedScalarCount(record.kind);
    const bool countStated = expectedScalars == -2; // a free-form record is checked by its own layout
    if (expectedScalars == -1 ||
        (!countStated && record.scalars.size() != static_cast<size_t>(expectedScalars))) {
      Error("RebuildFromRecords", "Shape %s: surface record %d has kind %d with %d scalar(s), expected %d", GetName(),
            static_cast<int>(recordIndex), record.kind, static_cast<int>(record.scalars.size()), expectedScalars);
      return discard();
    }

    const Point3D origin = makePoint3D(record.origin);
    const Point3D axisA = makePoint3D(record.axisA);
    const Point3D axisB = makePoint3D(record.axisB);
    const auto& s = record.scalars;

    std::vector<PlanarBoundaryCurve> outerWire;
    std::vector<std::vector<PlanarBoundaryCurve>> innerWires;
    std::vector<Point2D> outerPolygon;
    std::vector<std::vector<Point2D>> innerPolygons;
    const bool wiresLoaded = record.kind == BVHSurfaceRecord::PlanarPolygon
                               ? loadPolygonWires(record, outerPolygon, innerPolygons)
                               : loadCurveWires(record, outerWire, innerWires);

    bool added = false;
    if (!wiresLoaded) {
      Error("RebuildFromRecords", "Shape %s: surface record %d has inconsistent wire sizes", GetName(),
            static_cast<int>(recordIndex));
    } else {
      switch (record.kind) {
        case BVHSurfaceRecord::PlanarPolygon:
          added = AddPlanarSurface(origin, axisA, axisB, outerPolygon, innerPolygons);
          break;
        case BVHSurfaceRecord::CurvedPlanar:
          added = AddCurvedPlanarSurface(origin, axisA, axisB, outerWire, innerWires);
          break;
        case BVHSurfaceRecord::Cylindrical:
          added = record.trimmed ? AddCylindricalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4],
                                                         record.innerWall, outerWire, innerWires)
                                 : AddCylindricalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4],
                                                         record.innerWall);
          break;
        case BVHSurfaceRecord::Spherical:
          added = record.trimmed ? AddSphericalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4],
                                                       record.innerWall, outerWire, innerWires)
                                 : AddSphericalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4],
                                                       record.innerWall);
          break;
        case BVHSurfaceRecord::Conical:
          added = record.trimmed ? AddConicalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4], s[5],
                                                     record.innerWall, outerWire, innerWires)
                                 : AddConicalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4], s[5],
                                                     record.innerWall);
          break;
        case BVHSurfaceRecord::Toroidal:
          added = record.trimmed ? AddToroidalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4], s[5],
                                                      record.innerWall, outerWire, innerWires)
                                 : AddToroidalSurface(origin, axisA, axisB, s[0], s[1], s[2], s[3], s[4], s[5],
                                                      record.innerWall);
          break;
        case BVHSurfaceRecord::FreeForm:
          added = AddFreeFormSurface(s, outerWire, innerWires);
          break;
        default:
          break;
      }
    }

    if (!added) {
      // a solid missing a face is a different solid: discard it rather than return a partial shape
      Error("RebuildFromRecords",
            "Shape %s: surface record %d (kind %d) did not rebuild, so the shape is discarded and stays undefined.",
            GetName(), static_cast<int>(recordIndex), record.kind);
      return discard();
    }

    // the edge identities are part of the record: replay them, or the read-back closure verdict could differ
    if (!record.boundaryEdgeIds.empty()) {
      SetSurfaceBoundaryEdges(static_cast<int>(recordIndex), record.boundaryEdgeIds, record.boundaryEdgeFlags);
    }
  }

  // check == false: replaying a solid must not re-emit the closure diagnostics that were already
  // reported when it was first built. The report itself is recomputed, not trusted.
  CloseShape(false);
  return true;
}

void HEPCadSurfaceSolid::Streamer(TBuffer& buffer)
{
  if (buffer.IsReading()) {
    buffer.ReadClassBuffer(HEPCadSurfaceSolid::Class(), this);
    RebuildFromRecords();
  } else {
    buffer.WriteClassBuffer(HEPCadSurfaceSolid::Class(), this);
  }
}