// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/g4/G4CADShapeAdapter.hh"

#include "G4AffineTransform.hh"
#include "G4BoundingEnvelope.hh"
#include "G4GeometryTolerance.hh"
#include "G4Polyhedron.hh"
#include "G4SystemOfUnits.hh"
#include "G4VGraphicsScene.hh"
#include "G4VisExtent.hh"

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/core/SurfaceKernels.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#include "TGeoBBox.h"
#include "TGeoShape.h"

#include <algorithm>
#include <cmath>
#include <ostream>

namespace hepcad
{

namespace
{

/// TGeo works in cm, Geant4 in mm.
constexpr double kToG4 = CLHEP::cm;
constexpr double kToTGeo = 1. / CLHEP::cm;

/// Distances at or beyond this are TGeo's "no intersection".
constexpr double kTGeoNoHit = 1.e29;

/// How far a ray start is pulled back along the ray, in cm. Geant4 starts rays on the surface and expects
/// the face under the start point to count; the TGeo kernels drop hits at or behind the start.
constexpr double kPullBack = 1.e-8;

/// The kernels call a point "surface" within 1e-9 cm of the boundary; this is that band in mm.
constexpr double kKernelSurfaceBand = 1.e-9 * CLHEP::cm;

/// Step used to probe which side of a mesh or CSG normal points to, in cm.
constexpr double kNormalProbe = 1.e-6;

struct TGeoPoint {
  explicit TGeoPoint(const G4ThreeVector& p) : xyz{p.x() * kToTGeo, p.y() * kToTGeo, p.z() * kToTGeo} {}
  double xyz[3];
};

/// The start point of a ray moved back by kPullBack.
struct TGeoRayStart {
  TGeoRayStart(const G4ThreeVector& p, const G4ThreeVector& v)
    : xyz{p.x() * kToTGeo - kPullBack * v.x(), p.y() * kToTGeo - kPullBack * v.y(), p.z() * kToTGeo - kPullBack * v.z()}
  {
  }
  double xyz[3];
};

struct TGeoDirection {
  explicit TGeoDirection(const G4ThreeVector& v) : xyz{v.x(), v.y(), v.z()} {}
  double xyz[3];
};

EInside toEInside(PointClass where)
{
  return where == PointClass::Inside ? kInside : where == PointClass::Surface ? kSurface : kOutside;
}

/// A ray distance measured from a pulled-back start, as Geant4 wants it from the true start.
G4double toG4RayDistance(double distanceCm, double halfTolerance)
{
  if (distanceCm >= kTGeoNoHit) {
    return kInfinity;
  }
  // exactly zero within half a tolerance, as Geant4's own solids answer
  const G4double step = std::max(0., distanceCm - kPullBack) * kToG4;
  return step < halfTolerance ? 0. : step;
}

} // namespace

G4CADShapeAdapter::G4CADShapeAdapter(const G4String& name, const TGeoShape* shape)
  : G4VSolid(name),
    fShape(shape),
    fSurfaceSolid(dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(shape)),
    fMesh(dynamic_cast<const hepcad::HEPCadTessellated*>(shape))
{
  double lower[3];
  double upper[3];
  for (int axis = 0; axis < 3; ++axis) {
    fShape->GetAxisRange(axis + 1, lower[axis], upper[axis]);
  }
  fMin.set(lower[0] * kToG4, lower[1] * kToG4, lower[2] * kToG4);
  fMax.set(upper[0] * kToG4, upper[1] * kToG4, upper[2] * kToG4);
}

EInside G4CADShapeAdapter::Inside(const G4ThreeVector& p) const
{
  const double halfTolerance = 0.5 * kCarTolerance;
  // The box test must not cut into the band in which the kernels still say "surface".
  const double margin = std::max(halfTolerance, kKernelSurfaceBand);
  if (p.x() < fMin.x() - margin || p.x() > fMax.x() + margin || p.y() < fMin.y() - margin || p.y() > fMax.y() + margin ||
      p.z() < fMin.z() - margin || p.z() > fMax.z() + margin) {
    return kOutside;
  }
  const TGeoPoint point(p);
  if (fSurfaceSolid != nullptr) {
    return toEInside(fSurfaceSolid->Classify(point.xyz));
  }
  if (fMesh != nullptr) {
    return toEInside(fMesh->Classify(point.xyz));
  }
  // Any other TGeo shape has no notion of "surface". A safety below the tolerance stands in for it,
  // which is only right where the shape's safety is an exact distance.
  const bool inside = fShape->Contains(point.xyz);
  if (fShape->Safety(point.xyz, inside) * kToG4 <= halfTolerance) {
    return kSurface;
  }
  return inside ? kInside : kOutside;
}

G4double G4CADShapeAdapter::DistanceToIn(const G4ThreeVector& p, const G4ThreeVector& v) const
{
  const TGeoRayStart start(p, v);
  const TGeoDirection direction(v);
  return toG4RayDistance(fShape->DistFromOutside(start.xyz, direction.xyz, 3), 0.5 * kCarTolerance);
}

G4double G4CADShapeAdapter::DistanceToIn(const G4ThreeVector& p) const
{
  const TGeoPoint point(p);
  // Geant4 needs only a lower bound; the approximate safeties stop early far from the surface.
  if (fSurfaceSolid != nullptr) {
    return fSurfaceSolid->SafetyApprox(point.xyz) * kToG4;
  }
  if (fMesh != nullptr) {
    return fMesh->SafetyApprox(point.xyz) * kToG4;
  }
  return std::max(0., fShape->Safety(point.xyz, false)) * kToG4;
}

G4double G4CADShapeAdapter::DistanceToOut(const G4ThreeVector& p, const G4ThreeVector& v, const G4bool calcNorm,
                                          G4bool* validNorm, G4ThreeVector*) const
{
  if (calcNorm && validNorm != nullptr) {
    *validNorm = false; // the solid may be concave, so the exit normal says nothing about re-entry
  }
  const TGeoRayStart start(p, v);
  const TGeoDirection direction(v);
  return toG4RayDistance(fShape->DistFromInside(start.xyz, direction.xyz, 3), 0.5 * kCarTolerance);
}

G4double G4CADShapeAdapter::DistanceToOut(const G4ThreeVector& p) const
{
  const TGeoPoint point(p);
  if (fSurfaceSolid != nullptr) {
    return fSurfaceSolid->SafetyApprox(point.xyz) * kToG4;
  }
  if (fMesh != nullptr) {
    return fMesh->SafetyApprox(point.xyz) * kToG4;
  }
  return std::max(0., fShape->Safety(point.xyz, true)) * kToG4;
}

G4ThreeVector G4CADShapeAdapter::SurfaceNormal(const G4ThreeVector& p) const
{
  const TGeoPoint point(p);
  double normal[3] = {0., 0., 1.};
  if (fSurfaceSolid != nullptr) {
    surface::outwardNormal(*fSurfaceSolid->GetSurfaceData(), point.xyz, normal,
                           [&](const double* q) { return fSurfaceSolid->Classify(q); });
    return {normal[0], normal[1], normal[2]};
  }
  const double reference[3] = {0., 0., 1.};
  fShape->ComputeNormal(point.xyz, reference, normal);
  // TGeo aligns the normal with the reference direction; Geant4 wants it to point out of the solid.
  const double probe[3] = {point.xyz[0] + kNormalProbe * normal[0], point.xyz[1] + kNormalProbe * normal[1],
                           point.xyz[2] + kNormalProbe * normal[2]};
  const double sign = fShape->Contains(probe) ? -1. : 1.;
  return {sign * normal[0], sign * normal[1], sign * normal[2]};
}

void G4CADShapeAdapter::BoundingLimits(G4ThreeVector& pMin, G4ThreeVector& pMax) const
{
  pMin = fMin;
  pMax = fMax;
}

G4bool G4CADShapeAdapter::CalculateExtent(const EAxis pAxis, const G4VoxelLimits& pVoxelLimit,
                                          const G4AffineTransform& pTransform, G4double& pMin, G4double& pMax) const
{
  G4BoundingEnvelope envelope(fMin, fMax);
  return envelope.CalculateExtent(pAxis, pVoxelLimit, pTransform, pMin, pMax);
}

G4double G4CADShapeAdapter::GetCubicVolume()
{
  return fShape->Capacity() * kToG4 * kToG4 * kToG4;
}

G4GeometryType G4CADShapeAdapter::GetEntityType() const
{
  return "G4CADShapeAdapter";
}

G4VSolid* G4CADShapeAdapter::Clone() const
{
  return new G4CADShapeAdapter(GetName(), fShape);
}

std::ostream& G4CADShapeAdapter::StreamInfo(std::ostream& os) const
{
  os << "Solid " << GetName() << " of type " << GetEntityType() << " over TGeo shape " << fShape->GetName() << " ("
     << fShape->ClassName() << "), bounding box " << fMin << " to " << fMax << " mm\n";
  return os;
}

void G4CADShapeAdapter::DescribeYourselfTo(G4VGraphicsScene& scene) const
{
  scene.AddSolid(*this);
}

G4VisExtent G4CADShapeAdapter::GetExtent() const
{
  return {fMin.x(), fMax.x(), fMin.y(), fMax.y(), fMin.z(), fMax.z()};
}

G4Polyhedron* G4CADShapeAdapter::CreatePolyhedron() const
{
  const G4ThreeVector half = 0.5 * (fMax - fMin);
  auto* box = new G4PolyhedronBox(half.x(), half.y(), half.z());
  box->Transform(G4Translate3D(0.5 * (fMax + fMin)));
  return box;
}

} // namespace hepcad
