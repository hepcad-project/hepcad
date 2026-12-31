// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/g4/G4CADSurfaceSolid.hh"

#include "G4CADExitNormal.h"
#include "G4CADPatchSurface.h"

#include "hepcad/core/SurfaceKernels.h"

#include "G4AffineTransform.hh"
#include "G4BoundingEnvelope.hh"
#include "G4GeometryTolerance.hh"
#include "G4Polyhedron.hh"
#include "G4SystemOfUnits.hh"
#include "G4VGraphicsScene.hh"
#include "G4VisExtent.hh"

#include <algorithm>
#include <cmath>
#include <ostream>

namespace hepcad
{

namespace
{
/// Geant4 length of one data unit, and its inverse: surface data is in cm.
constexpr double kToG4 = CLHEP::cm;
constexpr double kToData = 1. / CLHEP::cm;
/// Distances at or beyond this are the kernels' "no intersection".
constexpr double kNoHit = 1.e29;
/// How far a ray start is pulled back along the ray, in data units. Geant4 starts rays on the surface and expects
/// the face under the start point to count; the kernels drop hits at or behind the start.
constexpr double kPullBack = 1.e-8;

EInside toEInside(PointClass where)
{
  return where == PointClass::Inside ? kInside : where == PointClass::Surface ? kSurface : kOutside;
}

/// A ray distance measured from a pulled-back start, as Geant4 wants it from the true start.
G4double toG4RayDistance(double distance, double halfTolerance)
{
  if (distance >= kNoHit) {
    return kInfinity;
  }
  // exactly zero within half a tolerance, as Geant4's own solids answer
  const G4double step = std::max(0., distance - kPullBack) * kToG4;
  return step < halfTolerance ? 0. : step;
}
} // namespace

G4CADSurfaceSolid::G4CADSurfaceSolid(const G4String& name, std::shared_ptr<const surface::SurfaceData> data)
  : G4VSolid(name), fData(std::move(data))
{
  fMin.set((fData->origin[0] - fData->half[0]) * kToG4, (fData->origin[1] - fData->half[1]) * kToG4,
           (fData->origin[2] - fData->half[2]) * kToG4);
  fMax.set((fData->origin[0] + fData->half[0]) * kToG4, (fData->origin[1] + fData->half[1]) * kToG4,
           (fData->origin[2] + fData->half[2]) * kToG4);
}

EInside G4CADSurfaceSolid::Inside(const G4ThreeVector& p) const
{
  const double halfTolerance = 0.5 * kCarTolerance;
  // The box test must not cut into the band in which the kernels still say "surface".
  const double margin = std::max(halfTolerance, surface::kTolerance * kToG4);
  if (p.x() < fMin.x() - margin || p.x() > fMax.x() + margin || p.y() < fMin.y() - margin || p.y() > fMax.y() + margin ||
      p.z() < fMin.z() - margin || p.z() > fMax.z() + margin) {
    return kOutside;
  }
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  return toEInside(surface::classify(*fData, point));
}

G4double G4CADSurfaceSolid::DistanceToIn(const G4ThreeVector& p, const G4ThreeVector& v) const
{
  const double start[3] = {p.x() * kToData - kPullBack * v.x(), p.y() * kToData - kPullBack * v.y(),
                           p.z() * kToData - kPullBack * v.z()};
  const double dir[3] = {v.x(), v.y(), v.z()};
  return toG4RayDistance(surface::distanceToIn(*fData, start, dir, surface::kBig), 0.5 * kCarTolerance);
}

G4double G4CADSurfaceSolid::DistanceToIn(const G4ThreeVector& p) const
{
  // Geant4 needs only a lower bound; the approximate safety stops early far from the surface.
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  return surface::safety(*fData, point, true) * kToG4;
}

G4double G4CADSurfaceSolid::DistanceToOut(const G4ThreeVector& p, const G4ThreeVector& v, const G4bool calcNorm,
                                         G4bool* validNorm, G4ThreeVector* n) const
{
  if (calcNorm && validNorm != nullptr) {
    *validNorm = false; // the solid may be concave, so the exit normal must not block re-entry
  }
  const double start[3] = {p.x() * kToData - kPullBack * v.x(), p.y() * kToData - kPullBack * v.y(),
                           p.z() * kToData - kPullBack * v.z()};
  const double dir[3] = {v.x(), v.y(), v.z()};
  double normal[3];
  const G4double step =
    toG4RayDistance(surface::distanceToOut(*fData, start, dir, surface::kBig, calcNorm ? normal : nullptr),
                    0.5 * kCarTolerance);
  if (calcNorm) {
    detail::rememberExit(this, p, v, step, normal, n);
  }
  return step;
}

G4double G4CADSurfaceSolid::DistanceToOut(const G4ThreeVector& p) const
{
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  return surface::safety(*fData, point, true) * kToG4;
}

G4ThreeVector G4CADSurfaceSolid::SurfaceNormal(const G4ThreeVector& p) const
{
  if (G4ThreeVector exitNormal; detail::rememberedExitNormal(this, p, exitNormal)) {
    return exitNormal;
  }
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  double normal[3];
  surface::outwardNormal(*fData, point, normal, [&](const double* q) { return surface::classify(*fData, q); });
  return {normal[0], normal[1], normal[2]};
}

void G4CADSurfaceSolid::BoundingLimits(G4ThreeVector& pMin, G4ThreeVector& pMax) const
{
  pMin = fMin;
  pMax = fMax;
}

G4bool G4CADSurfaceSolid::CalculateExtent(const EAxis pAxis, const G4VoxelLimits& pVoxelLimit,
                                         const G4AffineTransform& pTransform, G4double& pMin, G4double& pMax) const
{
  G4BoundingEnvelope envelope(fMin, fMax);
  return envelope.CalculateExtent(pAxis, pVoxelLimit, pTransform, pMin, pMax);
}

G4double G4CADSurfaceSolid::GetCubicVolume()
{
  return surface::capacity(*fData) * kToG4 * kToG4 * kToG4;
}

G4GeometryType G4CADSurfaceSolid::GetEntityType() const
{
  return "G4CADSurfaceSolid";
}

G4VSolid* G4CADSurfaceSolid::Clone() const
{
  return new G4CADSurfaceSolid(GetName(), fData);
}

std::ostream& G4CADSurfaceSolid::StreamInfo(std::ostream& os) const
{
  os << "Solid " << GetName() << " of type " << GetEntityType() << " with " << fData->surfaces.size()
     << " surfaces, bounding box " << fMin << " to " << fMax << " mm\n";
  return os;
}

void G4CADSurfaceSolid::DescribeYourselfTo(G4VGraphicsScene& scene) const
{
  scene.AddSolid(*this);
}

G4VisExtent G4CADSurfaceSolid::GetExtent() const
{
  return {fMin.x(), fMax.x(), fMin.y(), fMax.y(), fMin.z(), fMax.z()};
}

const G4CADTriangleSurface& G4CADSurfaceSolid::Triangles() const
{
  // the display mesh, which approximates the patches within its sag
  std::call_once(fTrianglesOnce, [this] {
    fTriangles = detail::makePatchSurface(*fData, fData->displayVertices, fData->displayTriangles,
                                          fData->displayTriangleSurface,
                                          [this](const double* point) { return surface::classify(*fData, point); });
  });
  return *fTriangles;
}

G4Polyhedron* G4CADSurfaceSolid::CreatePolyhedron() const
{
  return Triangles().CreatePolyhedron();
}

G4Polyhedron* G4CADSurfaceSolid::GetPolyhedron() const
{
  std::call_once(fPolyhedronOnce, [this] { fPolyhedron.reset(CreatePolyhedron()); });
  return fPolyhedron.get();
}

G4double G4CADSurfaceSolid::GetSurfaceArea()
{
  std::call_once(fAreaOnce, [this] { fSurfaceArea = detail::patchSurfaceArea(*fData, Triangles()); });
  return fSurfaceArea;
}

G4ThreeVector G4CADSurfaceSolid::GetPointOnSurface() const
{
  return detail::samplePatchPoint(Triangles(), *fData);
}

} // namespace hepcad
