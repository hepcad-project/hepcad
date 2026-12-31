// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/g4/G4CADHybridSolid.hh"

#include "G4CADExitNormal.h"
#include "G4CADPatchSurface.h"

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

namespace hepcad::hybrid
{

namespace
{
/// The conventions of G4CADSurfaceSolid: data in cm, rays pulled back by kPullBack.
constexpr double kToG4 = CLHEP::cm;
constexpr double kToData = 1. / CLHEP::cm;
constexpr double kNoHit = 1.e29;
constexpr double kPullBack = 1.e-8;

EInside toEInside(PointClass where)
{
  return where == PointClass::Inside ? kInside : where == PointClass::Surface ? kSurface : kOutside;
}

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

G4CADHybridSolid::G4CADHybridSolid(const G4String& name, std::shared_ptr<const HybridData> data)
  : G4VSolid(name), fData(std::move(data))
{
  const surface::SurfaceData& e = *fData->exact;
  fMin.set((e.origin[0] - e.half[0]) * kToG4, (e.origin[1] - e.half[1]) * kToG4, (e.origin[2] - e.half[2]) * kToG4);
  fMax.set((e.origin[0] + e.half[0]) * kToG4, (e.origin[1] + e.half[1]) * kToG4, (e.origin[2] + e.half[2]) * kToG4);
}

EInside G4CADHybridSolid::Inside(const G4ThreeVector& p) const
{
  const double margin = std::max(0.5 * kCarTolerance, surface::kTolerance * kToG4);
  if (p.x() < fMin.x() - margin || p.x() > fMax.x() + margin || p.y() < fMin.y() - margin ||
      p.y() > fMax.y() + margin || p.z() < fMin.z() - margin || p.z() > fMax.z() + margin) {
    return kOutside;
  }
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  return toEInside(classify(*fData, point));
}

G4double G4CADHybridSolid::DistanceToIn(const G4ThreeVector& p, const G4ThreeVector& v) const
{
  const double start[3] = {p.x() * kToData - kPullBack * v.x(), p.y() * kToData - kPullBack * v.y(),
                           p.z() * kToData - kPullBack * v.z()};
  const double dir[3] = {v.x(), v.y(), v.z()};
  return toG4RayDistance(distanceToIn(*fData, start, dir, surface::kBig), 0.5 * kCarTolerance);
}

G4double G4CADHybridSolid::DistanceToIn(const G4ThreeVector& p) const
{
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  return safety(*fData, point, true) * kToG4;
}

G4double G4CADHybridSolid::DistanceToOut(const G4ThreeVector& p, const G4ThreeVector& v, const G4bool calcNorm,
                                         G4bool* validNorm, G4ThreeVector* n) const
{
  if (calcNorm && validNorm != nullptr) {
    *validNorm = false;
  }
  const double start[3] = {p.x() * kToData - kPullBack * v.x(), p.y() * kToData - kPullBack * v.y(),
                           p.z() * kToData - kPullBack * v.z()};
  const double dir[3] = {v.x(), v.y(), v.z()};
  double normal[3];
  const G4double step =
    toG4RayDistance(distanceToOut(*fData, start, dir, surface::kBig, calcNorm ? normal : nullptr), 0.5 * kCarTolerance);
  if (calcNorm) {
    hepcad::detail::rememberExit(this, p, v, step, normal, n);
  }
  return step;
}

G4double G4CADHybridSolid::DistanceToOut(const G4ThreeVector& p) const
{
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  return safety(*fData, point, true) * kToG4;
}

G4ThreeVector G4CADHybridSolid::SurfaceNormal(const G4ThreeVector& p) const
{
  if (G4ThreeVector exitNormal; hepcad::detail::rememberedExitNormal(this, p, exitNormal)) {
    return exitNormal;
  }
  const double point[3] = {p.x() * kToData, p.y() * kToData, p.z() * kToData};
  double normal[3];
  surface::outwardNormal(*fData->exact, point, normal, [&](const double* q) { return classify(*fData, q); });
  return {normal[0], normal[1], normal[2]};
}

void G4CADHybridSolid::BoundingLimits(G4ThreeVector& pMin, G4ThreeVector& pMax) const
{
  pMin = fMin;
  pMax = fMax;
}

G4bool G4CADHybridSolid::CalculateExtent(const EAxis pAxis, const G4VoxelLimits& pVoxelLimit,
                                         const G4AffineTransform& pTransform, G4double& pMin, G4double& pMax) const
{
  G4BoundingEnvelope envelope(fMin, fMax);
  return envelope.CalculateExtent(pAxis, pVoxelLimit, pTransform, pMin, pMax);
}

G4double G4CADHybridSolid::GetCubicVolume()
{
  return surface::capacity(*fData->exact) * kToG4 * kToG4 * kToG4;
}

G4GeometryType G4CADHybridSolid::GetEntityType() const
{
  return "G4CADHybridSolid";
}

G4VSolid* G4CADHybridSolid::Clone() const
{
  return new G4CADHybridSolid(GetName(), fData);
}

std::ostream& G4CADHybridSolid::StreamInfo(std::ostream& os) const
{
  os << "Solid " << GetName() << " of type " << GetEntityType() << " with " << fData->exact->surfaces.size()
     << " surfaces and " << fData->triangles.size() << " triangles, bounding box " << fMin << " to " << fMax << " mm\n";
  return os;
}

void G4CADHybridSolid::DescribeYourselfTo(G4VGraphicsScene& scene) const
{
  scene.AddSolid(*this);
}

G4VisExtent G4CADHybridSolid::GetExtent() const
{
  return {fMin.x(), fMax.x(), fMin.y(), fMax.y(), fMin.z(), fMax.z()};
}

const G4CADTriangleSurface& G4CADHybridSolid::Triangles() const
{
  // the hybrid's own triangles, finer than the exact solid's display mesh and certified against the patches
  std::call_once(fTrianglesOnce, [this] {
    fTriangles = hepcad::detail::makePatchSurface(*fData->exact, fData->vertices, fData->triangles, fData->trianglePatch,
                                                  [this](const double* point) { return classify(*fData, point); });
  });
  return *fTriangles;
}

G4Polyhedron* G4CADHybridSolid::CreatePolyhedron() const
{
  return Triangles().CreatePolyhedron();
}

G4Polyhedron* G4CADHybridSolid::GetPolyhedron() const
{
  std::call_once(fPolyhedronOnce, [this] { fPolyhedron.reset(CreatePolyhedron()); });
  return fPolyhedron.get();
}

G4double G4CADHybridSolid::GetSurfaceArea()
{
  std::call_once(fAreaOnce, [this] { fSurfaceArea = hepcad::detail::patchSurfaceArea(*fData->exact, Triangles()); });
  return fSurfaceArea;
}

G4ThreeVector G4CADHybridSolid::GetPointOnSurface() const
{
  return hepcad::detail::samplePatchPoint(Triangles(), *fData->exact);
}

} // namespace hepcad::hybrid
