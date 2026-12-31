// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/g4/G4CADTessellated.hh"

#include "hepcad/core/MeshKernels.h"

#include "G4CADExitNormal.h"

#include "G4AffineTransform.hh"
#include "G4BoundingEnvelope.hh"
#include "G4GeometryTolerance.hh"
#include "G4Polyhedron.hh"
#include "G4VGraphicsScene.hh"
#include "G4VisExtent.hh"

#include <algorithm>
#include <cmath>
#include <ostream>

namespace hepcad
{

namespace
{
/// Distances at or beyond this are the kernels' "no intersection".
constexpr double kNoHit = 1.e29;
/// How far a ray start is pulled back along the ray, in data units. Geant4 starts rays on the surface and expects
/// the face under the start point to count; the kernels drop hits at or behind the start.
constexpr double kPullBack = 1.e-8;
/// The kernels call a point "surface" within this distance of the boundary, in data units.
constexpr double kKernelSurfaceBand = 1.e-9;
/// Step used to probe which side of the surface a normal points to, in data units.
constexpr double kNormalProbe = 1.e-6;

EInside toEInside(PointClass where)
{
  return where == PointClass::Inside ? kInside : where == PointClass::Surface ? kSurface : kOutside;
}

/// A ray distance measured from a pulled-back start, as Geant4 wants it from the true start.
G4double toG4RayDistance(double distance, double toG4, double halfTolerance)
{
  if (distance >= kNoHit) {
    return kInfinity;
  }
  // exactly zero within half a tolerance, as Geant4's own solids answer
  const G4double step = std::max(0., distance - kPullBack) * toG4;
  return step < halfTolerance ? 0. : step;
}
} // namespace

G4CADTessellated::G4CADTessellated(const G4String& name, std::shared_ptr<const mesh::MeshData> data, double lengthUnit)
  : G4VSolid(name), fData(std::move(data)), fToG4(lengthUnit), fToData(1. / lengthUnit)
{
  fMin.set((fData->origin[0] - fData->half[0]) * fToG4, (fData->origin[1] - fData->half[1]) * fToG4,
           (fData->origin[2] - fData->half[2]) * fToG4);
  fMax.set((fData->origin[0] + fData->half[0]) * fToG4, (fData->origin[1] + fData->half[1]) * fToG4,
           (fData->origin[2] + fData->half[2]) * fToG4);
}

EInside G4CADTessellated::Inside(const G4ThreeVector& p) const
{
  const double halfTolerance = 0.5 * kCarTolerance;
  // The box test must not cut into the band in which the kernels still say "surface".
  const double margin = std::max(halfTolerance, kKernelSurfaceBand * fToG4);
  if (p.x() < fMin.x() - margin || p.x() > fMax.x() + margin || p.y() < fMin.y() - margin || p.y() > fMax.y() + margin ||
      p.z() < fMin.z() - margin || p.z() > fMax.z() + margin) {
    return kOutside;
  }
  const double point[3] = {p.x() * fToData, p.y() * fToData, p.z() * fToData};
  return toEInside(mesh::classify(*fData, point, kKernelSurfaceBand));
}

G4double G4CADTessellated::DistanceToIn(const G4ThreeVector& p, const G4ThreeVector& v) const
{
  const double start[3] = {p.x() * fToData - kPullBack * v.x(), p.y() * fToData - kPullBack * v.y(),
                           p.z() * fToData - kPullBack * v.z()};
  const double dir[3] = {v.x(), v.y(), v.z()};
  return toG4RayDistance(mesh::distanceToIn(*fData, start, dir, mesh::kBig), fToG4, 0.5 * kCarTolerance);
}

G4double G4CADTessellated::DistanceToIn(const G4ThreeVector& p) const
{
  // Geant4 needs only a lower bound; the approximate safety stops early far from the surface.
  const double point[3] = {p.x() * fToData, p.y() * fToData, p.z() * fToData};
  return mesh::safety<true>(*fData, point, true) * fToG4;
}

G4double G4CADTessellated::DistanceToOut(const G4ThreeVector& p, const G4ThreeVector& v, const G4bool calcNorm,
                                         G4bool* validNorm, G4ThreeVector* n) const
{
  if (calcNorm && validNorm != nullptr) {
    *validNorm = false; // the solid may be concave, so the exit normal must not block re-entry
  }
  const double start[3] = {p.x() * fToData - kPullBack * v.x(), p.y() * fToData - kPullBack * v.y(),
                           p.z() * fToData - kPullBack * v.z()};
  const double dir[3] = {v.x(), v.y(), v.z()};
  double normal[3];
  const G4double step =
    toG4RayDistance(mesh::distanceToOut(*fData, start, dir, calcNorm ? normal : nullptr), fToG4, 0.5 * kCarTolerance);
  if (calcNorm) {
    detail::rememberExit(this, p, v, step, normal, n);
  }
  return step;
}

G4double G4CADTessellated::DistanceToOut(const G4ThreeVector& p) const
{
  const double point[3] = {p.x() * fToData, p.y() * fToData, p.z() * fToData};
  return mesh::safety<true>(*fData, point, true) * fToG4;
}

G4ThreeVector G4CADTessellated::SurfaceNormal(const G4ThreeVector& p) const
{
  if (G4ThreeVector exitNormal; detail::rememberedExitNormal(this, p, exitNormal)) {
    return exitNormal;
  }
  const double point[3] = {p.x() * fToData, p.y() * fToData, p.z() * fToData};
  const double reference[3] = {0., 0., 1.};
  double normal[3] = {0., 0., 1.};
  mesh::normal(*fData, point, reference, normal);
  // the kernel aligns the normal with the reference direction; Geant4 wants it to point out of the solid
  const double probe[3] = {point[0] + kNormalProbe * normal[0], point[1] + kNormalProbe * normal[1],
                           point[2] + kNormalProbe * normal[2]};
  const double sign = mesh::contains(*fData, probe) ? -1. : 1.;
  return {sign * normal[0], sign * normal[1], sign * normal[2]};
}

void G4CADTessellated::BoundingLimits(G4ThreeVector& pMin, G4ThreeVector& pMax) const
{
  pMin = fMin;
  pMax = fMax;
}

G4bool G4CADTessellated::CalculateExtent(const EAxis pAxis, const G4VoxelLimits& pVoxelLimit,
                                         const G4AffineTransform& pTransform, G4double& pMin, G4double& pMax) const
{
  G4BoundingEnvelope envelope(fMin, fMax);
  return envelope.CalculateExtent(pAxis, pVoxelLimit, pTransform, pMin, pMax);
}

G4double G4CADTessellated::GetCubicVolume()
{
  return mesh::capacity(*fData) * fToG4 * fToG4 * fToG4;
}

G4GeometryType G4CADTessellated::GetEntityType() const
{
  return "G4CADTessellated";
}

G4VSolid* G4CADTessellated::Clone() const
{
  return new G4CADTessellated(GetName(), fData, fToG4);
}

std::ostream& G4CADTessellated::StreamInfo(std::ostream& os) const
{
  os << "Solid " << GetName() << " of type " << GetEntityType() << " with " << fData->triangles.size()
     << " triangles, bounding box " << fMin << " to " << fMax << " mm\n";
  return os;
}

void G4CADTessellated::DescribeYourselfTo(G4VGraphicsScene& scene) const
{
  scene.AddSolid(*this);
}

G4VisExtent G4CADTessellated::GetExtent() const
{
  return {fMin.x(), fMax.x(), fMin.y(), fMax.y(), fMin.z(), fMax.z()};
}

const G4CADTriangleSurface& G4CADTessellated::Triangles() const
{
  // the mesh is the surface; triangles are wound along their outward normals
  std::call_once(fTrianglesOnce, [this] {
    std::vector<G4ThreeVector> vertices;
    vertices.reserve(fData->vertices.size());
    for (const auto& v : fData->vertices) {
      vertices.emplace_back(v.x * fToG4, v.y * fToG4, v.z * fToG4);
    }
    std::vector<std::array<int, 3>> triangles = fData->triangles;
    for (size_t index = 0; index < triangles.size() && index < fData->normals.size(); ++index) {
      auto& t = triangles[index];
      const auto& n = fData->normals[index];
      if ((vertices[t[1]] - vertices[t[0]]).cross(vertices[t[2]] - vertices[t[0]]).dot(G4ThreeVector(n.x, n.y, n.z)) < 0.) {
        std::swap(t[1], t[2]);
      }
    }
    fTriangles = std::make_unique<G4CADTriangleSurface>(std::move(vertices), triangles, std::vector<int>{});
  });
  return *fTriangles;
}

G4Polyhedron* G4CADTessellated::CreatePolyhedron() const
{
  return Triangles().CreatePolyhedron();
}

G4Polyhedron* G4CADTessellated::GetPolyhedron() const
{
  std::call_once(fPolyhedronOnce, [this] { fPolyhedron.reset(CreatePolyhedron()); });
  return fPolyhedron.get();
}

G4double G4CADTessellated::GetSurfaceArea()
{
  return Triangles().Area();
}

G4ThreeVector G4CADTessellated::GetPointOnSurface() const
{
  const G4CADTriangleSurface& triangles = Triangles();
  return triangles.TriangleCount() == 0 ? G4ThreeVector() : triangles.SamplePointOn(triangles.SampleTriangle());
}

} // namespace hepcad
