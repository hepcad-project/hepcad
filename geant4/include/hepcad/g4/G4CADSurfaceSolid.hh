// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A Geant4 solid over a shared exact surface solid, answering through the core kernels.
#ifndef HEPCAD_G4_G4CADSURFACESOLID_HH
#define HEPCAD_G4_G4CADSURFACESOLID_HH

#include "hepcad/core/SurfaceData.h"

#include "hepcad/g4/G4CADTriangleSurface.hh"

#include "G4VSolid.hh"

#include <memory>
#include <mutex>

namespace hepcad
{

/// The exact solid's data is shared with its TGeo front-end; it is in cm.
class G4CADSurfaceSolid : public G4VSolid
{
 public:
  G4CADSurfaceSolid(const G4String& name, std::shared_ptr<const surface::SurfaceData> data);
  ~G4CADSurfaceSolid() override = default;

  const surface::SurfaceData& GetSurfaceData() const { return *fData; }

  EInside Inside(const G4ThreeVector& p) const override;
  G4double DistanceToIn(const G4ThreeVector& p, const G4ThreeVector& v) const override;
  G4double DistanceToIn(const G4ThreeVector& p) const override;
  G4double DistanceToOut(const G4ThreeVector& p, const G4ThreeVector& v, const G4bool calcNorm = false,
                         G4bool* validNorm = nullptr, G4ThreeVector* n = nullptr) const override;
  G4double DistanceToOut(const G4ThreeVector& p) const override;
  G4ThreeVector SurfaceNormal(const G4ThreeVector& p) const override;
  void BoundingLimits(G4ThreeVector& pMin, G4ThreeVector& pMax) const override;
  G4bool CalculateExtent(const EAxis pAxis, const G4VoxelLimits& pVoxelLimit, const G4AffineTransform& pTransform,
                         G4double& pMin, G4double& pMax) const override;
  G4double GetCubicVolume() override;
  G4GeometryType GetEntityType() const override;
  G4VSolid* Clone() const override;
  std::ostream& StreamInfo(std::ostream& os) const override;
  void DescribeYourselfTo(G4VGraphicsScene& scene) const override;
  G4VisExtent GetExtent() const override;
  G4Polyhedron* CreatePolyhedron() const override;
  /// The polyhedron Geant4's visualisation asks for, built once: the solid never changes.
  G4Polyhedron* GetPolyhedron() const override;
  G4double GetSurfaceArea() override;
  G4ThreeVector GetPointOnSurface() const override;

 private:
  /// The surface triangles in Geant4 units, built on first use.
  const G4CADTriangleSurface& Triangles() const;

  std::shared_ptr<const surface::SurfaceData> fData;
  G4ThreeVector fMin;
  G4ThreeVector fMax;
  mutable std::once_flag fTrianglesOnce;
  mutable std::unique_ptr<const G4CADTriangleSurface> fTriangles;
  mutable std::once_flag fPolyhedronOnce;
  mutable std::unique_ptr<G4Polyhedron> fPolyhedron;
  mutable std::once_flag fAreaOnce;
  mutable G4double fSurfaceArea = 0.; ///< from the patches, on first use
};

} // namespace hepcad

#endif
