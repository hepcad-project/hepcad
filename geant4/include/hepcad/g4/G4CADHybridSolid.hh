// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A Geant4 solid over shared hybrid data, answering as G4CADSurfaceSolid with the mesh choosing the patches.
#ifndef HEPCAD_G4_G4CADHYBRIDSOLID_HH
#define HEPCAD_G4_G4CADHYBRIDSOLID_HH

#include "hepcad/hybrid/HybridSolid.h"

#include "hepcad/g4/G4CADTriangleSurface.hh"

#include "G4VSolid.hh"

#include <memory>
#include <mutex>

namespace hepcad::hybrid
{

/// The hybrid data is in cm; ray distances, Inside and normals are the exact solid's, safeties the hybrid bound.
class G4CADHybridSolid : public G4VSolid
{
 public:
  G4CADHybridSolid(const G4String& name, std::shared_ptr<const HybridData> data);
  ~G4CADHybridSolid() override = default;

  const HybridData& GetHybridData() const { return *fData; }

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

  std::shared_ptr<const HybridData> fData;
  G4ThreeVector fMin;
  G4ThreeVector fMax;
  mutable std::once_flag fTrianglesOnce;
  mutable std::unique_ptr<const G4CADTriangleSurface> fTriangles;
  mutable std::once_flag fPolyhedronOnce;
  mutable std::unique_ptr<G4Polyhedron> fPolyhedron;
  mutable std::once_flag fAreaOnce;
  mutable G4double fSurfaceArea = 0.; ///< from the patches, on first use
};

} // namespace hepcad::hybrid

#endif
