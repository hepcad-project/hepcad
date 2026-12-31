// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A Geant4 solid that forwards every query to a TGeo shape.

#ifndef HEPCAD_G4_G4CADSHAPEADAPTER_HH
#define HEPCAD_G4_G4CADSHAPEADAPTER_HH

#include "G4VSolid.hh"

class TGeoShape;
namespace hepcad
{
class HEPCadSurfaceSolid;
class HEPCadTessellated;

/// A G4VSolid over any TGeoShape; lengths are converted between Geant4 (mm) and TGeo (cm) here and nowhere else.
/// The shape is not owned: TGeo keeps it, and it must outlive the solid.
class G4CADShapeAdapter : public G4VSolid
{
 public:
  G4CADShapeAdapter(const G4String& name, const TGeoShape* shape);
  ~G4CADShapeAdapter() override = default;

  const TGeoShape* GetShape() const { return fShape; }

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

 private:
  const TGeoShape* fShape; ///< the TGeo shape that answers every query
  const hepcad::HEPCadSurfaceSolid* fSurfaceSolid; ///< the same shape if it is an exact solid, for Inside()
  const hepcad::HEPCadTessellated* fMesh;            ///< the same shape if it is a mesh, for Inside()
  G4ThreeVector fMin;      ///< lower corner of the bounding box, in mm
  G4ThreeVector fMax;      ///< upper corner of the bounding box, in mm
};

} // namespace hepcad

#endif
