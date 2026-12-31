// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/dd4hep/Geant4Converter.h"

#include "hepcad/g4/G4CADShapeAdapter.hh"
#include "hepcad/g4/G4CADSurfaceSolid.hh"
#include "hepcad/g4/G4CADTessellated.hh"
#include "hepcad/g4/G4CADHybridSolid.hh"
#include "hepcad/tgeo/HEPCadHybridSolid.h"

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/HEPCadFlatCSG.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#include <DD4hep/Printout.h>

#include <cstdlib>
#include <string>

#include <G4Box.hh>
#include <G4DisplacedSolid.hh>
#include <G4IntersectionSolid.hh>
#include <G4SubtractionSolid.hh>
#include <G4SystemOfUnits.hh>
#include <G4UnionSolid.hh>

#include <TGeoBBox.h>
#include <TGeoBoolNode.h>
#include <TGeoCompositeShape.h>
#include <TGeoMatrix.h>

namespace hepcad
{

bool isCADSolid(const TGeoShape* shape)
{
  // the hybrid has no dictionary of its own, so its class is TGeoBBox's
  if (dynamic_cast<const hepcad::HEPCadHybridSolid*>(shape) != nullptr) {
    return true;
  }
  const TClass* type = shape->IsA();
  return type == hepcad::HEPCadSurfaceSolid::Class() || type == hepcad::HEPCadTessellated::Class() ||
         type == hepcad::HEPCadFlatCSG::Class();
}

namespace
{

/// A TGeo placement (shape frame to mother frame, cm) as a Geant4 transform (mm).
G4Transform3D toG4(const TGeoMatrix& matrix, const std::string& name)
{
  if (matrix.IsReflection()) {
    dd4hep::except("Geant4Converter", "+++ %s: a Boolean operand is placed with a reflection, which is not supported",
                   name.c_str());
  }
  const double* r = matrix.GetRotationMatrix();
  const double* t = matrix.GetTranslation();
  CLHEP::HepRotation rotation;
  rotation.set(CLHEP::HepRep3x3(r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]));
  return G4Transform3D(rotation, G4ThreeVector(t[0] * CLHEP::cm, t[1] * CLHEP::cm, t[2] * CLHEP::cm));
}

} // namespace

void* Geant4Converter::handleBooleanWithLeftMatrix(const std::string& name, const TGeoCompositeShape* shape) const
{
  G4VSolid*& solid = data().g4Solids[shape];
  if (solid != nullptr) {
    return solid;
  }
  const TGeoBoolNode* node = shape->GetBoolNode();
  auto* left = static_cast<G4VSolid*>(handleSolid(name + "_left", node->GetLeftShape()));
  auto* right = static_cast<G4VSolid*>(handleSolid(name + "_right", node->GetRightShape()));
  if (left == nullptr || right == nullptr) {
    dd4hep::except("Geant4Converter", "+++ %s: an operand of the Boolean has no Geant4 solid", name.c_str());
  }
  // Geant4 places only the second operand of a Boolean, so the first is wrapped with its own placement.
  auto* placedLeft = new G4DisplacedSolid(name + "_left_placed", left, toG4(*node->GetLeftMatrix(), name));
  const G4Transform3D rightPlacement = toG4(*node->GetRightMatrix(), name);
  switch (node->GetBooleanOperator()) {
    case TGeoBoolNode::kGeoUnion:
      solid = new G4UnionSolid(name, placedLeft, right, rightPlacement);
      break;
    case TGeoBoolNode::kGeoIntersection:
      solid = new G4IntersectionSolid(name, placedLeft, right, rightPlacement);
      break;
    case TGeoBoolNode::kGeoSubtraction:
      solid = new G4SubtractionSolid(name, placedLeft, right, rightPlacement);
      break;
  }
  return solid;
}

void* Geant4Converter::handleOffsetBox(const std::string& name, const TGeoBBox* box) const
{
  G4VSolid*& solid = data().g4Solids[box];
  if (solid == nullptr) {
    const double* origin = box->GetOrigin();
    auto* centred = new G4Box(name + "_centred", box->GetDX() * CLHEP::cm, box->GetDY() * CLHEP::cm, box->GetDZ() * CLHEP::cm);
    solid = new G4DisplacedSolid(name, centred, nullptr,
                                 G4ThreeVector(origin[0] * CLHEP::cm, origin[1] * CLHEP::cm, origin[2] * CLHEP::cm));
  }
  return solid;
}

void* Geant4Converter::handleSolid(const std::string& name, const TGeoShape* shape) const
{
  if (shape != nullptr && shape->IsA() == TGeoBBox::Class() && !isCADSolid(shape)) {
    const auto* box = static_cast<const TGeoBBox*>(shape);
    const double* origin = box->GetOrigin();
    if (origin[0] != 0. || origin[1] != 0. || origin[2] != 0.) {
      return handleOffsetBox(name, box);
    }
  }
  if (shape != nullptr && shape->IsA() == TGeoCompositeShape::Class()) {
    const auto* composite = static_cast<const TGeoCompositeShape*>(shape);
    if (!composite->GetBoolNode()->GetLeftMatrix()->IsIdentity()) {
      return handleBooleanWithLeftMatrix(name, composite);
    }
  }
  if (shape == nullptr || !isCADSolid(shape)) {
    return dd4hep::sim::Geant4Converter::handleSolid(name, shape);
  }
  G4VSolid*& solid = data().g4Solids[shape];
  if (solid == nullptr) {
    // meshes, exact solids and hybrids become native Geant4 solids over their shared data; HEPCAD_G4_MESH=adapter
    // and HEPCAD_G4_EXACT=adapter (also for hybrids) keep the adapter
    const auto* mesh = dynamic_cast<const hepcad::HEPCadTessellated*>(shape);
    const auto* exact = dynamic_cast<const hepcad::HEPCadSurfaceSolid*>(shape);
    const auto* hybrid = dynamic_cast<const hepcad::HEPCadHybridSolid*>(shape);
    const char* meshRoute = std::getenv("HEPCAD_G4_MESH");
    const char* exactRoute = std::getenv("HEPCAD_G4_EXACT");
    if (mesh != nullptr && mesh->GetMeshData() && !(meshRoute != nullptr && std::string(meshRoute) == "adapter")) {
      solid = new G4CADTessellated(name, mesh->GetMeshData());
      dd4hep::printout(outputLevel, "Geant4Converter", "+++ %s of class %s becomes a G4CADTessellated",
                       name.c_str(), shape->ClassName());
    } else if (hybrid != nullptr && !(exactRoute != nullptr && std::string(exactRoute) == "adapter")) {
      solid = new hybrid::G4CADHybridSolid(name, hybrid->GetHybridDataPtr());
      dd4hep::printout(outputLevel, "Geant4Converter", "+++ %s, a hybrid surface solid, becomes a G4CADHybridSolid",
                       name.c_str());
    } else if (exact != nullptr && exact->GetSurfaceData() &&
               !(exactRoute != nullptr && std::string(exactRoute) == "adapter")) {
      solid = new G4CADSurfaceSolid(name, exact->GetSurfaceData());
      dd4hep::printout(outputLevel, "Geant4Converter", "+++ %s of class %s becomes a G4CADSurfaceSolid",
                       name.c_str(), shape->ClassName());
    } else {
      solid = new G4CADShapeAdapter(name, shape);
      dd4hep::printout(outputLevel, "Geant4Converter", "+++ %s of class %s becomes a G4CADShapeAdapter",
                       name.c_str(), shape->ClassName());
    }
  }
  return solid;
}

} // namespace hepcad
