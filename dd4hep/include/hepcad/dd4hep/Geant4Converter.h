// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// DDG4's geometry converter, extended to the solids of this library.

#ifndef HEPCAD_DD4HEP_GEANT4CONVERTER_H
#define HEPCAD_DD4HEP_GEANT4CONVERTER_H

#include <DDG4/Geant4Converter.h>

#include <string>

class TGeoBBox;
class TGeoCompositeShape;
class TGeoShape;

namespace hepcad
{

/// Whether \a shape is one of the solids this library navigates itself.
bool isCADSolid(const TGeoShape* shape);

/// DDG4's converter knows a closed list of TGeo shape classes and stops at any other.
/// This one turns ours into G4CADShapeAdapter and leaves the rest to DDG4, with two exceptions
/// that the recognised CSG shapes of the converter need and DDG4 does not read:
/// the matrix of the first operand of a TGeo Boolean, and the offset of a TGeoBBox from its own origin.
class Geant4Converter final : public dd4hep::sim::Geant4Converter
{
 public:
  using dd4hep::sim::Geant4Converter::Geant4Converter;

  void* handleSolid(const std::string& name, const TGeoShape* shape) const override;

 private:
  void* handleBooleanWithLeftMatrix(const std::string& name, const TGeoCompositeShape* shape) const;
  void* handleOffsetBox(const std::string& name, const TGeoBBox* box) const;
};

} // namespace hepcad

#endif
