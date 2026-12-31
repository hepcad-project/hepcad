// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The entry point for a DD4hep detector builder: a converted folder as a dd4hep::Volume to place.

#ifndef HEPCAD_DD4HEP_IMPORT_H
#define HEPCAD_DD4HEP_IMPORT_H

#include "hepcad/tgeo/Scene.h"
#include "hepcad/tgeo/SceneBuilder.h"

#include <DD4hep/Detector.h>
#include <DD4hep/Volumes.h>

#include <map>
#include <string>

namespace hepcad
{

/// What a CAD material without an entry in DD4hepImportOptions::materials becomes.
enum class UnmappedMaterial {
  Error,   ///< an error that names it
  Manifest ///< a material made from the composition in the manifest
};

/// How importScene() builds a converted model; the defaults are those of HEPCAD_Import.
struct DD4hepImportOptions {
  /// The forms and names of the solids; its medium is ignored, since the fields below decide the materials, and its
  /// namePrefix and firstMediumId apply to the materials made from the manifest. A flat-CSG solid is always built in
  /// another form, because flat CSG has no Geant4 form.
  SceneBuildOptions build;
  /// CAD material name to the name of a material of the description, which wins over the rest.
  std::map<std::string, std::string> materials;
  /// Take CAD_<name>, or the converter's compact name, from the description, as included from the converter's
  /// materials.gdml; it must agree with the manifest in density and mass fractions, and takes its X0 and lambda.
  bool compactMaterials = false;
  UnmappedMaterial unmapped = UnmappedMaterial::Error;
  /// The vis attributes of the description that every volume takes; empty for none.
  std::string vis;
  /// What the messages name: the detector, or by default the manifest.
  std::string name;
  /// The tag of the messages printed with dd4hep::printout.
  std::string tag = "HEPCad";
};

/// A converted model as importScene() returns it.
struct DD4hepImport {
  dd4hep::Volume volume; ///< the model's top volume, imported into DD4hep, to place in a volume of the builder's
  Scene scene;
  BuiltScene built;
  double seconds = 0.; ///< the time the manifest took to read and the solids to build
};

/// Reads the converted folder, or its scene.json, at \a path and builds it as \a description's volumes, as HEPCAD_Import
/// does, for a detector builder to place DD4hepImport::volume where it wants. \a path is used as given, not relative to
/// the compact file. It prints, with dd4hep::printout, the solids that took another form than asked and how many exact
/// solids became hybrids. Throws std::runtime_error.
///
/// The contract is that of hepcad::loadScene(): it builds in gGeoManager, which must be \a description's TGeoManager,
/// and is not thread-safe; what is built is owned as loadScene() says, and DD4hepImport only points at it; a throw
/// leaves what was built until then. Each call builds the model again, with its own media and the same volume and
/// material names unless DD4hepImportOptions::build.namePrefix differs: import a model once and place
/// DD4hepImport::volume as often as needed. For hits, mark the volumes of DD4hepImport::built.volumes (by the solid ids of DD4hepImport::scene) with
/// setSensitiveDetector, then give the placements their identifiers with hepcad::assignVolumeIDs
/// (hepcad/dd4hep/VolumeIDs.h), as HEPCAD_Import does; without it every hit of the model has the same cell id.
DD4hepImport importScene(dd4hep::Detector& description, const std::string& path,
                         const DD4hepImportOptions& options = {});

} // namespace hepcad

#endif
