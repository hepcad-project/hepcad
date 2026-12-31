// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The scene manifest (scene.json) as plain data.

#ifndef HEPCAD_TGEO_SCENE_H
#define HEPCAD_TGEO_SCENE_H

#include <array>
#include <map>
#include <string>
#include <vector>

namespace hepcad
{

/// One element of a material, as a mass fraction.
struct SceneElement {
  std::string symbol;
  int z = 0;
  double a = 0.; ///< g/mol
  double massFraction = 0.;
};

/// A material of the manifest. Unresolved means the converter could not name its composition.
struct SceneMaterial {
  std::string name;
  bool resolved = false;
  std::string nist;    ///< Geant4 NIST name, empty if none
  double density = 0.; ///< g/cm3
  double radlen = 0.;  ///< cm, 0 if not stated
  double intlen = 0.;  ///< cm, 0 if not stated
  std::vector<SceneElement> elements;
  // Written only by the converter's explicit materials mode; an older manifest leaves them empty.
  std::string state;              ///< solid, liquid or gas; empty if not stated
  double temperature = 0.;        ///< K, 0 if not stated
  double pressure = 0.;           ///< Pa, 0 if not stated
  std::string origin;             ///< the definition's source, as file:line
  std::string compactName;        ///< its name in materials.gdml, empty if not stated
  bool hasMedium = false;         ///< whether \a medium holds what the source states
  std::array<double, 8> medium{}; ///< isvol, ifield, fieldm, tmaxfd, stemax, deemax, epsil, stmin
};

/// How a solid is stored; the order is the conversion cascade's.
enum class SolidKind { FlatCSG,
                       Shape,
                       Surface,
                       Mesh,
                       Placeholder,
                       Assembly };

const char* toString(SolidKind kind);

/// What the manifest states about one sidecar file.
struct SceneFile {
  long bytes = -1;    ///< size, -1 if not stated
  std::string sha256; ///< checksum as hexadecimal digits, empty if not stated
};

/// A solid or an assembly. File names are relative to the manifest.
struct SceneSolid {
  std::string id;
  std::string name;
  SolidKind kind = SolidKind::Assembly;
  std::string file;     ///< the sidecar of this kind; empty for assemblies and placeholders
  std::string mesh;     ///< the facets file, present for every solid that has triangles
  std::string surfaces; ///< a flat-CSG solid's exact surfaces, for front-ends without a flat-CSG form; may be empty
  std::string material; ///< empty for assemblies
  long triangles = 0;
  bool meshOpen = false; ///< the mesh has holes the converter could not close; mesh variants use the exact solid
  std::map<std::string, SceneFile> files; ///< size and checksum by file name, where the manifest states them
};

/// One daughter of an assembly; lengths in cm, rotation row by row.
struct ScenePlacement {
  std::string parent;
  std::string child;
  int copy = 0;
  std::array<double, 9> rotation{1., 0., 0., 0., 1., 0., 0., 0., 1.};
  std::array<double, 3> translation{0., 0., 0.};
};

struct Scene {
  std::string folder; ///< where the manifest was read from; sidecars are relative to it
  bool complete = true;
  std::vector<std::string> notes;
  std::vector<SceneMaterial> materials;
  std::vector<SceneSolid> solids;
  std::vector<ScenePlacement> placements;
  std::vector<std::string> tops;

  const SceneSolid* findSolid(const std::string& id) const;
  const SceneMaterial* findMaterial(const std::string& name) const;
  /// The absolute path of a file named in the manifest.
  std::string path(const std::string& file) const;
};

/// Read and check a manifest, given as its file or as the converted folder that holds it as scene.json. Throws
/// std::runtime_error naming the file and the fault.
Scene readScene(const std::string& path);

} // namespace hepcad

#endif
