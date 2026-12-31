// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Builds the TGeo volumes of a scene manifest.

#ifndef HEPCAD_TGEO_SCENEBUILDER_H
#define HEPCAD_TGEO_SCENEBUILDER_H

#include "hepcad/tgeo/Scene.h"

#include <functional>
#include <map>
#include <string>
#include <vector>

class TGeoMaterial;
class TGeoMedium;
class TGeoVolume;

namespace hepcad
{

/// Which class carries a mesh.
enum class MeshBackend {
  Own, ///< HEPCadTessellated, our BVH mesh
  TGeo ///< ROOT's TGeoTessellated, which frameworks convert to their stock solid; an open mesh takes ours
};

/// Which shape an exact surface solid (kind surface) becomes.
enum class SurfaceForm {
  Auto,  ///< the hybrid where a valid hybrid_<part>.bin lies beside its surfaces and does not prefer the exact solid
  Exact, ///< HEPCadSurfaceSolid, whatever lies beside it
  Hybrid ///< the hybrid; a solid without a valid sidecar stays exact and is named in BuiltScene::hybridFallbacks
};

struct SceneBuildOptions {
  MeshBackend mesh = MeshBackend::Own;
  /// The acceleration of our meshes, "embree" or "bvh2"; empty: HEPCAD_MESH_ACCEL decides.
  std::string meshAccel;
  /// The acceleration of the exact surface solids, "embree" or "bvh2"; empty: HEPCAD_SURFACE_ACCEL decides.
  std::string surfaceAccel;
  /// The form of the exact surface solids; the hybrid answers as the exact solid, so exactOnly accepts it.
  SurfaceForm surfaceForm = SurfaceForm::Auto;
  /// The acceleration of the hybrid's walks, "embree" or "bvh2"; empty: HEPCAD_HYBRID_ACCEL decides.
  std::string hybridAccel;
  /// Build every solid from its facets file, whatever its kind: the all-mesh reference geometry.
  bool meshOnly = false;
  /// Build each flat-CSG solid from its exact surfaces, in the surface form, or without them from its mesh; for
  /// front-ends that have no flat-CSG form, such as Geant4. Each such solid is named in BuiltScene::flatCSGFallbacks.
  /// Its flat-CSG file is then not read; its surfaces are checked as those of a surface solid, so with \a check
  /// surfaces that are not navigable refuse the scene rather than fall back to the mesh.
  bool flatCSGFallback = false;
  /// Refuse a scene in which the converter gave any solid the mesh, or a stored shape that is a mesh (TGeoTessellated
  /// or HEPCadTessellated); the error names every such solid.
  bool exactOnly = false;
  /// Run the solids' own closure checks while loading.
  bool check = false;
  /// Compare each sidecar's SHA-256 with the manifest before loading it. The size is always compared.
  bool verifyChecksums = false;
  /// Gives the medium of a material; required by buildScene(). makeMedium() builds one from the manifest's composition.
  std::function<TGeoMedium*(const SceneMaterial&)> medium;
  /// Put before the name of every volume built, of the assembly that wraps several tops, and of the materials and
  /// media that loadScene() and importScene() make from the manifest; the shapes keep the solids' names. Empty: none.
  std::string namePrefix;
  /// The id of the first medium that loadScene() and importScene() make from the manifest, the others counting up
  /// from it in the order the solids first use them; a material the manifest does not resolve takes no id. Negative:
  /// a counter of the whole process, from 1000.
  int firstMediumId = -1;
  /// The name, after namePrefix, of the assembly that holds the tops of a scene that has several, or one whose shape
  /// carries its own placement.
  std::string topAssemblyName = "WORLD";
  /// Called after each solid is built with the time it took, in seconds; optional.
  std::function<void(const SceneSolid&, double)> built;
};

struct BuiltScene {
  TGeoVolume* top = nullptr;                 ///< the single top volume; else an assembly (topAssemblyName) of the tops
  std::map<std::string, TGeoVolume*> volumes; ///< by solid id
  int hybridSolids = 0;                       ///< surface solids built as the hybrid
  int exactSurfaceSolids = 0;                 ///< surface solids built as the exact solid
  /// "'name' [id]: reason" per surface solid that stayed exact although a hybrid was asked for or a sidecar is there.
  std::vector<std::string> hybridFallbacks;
  /// "'name' [id]" per solid whose TGeo mesh is open and was replaced by our mesh.
  std::vector<std::string> meshFallbacks;
  /// "'name' [id]" per surface solid that auto left exact because its valid sidecar prefers the exact solid.
  std::vector<std::string> exactByPreference;
  /// "'name' [id] is built as the exact solid|the hybrid|the mesh" per flat-CSG solid under flatCSGFallback.
  std::vector<std::string> flatCSGFallbacks;
  /// "'name' [id] is built as <form>" per solid whose open mesh (mesh_open) is or would have been taken.
  std::vector<std::string> openMeshes;
};

/// Build all volumes and placements of \a scene in gGeoManager, which must exist. Throws std::runtime_error on a
/// sidecar that does not load. The contract is that of loadScene().
BuiltScene buildScene(const Scene& scene, const SceneBuildOptions& options);

/// A converted model as loadScene() returns it: its manifest, and the volumes built from it.
struct LoadedScene {
  Scene scene;
  BuiltScene built; ///< built.top is the volume to place
};

/// The entry point for a detector builder on TGeo: reads a converted folder, or its scene.json, at \a path and builds
/// its volumes, for the builder to place built.top inside a volume of its own. Without SceneBuildOptions::medium, each
/// material is made from the manifest's composition (makeMedium()), and a material the manifest does not resolve is an
/// error. Throws std::runtime_error.
///
/// - It builds in gGeoManager, which must exist, and is not thread-safe: call it from one thread, before the geometry
///   is closed.
/// - The TGeoManager owns the volumes, materials, media and matrices built, and the shapes built from sidecars.
///   BuiltScene and LoadedScene only point at them and delete nothing. Two kinds belong to nobody and live until the
///   process ends: the shapes read from shape files (shape_*.root), with their parts, and the elements of mixtures.
/// - Each call builds the model again: a second set of shapes, volumes, materials and media. The volumes, materials
///   and media have the same names unless SceneBuildOptions::namePrefix differs; the media ids are new from the
///   process's counter, but SceneBuildOptions::firstMediumId gives the same ids again, so give each call its own base.
///   Load a model once and place built.top as often as needed.
/// - A throw leaves what was built until then where it would have been, unplaced.
/// - A stored mesh that is not usable (HEPCadTessellated::IsUsable()) is an error.
LoadedScene loadScene(const std::string& path, SceneBuildOptions options = {});

/// Whether a triangle (nine coordinates in cm) has no area to speak of: its height over its longest side is below
/// Geant4's surface tolerance. Such a triangle bounds nothing, and Geant4's tessellated solid refuses the whole mesh over it.
bool isSliverTriangle(const float* v);

/// A TGeoMedium from the composition in the manifest, named as the material, with the next id of the process's counter
/// (from 1000); nullptr if the material is unresolved.
TGeoMedium* makeMedium(const SceneMaterial& material);

/// The same, with the material and the medium named \a name and the medium's id \a id; a negative id takes the next one
/// of the process's counter.
TGeoMedium* makeMedium(const SceneMaterial& material, const std::string& name, int id);

/// The media of loadScene() and importScene(): makeMedium() with SceneBuildOptions::namePrefix and the ids from
/// SceneBuildOptions::firstMediumId. Each function returned counts its own ids.
std::function<TGeoMedium*(const SceneMaterial&)> manifestMedia(const SceneBuildOptions& options);

/// Put the manifest's X0 and lambda on a material; what it does not state stays as it is.
void applyLengths(TGeoMaterial& built, const SceneMaterial& material);

} // namespace hepcad

#endif
