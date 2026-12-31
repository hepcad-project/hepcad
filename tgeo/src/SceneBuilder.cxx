// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/tgeo/SceneBuilder.h"

#include "Sha256.h"

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/HEPCadFlatCSG.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/tgeo/HEPCadTessellated.h"
#include "hepcad/hybrid/HybridSidecar.h"
#include "hepcad/tgeo/HEPCadHybridSolid.h"

#include "TFile.h"
#include "TError.h"
#include "TGeoBBox.h"
#include "TGeoElement.h"
#include "TGeoManager.h"
#include "TGeoSystemOfUnits.h"
#include "TGeoMaterial.h"
#include "TGeoMatrix.h"
#include "TGeoMedium.h"
#include "TGeoTessellated.h"
#include "TGeoVolume.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>

namespace hepcad
{

bool isSliverTriangle(const float* v)
{
  constexpr double kMinHeight = 1.e-10; // cm, Geant4's 1e-9 mm
  const double a[3] = {double(v[3]) - v[0], double(v[4]) - v[1], double(v[5]) - v[2]};
  const double b[3] = {double(v[6]) - v[0], double(v[7]) - v[1], double(v[8]) - v[2]};
  const double c[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const double cross[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
  const double twiceArea = std::sqrt(cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]);
  const double longest = std::sqrt(std::max({a[0] * a[0] + a[1] * a[1] + a[2] * a[2], b[0] * b[0] + b[1] * b[1] + b[2] * b[2],
                                             c[0] * c[0] + c[1] * c[1] + c[2] * c[2]}));
  return longest <= kMinHeight || twiceArea / longest <= kMinHeight;
}

namespace
{

[[noreturn]] void fail(const SceneSolid& solid, const std::string& what)
{
  throw std::runtime_error("scene solid '" + solid.name + "' [" + solid.id + "]: " + what);
}

/// A leaf's shape and, for a CSG shape, the transform from the shape's frame to the part's.
struct LoadedShape {
  TGeoShape* shape = nullptr;
  std::unique_ptr<TGeoHMatrix> placement;
  bool hybrid = false;          ///< a surface solid that became the hybrid
  bool exactByPreference = false; ///< auto kept the exact solid because the sidecar prefers it
  std::string hybridFallback;   ///< why a surface solid stayed exact, when that deserves a message
  bool meshFallback = false;    ///< an open TGeo mesh that our mesh replaced
  bool surface = false;         ///< built from exact surfaces, as the exact solid or the hybrid
  std::string flatCSGForm;      ///< the form a flat-CSG solid took under flatCSGFallback, empty otherwise
  bool fromMesh = false;        ///< built from its facets file
  bool openMeshAvoided = false; ///< an open mesh that meshOnly would have taken, replaced by the solid's own form
};

/// The hybrid over a closed exact solid, or null with the reason in \a fallback when it is not to be used. Under auto,
/// a sidecar that prefers the exact solid leaves it, with \a byPreference set.
TGeoShape* hybridOf(const SceneSolid& solid, const std::string& file, const hepcad::HEPCadSurfaceSolid& exact,
                    const SceneBuildOptions& options, std::string& fallback, bool& byPreference)
{
  if (options.surfaceForm == SurfaceForm::Exact || options.meshOnly) {
    return nullptr;
  }
  const bool present = std::filesystem::exists(hybrid::hybridSidecarPathFor(file));
  if (!present && options.surfaceForm == SurfaceForm::Auto) {
    return nullptr;
  }
  if (!exact.GetSurfaceData()) {
    fallback = "the exact solid has no navigation data";
    return nullptr;
  }
  hybrid::HybridBuildOptions build;
  build.accel = options.hybridAccel.empty() ? hybrid::hybridAccelFromEnvironment()
                                            : accelFromName(options.hybridAccel.c_str());
  std::string reason;
  auto data = hybrid::loadHybridFor(file, exact.GetSurfaceData(), build, &reason);
  if (!data) {
    fallback = reason;
    return nullptr;
  }
  if (options.surfaceForm == SurfaceForm::Auto && data->preference && data->preference->preferExact) {
    byPreference = true;
    return nullptr;
  }
  return new hepcad::HEPCadHybridSolid(solid.name.c_str(), std::move(data));
}

TGeoShape* loadOwnMesh(const SceneSolid& solid, const std::string& file, bool check, const std::string& accel)
{
  auto* mesh = new hepcad::HEPCadTessellated(solid.name.c_str());
  mesh->SetMeshAccel(accel.c_str());
  if (!hepcad::LoadFacetSolid(file, *mesh)) {
    fail(solid, "facet file " + file + " does not load");
  }
  mesh->CloseShape(check, true, false);
  return mesh;
}

/// A facets file is a uint32 triangle count followed by nine float32 per triangle, in cm.
TGeoShape* loadTGeoMesh(const SceneSolid& solid, const std::string& file, bool check, const std::string& accel,
                        bool& fellBack)
{
  std::ifstream input(file, std::ios::binary);
  std::uint32_t count = 0;
  input.read(reinterpret_cast<char*>(&count), sizeof(count));
  if (!input) {
    fail(solid, "facet file " + file + " cannot be read");
  }
  // No facet count is declared: TGeo closes a mesh by itself when the declared count is reached, and
  // triangles are left out below.
  auto* mesh = new TGeoTessellated(solid.name.c_str());
  long skipped = 0;
  for (std::uint32_t index = 0; index < count; ++index) {
    float v[9];
    input.read(reinterpret_cast<char*>(v), sizeof(v));
    if (!input) {
      fail(solid, "facet file " + file + " ends before triangle " + std::to_string(index));
    }
    if (isSliverTriangle(v)) {
      ++skipped;
      continue;
    }
    using Vertex = TGeoTessellated::Vertex_t;
    mesh->AddFacet(Vertex(v[0], v[1], v[2]), Vertex(v[3], v[4], v[5]), Vertex(v[6], v[7], v[8]));
  }
  if (skipped > 0) {
    ::Warning("hepcad::buildScene", "%s: skipped %ld triangle(s) without area of %u", file.c_str(), skipped, count);
  }
  // The closure check always runs: DDG4 closes the Geant4 solid only if TGeo found the mesh closed.
  mesh->CloseShape(true, true, false);
  if (!mesh->IsClosedBody()) {
    if (check) {
      fail(solid, "the mesh in " + file + " is not a closed body");
    }
    // an unclosed G4TessellatedSolid has no voxels and no extent, so every navigation step tests all its facets
    ::Warning("hepcad::buildScene",
              "%s: the mesh is not a closed body, which Geant4's tessellated solid cannot use; '%s' takes our mesh, "
              "but an open part is unreliable in either and should be closed in the converter",
              file.c_str(), solid.name.c_str());
    if (gGeoManager != nullptr && gGeoManager->GetListOfShapes() != nullptr) {
      gGeoManager->GetListOfShapes()->Remove(mesh);
    }
    delete mesh;
    fellBack = true;
    return loadOwnMesh(solid, file, false, accel);
  }
  return mesh;
}

TGeoShape* loadMesh(const Scene& scene, const SceneSolid& solid, const std::string& file, const SceneBuildOptions& options,
                    bool& fellBack)
{
  const std::string path = scene.path(file);
  return options.mesh == MeshBackend::Own ? loadOwnMesh(solid, path, options.check, options.meshAccel) : loadTGeoMesh(solid, path, options.check, options.meshAccel, fellBack);
}

LoadedShape loadStoredShape(const SceneSolid& solid, const std::string& file)
{
  std::unique_ptr<TFile> input(TFile::Open(file.c_str(), "READ"));
  if (!input || input->IsZombie()) {
    fail(solid, "shape file " + file + " cannot be opened");
  }
  LoadedShape loaded;
  loaded.shape = dynamic_cast<TGeoShape*>(input->Get("shape"));
  if (loaded.shape == nullptr) {
    fail(solid, "shape file " + file + " holds no TGeoShape under the key \"shape\"");
  }
  loaded.shape->SetName(solid.name.c_str());
  if (const auto* mesh = dynamic_cast<const hepcad::HEPCadTessellated*>(loaded.shape); mesh != nullptr && !mesh->IsUsable()) {
    delete loaded.shape; // read from the file, so in no list of the TGeoManager
    fail(solid, "shape file " + file + " holds a mesh that is not usable, which would answer as empty");
  }
  if (auto* stored = dynamic_cast<TGeoHMatrix*>(input->Get("placement"))) {
    loaded.placement = std::make_unique<TGeoHMatrix>(*stored);
  }
  return loaded;
}

/// Refuse a sidecar whose size or, on request, checksum is not what the manifest states.
void checkFile(const Scene& scene, const SceneSolid& solid, const std::string& name, const SceneBuildOptions& options)
{
  const auto stated = solid.files.find(name);
  if (stated == solid.files.end()) {
    return;
  }
  const std::string path = scene.path(name);
  std::error_code error;
  const auto size = std::filesystem::file_size(path, error);
  if (error) {
    fail(solid, "file " + path + " cannot be read");
  }
  if (stated->second.bytes >= 0 && static_cast<long>(size) != stated->second.bytes) {
    fail(solid, "file " + path + " has " + std::to_string(size) + " bytes, the manifest says " + std::to_string(stated->second.bytes));
  }
  if (options.verifyChecksums && !stated->second.sha256.empty() && detail::sha256OfFile(path) != stated->second.sha256) {
    fail(solid, "file " + path + " does not have the checksum the manifest states");
  }
}

/// An exact surface solid from \a file, or the hybrid over it where the options and its sidecar ask for that.
void loadSurface(const SceneSolid& solid, const std::string& file, const SceneBuildOptions& options, LoadedShape& loaded)
{
  auto* shape = new hepcad::HEPCadSurfaceSolid(solid.name.c_str());
  if (!hepcad::LoadSurfaceSolid(file, *shape)) {
    fail(solid, "surface file " + file + " does not load");
  }
  shape->SetAccel(options.surfaceAccel.c_str());
  shape->CloseShape(options.check);
  if (options.check && !shape->IsNavigable()) {
    fail(solid, std::string("surface solid is not navigable: ") +
                  hepcad::HEPCadSurfaceSolid::GetNavigationReliabilityName(shape->GetNavigationReliability()));
  }
  loaded.shape = shape;
  loaded.surface = true;
  if (TGeoShape* hybrid = hybridOf(solid, file, *shape, options, loaded.hybridFallback, loaded.exactByPreference)) {
    // the hybrid shares the exact data; the exact shape itself is no longer needed
    if (gGeoManager->GetListOfShapes() != nullptr) {
      gGeoManager->GetListOfShapes()->Remove(shape);
    }
    delete shape;
    loaded.shape = hybrid;
    loaded.hybrid = true;
  }
}

LoadedShape loadShape(const Scene& scene, const SceneSolid& solid, const SceneBuildOptions& options)
{
  LoadedShape loaded;
  // a mesh with holes misleads navigation, so the mesh variants build such a solid in its own form where it has one
  loaded.openMeshAvoided = options.meshOnly && solid.meshOpen && solid.kind != SolidKind::Mesh;
  if (options.meshOnly && !solid.mesh.empty() && !loaded.openMeshAvoided) {
    checkFile(scene, solid, solid.mesh, options);
    loaded.shape = loadMesh(scene, solid, solid.mesh, options, loaded.meshFallback);
    loaded.fromMesh = true;
    return loaded;
  }
  SceneBuildOptions own = options;
  own.meshOnly = options.meshOnly && !loaded.openMeshAvoided;
  // under the fallback a flat-CSG solid is read as its exact surfaces or else as its mesh; its own file is not read
  SolidKind kind = solid.kind;
  std::string name = solid.file;
  if (kind == SolidKind::FlatCSG && options.flatCSGFallback) {
    if (!solid.surfaces.empty()) {
      kind = SolidKind::Surface;
      name = solid.surfaces;
    } else if (!solid.mesh.empty()) {
      kind = SolidKind::Mesh;
      name = solid.mesh;
    } else {
      fail(solid, "flat-CSG solid has neither exact surfaces nor a mesh to fall back to");
    }
  }
  if (!name.empty()) {
    checkFile(scene, solid, name, options);
  }
  const std::string file = scene.path(name);
  switch (kind) {
    case SolidKind::FlatCSG: {
      auto* shape = new hepcad::HEPCadFlatCSG(solid.name.c_str());
      if (!hepcad::LoadFlatCSG(file, *shape)) {
        fail(solid, "flat-CSG file " + file + " does not load");
      }
      shape->CloseShape();
      if (!shape->IsClosed()) {
        fail(solid, "flat-CSG shape refused to close");
      }
      loaded.shape = shape;
      break;
    }
    case SolidKind::Shape: {
      const bool avoided = loaded.openMeshAvoided;
      loaded = loadStoredShape(solid, file);
      loaded.openMeshAvoided = avoided;
      break;
    }
    case SolidKind::Surface:
      loadSurface(solid, file, own, loaded);
      break;
    case SolidKind::Mesh:
      loaded.shape = loadMesh(scene, solid, name, own, loaded.meshFallback);
      loaded.fromMesh = true;
      break;
    case SolidKind::Placeholder:
      loaded.shape = new TGeoBBox(solid.name.c_str(), 0.001, 0.001, 0.001);
      break;
    case SolidKind::Assembly:
      break;
  }
  if (kind != solid.kind) {
    loaded.flatCSGForm = kind == SolidKind::Mesh ? "the mesh" : loaded.hybrid ? "the hybrid" : "the exact solid";
  }
  return loaded;
}

/// The node matrix of a placement: the part's placement, times the shape's own placement if it has one.
TGeoMatrix* nodeMatrix(const ScenePlacement& placement, const TGeoHMatrix* shapePlacement)
{
  TGeoRotation rotation;
  rotation.SetMatrix(placement.rotation.data());
  const TGeoTranslation translation(placement.translation[0], placement.translation[1], placement.translation[2]);
  // this constructor copies the rotation and owns the copy, so that TGeo frees it with the matrix
  if (shapePlacement == nullptr) {
    return new TGeoCombiTrans(translation, rotation);
  }
  auto* composed = new TGeoHMatrix(TGeoCombiTrans(translation, rotation));
  composed->Multiply(shapePlacement);
  return composed;
}

// The allocation of an element; ASan's fast unwinder skips this frame, as ROOT's TStorage keeps no frame pointer.
[[gnu::noinline]] TGeoElement* allocateElement(const SceneElement& element)
{
  return new TGeoElement(element.symbol.c_str(), element.symbol.c_str(), element.z, element.a);
}

// A mixture's element, never deleted because TGeoMixture does not own it; cmake/lsan.supp names this frame.
[[gnu::noinline]] TGeoElement* newUnownedElement(const SceneElement& element)
{
  TGeoElement* built = allocateElement(element);
  asm volatile("" : : "r"(built) : "memory"); // keeps this frame on the stack: no tail call
  return built;
}

} // namespace

void applyLengths(TGeoMaterial& built, const SceneMaterial& material)
{
  if (material.radlen > 0.) {
    // Negative arguments make TGeo take the values as given; positive ones make it recompute them.
    built.SetRadLen(-material.radlen, material.intlen > 0. ? -material.intlen : 0.);
  }
}

TGeoMedium* makeMedium(const SceneMaterial& material) { return makeMedium(material, material.name, -1); }

TGeoMedium* makeMedium(const SceneMaterial& material, const std::string& name, int id)
{
  if (!material.resolved || material.elements.empty()) {
    return nullptr;
  }
  static int nextMediumId = 1000;
  if (id < 0) {
    id = nextMediumId++;
  }
  // Geant4 refuses a material without density; its own vacuum has 1e-25 g/cm3.
  const double density = std::max(material.density, 1.e-25);
  TGeoMaterial* built = nullptr;
  if (material.elements.size() == 1 && std::abs(material.elements[0].massFraction - 1.) < 1.e-6) {
    const SceneElement& element = material.elements[0];
    built = new TGeoMaterial(name.c_str(), element.a, element.z, density);
  } else {
    auto* mixture = new TGeoMixture(name.c_str(), static_cast<int>(material.elements.size()), density);
    for (const SceneElement& element : material.elements) {
      mixture->AddElement(newUnownedElement(element), element.massFraction);
    }
    built = mixture;
  }
  applyLengths(*built, material);
  if (material.state == "solid") {
    built->SetState(TGeoMaterial::kMatStateSolid);
  } else if (material.state == "liquid") {
    built->SetState(TGeoMaterial::kMatStateLiquid);
  } else if (material.state == "gas") {
    built->SetState(TGeoMaterial::kMatStateGas);
  }
  if (material.temperature > 0.) {
    built->SetTemperature(material.temperature);
  }
  if (material.pressure > 0.) {
    built->SetPressure(material.pressure * TGeoUnit::pascal);
  }
  if (material.hasMedium) {
    // as many as TGeoMedium::fParams holds, since its constructor copies more than our eight; the rest stay zero
    std::array<double, 20> parameters{};
    std::copy(material.medium.begin(), material.medium.end(), parameters.begin());
    return new TGeoMedium(name.c_str(), id, built, parameters.data());
  }
  return new TGeoMedium(name.c_str(), id, built);
}

std::function<TGeoMedium*(const SceneMaterial&)> manifestMedia(const SceneBuildOptions& options)
{
  auto next = std::make_shared<int>(options.firstMediumId);
  return [prefix = options.namePrefix, next](const SceneMaterial& material) -> TGeoMedium* {
    if (!material.resolved || material.elements.empty()) {
      return nullptr; // takes no id
    }
    return makeMedium(material, prefix + material.name, *next < 0 ? -1 : (*next)++);
  };
}

BuiltScene buildScene(const Scene& scene, const SceneBuildOptions& options)
{
  if (gGeoManager == nullptr) {
    throw std::runtime_error("buildScene needs a TGeoManager; create one first");
  }
  if (!options.medium) {
    throw std::runtime_error("buildScene needs SceneBuildOptions::medium to say which medium a material is");
  }
  if (options.exactOnly) {
    if (options.meshOnly) {
      throw std::runtime_error("buildScene: exactOnly and meshOnly exclude each other");
    }
    std::string meshed, flat;
    int count = 0, flatCount = 0;
    for (const SceneSolid& solid : scene.solids) {
      if (solid.kind == SolidKind::Mesh) {
        meshed += "\n  '" + solid.name + "' [" + solid.id + "]";
        ++count;
      }
      // a flat-CSG solid without exact surfaces would fall back to its mesh
      if (options.flatCSGFallback && solid.kind == SolidKind::FlatCSG && solid.surfaces.empty()) {
        flat += "\n  '" + solid.name + "' [" + solid.id + "]";
        ++flatCount;
      }
    }
    std::string why;
    if (count > 0) {
      why += "the converter gave " + std::to_string(count) +
             " solid(s) the mesh (its representations.json names the faces that block each):" + meshed;
    }
    if (flatCount > 0) {
      why += std::string(why.empty() ? "" : "\nand ") + std::to_string(flatCount) +
             " flat-CSG solid(s) have no exact surfaces to fall back to, only their mesh (convert with --exact-surfaces):" +
             flat;
    }
    if (!why.empty()) {
      throw std::runtime_error("buildScene: exact only, but " + why);
    }
  }

  std::map<std::string, TGeoMedium*> media;
  auto mediumOf = [&](const SceneSolid& solid) {
    auto found = media.find(solid.material);
    if (found == media.end()) {
      TGeoMedium* medium = options.medium(*scene.findMaterial(solid.material));
      if (medium == nullptr) {
        fail(solid, "no medium for material '" + solid.material + "'");
      }
      found = media.emplace(solid.material, medium).first;
    }
    return found->second;
  };

  BuiltScene built;
  std::map<std::string, std::unique_ptr<TGeoHMatrix>> shapePlacements;
  std::string storedMeshes;
  int storedMeshCount = 0;
  for (const SceneSolid& solid : scene.solids) {
    if (solid.kind == SolidKind::Assembly) {
      built.volumes[solid.id] = new TGeoVolumeAssembly((options.namePrefix + solid.name).c_str());
      continue;
    }
    const auto start = std::chrono::steady_clock::now();
    LoadedShape loaded = loadShape(scene, solid, options);
    // a stored shape can itself be a mesh, which only its class tells
    const std::string className = loaded.shape != nullptr ? loaded.shape->ClassName() : "";
    if (options.exactOnly && solid.kind == SolidKind::Shape && className.find("Tessellated") != std::string::npos) {
      storedMeshes += "\n  '" + solid.name + "' [" + solid.id + "] (" + className + ")";
      ++storedMeshCount;
    }
    if (loaded.meshFallback) {
      built.meshFallbacks.push_back("'" + solid.name + "' [" + solid.id + "]");
    }
    if (!loaded.flatCSGForm.empty()) {
      built.flatCSGFallbacks.push_back("'" + solid.name + "' [" + solid.id + "] is built as " + loaded.flatCSGForm);
    }
    if (solid.meshOpen && (loaded.fromMesh || loaded.openMeshAvoided)) {
      const char* form = loaded.fromMesh ? "its open mesh"
                         : loaded.hybrid ? "the hybrid"
                         : loaded.surface ? "the exact solid"
                                          : "its exact shape";
      built.openMeshes.push_back("'" + solid.name + "' [" + solid.id + "] is built as " + form);
    }
    if (loaded.surface) {
      ++(loaded.hybrid ? built.hybridSolids : built.exactSurfaceSolids);
      if (loaded.exactByPreference) {
        built.exactByPreference.push_back("'" + solid.name + "' [" + solid.id + "]");
      }
      if (!loaded.hybridFallback.empty()) {
        built.hybridFallbacks.push_back("'" + solid.name + "' [" + solid.id + "]: " + loaded.hybridFallback);
      }
    }
    if (options.built) {
      options.built(solid, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    built.volumes[solid.id] = new TGeoVolume((options.namePrefix + solid.name).c_str(), loaded.shape, mediumOf(solid));
    if (loaded.placement) {
      shapePlacements[solid.id] = std::move(loaded.placement);
    }
  }
  if (storedMeshCount > 0) {
    throw std::runtime_error("buildScene: exact only, but " + std::to_string(storedMeshCount) +
                             " stored shape(s) are meshes:" + storedMeshes);
  }
  auto shapePlacementOf = [&](const std::string& id) -> const TGeoHMatrix* {
    const auto found = shapePlacements.find(id);
    return found == shapePlacements.end() ? nullptr : found->second.get();
  };

  for (const ScenePlacement& placement : scene.placements) {
    built.volumes.at(placement.parent)
      ->AddNode(built.volumes.at(placement.child), placement.copy, nodeMatrix(placement, shapePlacementOf(placement.child)));
  }

  if (scene.tops.size() == 1 && shapePlacementOf(scene.tops.front()) == nullptr) {
    built.top = built.volumes.at(scene.tops.front());
    return built;
  }
  // Several tops, or a top whose shape carries its own placement: one assembly holds them.
  built.top = new TGeoVolumeAssembly((options.namePrefix + options.topAssemblyName).c_str());
  int copy = 0;
  for (const std::string& id : scene.tops) {
    ScenePlacement identity;
    built.top->AddNode(built.volumes.at(id), ++copy, nodeMatrix(identity, shapePlacementOf(id)));
  }
  return built;
}

LoadedScene loadScene(const std::string& path, SceneBuildOptions options)
{
  if (!options.medium) {
    options.medium = [media = manifestMedia(options)](const SceneMaterial& material) {
      TGeoMedium* medium = media(material);
      if (medium == nullptr) {
        throw std::runtime_error("CAD material '" + material.name +
                                 "': the manifest does not state its composition; give SceneBuildOptions::medium");
      }
      return medium;
    };
  }
  LoadedScene loaded;
  loaded.scene = readScene(path);
  loaded.built = buildScene(loaded.scene, options);
  return loaded;
}

} // namespace hepcad
