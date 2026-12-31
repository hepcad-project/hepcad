// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A converted folder as a dd4hep::Volume, for HEPCAD_Import and for detector builders.

#include "hepcad/dd4hep/Import.h"

#include <DD4hep/Printout.h>

#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMedium.h>
#include <TGeoVolume.h>

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace hepcad
{
namespace
{

/// The compact material of a CAD material under compactMaterials, or nullptr if the description has none.
/// It must agree with the manifest in density and mass fractions; it then takes the manifest's X0 and lambda.
TGeoMedium* compactMedium(dd4hep::Detector& description, const SceneMaterial& material)
{
  const std::string name = material.compactName.empty() ? "CAD_" + material.name : material.compactName;
  if (!material.resolved || material.elements.empty()) {
    throw std::runtime_error("CAD material '" + material.name + "': the manifest does not state the composition, so " + name +
                             " cannot be checked; convert in the explicit materials mode or give a <material cad=...> line");
  }
  TGeoMedium* medium = description.manager().GetMedium(name.c_str());
  if (medium == nullptr) {
    return nullptr;
  }
  TGeoMaterial* found = medium->GetMaterial();
  if (std::abs(found->GetDensity() - material.density) > 1.e-6 * material.density) {
    throw std::runtime_error(name + " has density " + std::to_string(found->GetDensity()) + " g/cm3 in the compact description and " +
                             std::to_string(material.density) + " in the manifest; another file may define that name");
  }
  std::map<int, double> ours;
  for (const SceneElement& element : material.elements) {
    ours[element.z] += element.massFraction;
  }
  std::map<int, double> theirs;
  if (auto* mixture = dynamic_cast<TGeoMixture*>(found); mixture != nullptr) {
    for (int i = 0; i < mixture->GetNelements(); ++i) {
      theirs[static_cast<int>(std::lround(mixture->GetZmixt()[i]))] += mixture->GetWmixt()[i];
    }
  } else {
    theirs[static_cast<int>(std::lround(found->GetZ()))] = 1.;
  }
  for (const auto* map : {&ours, &theirs}) {
    for (const auto& [z, unused] : *map) {
      const double a = ours.count(z) != 0 ? ours[z] : 0.;
      const double b = theirs.count(z) != 0 ? theirs[z] : 0.;
      if (std::abs(a - b) > 1.e-6) {
        throw std::runtime_error(name + " has mass fraction " + std::to_string(b) + " of Z = " + std::to_string(z) +
                                 " in the compact description and " + std::to_string(a) + " in the manifest");
      }
    }
  }
  // ROOT's own X0 of a mixture is up to 1.2 % from Geant4's; the manifest's is within 1e-5.
  applyLengths(*found, material);
  return medium;
}

/// The medium of each CAD material: the mapping first, then the description's compact material, then the manifest's.
std::function<TGeoMedium*(const SceneMaterial&)> mediumOf(dd4hep::Detector& description, const DD4hepImportOptions& options)
{
  return [&description, mapped = options.materials, unmapped = options.unmapped, compact = options.compactMaterials,
          media = manifestMedia(options.build)](const SceneMaterial& material) -> TGeoMedium* {
    const auto entry = mapped.find(material.name);
    if (entry != mapped.end()) {
      const dd4hep::Material chosen = description.material(entry->second);
      if (!chosen.isValid()) {
        throw std::runtime_error("CAD material '" + material.name + "' is mapped to '" + entry->second +
                                 "', which the compact description does not define");
      }
      return chosen.ptr();
    }
    if (compact) {
      if (TGeoMedium* found = compactMedium(description, material); found != nullptr) {
        return found;
      }
      if (unmapped != UnmappedMaterial::Manifest) {
        const std::string name = material.compactName.empty() ? "CAD_" + material.name : material.compactName;
        throw std::runtime_error("CAD material '" + material.name + "': the compact description has no material '" + name +
                                 "'; include the converter's materials.gdml, after DD4hep's elements.xml");
      }
    }
    TGeoMedium* built = unmapped == UnmappedMaterial::Manifest ? media(material) : nullptr;
    if (built == nullptr) {
      throw std::runtime_error("CAD material '" + material.name + "' has no <material cad=\"" + material.name +
                               "\" name=\"...\"/> line" +
                               (unmapped == UnmappedMaterial::Manifest ? " and the manifest does not state its composition" : ""));
    }
    return built;
  };
}

} // namespace

DD4hepImport importScene(dd4hep::Detector& description, const std::string& path, const DD4hepImportOptions& options)
{
  const std::string name = options.name.empty() ? path : options.name;
  const char* tag = options.tag.c_str();
  if (gGeoManager != &description.manager()) {
    throw std::runtime_error("importScene: gGeoManager is not the TGeoManager of the description");
  }
  SceneBuildOptions build = options.build;
  build.medium = mediumOf(description, options);
  // The Geant4 adapter cannot tell inside from surface for a flat-CSG solid, whose inside safety is always zero, so
  // each one is built from its exact surfaces or its mesh instead.
  build.flatCSGFallback = true;
  const auto start = std::chrono::steady_clock::now();
  DD4hepImport imported;
  imported.scene = readScene(path);
  imported.built = buildScene(imported.scene, build);
  imported.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

  const BuiltScene& built = imported.built;
  for (const std::string& solid : built.meshFallbacks) {
    dd4hep::printout(dd4hep::WARNING, tag, "%s: %s has an open mesh; our mesh is used instead of the stock solid",
                     name.c_str(), solid.c_str());
  }
  for (const std::string& solid : built.openMeshes) {
    dd4hep::printout(dd4hep::WARNING, tag, "%s: %s, since its mesh has holes the converter could not close", name.c_str(),
                     solid.c_str());
  }
  for (const std::string& fallback : built.hybridFallbacks) {
    dd4hep::printout(dd4hep::WARNING, tag, "%s: no hybrid for %s; the exact solid is used", name.c_str(), fallback.c_str());
  }
  for (const std::string& fallback : built.flatCSGFallbacks) {
    dd4hep::printout(dd4hep::WARNING, tag, "%s: flat-CSG solid %s, since flat CSG has no Geant4 form", name.c_str(),
                     fallback.c_str());
  }
  for (const std::string& solid : built.exactByPreference) {
    dd4hep::printout(dd4hep::INFO, tag, "%s: %s stays exact: its hybrid sidecar prefers the exact solid", name.c_str(),
                     solid.c_str());
  }
  if (built.hybridSolids + built.exactSurfaceSolids > 0) {
    dd4hep::printout(dd4hep::INFO, tag, "%s: %d exact surface solid(s) as the hybrid, %d as the exact solid", name.c_str(),
                     built.hybridSolids, built.exactSurfaceSolids);
  }
  if (!imported.scene.complete) {
    for (const std::string& note : imported.scene.notes) {
      dd4hep::printout(dd4hep::WARNING, tag, "%s: the manifest is not a complete description: %s", name.c_str(), note.c_str());
    }
  }

  imported.volume = dd4hep::Volume(built.top);
  imported.volume.import(); // attach DD4hep's extensions to the plain TGeo tree
  if (!options.vis.empty()) {
    for (const auto& [solidId, volume] : built.volumes) {
      dd4hep::Volume(volume).setVisAttributes(description, options.vis);
    }
  }
  return imported;
}

} // namespace hepcad
