// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/tgeo/Scene.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <set>
#include <stdexcept>

namespace hepcad
{

namespace
{
using json = nlohmann::json;

constexpr const char* kFormat = "hepcad-scene";
// Version 2 adds the converter record, which this reader does not need.
constexpr int kOldestVersion = 1;
constexpr int kVersion = 2;

[[noreturn]] void fail(const std::string& file, const std::string& what)
{
  throw std::runtime_error("scene manifest " + file + ": " + what);
}

SolidKind kindFromString(const std::string& file, const std::string& text)
{
  for (const SolidKind kind : {SolidKind::FlatCSG, SolidKind::Shape, SolidKind::Surface, SolidKind::Mesh,
                               SolidKind::Placeholder, SolidKind::Assembly}) {
    if (text == toString(kind)) {
      return kind;
    }
  }
  fail(file, "unknown solid kind '" + text + "'");
}

/// A file name of the manifest must stay inside the manifest's folder.
void requireRelative(const std::string& file, const std::string& name)
{
  const std::filesystem::path path(name);
  if (path.is_absolute() || std::find(path.begin(), path.end(), "..") != path.end()) {
    fail(file, "file name '" + name + "' is not relative to the manifest");
  }
}

template <std::size_t N>
std::array<double, N> numbers(const std::string& file, const json& node, const char* key)
{
  if (!node.contains(key) || !node[key].is_array() || node[key].size() != N) {
    fail(file, std::string("placement needs ") + std::to_string(N) + " numbers under '" + key + "'");
  }
  std::array<double, N> values;
  for (std::size_t index = 0; index < N; ++index) {
    values[index] = node[key][index].get<double>();
  }
  return values;
}

double numberOrZero(const json& node, const char* key)
{
  return node.contains(key) && node[key].is_number() ? node[key].get<double>() : 0.;
}
} // namespace

const char* toString(SolidKind kind)
{
  switch (kind) {
    case SolidKind::FlatCSG:
      return "flatcsg";
    case SolidKind::Shape:
      return "shape";
    case SolidKind::Surface:
      return "surface";
    case SolidKind::Mesh:
      return "mesh";
    case SolidKind::Placeholder:
      return "placeholder";
    case SolidKind::Assembly:
      return "assembly";
  }
  return "unknown";
}

const SceneSolid* Scene::findSolid(const std::string& id) const
{
  const auto found = std::find_if(solids.begin(), solids.end(), [&](const SceneSolid& solid) { return solid.id == id; });
  return found == solids.end() ? nullptr : &*found;
}

const SceneMaterial* Scene::findMaterial(const std::string& name) const
{
  const auto found =
    std::find_if(materials.begin(), materials.end(), [&](const SceneMaterial& material) { return material.name == name; });
  return found == materials.end() ? nullptr : &*found;
}

std::string Scene::path(const std::string& file) const
{
  return (std::filesystem::path(folder) / file).string();
}

Scene readScene(const std::string& path)
{
  const std::string manifestPath =
    std::filesystem::is_directory(path) ? (std::filesystem::path(path) / "scene.json").string() : path;
  std::ifstream input(manifestPath);
  if (!input) {
    fail(manifestPath, "cannot be opened");
  }
  json document;
  try {
    document = json::parse(input);
  } catch (const json::parse_error& error) {
    fail(manifestPath, std::string("is not valid JSON: ") + error.what());
  }

  if (document.value("format", "") != kFormat) {
    fail(manifestPath, std::string("is not a '") + kFormat + "' file");
  }
  const int version = document.value("version", 0);
  if (version < kOldestVersion || version > kVersion) {
    fail(manifestPath, "has version " + std::to_string(version) + ", this reader knows versions " +
                         std::to_string(kOldestVersion) + " to " + std::to_string(kVersion));
  }
  if (document.value("length_unit", "") != "cm") {
    fail(manifestPath, "has length unit '" + document.value("length_unit", "") + "', only cm is supported");
  }

  // The sidecars are raw binary. A manifest that does not state the byte order was written before it mattered.
  const std::string byteOrder = document.value("byte_order", "little");
  if (byteOrder != "little") {
    fail(manifestPath, "has byte order '" + byteOrder + "', and the sidecars are read as little-endian");
  }

  Scene scene;
  scene.folder = std::filesystem::absolute(std::filesystem::path(manifestPath)).parent_path().string();
  scene.complete = document.value("complete", true);
  scene.notes = document.value("notes", std::vector<std::string>{});
  scene.tops = document.value("tops", std::vector<std::string>{});

  try {
    for (const auto& node : document.at("materials")) {
      SceneMaterial material;
      material.name = node.at("name").get<std::string>();
      material.resolved = node.value("resolved", false);
      material.nist = node.contains("nist") && node["nist"].is_string() ? node["nist"].get<std::string>() : "";
      material.density = numberOrZero(node, "density_g_cm3");
      material.radlen = numberOrZero(node, "radlen_cm");
      material.intlen = numberOrZero(node, "intlen_cm");
      for (const auto& element : node.value("elements", json::array())) {
        material.elements.push_back({element.at("symbol").get<std::string>(), element.at("Z").get<int>(),
                                     element.at("A_g_mol").get<double>(), element.at("mass_fraction").get<double>()});
      }
      material.state = node.value("state", "");
      material.temperature = numberOrZero(node, "temperature_K");
      material.pressure = numberOrZero(node, "pressure_Pa");
      material.origin = node.value("origin", "");
      material.compactName = node.value("compact_name", "");
      if (node.contains("medium")) {
        static const char* const kParameters[8] = {"isvol", "ifield", "fieldm", "tmaxfd", "stemax", "deemax", "epsil", "stmin"};
        for (int i = 0; i < 8; ++i) {
          material.medium[i] = node["medium"].at(kParameters[i]).get<double>();
        }
        material.hasMedium = true;
      }
      scene.materials.push_back(std::move(material));
    }
    for (const auto& node : document.at("solids")) {
      SceneSolid solid;
      solid.id = node.at("id").get<std::string>();
      solid.name = node.value("name", solid.id);
      solid.kind = kindFromString(manifestPath, node.at("kind").get<std::string>());
      solid.file = node.value("file", "");
      solid.mesh = node.value("mesh", "");
      solid.surfaces = node.value("surfaces", "");
      solid.material = node.value("material", "");
      solid.triangles = node.value("triangles", 0L);
      solid.meshOpen = node.value("mesh_open", false);
      const json files = node.value("files", json::object());
      for (const auto& [name, record] : files.items()) {
        solid.files[name] = {record.value("bytes", -1L), record.value("sha256", "")};
      }
      scene.solids.push_back(std::move(solid));
    }
    for (const auto& node : document.at("placements")) {
      ScenePlacement placement;
      placement.parent = node.at("parent").get<std::string>();
      placement.child = node.at("child").get<std::string>();
      placement.copy = node.at("copy").get<int>();
      placement.rotation = numbers<9>(manifestPath, node, "rotation");
      placement.translation = numbers<3>(manifestPath, node, "translation");
      scene.placements.push_back(placement);
    }
  } catch (const json::exception& error) {
    fail(manifestPath, std::string("is missing a field or has one of the wrong type: ") + error.what());
  }

  // Everything a later stage would trip over is refused here, with the name of the offender.
  std::set<std::string> ids;
  for (const SceneSolid& solid : scene.solids) {
    if (!ids.insert(solid.id).second) {
      fail(manifestPath, "solid id '" + solid.id + "' appears twice");
    }
    const bool hasGeometry = solid.kind != SolidKind::Assembly && solid.kind != SolidKind::Placeholder;
    if (hasGeometry && solid.file.empty()) {
      fail(manifestPath, "solid '" + solid.id + "' of kind " + toString(solid.kind) + " names no file");
    }
    for (const std::string& name : {solid.file, solid.mesh, solid.surfaces}) {
      if (!name.empty()) {
        requireRelative(manifestPath, name);
      }
    }
    if (solid.kind != SolidKind::Assembly && scene.findMaterial(solid.material) == nullptr) {
      fail(manifestPath, "solid '" + solid.id + "' names material '" + solid.material + "', which the manifest does not define");
    }
  }
  for (const ScenePlacement& placement : scene.placements) {
    for (const std::string& id : {placement.parent, placement.child}) {
      if (ids.count(id) == 0) {
        fail(manifestPath, "a placement names solid '" + id + "', which the manifest does not define");
      }
    }
  }
  if (scene.tops.empty()) {
    fail(manifestPath, "names no top solid");
  }
  for (const std::string& id : scene.tops) {
    if (ids.count(id) == 0) {
      fail(manifestPath, "top '" + id + "' is not a solid of the manifest");
    }
  }
  return scene;
}

} // namespace hepcad
