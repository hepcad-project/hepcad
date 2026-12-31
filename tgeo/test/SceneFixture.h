// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A small scene on disk for tests: sidecars and a manifest in a temporary folder.

#ifndef HEPCAD_TGEO_TEST_SCENEFIXTURE_H
#define HEPCAD_TGEO_TEST_SCENEFIXTURE_H

#include "../../geant4/test/Fixtures.h"

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/hybrid/HybridSidecar.h"

#include "TFile.h"
#include "TGeoBBox.h"
#include "TGeoBoolNode.h"
#include "TGeoCompositeShape.h"
#include "TGeoMatrix.h"
#include "TGeoTube.h"

#include <nlohmann/json.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace hepcad::test
{

using json = nlohmann::json;
namespace fs = std::filesystem;

/// A folder that holds one scene: a meshed box, a stored tube with its own placement, a placeholder and two assemblies.
struct SceneFolder {
  fs::path folder;
  json manifest;

  /// \a withComposite adds a third solid to inner: a Boolean shape whose left operands carry their own matrices.
  /// It also adds a box that is offset from its own origin, and an exact surface tube stored as a ROOT shape.
  explicit SceneFolder(const std::string& name, bool withComposite = false)
  {
    folder = fs::temp_directory_path() / ("hepcad_scene_" + name + "_" + std::to_string(::getpid()));
    fs::create_directories(folder);
    writeBoxFacets("facets_box.bin", 1., 2., 3.);
    writeBoxFacets("facets_tube.bin", 5., 5., 10.);
    writeTube("shape_tube.root");
    manifest = {
      {"format", "hepcad-scene"},
      {"version", 1},
      {"length_unit", "cm"},
      {"complete", true},
      {"notes", json::array()},
      {"materials",
       {{{"name", "Default"}, {"resolved", false}},
        {{"name", "ALUMINIUM"},
         {"resolved", true},
         {"nist", "G4_Al"},
         {"density_g_cm3", 2.699},
         {"radlen_cm", 8.9},
         {"intlen_cm", 38.9},
         {"elements", {{{"symbol", "Al"}, {"Z", 13}, {"A_g_mol", 26.98}, {"mass_fraction", 1.}}}}},
        {{"name", "WATER"},
         {"resolved", true},
         {"density_g_cm3", 1.},
         {"elements",
          {{{"symbol", "H"}, {"Z", 1}, {"A_g_mol", 1.008}, {"mass_fraction", 0.112}},
           {{"symbol", "O"}, {"Z", 8}, {"A_g_mol", 15.999}, {"mass_fraction", 0.888}}}}}}},
      {"solids",
       {{{"id", "0:1"}, {"name", "box"}, {"kind", "mesh"}, {"file", "facets_box.bin"}, {"mesh", "facets_box.bin"}, {"triangles", 12}, {"material", "ALUMINIUM"}},
        {{"id", "0:2"}, {"name", "tube"}, {"kind", "shape"}, {"file", "shape_tube.root"}, {"mesh", "facets_tube.bin"}, {"triangles", 12}, {"material", "WATER"}},
        {{"id", "0:3"}, {"name", "ghost"}, {"kind", "placeholder"}, {"material", "Default"}},
        {{"id", "0:8"}, {"name", "inner"}, {"kind", "assembly"}},
        {{"id", "0:9"}, {"name", "outer"}, {"kind", "assembly"}}}},
      {"placements",
       {{{"parent", "0:8"}, {"child", "0:1"}, {"copy", 1}, {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {10., 0., 0.}}},
        {{"parent", "0:8"}, {"child", "0:2"}, {"copy", 2}, {"rotation", {0, -1, 0, 1, 0, 0, 0, 0, 1}}, {"translation", {0., 20., 0.}}},
        {{"parent", "0:9"}, {"child", "0:8"}, {"copy", 3}, {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {0., 0., 100.}}},
        {{"parent", "0:9"}, {"child", "0:8"}, {"copy", 4}, {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {0., 0., -100.}}},
        {{"parent", "0:9"}, {"child", "0:3"}, {"copy", 5}, {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {0., 0., 0.}}}}},
      {"tops", {"0:9"}}};
    if (withComposite) {
      writeOffsetBox("shape_offset.root");
      manifest["solids"].push_back({{"id", "0:5"}, {"name", "offset"}, {"kind", "shape"}, {"file", "shape_offset.root"},
                                    {"mesh", "facets_box.bin"}, {"triangles", 12}, {"material", "ALUMINIUM"}});
      manifest["placements"].push_back({{"parent", "0:8"}, {"child", "0:5"}, {"copy", 7},
                                        {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {0., 0., 40.}}});
      writeComposite("shape_bracket.root");
      manifest["solids"].push_back({{"id", "0:4"}, {"name", "bracket"}, {"kind", "shape"}, {"file", "shape_bracket.root"},
                                    {"mesh", "facets_box.bin"}, {"triangles", 12}, {"material", "ALUMINIUM"}});
      manifest["placements"].push_back({{"parent", "0:8"}, {"child", "0:4"}, {"copy", 6},
                                        {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {0., -30., 0.}}});
      writeExactTube("shape_exact.root");
      manifest["solids"].push_back({{"id", "0:6"}, {"name", "exact"}, {"kind", "shape"}, {"file", "shape_exact.root"},
                                    {"mesh", "facets_tube.bin"}, {"triangles", 12}, {"material", "WATER"}});
      manifest["placements"].push_back({{"parent", "0:8"}, {"child", "0:6"}, {"copy", 8},
                                        {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {-20., 0., 0.}}});
    }
  }

  ~SceneFolder() { fs::remove_all(folder); }

  /// What lies beside the rod's surfaces: a hybrid sidecar made for them, none, one made for other surfaces, a valid
  /// one that prefers the exact solid, or one whose mesh is 0.05 cm wider than its epsilon allows.
  enum class RodHybrid { Valid, None, Stale, PreferExact, Inflated };

  /// Adds "rod" [0:7], an exact surface tube of radius 2 cm and half length 3 cm at (30, 30, 0) in inner, from
  /// surfaces_rod.bin, with its facets and, as \a sidecar says, hybrid_rod.bin.
  void addSurfaceRod(RodHybrid sidecar = RodHybrid::Valid)
  {
    constexpr double radius = 2.;
    constexpr double halfLength = 3.;
    constexpr int sides = 48;
    const std::string surfaces = (folder / "surfaces_rod.bin").string();
    writeRodSurfaces(surfaces, radius, halfLength);

    // a closed mesh: the side is patch 0, the top cap 1 and the bottom cap 2, in the order of the records
    std::vector<surface::Vec3> vertices = {{0., 0., halfLength}, {0., 0., -halfLength}};
    for (int i = 0; i < sides; ++i) {
      const double phi = 2. * M_PI * i / sides;
      vertices.push_back({radius * std::cos(phi), radius * std::sin(phi), halfLength});
      vertices.push_back({radius * std::cos(phi), radius * std::sin(phi), -halfLength});
    }
    std::vector<std::array<int, 3>> triangles;
    std::vector<int> patches;
    for (int i = 0; i < sides; ++i) {
      const int topI = 2 + 2 * i, bottomI = topI + 1, topJ = 2 + 2 * ((i + 1) % sides), bottomJ = topJ + 1;
      triangles.insert(triangles.end(), {{bottomI, bottomJ, topJ}, {bottomI, topJ, topI}, {0, topI, topJ}, {1, bottomJ, bottomI}});
      patches.insert(patches.end(), {0, 0, 1, 2});
    }
    {
      std::ofstream out(folder / "facets_rod.bin", std::ios::binary);
      const auto count = static_cast<std::uint32_t>(triangles.size());
      out.write(reinterpret_cast<const char*>(&count), sizeof(count));
      for (const auto& triangle : triangles) {
        for (const int corner : triangle) {
          const float xyz[3] = {float(vertices[corner].xCoord), float(vertices[corner].yCoord), float(vertices[corner].zCoord)};
          out.write(reinterpret_cast<const char*>(xyz), sizeof(xyz));
        }
      }
    }
    if (sidecar != RodHybrid::None) {
      hepcad::HEPCadSurfaceSolid solid("rod_prepare");
      if (!hepcad::LoadSurfaceSolid(surfaces, solid)) {
        throw std::runtime_error("the rod's surfaces do not load");
      }
      solid.CloseShape(false);
      const double sag = radius * (1. - std::cos(M_PI / sides));
      auto data = hybrid::buildHybridWithPatches(solid.GetSurfaceData(), vertices, triangles, patches, {sag, sag, sag});
      if (data && sidecar == RodHybrid::Inflated) {
        std::vector<surface::Vec3> wider = data->vertices;
        for (surface::Vec3& v : wider) {
          v = {v.xCoord * (radius + 0.05) / radius, v.yCoord * (radius + 0.05) / radius, v.zCoord};
        }
        data = hybrid::assembleHybrid(data->exact, wider, data->triangles, data->trianglePatch, data->patchEpsilon,
                                      data->options, data->patchStatus, data->crossingsLeft);
      }
      const std::string bound = sidecar != RodHybrid::Stale ? hybrid::sha256Hex(surfaces) : std::string(64, '0');
      // the rod has no free-form face, so any threshold above its candidates per ray makes it prefer the exact solid
      const hybrid::HybridPreference preference = data ? hybrid::measurePreference(*data, 1.e9) : hybrid::HybridPreference{};
      const auto* stored = sidecar == RodHybrid::PreferExact ? &preference : nullptr;
      if (!data || !hybrid::writeHybridSidecar((folder / "hybrid_rod.bin").string(), *data, bound, stored)) {
        throw std::runtime_error("the rod's hybrid sidecar cannot be made");
      }
    }
    manifest["solids"].push_back({{"id", "0:7"}, {"name", "rod"}, {"kind", "surface"}, {"file", "surfaces_rod.bin"},
                                  {"mesh", "facets_rod.bin"}, {"triangles", triangles.size()}, {"material", "ALUMINIUM"}});
    manifest["placements"].push_back({{"parent", "0:8"}, {"child", "0:7"}, {"copy", 9},
                                      {"rotation", {1, 0, 0, 0, 1, 0, 0, 0, 1}}, {"translation", {30., 30., 0.}}});
  }

  /// A surfaces sidecar (version 1) of a tube: the side and two disk caps with arc wires.
  static void writeRodSurfaces(const std::string& path, double radius, double halfLength)
  {
    std::ofstream out(path, std::ios::binary);
    auto u32 = [&](std::uint32_t value) { out.write(reinterpret_cast<const char*>(&value), sizeof(value)); };
    auto f64 = [&](std::initializer_list<double> values) {
      for (const double value : values) {
        out.write(reinterpret_cast<const char*>(&value), sizeof(value));
      }
    };
    out.write("O2SS", 4);
    u32(1); // version
    u32(3); // surfaces
    u32(0); // reserved
    u32(2); // cylinder
    u32(0); // outer wall
    u32(14);
    f64({0., 0., 0., 0., 0., 1., 1., 0., 0., radius, -halfLength, halfLength, 0., 2. * M_PI});
    u32(0); // no wires
    // caps: the outward normal is axisU x axisV
    for (const double side : {1., -1.}) {
      u32(1); // plane
      u32(0);
      u32(9);
      f64({0., 0., side * halfLength, 1., 0., 0., 0., side, 0.});
      u32(1); // one wire
      u32(0); // outer
      u32(1); // one edge
      u32(1); // arc
      u32(5);
      f64({0., 0., radius, 0., 2. * M_PI});
    }
  }

  /// Twelve outward triangles of a box, in the facets format; \a slivers adds triangles without area, \a open drops a face.
  void writeBoxFacets(const std::string& name, float hx, float hy, float hz, int slivers = 0, bool open = false) const
  {
    const float c[8][3] = {{-hx, -hy, -hz}, {hx, -hy, -hz}, {hx, hy, -hz}, {-hx, hy, -hz},
                           {-hx, -hy, hz},  {hx, -hy, hz},  {hx, hy, hz},  {-hx, hy, hz}};
    const int quads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
    std::ofstream out(folder / name, std::ios::binary);
    const int faces = open ? 5 : 6; // an open box lacks its last face
    const std::uint32_t count = 2 * faces + slivers;
    out.write(reinterpret_cast<const char*>(&count), sizeof(count));
    for (int sliver = 0; sliver < slivers; ++sliver) {
      // three points on one edge of the box: the third is the midpoint of the first two
      const float collinear[9] = {-hx, -hy, -hz, hx, -hy, -hz, 0.f, -hy, -hz};
      out.write(reinterpret_cast<const char*>(collinear), sizeof(collinear));
    }
    for (int face = 0; face < faces; ++face) {
      const auto& q = quads[face];
      for (const auto& triangle : {std::array<int, 3>{q[0], q[1], q[2]}, std::array<int, 3>{q[0], q[2], q[3]}}) {
        for (const int corner : triangle) {
          out.write(reinterpret_cast<const char*>(c[corner]), 3 * sizeof(float));
        }
      }
    }
  }

  /// A tube stored the way the converter stores recognised CSG, shifted by 7 cm along its own z.
  void writeTube(const std::string& name) const
  {
    TFile file((folder / name).c_str(), "RECREATE");
    TGeoTube tube("stored", 2., 5., 10.);
    TGeoHMatrix placement("placement");
    placement.SetDz(7.);
    file.WriteObject(&tube, "shape");
    file.WriteObject(&placement, "placement");
  }

  /// A box that is not centred on its own origin: TGeoBBox carries an offset, which a converter must not drop.
  void writeOffsetBox(const std::string& name) const
  {
    TFile file((folder / name).c_str(), "RECREATE");
    const double origin[3] = {5., -2., 1.};
    TGeoBBox box("stored", 2., 1., 3., const_cast<double*>(origin));
    file.WriteObject(&box, "shape");
  }

  /// An exact surface tube, streamed with its surface records.
  void writeExactTube(const std::string& name) const
  {
    TFile file((folder / name).c_str(), "RECREATE");
    const auto tube = hepcad::test::makeSurfaceTube("stored", 1.5, 4., 5.);
    file.WriteObject(tube.get(), "shape");
  }

  /// A plate with a hole, cut by a slanted box: (plate - tube) * box, with a matrix on every left operand.
  /// Converters that read only the right-hand matrix of a Boolean get this shape wrong.
  void writeComposite(const std::string& name) const
  {
    TFile file((folder / name).c_str(), "RECREATE");
    auto* plate = new TGeoBBox("plate", 6., 4., 1.);
    auto* hole = new TGeoTube("hole", 0., 1.5, 3.);
    auto* cutter = new TGeoBBox("cutter", 5., 5., 5.);
    auto* plateRotation = new TGeoRotation("plateRotation", 30., 0., 0.);
    auto* platePlace = new TGeoCombiTrans("platePlace", 2., 1., 0.5, plateRotation);
    auto* holePlace = new TGeoTranslation("holePlace", 3., 1.5, 0.5);
    auto* drilled = new TGeoCompositeShape("drilled", new TGeoSubtraction(plate, hole, platePlace, holePlace));
    auto* drilledRotation = new TGeoRotation("drilledRotation", 0., 20., 0.);
    auto* drilledPlace = new TGeoCombiTrans("drilledPlace", -1., 0., 2., drilledRotation);
    auto* cutterPlace = new TGeoTranslation("cutterPlace", 1., 0., 2.);
    TGeoCompositeShape bracket("stored", new TGeoIntersection(drilled, cutter, drilledPlace, cutterPlace));
    file.WriteObject(&bracket, "shape");
  }

  std::string write(const json& document) const
  {
    const fs::path path = folder / "scene.json";
    std::ofstream(path) << document.dump(1);
    return path.string();
  }
  std::string write() const { return write(manifest); }
};

} // namespace hepcad::test

#endif
