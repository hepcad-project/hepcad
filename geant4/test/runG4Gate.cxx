// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The stage 0 gate: converted CAD parts under G4Navigator, compared ray by ray with TGeo's navigator.
//
// For every part of a converted folder (a surfaces_<part>.bin and/or facets_<part>.bin sidecar) the
// part is placed alone in a world, once as exact surface solid (the native G4CADSurfaceSolid) and once as mesh (the native G4CADTessellated). The same rays go
// through G4Navigator and through TGeoNavigator; the path length inside the part must agree.
// With --with-g4tess the mesh is also given to Geant4 as its stock G4TessellatedSolid, for comparison.

#include "hepcad/g4/G4CADShapeAdapter.hh"
#include "hepcad/g4/G4CADSurfaceSolid.hh"
#include "hepcad/g4/G4CADTessellated.hh"
#include "hepcad/tgeo/SceneBuilder.h"

#include "NavigatorScan.h"

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/tgeo/HEPCadTessellated.h"

#ifdef HEPCAD_GATE_WITH_HYBRID
#include "hepcad/g4/G4CADHybridSolid.hh"
#include "hepcad/hybrid/HybridSidecar.h"
#include "hepcad/tgeo/HEPCadHybridSolid.h"
#endif

#include "G4Box.hh"
#include "G4Material.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4TessellatedSolid.hh"
#include "G4TriangularFacet.hh"

#include "TGeoBBox.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMedium.h"
#include "TGeoNavigator.h"
#include "TGeoVolume.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <vector>

using namespace hepcad::test;
using json = nlohmann::json;
namespace fs = std::filesystem;

namespace
{

struct Options {
  std::string db;
  std::string parts;
  std::string out;
  long rays = 100000;
  double pathTolerance = 1.e-5; ///< mm, the gate's 1e-6 cm
  bool withG4Tess = false;
  bool hybrid = false; ///< --hybrid, in the hybrid gate build only: the hybrid solid next to the exact one
  json rayBoxes; ///< per solid tag, the ray box of an earlier report (--ray-boxes), so two builds trace the same rays
  std::string rayDump; ///< --ray-dump: a folder for each solid's per-ray paths and steps, to compare two builds
};

struct PartFiles {
  std::string surfaces;
  std::string facets;
};

/// Sidecars of a folder, keyed by part name.
std::map<std::string, PartFiles> findParts(const Options& options)
{
  std::map<std::string, PartFiles> parts;
  for (const auto& entry : fs::directory_iterator(options.db)) {
    const std::string file = entry.path().filename().string();
    if (entry.path().extension() != ".bin") {
      continue;
    }
    const std::string stem = entry.path().stem().string();
    for (const auto& [prefix, member] :
         {std::pair{std::string("surfaces_"), &PartFiles::surfaces}, std::pair{std::string("facets_"), &PartFiles::facets}}) {
      if (stem.rfind(prefix, 0) == 0) {
        const std::string name = stem.substr(prefix.size());
        if (options.parts.empty() || name.find(options.parts) != std::string::npos) {
          parts[name].*member = entry.path().string();
        }
      }
    }
  }
  return parts;
}

/// Rays through the bounding box given in mm: half start on a sphere around it and aim into it, half start inside it.
std::vector<Ray> makeRays(long count, const G4ThreeVector& center, const G4ThreeVector& half, unsigned long seed)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  std::normal_distribution<double> gauss(0., 1.);
  const double radius = 1.5 * half.mag();
  auto pointInBox = [&] {
    return center + G4ThreeVector(unit(engine) * half.x(), unit(engine) * half.y(), unit(engine) * half.z());
  };
  auto randomDirection = [&] { return G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit(); };
  std::vector<Ray> rays(count);
  for (long index = 0; index < count; ++index) {
    if (index % 2 == 0) {
      rays[index].start = center + radius * randomDirection();
      rays[index].direction = (pointInBox() - rays[index].start).unit();
    } else {
      rays[index].start = pointInBox();
      rays[index].direction = randomDirection();
    }
  }
  return rays;
}

template <typename Function>
double secondsOf(Function&& function)
{
  const auto begin = std::chrono::steady_clock::now();
  function();
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
}

/// Geant4's stock tessellated solid from a facets file, without the triangles the DD4hep import also leaves out.
G4TessellatedSolid* makeStockMesh(const std::string& name, const std::string& file)
{
  std::ifstream input(file, std::ios::binary);
  std::uint32_t count = 0;
  input.read(reinterpret_cast<char*>(&count), sizeof(count));
  auto* solid = new G4TessellatedSolid(name);
  for (std::uint32_t index = 0; index < count && input; ++index) {
    float v[9];
    input.read(reinterpret_cast<char*>(v), sizeof(v));
    if (!input || hepcad::isSliverTriangle(v)) {
      continue;
    }
    auto vertex = [&](int i) { return G4ThreeVector(v[3 * i], v[3 * i + 1], v[3 * i + 2]) * CLHEP::cm; };
    solid->AddFacet(new G4TriangularFacet(vertex(0), vertex(1), vertex(2), ABSOLUTE));
  }
  return solid;
}

/// Place \a shape alone in a world, in TGeo and in Geant4, and compare the two navigators on \a count rays.
/// Geant4 gets \a g4Solid if given, else the adapter around \a shape.
json gateShape(const std::string& tag, TGeoManager& manager, TGeoBBox* shape, const Options& options,
               G4VSolid* g4Solid = nullptr, ScanResult* g4Scan = nullptr, ScanResult* tgeoScan = nullptr)
{
  static G4Material* g4Vacuum = new G4Material("GateVacuum", 1., 1.008 * CLHEP::g / CLHEP::mole, 1.e-25 * CLHEP::g / CLHEP::cm3);
  const double* origin = shape->GetOrigin();
  const G4ThreeVector center = G4ThreeVector(origin[0], origin[1], origin[2]) * CLHEP::cm;
  const G4ThreeVector half = G4ThreeVector(shape->GetDX(), shape->GetDY(), shape->GetDZ()) * CLHEP::cm;
  G4ThreeVector rayCenter = center;
  G4ThreeVector rayHalf = half;
  if (options.rayBoxes.contains(tag)) {
    const json& box = options.rayBoxes[tag];
    rayCenter = G4ThreeVector(box["center"][0], box["center"][1], box["center"][2]);
    rayHalf = G4ThreeVector(box["half"][0], box["half"][1], box["half"][2]);
  }
  const double worldHalf = 2. * std::max(half.mag() + center.mag(), rayHalf.mag() + rayCenter.mag());

  auto* medium = new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0., 0., 0.));
  TGeoVolume* top = manager.MakeBox("world", medium, worldHalf / CLHEP::cm, worldHalf / CLHEP::cm, worldHalf / CLHEP::cm);
  auto* target = new TGeoVolume("target", shape, medium);
  top->AddNode(target, 1);
  manager.SetTopVolume(top);
  manager.CloseGeometry();

  auto* worldLogical = new G4LogicalVolume(new G4Box(tag + "/world", worldHalf, worldHalf, worldHalf), g4Vacuum, "world");
  auto* targetLogical = new G4LogicalVolume(g4Solid ? g4Solid : new hepcad::G4CADShapeAdapter(tag, shape), g4Vacuum, "target");
  new G4PVPlacement(nullptr, {}, targetLogical, tag + "/target", worldLogical, false, 0);
  auto* world = new G4PVPlacement(nullptr, {}, worldLogical, tag + "/world", nullptr, false, 0);

  const auto rays = makeRays(options.rays, rayCenter, rayHalf, 20261009);
  ScanResult geant4;
  ScanResult tgeo;
  const double geant4Seconds = secondsOf([&] { geant4 = scanWorld(world, rays, "target"); });
  const double tgeoSeconds = secondsOf([&] { tgeo = scanTGeo(manager, rays, "target"); });
  const ScanDifference difference = compareScans(geant4, tgeo, options.pathTolerance);

  // The first few disagreeing rays, in mm, so that they can be replayed with hepcad-ray-probe.
  json mismatches = json::array();
  for (std::size_t index = 0; index < rays.size() && mismatches.size() < 20; ++index) {
    // Rays on which TGeo found no way out are recorded too: they are where the two navigators part.
    if (std::abs(geant4.rays[index].pathInTarget - tgeo.rays[index].pathInTarget) > options.pathTolerance) {
      const Ray& ray = rays[index];
      mismatches.push_back({{"ray", index},
                            {"start_mm", {ray.start.x(), ray.start.y(), ray.start.z()}},
                            {"direction", {ray.direction.x(), ray.direction.y(), ray.direction.z()}},
                            {"g4_path_mm", geant4.rays[index].pathInTarget},
                            {"tgeo_path_mm", tgeo.rays[index].pathInTarget},
                            {"g4_steps", geant4.rays[index].stepsInTarget},
                            {"tgeo_steps", tgeo.rays[index].stepsInTarget}});
    }
  }

  if (!options.rayDump.empty()) {
    // per ray: Geant4 path (mm) and steps, then TGeo's, as double and int32
    std::string file = tag;
    std::replace(file.begin(), file.end(), '/', '_');
    std::ofstream dump(fs::path(options.rayDump) / (file + ".rays"), std::ios::binary);
    for (std::size_t index = 0; index < rays.size(); ++index) {
      const std::int32_t steps[2] = {geant4.rays[index].stepsInTarget, tgeo.rays[index].stepsInTarget};
      dump.write(reinterpret_cast<const char*>(&geant4.rays[index].pathInTarget), sizeof(double));
      dump.write(reinterpret_cast<const char*>(&steps[0]), sizeof(std::int32_t));
      dump.write(reinterpret_cast<const char*>(&tgeo.rays[index].pathInTarget), sizeof(double));
      dump.write(reinterpret_cast<const char*>(&steps[1]), sizeof(std::int32_t));
    }
  }
  if (g4Scan != nullptr) {
    *g4Scan = geant4;
  }
  if (tgeoScan != nullptr) {
    *tgeoScan = tgeo;
  }
  long raysThroughTarget = 0;
  for (const auto& record : tgeo.rays) {
    raysThroughTarget += record.pathInTarget > 0.;
  }
  return {{"rays", options.rays},
          {"ray_box_mm", {{"center", {rayCenter.x(), rayCenter.y(), rayCenter.z()}}, {"half", {rayHalf.x(), rayHalf.y(), rayHalf.z()}}}},
          {"rays_through_part", raysThroughTarget},
          {"g4_steps", geant4.steps},
          {"g4_zero_steps", geant4.zeroSteps},
          {"g4_stuck_rays", geant4.stuckRays},
          {"g4_endless_rays", geant4.endlessRays},
          {"tgeo_steps", tgeo.steps},
          {"tgeo_endless_rays", tgeo.endlessRays},
          {"path_mismatch_rays", difference.pathMismatch},
          {"tgeo_unbounded_rays", difference.referenceFailures},
          {"largest_path_difference_mm", difference.largestPathDifference},
          {"mismatches", mismatches},
          {"g4_ns_per_ray", 1.e9 * geant4Seconds / options.rays},
          {"tgeo_ns_per_ray", 1.e9 * tgeoSeconds / options.rays}};
}

#ifdef HEPCAD_GATE_WITH_HYBRID
/// The hybrid solid of a part on the exact solid's rays, and per ray how its paths and steps compare with the exact
/// solid's: a path must not change; a step count may only fall, where a larger safety allows longer steps.
json gateHybrid(const std::string& name, const PartFiles& files,
                std::shared_ptr<const hepcad::surface::SurfaceData> data, const Options& options,
                const ScanResult& surfaceG4, const ScanResult& surfaceTGeo)
{
  namespace hy = hepcad::hybrid;
  json entry = {{"loaded", false}};
  std::shared_ptr<const hy::HybridData> hybrid;
  hy::gHybridSampleCount = 0;
  hy::HybridBuildOptions walks;
  walks.accel = hy::hybridAccelFromEnvironment();
  // the sidecar made at conversion when there is one, else the facets with recovered ids and sampling
  if (fs::exists(fs::path(files.surfaces).parent_path() / ("hybrid_" + name + ".bin"))) {
    entry["source"] = "sidecar";
    entry["load_seconds"] = secondsOf([&] { hybrid = hy::loadHybridFor(files.surfaces, data, walks); });
  } else {
    std::vector<hepcad::surface::Vec3> vertices;
    std::vector<std::array<int, 3>> triangles;
    if (files.facets.empty() || !hy::readFacets(files.facets, vertices, triangles)) {
      return entry;
    }
    entry["source"] = "facets, sampled";
    entry["load_seconds"] = secondsOf([&] { hybrid = hy::buildHybrid(data, vertices, triangles, walks); });
  }
  entry["load_samples"] = hy::gHybridSampleCount;
  if (!hybrid) {
    return entry;
  }
  entry["loaded"] = true;
  entry["accel"] = hybrid->embree ? "embree" : "bvh2";
  entry["triangles"] = hybrid->triangles.size();
  entry["max_epsilon_cm"] = hybrid->maxEpsilon;
  auto* manager = new TGeoManager(("hybrid_" + name).c_str(), "gate");
  auto* shape = new hepcad::HEPCadHybridSolid(name.c_str(), hybrid);
  ScanResult g4, tgeo;
  entry.update(gateShape("hybrid/" + name, *manager, shape, options, new hy::G4CADHybridSolid("hybrid/" + name, hybrid),
                         &g4, &tgeo));
  auto compare = [&](const ScanResult& exact, const ScanResult& mine) {
    long pathChanged = 0, fewerSteps = 0, moreSteps = 0;
    double largest = 0.;
    for (std::size_t index = 0; index < exact.rays.size() && index < mine.rays.size(); ++index) {
      const double difference = std::abs(exact.rays[index].pathInTarget - mine.rays[index].pathInTarget);
      largest = std::max(largest, difference);
      pathChanged += difference > options.pathTolerance;
      fewerSteps += mine.rays[index].stepsInTarget < exact.rays[index].stepsInTarget;
      moreSteps += mine.rays[index].stepsInTarget > exact.rays[index].stepsInTarget;
    }
    return json{{"path_changed_rays", pathChanged},
                {"largest_path_change_mm", largest},
                {"rays_fewer_steps", fewerSteps},
                {"rays_more_steps", moreSteps},
                {"exact_steps", exact.steps},
                {"hybrid_steps", mine.steps}};
  };
  entry["vs_surface"] = {{"g4", compare(surfaceG4, g4)}, {"tgeo", compare(surfaceTGeo, tgeo)}};
  return entry;
}
#endif

bool parse(int argc, char** argv, Options& options)
{
  for (int i = 1; i < argc; ++i) {
    const std::string argument = argv[i];
    auto next = [&]() -> std::string { return i + 1 < argc ? argv[++i] : ""; };
    if (argument == "--db") {
      options.db = next();
    } else if (argument == "--parts") {
      options.parts = next();
    } else if (argument == "--rays") {
      options.rays = std::stol(next());
    } else if (argument == "--out") {
      options.out = next();
    } else if (argument == "--with-g4tess") {
      options.withG4Tess = true;
#ifdef HEPCAD_GATE_WITH_HYBRID
    } else if (argument == "--hybrid") {
      options.hybrid = true;
#endif
    } else if (argument == "--ray-dump") {
      options.rayDump = next();
      fs::create_directories(options.rayDump);
    } else if (argument == "--tolerance") {
      options.pathTolerance = std::stod(next());
    } else if (argument == "--ray-boxes") {
      std::ifstream input(next());
      if (!input) {
        return false;
      }
      const json report = json::parse(input);
      for (const auto& part : report["parts"]) {
        for (const char* kind : {"surface", "mesh", "g4tess", "hybrid"}) {
          if (part.contains(kind) && part[kind].contains("ray_box_mm")) {
            options.rayBoxes[std::string(kind) + "/" + part["name"].get<std::string>()] = part[kind]["ray_box_mm"];
          }
        }
#ifdef HEPCAD_GATE_WITH_HYBRID
        // the hybrid shoots the exact solid's rays unless the report has its own box
        const std::string name = part["name"].get<std::string>();
        if (part.contains("surface") && part["surface"].contains("ray_box_mm") &&
            !options.rayBoxes.contains("hybrid/" + name)) {
          options.rayBoxes["hybrid/" + name] = part["surface"]["ray_box_mm"];
        }
#endif
      }
    } else {
      return false;
    }
  }
  return !options.db.empty();
}

} // namespace

int main(int argc, char** argv)
{
  Options options;
  if (!parse(argc, argv, options)) {
    std::cerr << "Usage: " << argv[0] << " --db <converted folder> [--parts <substring>] [--rays N] [--tolerance mm] [--with-g4tess] [--ray-boxes <earlier report>] [--ray-dump <folder>] [--out <json>]\n";
    return 2;
  }

  json report = {{"db", options.db}, {"rays", options.rays}, {"path_tolerance_mm", options.pathTolerance}, {"parts", json::array()}};
  long failures = 0;
  long defects = 0; ///< solids whose input is not a closed body
  for (const auto& [name, files] : findParts(options)) {
    json part = {{"name", name}};
    if (!files.surfaces.empty()) {
      auto* manager = new TGeoManager(("surface_" + name).c_str(), "gate");
      auto* solid = new hepcad::HEPCadSurfaceSolid(name.c_str());
      double closeSeconds = 0.;
      const bool loaded = hepcad::LoadSurfaceSolid(files.surfaces, *solid);
      if (loaded) {
        closeSeconds = secondsOf([&] { solid->CloseShape(false); });
      }
      json entry = {{"loaded", loaded}};
      if (loaded) {
        entry["faces"] = solid->GetNsurfaces();
        entry["close_seconds"] = closeSeconds;
        entry["reliability"] = hepcad::HEPCadSurfaceSolid::GetNavigationReliabilityName(solid->GetNavigationReliability());
        const auto data = solid->GetSurfaceData();
        ScanResult surfaceG4, surfaceTGeo;
        entry.update(gateShape("surface/" + name, *manager, solid, options,
                               data ? new hepcad::G4CADSurfaceSolid("surface/" + name, data) : nullptr, &surfaceG4,
                               &surfaceTGeo));
#ifdef HEPCAD_GATE_WITH_HYBRID
        if (options.hybrid && data) {
          part["hybrid"] = gateHybrid(name, files, data, options, surfaceG4, surfaceTGeo);
        }
#endif
      }
      part["surface"] = entry;
    }
    if (!files.facets.empty()) {
      auto* manager = new TGeoManager(("mesh_" + name).c_str(), "gate");
      auto* mesh = new hepcad::HEPCadTessellated(name.c_str());
      const bool loaded = hepcad::LoadFacetSolid(files.facets, *mesh);
      json entry = {{"loaded", loaded}};
      if (loaded) {
        mesh->CloseShape(true, true, false);
        entry["facets"] = mesh->GetNfacets();
        entry["closed"] = mesh->IsClosedBody();
        entry.update(gateShape("mesh/" + name, *manager, mesh, options,
                               new hepcad::G4CADTessellated("mesh/" + name, mesh->GetMeshData())));
      }
      part["mesh"] = entry;
    }
    if (!files.facets.empty() && options.withG4Tess && part["mesh"].value("loaded", false)) {
      auto* manager = new TGeoManager(("g4tess_" + name).c_str(), "gate");
      auto* mesh = new hepcad::HEPCadTessellated(name.c_str());
      hepcad::LoadFacetSolid(files.facets, *mesh);
      mesh->CloseShape(false, true, false);
      G4TessellatedSolid* stock = makeStockMesh("g4tess/" + name, files.facets);
      json entry = {{"loaded", true}, {"facets", stock->GetNumberOfFacets()}};
      // Closing the stock solid builds its voxels: Geant4's start-up cost of a mesh.
      entry["close_seconds"] = secondsOf([&] { stock->SetSolidClosed(true); });
      entry.update(gateShape("g4tess/" + name, *manager, mesh, options, stock));
      part["g4tess"] = entry;
    }
    // A solid whose own closure check failed has no defined inside; no navigator can be judged on it.
    const bool surfaceUsable = part.contains("surface") && part["surface"].value("reliability", "") == "reliable";
    const bool meshUsable = part.contains("mesh") && part["mesh"].value("closed", false);
    for (const auto& [kind, usable] :
         {std::pair{"surface", surfaceUsable}, std::pair{"mesh", meshUsable}, std::pair{"g4tess", meshUsable},
          std::pair{"hybrid", surfaceUsable}}) {
      if (!part.contains(kind) || !part[kind].value("loaded", false)) {
        continue;
      }
      json& entry = part[kind];
      const bool clean = entry["g4_stuck_rays"] == 0 && entry["g4_endless_rays"] == 0 && entry["path_mismatch_rays"] == 0;
      const std::string verdict = !usable ? "DEFECT" : clean ? "PASS" : "FAIL";
      entry["verdict"] = verdict;
      failures += verdict == "FAIL";
      defects += verdict == "DEFECT";
      std::cout << verdict << " " << kind << " " << name << ": stuck " << entry["g4_stuck_rays"] << ", zero steps "
                << entry["g4_zero_steps"] << ", TGeo unbounded " << entry["tgeo_unbounded_rays"] << ", path mismatches "
                << entry["path_mismatch_rays"] << " (largest "
                << entry["largest_path_difference_mm"] << " mm), G4 " << entry["g4_ns_per_ray"].get<double>() << " ns/ray, TGeo "
                << entry["tgeo_ns_per_ray"].get<double>() << " ns/ray" << std::endl;
    }
    report["parts"].push_back(part);
  }
  report["failures"] = failures;
  report["defective_inputs"] = defects;
  if (!options.out.empty()) {
    std::ofstream(options.out) << report.dump(1) << "\n";
  }
  std::cout << "gate: " << report["parts"].size() << " parts, " << failures << " failing solid(s), " << defects << " defective input(s)\n";
  return failures == 0 ? 0 : 1;
}
