// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Loads a compact description, converts it to Geant4 with our converter, and checks that Geant4 and TGeo see the
// same matter along rays from the origin: the path outside the world volume and the radiation lengths crossed.
//
// hepcad-dd4hep-scan --compact <file.xml> [--rays N] [--eta-max E] [--tolerance mm] [--locate x y z]... [--out <json>]
//                    [--paths <json>] [--nav <mothers>] [--ray x y z dx dy dz]... [--materials <json>]
// --ray replaces the rays from the origin by the given ones, in mm, and reports x/X0 of each through both navigators.
// --materials writes what the Geant4 materials became: density, X0, lambda, mean excitation energy, state, fractions.
// --locate takes a point in mm and reports the volume and material both navigators find there.
// --paths writes Geant4's path per ray and volume, to compare two variants of one geometry ray by ray.
// --nav also scans with the BVH navigation of the mothers named as for NavMothers ("world", "daughters:N",
// "names:a,b"), and requires the same path, steps and path per volume on every ray as Geant4's own navigation.

#include "hepcad/g4/G4CADExternalNavigation.hh"
#include "hepcad/dd4hep/Geant4Converter.h"

#include "NavigatorScan.h"

#include <DD4hep/Detector.h>
#include <DDG4/Geant4GeometryInfo.h>

#include <G4GeometryManager.hh>
#include <G4Material.hh>
#include <G4Navigator.hh>

#include <TGeoManager.h>
#include <TGeoNode.h>

#include <nlohmann/json.hpp>

#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>

using namespace hepcad::test;
using json = nlohmann::json;

namespace
{
template <typename Function>
double secondsOf(Function&& function)
{
  const auto begin = std::chrono::steady_clock::now();
  function();
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
}

/// Rays from the origin, flat in pseudorapidity within +-etaMax and in azimuth, as a particle gun would shoot.
std::vector<Ray> originRays(long count, double etaMax, unsigned long seed)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> eta(-etaMax, etaMax);
  std::uniform_real_distribution<double> phi(0., 2. * M_PI);
  std::vector<Ray> rays(count);
  for (Ray& ray : rays) {
    const double theta = 2. * std::atan(std::exp(-eta(engine)));
    const double azimuth = phi(engine);
    ray.direction.set(std::sin(theta) * std::cos(azimuth), std::sin(theta) * std::sin(azimuth), std::cos(theta));
  }
  return rays;
}
} // namespace

int main(int argc, char** argv)
{
  std::string compact;
  std::string out;
  std::string pathsOut;
  std::string navMothers;
  long count = 100000;
  double etaMax = 1.;
  double tolerance = 1.e-5;
  std::vector<G4ThreeVector> locate; // points, in mm, at which to say what both navigators find
  std::vector<Ray> givenRays;
  std::string materialsOut;
  for (int i = 1; i < argc; ++i) {
    const std::string argument = argv[i];
    auto next = [&]() -> std::string { return i + 1 < argc ? argv[++i] : ""; };
    if (argument == "--compact") {
      compact = next();
    } else if (argument == "--rays") {
      count = std::stol(next());
    } else if (argument == "--eta-max") {
      etaMax = std::stod(next());
    } else if (argument == "--tolerance") {
      tolerance = std::stod(next());
    } else if (argument == "--nav") {
      navMothers = next();
    } else if (argument == "--paths") {
      pathsOut = next();
    } else if (argument == "--ray") {
      double numbers[6];
      try {
        for (double& number : numbers) {
          number = std::stod(next());
        }
      } catch (const std::logic_error&) {
        std::cerr << "--ray takes six numbers: x y z dx dy dz\n";
        return 2;
      }
      Ray ray;
      ray.start.set(numbers[0], numbers[1], numbers[2]);
      ray.direction = G4ThreeVector(numbers[3], numbers[4], numbers[5]).unit();
      givenRays.push_back(ray);
    } else if (argument == "--materials") {
      materialsOut = next();
    } else if (argument == "--out") {
      out = next();
    } else if (argument == "--locate") {
      const std::string x = next(), y = next(), z = next();
      locate.emplace_back(std::stod(x), std::stod(y), std::stod(z));
    } else {
      compact.clear();
      break;
    }
  }
  if (compact.empty()) {
    std::cerr << "Usage: " << argv[0] << " --compact <file.xml> [--rays N] [--eta-max E] [--tolerance mm] [--locate x y z]... [--out <json>] [--paths <json>] [--nav <mothers>]\n";
    return 2;
  }

  dd4hep::Detector& description = dd4hep::Detector::getInstance();
  const double loadSeconds = secondsOf([&] { description.fromXML(compact); });
  dd4hep::sim::Geant4GeometryInfo* geometry = nullptr;
  const double convertSeconds = secondsOf([&] {
    hepcad::Geant4Converter converter(description, dd4hep::DEBUG);
    geometry = converter.create(description.world()).detach();
  });
  G4VPhysicalVolume* world = geometry->world();
  const double voxelSeconds = secondsOf([&] { G4GeometryManager::GetInstance()->CloseGeometry(true, false, world); });

  json located = json::array();
  for (const G4ThreeVector& point : locate) {
    G4Navigator navigator;
    navigator.SetWorldVolume(world);
    const G4VPhysicalVolume* g4Volume = navigator.LocateGlobalPointAndSetup(point);
    const TGeoNode* node = description.manager().FindNode(point.x() / CLHEP::cm, point.y() / CLHEP::cm, point.z() / CLHEP::cm);
    located.push_back({{"point_mm", {point.x(), point.y(), point.z()}},
                       {"geant4_volume", g4Volume != nullptr ? std::string(g4Volume->GetLogicalVolume()->GetName()) : ""},
                       {"geant4_material", g4Volume != nullptr ? std::string(g4Volume->GetLogicalVolume()->GetMaterial()->GetName()) : ""},
                       {"tgeo_volume", node != nullptr ? node->GetVolume()->GetName() : ""},
                       {"tgeo_material", node != nullptr ? node->GetVolume()->GetMaterial()->GetName() : ""}});
  }

  if (!materialsOut.empty()) {
    json materials = json::array();
    for (const G4Material* material : *G4Material::GetMaterialTable()) {
      json elements = json::array();
      for (std::size_t i = 0; i < material->GetNumberOfElements(); ++i) {
        elements.push_back({{"symbol", std::string(material->GetElement(i)->GetSymbol())},
                            {"Z", material->GetElement(i)->GetZ()},
                            {"A_g_mol", material->GetElement(i)->GetA() / (CLHEP::g / CLHEP::mole)},
                            {"mass_fraction", material->GetFractionVector()[i]}});
      }
      materials.push_back({{"name", std::string(material->GetName())},
                           {"density_g_cm3", material->GetDensity() / (CLHEP::g / CLHEP::cm3)},
                           {"radlen_cm", material->GetRadlen() / CLHEP::cm},
                           {"intlen_cm", material->GetNuclearInterLength() / CLHEP::cm},
                           {"mee_eV", material->GetIonisation()->GetMeanExcitationEnergy() / CLHEP::eV},
                           {"density_effect_c", material->GetIonisation()->GetCdensity()},
                           {"state", static_cast<int>(material->GetState())},
                           {"temperature_K", material->GetTemperature() / CLHEP::kelvin},
                           {"pressure_Pa", material->GetPressure() / CLHEP::hep_pascal},
                           {"elements", elements}});
    }
    std::ofstream(materialsOut) << materials.dump(1) << "\n";
  }

  const std::vector<Ray> rays = givenRays.empty() ? originRays(count, etaMax, 20261009) : givenRays;
  count = static_cast<long>(rays.size());
  std::vector<MatterRecord> geant4;
  std::vector<MatterRecord> tgeo;
  const double geant4Seconds = secondsOf([&] { geant4 = matterGeant4(world, rays); });
  const double tgeoSeconds = secondsOf([&] { tgeo = matterTGeo(description.manager(), rays); });

  long pathMismatch = 0;
  long tgeoUnbounded = 0; // rays on which TGeo found no way out of a solid; they are counted apart and not compared
  long compared = 0;
  double largestPathDifference = 0.;
  double geant4Path = 0., tgeoPath = 0., geant4X0 = 0., tgeoX0 = 0.;
  double largestX0Difference = 0.; // over the rays whose path lengths agree
  std::vector<std::size_t> worst;
  std::vector<std::size_t> unbounded;
  long stuckRays = 0;
  long zeroSteps = 0;
  std::map<std::string, long> stuckIn;
  json stuckExamples = json::array();
  for (std::size_t index = 0; index < rays.size(); ++index) {
    zeroSteps += geant4[index].zeroSteps;
    if (geant4[index].stuck) {
      ++stuckRays;
      ++stuckIn[geant4[index].stuckIn];
      if (stuckExamples.size() < 10) {
        stuckExamples.push_back({{"ray", index},
                                 {"direction", {rays[index].direction.x(), rays[index].direction.y(), rays[index].direction.z()}},
                                 {"volume", geant4[index].stuckIn}});
      }
    }
  }
  for (std::size_t index = 0; index < rays.size(); ++index) {
    if (tgeo[index].path > kUnboundedPath) {
      ++tgeoUnbounded;
      if (unbounded.size() < 10) {
        unbounded.push_back(index);
      }
      continue;
    }
    ++compared;
    const double difference = std::abs(geant4[index].path - tgeo[index].path);
    largestPathDifference = std::max(largestPathDifference, difference);
    if (difference > tolerance) {
      ++pathMismatch;
      if (worst.size() < 10) {
        worst.push_back(index);
      }
    }
    geant4Path += geant4[index].path;
    tgeoPath += tgeo[index].path;
    geant4X0 += geant4[index].radiationLengths;
    tgeoX0 += tgeo[index].radiationLengths;
    if (geant4[index].radiationLengths > 0. && difference <= tolerance) {
      largestX0Difference = std::max(largestX0Difference, std::abs(tgeo[index].radiationLengths / geant4[index].radiationLengths - 1.));
    }
  }

  // For the first disagreeing rays, say in which volumes the two navigators differ; then the same for TGeo's unbounded rays.
  json examples = json::array();
  worst.insert(worst.end(), unbounded.begin(), unbounded.end());
  if (!worst.empty()) {
    std::vector<Ray> replay;
    for (const std::size_t index : worst) {
      replay.push_back(rays[index]);
    }
    const auto geant4Detail = matterGeant4(world, replay, true);
    const auto tgeoDetail = matterTGeo(description.manager(), replay, true);
    for (std::size_t k = 0; k < replay.size(); ++k) {
      json volumes = json::object();
      std::map<std::string, double> names = geant4Detail[k].pathIn;
      names.insert(tgeoDetail[k].pathIn.begin(), tgeoDetail[k].pathIn.end());
      for (const auto& [name, unused] : names) {
        const auto g = geant4Detail[k].pathIn.find(name);
        const auto t = tgeoDetail[k].pathIn.find(name);
        const double inGeant4 = g == geant4Detail[k].pathIn.end() ? 0. : g->second;
        const double inTGeo = t == tgeoDetail[k].pathIn.end() ? 0. : t->second;
        if (std::abs(inGeant4 - inTGeo) > tolerance) {
          volumes[name] = {{"geant4_mm", inGeant4}, {"tgeo_mm", inTGeo}};
        }
      }
      examples.push_back({{"ray", worst[k]},
                          {"direction", {replay[k].direction.x(), replay[k].direction.y(), replay[k].direction.z()}},
                          {"volumes", volumes}});
    }
  }

  // the same rays with the BVH navigation, compared ray by ray and volume by volume with Geant4's own
  json external = json::object();
  long navMismatch = 0;
  long navStuck = 0;
  if (!navMothers.empty()) {
    const auto reference = matterGeant4(world, rays, true);
    const auto mothers = hepcad::SelectMothers(world, navMothers);
    std::unique_ptr<hepcad::G4CADNavigationDispatcher> dispatcher(hepcad::MakeExternalNavigation(mothers));
    std::vector<MatterRecord> timed;
    const double navSeconds = secondsOf([&] { timed = matterGeant4(world, rays, false, 100000, dispatcher.get()); });
    const auto detail = matterGeant4(world, rays, true, 100000, dispatcher.get());
    hepcad::RestoreDaughtersType(mothers);
    long pathRays = 0, stepRays = 0, volumeRays = 0;
    json navExamples = json::array();
    for (std::size_t index = 0; index < rays.size(); ++index) {
      const bool path = detail[index].path != reference[index].path || timed[index].path != reference[index].path;
      const bool steps = detail[index].steps != reference[index].steps;
      const bool volumes = detail[index].pathIn != reference[index].pathIn;
      pathRays += path;
      stepRays += steps;
      volumeRays += volumes;
      navStuck += detail[index].stuck;
      if ((path || steps || volumes) && navExamples.size() < 10) {
        navExamples.push_back({{"ray", index},
                               {"path_mm", detail[index].path},
                               {"reference_path_mm", reference[index].path},
                               {"steps", detail[index].steps},
                               {"reference_steps", reference[index].steps}});
      }
      navMismatch += path || steps || volumes;
    }
    json motherNames = json::array();
    for (const G4LogicalVolume* mother : mothers) {
      motherNames.push_back({{"name", mother->GetName()}, {"daughters", mother->GetNoDaughters()}});
    }
    external = {{"mothers", motherNames},
                {"accel", hepcad::accelFromEnvironment("HEPCAD_NAV_ACCEL") == hepcad::Accel::Embree ? "embree" : "bvh2"},
                {"mismatch_rays", navMismatch},
                {"path_mismatch_rays", pathRays},
                {"step_mismatch_rays", stepRays},
                {"volume_mismatch_rays", volumeRays},
                {"stuck_rays", navStuck},
                {"us_per_ray", 1.e6 * navSeconds / count},
                {"examples", navExamples},
                {"statistics", hepcad::ExternalNavigationStatistics()}};
  }

  json perRay = json::array();
  if (!givenRays.empty()) {
    for (std::size_t index = 0; index < rays.size(); ++index) {
      perRay.push_back({{"start_mm", {rays[index].start.x(), rays[index].start.y(), rays[index].start.z()}},
                        {"direction", {rays[index].direction.x(), rays[index].direction.y(), rays[index].direction.z()}},
                        {"path_geant4_mm", geant4[index].path},
                        {"path_tgeo_mm", tgeo[index].path},
                        {"x_over_x0_geant4", geant4[index].radiationLengths},
                        {"x_over_x0_tgeo", tgeo[index].radiationLengths}});
    }
  }
  const json report = {{"compact", compact},
                       {"rays", count},
                       {"eta_max", etaMax},
                       {"path_tolerance_mm", tolerance},
                       {"compared_rays", compared},
                       {"tgeo_unbounded_rays", tgeoUnbounded},
                       {"geant4_stuck_rays", stuckRays},
                       {"geant4_zero_steps", zeroSteps},
                       {"geant4_stuck_in", stuckIn},
                       {"stuck_examples", stuckExamples},
                       {"path_mismatch_rays", pathMismatch},
                       {"largest_path_difference_mm", largestPathDifference},
                       {"mean_path_geant4_mm", geant4Path / compared},
                       {"mean_path_tgeo_mm", tgeoPath / compared},
                       {"mean_x_over_x0_geant4", geant4X0 / compared},
                       {"mean_x_over_x0_tgeo", tgeoX0 / compared},
                       {"largest_relative_x_over_x0_difference", largestX0Difference},
                       {"seconds", {{"load_compact", loadSeconds}, {"convert_to_geant4", convertSeconds}, {"voxelise", voxelSeconds}}},
                       {"us_per_ray", {{"geant4", 1.e6 * geant4Seconds / count}, {"tgeo", 1.e6 * tgeoSeconds / count}}},
                       {"located", located},
                       {"given_rays", perRay},
                       {"examples", examples},
                       {"external_navigation", external}};
  if (!pathsOut.empty()) {
    // a second pass, after the timed one, since the path per volume costs time
    const auto detail = matterGeant4(world, rays, true);
    json paths = json::array();
    for (const MatterRecord& record : detail) {
      paths.push_back({{"path", record.path}, {"stuck", record.stuck}, {"volumes", record.pathIn}});
    }
    std::ofstream(pathsOut) << json{{"compact", compact}, {"rays", paths}}.dump() << "\n";
  }
  std::cout << report.dump(1) << std::endl;
  if (!out.empty()) {
    std::ofstream(out) << report.dump(1) << "\n";
  }
  return pathMismatch == 0 && stuckRays == 0 && navMismatch == 0 && navStuck == 0 ? 0 : 1;
}
