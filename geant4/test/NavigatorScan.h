// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Drives rays through a Geant4 geometry with G4Navigator alone, the way G4Transportation does.

#ifndef HEPCAD_TGEO_TEST_NAVIGATORSCAN_H
#define HEPCAD_TGEO_TEST_NAVIGATORSCAN_H

#include "G4GeometryManager.hh"
#include "G4GeometryTolerance.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Navigator.hh"
#include "G4VExternalNavigation.hh"
#include "G4ThreeVector.hh"
#include "G4SystemOfUnits.hh"
#include "G4VPhysicalVolume.hh"

#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoNavigator.h"
#include "TGeoVolume.h"

#include <cmath>
#include <map>
#include <random>
#include <string>
#include <vector>

namespace hepcad::test
{

struct Ray {
  G4ThreeVector start;
  G4ThreeVector direction;
};

/// What one ray saw: the path length inside volumes called \a target and how many steps it took there.
struct RayRecord {
  double pathInTarget = 0.;
  int stepsInTarget = 0;
};

struct ScanResult {
  std::vector<RayRecord> rays;
  long steps = 0;
  long zeroSteps = 0;  ///< steps no longer than the surface tolerance
  long stuckRays = 0;  ///< rays with ten zero steps in a row, where G4Navigator starts to push
  long endlessRays = 0; ///< rays cut off at the step limit
};

/// Random rays starting anywhere in a cube of half side \a extent (mm).
inline std::vector<Ray> randomRays(long count, double extent, unsigned long seed = 4711)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> coordinate(-extent, extent);
  std::normal_distribution<double> gauss(0., 1.);
  std::vector<Ray> rays(count);
  for (auto& ray : rays) {
    ray.start.set(coordinate(engine), coordinate(engine), coordinate(engine));
    ray.direction = G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit();
  }
  return rays;
}

/// Close the geometry below \a world (building voxels) and follow every ray until it leaves the world.
inline ScanResult scanWorld(G4VPhysicalVolume* world, const std::vector<Ray>& rays, const std::string& target,
                            int maxSteps = 10000)
{
  G4GeometryManager::GetInstance()->OpenGeometry(world);
  G4GeometryManager::GetInstance()->CloseGeometry(true, false, world);

  G4Navigator navigator;
  navigator.SetWorldVolume(world);
  navigator.SetVerboseLevel(0);
  navigator.SetPushVerbosity(false);
  const double tolerance = G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();

  ScanResult result;
  result.rays.resize(rays.size());
  for (std::size_t index = 0; index < rays.size(); ++index) {
    G4ThreeVector point = rays[index].start;
    const G4ThreeVector direction = rays[index].direction;
    RayRecord& record = result.rays[index];
    const G4VPhysicalVolume* volume = navigator.LocateGlobalPointAndSetup(point, &direction, false);
    int consecutiveZero = 0;
    bool stuck = false;
    int step = 0;
    for (; step < maxSteps && volume != nullptr; ++step) {
      double safety = 0.;
      const double length = navigator.ComputeStep(point, direction, kInfinity, safety);
      if (length == kInfinity) {
        break;
      }
      ++result.steps;
      if (length <= tolerance) {
        ++result.zeroSteps;
        stuck = stuck || ++consecutiveZero >= 10;
      } else {
        consecutiveZero = 0;
      }
      if (volume->GetLogicalVolume()->GetName() == target) {
        record.pathInTarget += length;
        ++record.stepsInTarget;
      }
      point += length * direction;
      navigator.SetGeometricallyLimitedStep();
      volume = navigator.LocateGlobalPointAndSetup(point, &direction, true);
    }
    result.stuckRays += stuck;
    result.endlessRays += step >= maxSteps;
  }
  G4GeometryManager::GetInstance()->OpenGeometry(world);
  return result;
}

/// What one ray crossed outside the world volume: path length, radiation lengths, and the path per volume name.
struct MatterRecord {
  double path = 0.;             ///< mm
  double radiationLengths = 0.; ///< x/X0
  int zeroSteps = 0;            ///< steps no longer than the surface tolerance (Geant4 scan only)
  int steps = 0;                ///< navigator steps (Geant4 scan only)
  bool stuck = false;           ///< ten zero steps in a row, where G4Navigator starts to push (Geant4 scan only)
  std::string stuckIn;          ///< the volume the ray was in when it got stuck
  std::map<std::string, double> pathIn;
};

/// Follow every ray with G4Navigator and add up what it crosses in any volume but the world. The geometry must be closed.
/// \a perVolume also fills the path per volume name, which costs time. A clone of \a external, if given, serves the
/// kExternal volumes.
inline std::vector<MatterRecord> matterGeant4(G4VPhysicalVolume* world, const std::vector<Ray>& rays, bool perVolume = false,
                                              int maxSteps = 100000, G4VExternalNavigation* external = nullptr)
{
  G4Navigator navigator;
  if (external != nullptr) {
    navigator.SetExternalNavigation(external->Clone());
  }
  navigator.SetWorldVolume(world);
  navigator.SetVerboseLevel(0);
  navigator.SetPushVerbosity(false);
  const double tolerance = G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();
  std::vector<MatterRecord> records(rays.size());
  for (std::size_t index = 0; index < rays.size(); ++index) {
    G4ThreeVector point = rays[index].start;
    const G4ThreeVector direction = rays[index].direction;
    const G4VPhysicalVolume* volume = navigator.LocateGlobalPointAndSetup(point, &direction, false);
    int consecutiveZero = 0;
    for (int step = 0; step < maxSteps && volume != nullptr; ++step) {
      double safety = 0.;
      const double length = navigator.ComputeStep(point, direction, kInfinity, safety);
      if (length == kInfinity) {
        break;
      }
      ++records[index].steps;
      if (length <= tolerance) {
        ++records[index].zeroSteps;
        if (++consecutiveZero >= 10 && !records[index].stuck) {
          records[index].stuck = true;
          records[index].stuckIn = volume->GetLogicalVolume()->GetName();
        }
      } else {
        consecutiveZero = 0;
      }
      if (volume != world) {
        const G4LogicalVolume* logical = volume->GetLogicalVolume();
        records[index].path += length;
        records[index].radiationLengths += length / logical->GetMaterial()->GetRadlen();
        if (perVolume) {
          records[index].pathIn[logical->GetName()] += length;
        }
      }
      point += length * direction;
      navigator.SetGeometricallyLimitedStep();
      volume = navigator.LocateGlobalPointAndSetup(point, &direction, true);
    }
  }
  return records;
}

/// The same through TGeoNavigator; rays in mm, results in mm.
inline std::vector<MatterRecord> matterTGeo(TGeoManager& manager, const std::vector<Ray>& rays, bool perVolume = false,
                                            int maxSteps = 100000)
{
  TGeoNavigator* navigator = manager.GetCurrentNavigator();
  const TGeoVolume* world = manager.GetTopVolume();
  std::vector<MatterRecord> records(rays.size());
  for (std::size_t index = 0; index < rays.size(); ++index) {
    const G4ThreeVector start = rays[index].start / CLHEP::cm;
    const G4ThreeVector& direction = rays[index].direction;
    navigator->InitTrack(start.x(), start.y(), start.z(), direction.x(), direction.y(), direction.z());
    for (int step = 0; step < maxSteps && !navigator->IsOutside(); ++step) {
      const TGeoVolume* volume = navigator->GetCurrentVolume();
      navigator->FindNextBoundaryAndStep(TGeoShape::Big());
      if (volume != world) {
        const double length = navigator->GetStep();
        records[index].path += length * CLHEP::cm;
        const double radiationLength = volume->GetMaterial()->GetRadLen();
        records[index].radiationLengths += radiationLength > 0. ? length / radiationLength : 0.;
        if (perVolume) {
          records[index].pathIn[volume->GetName()] += length * CLHEP::cm;
        }
      }
    }
  }
  return records;
}

/// The same scan as scanWorld(), through TGeoNavigator on a closed TGeo geometry; rays and results in mm.
inline ScanResult scanTGeo(TGeoManager& manager, const std::vector<Ray>& rays, const std::string& target, int maxSteps = 10000)
{
  TGeoNavigator* navigator = manager.GetCurrentNavigator();
  ScanResult result;
  result.rays.resize(rays.size());
  for (std::size_t index = 0; index < rays.size(); ++index) {
    const G4ThreeVector start = rays[index].start / CLHEP::cm;
    const G4ThreeVector& direction = rays[index].direction;
    navigator->InitTrack(start.x(), start.y(), start.z(), direction.x(), direction.y(), direction.z());
    int step = 0;
    for (; step < maxSteps && !navigator->IsOutside(); ++step) {
      const bool inTarget = target == navigator->GetCurrentVolume()->GetName();
      navigator->FindNextBoundaryAndStep(TGeoShape::Big());
      ++result.steps;
      if (inTarget) {
        result.rays[index].pathInTarget += navigator->GetStep() * CLHEP::cm;
        ++result.rays[index].stepsInTarget;
      }
    }
    result.endlessRays += step >= maxSteps;
  }
  return result;
}

/// How many rays differ between two scans of the same rays in path length (beyond \a tolerance mm) or step count.
struct ScanDifference {
  long pathMismatch = 0;
  long stepMismatch = 0;
  long referenceFailures = 0; ///< rays on which the reference itself reported an unbounded path
  double largestPathDifference = 0.;
};

/// A path this long, in mm, is a navigator that found no way out of a finite solid.
inline constexpr double kUnboundedPath = 1.e20;

/// Compare \a a with the reference \a b. Rays on which the reference failed are counted apart and not compared.
inline ScanDifference compareScans(const ScanResult& a, const ScanResult& b, double tolerance = 1.e-5)
{
  ScanDifference difference;
  for (std::size_t index = 0; index < a.rays.size(); ++index) {
    if (b.rays[index].pathInTarget > kUnboundedPath) {
      ++difference.referenceFailures;
      continue;
    }
    const double delta = std::abs(a.rays[index].pathInTarget - b.rays[index].pathInTarget);
    difference.largestPathDifference = std::max(difference.largestPathDifference, delta);
    difference.pathMismatch += delta > tolerance;
    difference.stepMismatch += a.rays[index].stepsInTarget != b.rays[index].stepsInTarget;
  }
  return difference;
}

} // namespace hepcad::test

#endif
