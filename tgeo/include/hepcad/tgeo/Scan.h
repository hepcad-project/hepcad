// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A straight ray through a closed TGeo geometry, with the path length in each volume and material: the walk of a
// material-budget scan, on TGeo alone.

#ifndef HEPCAD_TGEO_SCAN_H
#define HEPCAD_TGEO_SCAN_H

#include <map>
#include <string>
#include <vector>

class TGeoManager;
class TGeoMaterial;
class TGeoNode;
class TGeoVolume;

namespace hepcad
{

/// One stretch of a ray inside one placement.
struct ScanStep {
  std::string path;                     ///< the placement, as TGeoNavigator::GetPath() names it
  const TGeoNode* node = nullptr;       ///< the placement's node
  const TGeoMaterial* material = nullptr;
  double length = 0.;                   ///< cm
};

/// A straight ray through a geometry, its stretches in order, and their sums.
struct ScanResult {
  std::vector<ScanStep> steps;
  std::map<const TGeoVolume*, double> lengthByVolume;     ///< cm, by volume (BuiltScene::volumes maps solid ids to them)
  std::map<const TGeoMaterial*, double> lengthByMaterial; ///< cm, by material
  double length = 0.;             ///< cm walked inside the top volume
  double radiationLengths = 0.;   ///< the sum of length / X0 over the stretches
  double interactionLengths = 0.; ///< the sum of length / lambda over the stretches
  bool stuck = false;             ///< the walk stopped at a boundary it could not leave
  /// cm of the ray not walked because it was stuck: to the boundary of the top volume, or of its box if it is an
  /// assembly, at most what was left of maxLength
  double lengthLeft = 0.;
};

/// Walks the ray from \a origin (cm, inside the top volume, else std::runtime_error) along \a direction (normalised
/// here) for \a maxLength cm or until it leaves the top volume, with \a geometry's current navigator; the geometry must
/// be closed. Each stretch counts for the placement it starts in. A walk that makes no progress at a boundary for 10
/// steps stops, sets ScanResult::stuck and keeps what it did not walk in ScanResult::lengthLeft. It moves the current
/// navigator, which afterwards stands where the walk ended: save its state first if the caller needs it. To scan from
/// several threads, call TGeoManager::SetMaxThreads(n) once before they start: each thread then gets a navigator of its
/// own.
ScanResult scanRay(TGeoManager& geometry, const double origin[3], const double direction[3], double maxLength = 1.e30);

} // namespace hepcad

#endif
