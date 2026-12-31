// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A straight ray through a closed TGeo geometry, summed by volume and by material.

#include "hepcad/tgeo/Scan.h"

#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoNavigator.h"
#include "TGeoNode.h"
#include "TGeoBBox.h"
#include "TGeoVolume.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcad
{

ScanResult scanRay(TGeoManager& geometry, const double origin[3], const double direction[3], double maxLength)
{
  if (!geometry.IsClosed()) {
    throw std::runtime_error("scanRay needs a closed geometry");
  }
  const double norm = std::sqrt(direction[0] * direction[0] + direction[1] * direction[1] + direction[2] * direction[2]);
  if (!(norm > 0.)) {
    throw std::runtime_error("scanRay needs a direction of non-zero length");
  }
  const double unit[3] = {direction[0] / norm, direction[1] / norm, direction[2] / norm};
  TGeoNavigator* navigator = geometry.GetCurrentNavigator();
  if (navigator == nullptr) {
    navigator = geometry.AddNavigator();
  }
  navigator->InitTrack(origin, unit);
  if (navigator->IsOutside()) {
    throw std::runtime_error("scanRay: the origin is outside the top volume (lengths are in cm)");
  }

  // a step this short makes no progress: TGeo's own push across a boundary, part of each step, is 1e-10 cm
  constexpr double kNoProgress = 1.e-8;
  constexpr int kMaxIdleSteps = 10;
  ScanResult result;
  int idle = 0;
  while (result.length < maxLength && !navigator->IsOutside()) {
    const TGeoNode* node = navigator->GetCurrentNode();
    std::string path = navigator->GetPath();
    navigator->FindNextBoundaryAndStep(maxLength - result.length);
    const double step = navigator->GetStep();
    idle = step < kNoProgress ? idle + 1 : 0;
    if (idle >= kMaxIdleSteps) {
      result.stuck = true;
      result.lengthLeft = maxLength - result.length;
      // what is left of the ray inside the top volume, in the master frame; for an assembly, inside its box
      const auto* top = static_cast<const TGeoBBox*>(geometry.GetTopVolume()->GetShape());
      const double* point = navigator->GetCurrentPoint();
      const double left = top->IsAssembly() ? top->TGeoBBox::DistFromInside(point, unit) : top->DistFromInside(point, unit);
      result.lengthLeft = std::max(0., std::min(result.lengthLeft, left));
      break;
    }
    if (step <= 0.) {
      continue;
    }
    const TGeoMaterial* material = node->GetVolume()->GetMaterial();
    if (!result.steps.empty() && result.steps.back().node == node && result.steps.back().path == path) {
      result.steps.back().length += step;
    } else {
      result.steps.push_back({std::move(path), node, material, step});
    }
    result.lengthByVolume[node->GetVolume()] += step;
    if (material != nullptr) {
      result.lengthByMaterial[material] += step;
      if (material->GetRadLen() > 0.) {
        result.radiationLengths += step / material->GetRadLen();
      }
      if (material->GetIntLen() > 0.) {
        result.interactionLengths += step / material->GetIntLen();
      }
    }
    result.length += step;
  }
  return result;
}

} // namespace hepcad
