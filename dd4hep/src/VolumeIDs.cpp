// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/dd4hep/VolumeIDs.h"

#include <DD4hep/Volumes.h>

#include <TGeoNode.h>
#include <TGeoVolume.h>

#include <algorithm>
#include <map>
#include <stdexcept>
#include <vector>

namespace hepcad
{

namespace
{

struct Walker {
  const std::vector<IDField>& fields;
  std::map<const TGeoVolume*, bool> leadsToSensitive;
  std::map<const TGeoVolume*, int> levelOf; ///< the longest way down from the top to this volume
  std::map<const TGeoVolume*, long> pathsBelow; ///< sensitive volumes below, itself included
  VolumeIDReport report;

  bool sensitiveBelow(TGeoVolume* volume)
  {
    const auto known = leadsToSensitive.find(volume);
    if (known != leadsToSensitive.end()) {
      return known->second;
    }
    bool found = dd4hep::Volume(volume).isSensitive();
    for (int index = 0; index < volume->GetNdaughters(); ++index) {
      found = sensitiveBelow(volume->GetNode(index)->GetVolume()) || found;
    }
    return leadsToSensitive[volume] = found;
  }

  /// The daughters of \a volume that lead to a sensitive volume.
  std::vector<TGeoNode*> nodesToNumber(TGeoVolume* volume)
  {
    std::vector<TGeoNode*> nodes;
    for (int index = 0; index < volume->GetNdaughters(); ++index) {
      TGeoNode* node = volume->GetNode(index);
      if (sensitiveBelow(node->GetVolume())) {
        nodes.push_back(node);
      }
    }
    return nodes;
  }

  /// Record that \a volume can be reached \a depth levels below the top, and push that down.
  void deepen(TGeoVolume* volume, int depth)
  {
    const auto known = levelOf.find(volume);
    if (known != levelOf.end() && known->second >= depth) {
      return;
    }
    levelOf[volume] = depth;
    for (TGeoNode* node : nodesToNumber(volume)) {
      deepen(node->GetVolume(), depth + 1);
    }
  }

  /// Number the daughters of \a volume once; returns the sensitive volumes below it, counted along every path.
  long number(TGeoVolume* volume)
  {
    const auto done = pathsBelow.find(volume);
    if (done != pathsBelow.end()) {
      return done->second;
    }
    long paths = dd4hep::Volume(volume).isSensitive() ? 1 : 0;
    const std::vector<TGeoNode*> nodes = nodesToNumber(volume);
    if (!nodes.empty()) {
      const int level = levelOf.at(volume) + 1;
      if (level > static_cast<int>(fields.size())) {
        throw std::runtime_error("sensitive volumes sit " + std::to_string(level) + " levels below the top (under '" +
                                 volume->GetName() + "'), but the readout offers only " + std::to_string(fields.size()) +
                                 " identifier field(s) after 'system'");
      }
      const IDField& field = fields[level - 1];
      if (static_cast<long>(nodes.size()) > field.capacity) {
        throw std::runtime_error("identifier field '" + field.name + "' holds " + std::to_string(field.capacity) +
                                 " values, but volume '" + volume->GetName() + "' has " + std::to_string(nodes.size()) +
                                 " daughters to number");
      }
      report.levels = std::max(report.levels, level);
      if (static_cast<int>(report.largestIndex.size()) < level) {
        report.largestIndex.resize(level, 0);
      }
      long next = 0;
      for (TGeoNode* node : nodes) {
        dd4hep::PlacedVolume(node).addPhysVolID(field.name, static_cast<int>(next));
        report.largestIndex[level - 1] = std::max(report.largestIndex[level - 1], next);
        ++next;
        paths += number(node->GetVolume());
      }
    }
    return pathsBelow[volume] = paths;
  }
};

} // namespace

VolumeIDReport assignVolumeIDs(TGeoVolume* top, const std::vector<IDField>& fields)
{
  Walker walker{fields, {}, {}, {}, {}};
  walker.deepen(top, 0);
  walker.report.sensitivePlacements = walker.number(top);
  return walker.report;
}

} // namespace hepcad
