// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Gives every placement that leads to a sensitive volume an identifier, level by level.

#ifndef HEPCAD_DD4HEP_VOLUMEIDS_H
#define HEPCAD_DD4HEP_VOLUMEIDS_H

#include <string>
#include <vector>

class TGeoVolume;

namespace hepcad
{

/// One identifier field of a readout: its name and how many values it can hold.
struct IDField {
  std::string name;
  long capacity = 0;
};

/// What assignVolumeIDs() did.
struct VolumeIDReport {
  int levels = 0;                    ///< how many identifier fields are in use
  long sensitivePlacements = 0;      ///< sensitive volumes counted along every path
  std::vector<long> largestIndex;    ///< per level, the largest identifier given
};

/// Number the daughters of every volume on the way to a sensitive volume, one field per level below \a top.
///
/// A CAD tree places the same sub-assembly many times, so an identifier can only be unique as a path:
/// each volume numbers its daughters in one field. The field is chosen by the longest way down from the
/// top to that volume, so a sub-assembly that is used at two depths still has one field for its daughters,
/// and no path uses a field twice. \a fields are used in order; a path that reaches a volume the short way
/// leaves the fields in between at zero. Throws std::runtime_error when there are fewer fields than levels
/// or when a field is too narrow. The volumes must already carry DD4hep's extensions (Volume::import).
VolumeIDReport assignVolumeIDs(TGeoVolume* top, const std::vector<IDField>& fields);

} // namespace hepcad

#endif
