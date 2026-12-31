// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0
/// \author Sandro Wenzel <sandro.wenzel@cern.ch>
/// \since 2026-07

#ifndef HEPCAD_TGEO_SURFACESOLIDIO_H
#define HEPCAD_TGEO_SURFACESOLIDIO_H

#include <cstdint>
#include <string>

namespace hepcad
{

class HEPCadTessellated;
class HEPCadSurfaceSolid;
class HEPCadFlatCSG;

/// Load an exact-surface sidecar (surfaces_*.bin, versions 1-3, surface types 1-6) into \a solid through its
/// Add*Surface methods; call CloseShape() after.
/// False on an I/O or format error, when the solid may be partly filled and should be discarded.
bool LoadSurfaceSolid(const std::string& file, HEPCadSurfaceSolid& solid);

/// The converter's record of a part mesh, appended to its facets file after the triangles.
struct FacetMeshStatus {
  enum Status : std::uint32_t { Clean = 0, Repaired = 1, Crossing = 2, Open = 3 };
  bool present = false;         ///< false for a file without a readable record
  std::uint32_t status = Clean; ///< clean as meshed, repaired by meshing again, still crossing, or with holes
  double deflectionCm = 0.;     ///< the linear deflection of the mesh in the file
  std::int64_t crossingPairs = 0; ///< crossing triangle pairs left, above 0 only when crossing
};

/// Load a facet sidecar (facets_*.bin: a uint32 triangle count, then nine float32 per triangle) into \a solid; call CloseShape() after.
/// False on an I/O or format error; degenerate facets are skipped and counted in a warning.
bool LoadFacetSolid(const std::string& file, hepcad::HEPCadTessellated& solid);
/// As above, and returns the converter's record in \a status.
bool LoadFacetSolid(const std::string& file, hepcad::HEPCadTessellated& solid, FacetMeshStatus* status);

/// Load a flat-CSG sidecar (flatcsg_*.bin, version 1) into \a solid; call CloseShape() after. False on an I/O or format error.
bool LoadFlatCSG(const std::string& file, HEPCadFlatCSG& solid);

/// Write \a solid in the same format. Used by the converter's tests and by the round-trip case;
/// the production writer is converter/hepcad/flat.py, and the two must agree byte for byte.
bool WriteFlatCSG(const std::string& file, const HEPCadFlatCSG& solid);

} // namespace hepcad

#endif
