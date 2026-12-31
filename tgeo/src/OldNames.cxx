// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The class names of geometry files written before the rename to HEPCad, read as the renamed classes; removed at 1.0.
// cmake/OldNamesRootmap.cmake copies the old names into the library's rootmap, so that ROOT loads it for such a file.

#include <Rtypes.h>

namespace
{
const int registered = [] {
  ROOT::AddClassAlternate("hepcad::HEPCadTessellated", "o2::base::O2Tessellated");
  ROOT::AddClassAlternate("hepcad::HEPCadSurfaceSolid", "o2::cad::O2BVHSurfaceSolid");
  ROOT::AddClassAlternate("hepcad::HEPCadFlatCSG", "o2::cad::O2FlatCSG");
  ROOT::AddClassAlternate("hepcad::HEPCadAssembly", "o2::cad::O2BVHAssembly");
  ROOT::AddClassAlternate("hepcad::BVHSurfaceRecord", "o2::cad::BVHSurfaceRecord");
  ROOT::AddClassAlternate("hepcad::BVHSurfaceCurveRecord", "o2::cad::BVHSurfaceCurveRecord");
  ROOT::AddClassAlternate("hepcad::FlatCSGCell", "o2::cad::FlatCSGCell");
  ROOT::AddClassAlternate("hepcad::FlatCSGHalfspace", "o2::cad::FlatCSGHalfspace");
  return 0;
}();
} // namespace
