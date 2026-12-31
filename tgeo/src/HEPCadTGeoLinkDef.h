// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0
/// \author Sandro Wenzel <sandro.wenzel@cern.ch>
/// \since 2026-09

#ifdef __CLING__

#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;

#pragma link C++ class hepcad::BVHSurfaceCurveRecord + ;
#pragma link C++ class hepcad::BVHSurfaceRecord + ;
#pragma link C++ class std::vector < hepcad::BVHSurfaceCurveRecord> + ;
#pragma link C++ class std::vector < hepcad::BVHSurfaceRecord> + ;
#pragma link C++ class hepcad::HEPCadSurfaceSolid - ;
#pragma link C++ class hepcad::HEPCadAssembly + ;
#pragma link C++ class hepcad::HEPCadTessellated - ;
#pragma link C++ class hepcad::FlatCSGHalfspace + ;
#pragma link C++ class hepcad::FlatCSGCell + ;
#pragma link C++ class std::vector < hepcad::FlatCSGHalfspace> + ;
#pragma link C++ class std::vector < hepcad::FlatCSGCell> + ;
#pragma link C++ class hepcad::HEPCadFlatCSG + ;
// Close every HEPCadFlatCSG read from a file, so that any reader gets the accelerated shape.
#pragma read sourceClass = "hepcad::HEPCadFlatCSG" targetClass = "hepcad::HEPCadFlatCSG" version = "[1-]" source = "" target = "" code = "{ newObj->CloseShape(); if (!newObj->IsClosed()) { newObj->Error(\"Streamer\", \"Shape %s was read from a file and CloseShape() refused it, so it has no sub-cell boxes and every query falls back to its _Loop twin. See the Error above: a cell bounding box is missing, inverted or non-finite.\", newObj->GetName()); } }";

#endif
