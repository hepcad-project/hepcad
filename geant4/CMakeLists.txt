# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Geant4 solids over the TGeo shapes.
add_library(HEPCadG4 SHARED src/G4CADShapeAdapter.cc src/G4CADTessellated.cc src/G4CADSurfaceSolid.cc src/G4CADTriangleSurface.cc src/G4CADHybridSolid.cc
                            src/G4CADExternalNavigation.cc)
add_library(HEPCad::G4 ALIAS HEPCadG4)
target_include_directories(HEPCadG4
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
         $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
# Public: only the Geant4 libraries of our headers. Private: G4ProductionCuts, in G4processes_core from Geant4 11.4 on.
if(TARGET Geant4::G4processes_core)
  set(_hepcad_g4_cuts Geant4::G4processes_core)
else()
  set(_hepcad_g4_cuts Geant4::G4processes)
endif()
target_link_libraries(HEPCadG4 PUBLIC HEPCadTGeo Geant4::G4geometry Geant4::G4global Geant4::G4graphics_reps
                      PRIVATE ${_hepcad_g4_cuts})
unset(_hepcad_g4_cuts)
set_target_properties(HEPCadG4 PROPERTIES EXPORT_NAME G4)
install(TARGETS HEPCadG4 EXPORT HEPCadG4Targets LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

if(BUILD_TESTING)
  foreach(name ShapeAdapter Navigation MeshFrontEnd SurfaceFrontEnd ExternalNavigation SurfaceSampling)
    add_executable(test${name} test/test${name}.cxx)
    target_link_libraries(test${name} PRIVATE HEPCadG4 ${Geant4_LIBRARIES} Boost::unit_test_framework Threads::Threads)
    if(name STREQUAL "MeshFrontEnd")
      hepcad_add_model_test(geant4.${name} test${name} model-01/thin-wall-facets.bin LABELS geant4)
    else()
      add_test(NAME geant4.${name} COMMAND test${name})
      set_tests_properties(geant4.${name} PROPERTIES LABELS geant4)
    endif()
  endforeach()
  # The converter's standard materials library, read as Geant4 builds it; needs Geant4's GDML reader.
  if(TARGET Geant4::G4gdml)
    add_executable(testMaterialsLibrary test/testMaterialsLibrary.cxx)
    target_link_libraries(testMaterialsLibrary PRIVATE Geant4::G4gdml ${Geant4_LIBRARIES} Boost::unit_test_framework)
    target_compile_definitions(testMaterialsLibrary PRIVATE
                               HEPCAD_MATERIALS_LIBRARY="${PROJECT_SOURCE_DIR}/converter/hepcad/data/materials_library")
    add_test(NAME geant4.MaterialsLibrary COMMAND testMaterialsLibrary)
    set_tests_properties(geant4.MaterialsLibrary PROPERTIES LABELS geant4)
  endif()
  target_compile_definitions(testMeshFrontEnd PRIVATE HEPCAD_THIN_WALL_FACETS="model-01/thin-wall-facets.bin"
                             HEPCAD_THIN_WALL_PROBES="model-01/thin-wall-probes.txt")
  if(HEPCAD_WITH_EMBREE)
    hepcad_add_model_test(geant4.MeshFrontEndEmbree testMeshFrontEnd model-01/thin-wall-facets.bin
                          LABELS geant4 ENVIRONMENT HEPCAD_MESH_ACCEL=embree)
    add_test(NAME geant4.SurfaceFrontEndEmbree COMMAND testSurfaceFrontEnd)
    set_tests_properties(geant4.SurfaceFrontEndEmbree PROPERTIES LABELS geant4 ENVIRONMENT HEPCAD_SURFACE_ACCEL=embree)
    add_test(NAME geant4.ExternalNavigationEmbree COMMAND testExternalNavigation)
    set_tests_properties(geant4.ExternalNavigationEmbree PROPERTIES LABELS geant4 ENVIRONMENT HEPCAD_NAV_ACCEL=embree)
  endif()
endif()

# The stage 0 gate over converted CAD parts.
add_executable(hepcad-g4-gate test/runG4Gate.cxx)
target_link_libraries(hepcad-g4-gate PRIVATE HEPCadG4 ${Geant4_LIBRARIES} nlohmann_json::nlohmann_json)

# Replays one ray on a converted part.
add_executable(hepcad-ray-probe test/runRayProbe.cxx)
target_link_libraries(hepcad-ray-probe PRIVATE HEPCadG4 ${Geant4_LIBRARIES})
