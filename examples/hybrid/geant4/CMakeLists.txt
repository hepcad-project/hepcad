# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# The hybrid solid in Geant4, and the gate built with its hybrid option.

if(BUILD_TESTING)
  add_executable(testHybridG4 ${CMAKE_CURRENT_SOURCE_DIR}/../test/testHybridG4.cxx)
  target_include_directories(testHybridG4 PRIVATE ${PROJECT_SOURCE_DIR}/geant4/test)
  target_link_libraries(testHybridG4 PRIVATE HEPCad::G4 ${Geant4_LIBRARIES} Boost::unit_test_framework Threads::Threads)
  add_test(NAME hybrid.G4 COMMAND testHybridG4)
  set_tests_properties(hybrid.G4 PROPERTIES LABELS hybrid)
  if(HEPCAD_WITH_EMBREE)
    add_test(NAME hybrid.G4Embree COMMAND testHybridG4)
    set_tests_properties(hybrid.G4Embree PROPERTIES LABELS hybrid ENVIRONMENT HEPCAD_HYBRID_ACCEL=embree)
  endif()
endif()

# hepcad-g4-gate with --hybrid: the hybrid solid on the exact solid's rays, compared ray by ray.
add_executable(hepcad-hybrid-gate ${PROJECT_SOURCE_DIR}/geant4/test/runG4Gate.cxx)
target_include_directories(hepcad-hybrid-gate PRIVATE ${PROJECT_SOURCE_DIR}/geant4/test)
target_compile_definitions(hepcad-hybrid-gate PRIVATE HEPCAD_GATE_WITH_HYBRID)
target_link_libraries(hepcad-hybrid-gate PRIVATE HEPCad::G4 ${Geant4_LIBRARIES} nlohmann_json::nlohmann_json)
