# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Gaudi component: the detector construction tool that lets k4SimGeant4 keep our solids.
find_package(Gaudi REQUIRED)
find_package(k4FWCore REQUIRED)

gaudi_add_module(HEPCadGaudi
  SOURCES src/SimG4HEPCADDetector.cpp
  LINK HEPCadDD4hep Gaudi::GaudiKernel k4FWCore::k4FWCore)

if(BUILD_TESTING)
  # Runs k4run on the example bracket assembly; skipped when HEPCAD_TEST_DATA has no converted brackets.
  add_test(NAME gaudi.brackets COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test/run_brackets.sh ${CMAKE_CURRENT_BINARY_DIR}/brackets)
  set_tests_properties(gaudi.brackets PROPERTIES LABELS gaudi SKIP_RETURN_CODE 77 TIMEOUT 600 ENVIRONMENT
    "LD_LIBRARY_PATH=${CMAKE_BINARY_DIR}/dd4hep:${CMAKE_LIBRARY_OUTPUT_DIRECTORY}:${CMAKE_BINARY_DIR}:$ENV{LD_LIBRARY_PATH};PYTHONPATH=${CMAKE_CURRENT_BINARY_DIR}/genConfDir:$ENV{PYTHONPATH}")
endif()
