# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# DD4hep plugins: the detector element that imports a scene, and the DDG4 construction that keeps our solids.
add_library(HEPCadDD4hep SHARED src/VolumeIDs.cpp src/Geant4Converter.cpp src/Import.cpp)
add_library(HEPCad::DD4hep ALIAS HEPCadDD4hep)
target_include_directories(HEPCadDD4hep PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
                                           $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(HEPCadDD4hep PUBLIC HEPCadTGeo HEPCadG4 DD4hep::DDCore DD4hep::DDG4)

dd4hep_add_plugin(HEPCadDD4hepPlugins
  SOURCES src/HEPCAD_Import_geo.cpp src/HEPCADGeant4Construction.cpp src/HEPCADStepStatistics.cpp
  USES HEPCadDD4hep)
# DD4hep writes the .components file in this folder and installs it from the plugin's: the two must be one.
set_target_properties(HEPCadDD4hepPlugins PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

set_target_properties(HEPCadDD4hep PROPERTIES EXPORT_NAME DD4hep)
install(TARGETS HEPCadDD4hep EXPORT HEPCadDD4hepTargets LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES python/hepcad_ddsim.py DESTINATION python)

# Checks that Geant4 and TGeo see the same matter in a compact description.
add_executable(hepcad-dd4hep-scan test/runDD4hepScan.cxx)
target_include_directories(hepcad-dd4hep-scan PRIVATE ${PROJECT_SOURCE_DIR}/geant4/test)
target_link_libraries(hepcad-dd4hep-scan PRIVATE HEPCadDD4hep nlohmann_json::nlohmann_json)

if(BUILD_TESTING)
  set(_hepcad_test_includes ${PROJECT_SOURCE_DIR}/tgeo/test ${PROJECT_SOURCE_DIR}/geant4/test)
  set(_hepcad_test_env "LD_LIBRARY_PATH=${CMAKE_CURRENT_BINARY_DIR}:${CMAKE_LIBRARY_OUTPUT_DIRECTORY}:$ENV{LD_LIBRARY_PATH}")

  add_executable(testImport test/testImport.cxx)
  target_include_directories(testImport PRIVATE ${_hepcad_test_includes})
  target_link_libraries(testImport PRIVATE HEPCadDD4hep Boost::unit_test_framework nlohmann_json::nlohmann_json)
  add_test(NAME dd4hep.Import COMMAND testImport)

  add_executable(testMaterials test/testMaterials.cxx)
  target_include_directories(testMaterials PRIVATE ${_hepcad_test_includes})
  target_link_libraries(testMaterials PRIVATE HEPCadDD4hep nlohmann_json::nlohmann_json)
  add_test(NAME dd4hep.Materials.compact COMMAND testMaterials compact)
  add_test(NAME dd4hep.Materials.manifest COMMAND testMaterials manifest)
  set_tests_properties(dd4hep.Materials.compact dd4hep.Materials.manifest PROPERTIES LABELS dd4hep ENVIRONMENT "${_hepcad_test_env}")

  # The compact reference docs/COMPACT.md against the attributes that HEPCAD_Import reads.
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME dd4hep.CompactDoc COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test/check_compact_doc.py
             ${CMAKE_CURRENT_SOURCE_DIR}/src/HEPCAD_Import_geo.cpp ${PROJECT_SOURCE_DIR}/docs/COMPACT.md)
    set_tests_properties(dd4hep.CompactDoc PROPERTIES LABELS dd4hep)
  else()
    message(STATUS "HEPCad: no Python 3, so the test dd4hep.CompactDoc is left out")
  endif()

  add_test(NAME dd4hep.Scan.shortRay COMMAND hepcad-dd4hep-scan --compact none.xml --ray 1 2)
  set_tests_properties(dd4hep.Scan.shortRay PROPERTIES LABELS dd4hep ENVIRONMENT "${_hepcad_test_env}"
                       PASS_REGULAR_EXPRESSION "--ray takes six numbers")

  add_executable(testConversion test/testConversion.cxx)
  target_include_directories(testConversion PRIVATE ${_hepcad_test_includes})
  target_link_libraries(testConversion PRIVATE HEPCadDD4hep nlohmann_json::nlohmann_json)
  add_test(NAME dd4hep.Conversion.own COMMAND testConversion own)
  add_test(NAME dd4hep.Conversion.tgeo COMMAND testConversion tgeo)
  add_test(NAME dd4hep.Conversion.exact COMMAND testConversion own exact)
  add_test(NAME dd4hep.Conversion.hybrid COMMAND testConversion own hybrid)

  set_tests_properties(dd4hep.Import dd4hep.Conversion.own dd4hep.Conversion.tgeo dd4hep.Conversion.exact
                       dd4hep.Conversion.hybrid
                       PROPERTIES LABELS dd4hep ENVIRONMENT "${_hepcad_test_env}")

  # One run per refused compact file; the names and messages mirror the table in testRefusal.cxx.
  add_executable(testRefusal test/testRefusal.cxx)
  target_include_directories(testRefusal PRIVATE ${_hepcad_test_includes})
  target_link_libraries(testRefusal PRIVATE HEPCadDD4hep nlohmann_json::nlohmann_json)
  set(_hepcad_refusals
    "no_mapping|CAD material 'Default' has no <material"
    "unmapped_error|CAD material 'ALUMINIUM' has no <material"
    "bad_mapping|NoSuchMaterial"
    "bad_sensitive|sensitive_volume 'nothing' is not a solid"
    "no_type|needs a <sensitive type="
    "no_readout|need a readout= attribute"
    "few_fields|offers only 1 identifier field"
    "narrow_field|identifier field 'l1' holds 1 values"
    "bad_mesh|is not one of own, tgeo"
    "bad_unmapped|is not one of error, manifest"
    "bad_solid|is not one of auto, exact, hybrid"
    "compact_missing|the compact description has no material 'CAD_ALUMINIUM'"
    "bad_materials|is not one of compact"
    "compact_density|CAD_ALUMINIUM has density"
    "compact_fractions|CAD_WATER has mass fraction"
    "compact_unresolved|does not state the composition"
    "exact_only|exact only, but the converter gave 1 solid"
    "step_unmapped|CAD material 'Stainless Steel, 440C' has no <material"
    "step_unknown|Cannot find a material referenced by name:AlBeMet162")
  foreach(_refusal IN LISTS _hepcad_refusals)
    string(REPLACE "|" ";" _parts "${_refusal}")
    list(GET _parts 0 _name)
    list(GET _parts 1 _message)
    # The refusal ends in an abort inside DD4hep; the shell turns that into an exit code ctest accepts.
    add_test(NAME dd4hep.Refusal.${_name} COMMAND sh -c "$<TARGET_FILE:testRefusal> ${_name} 2>&1 || true")
    set_tests_properties(dd4hep.Refusal.${_name} PROPERTIES LABELS dd4hep ENVIRONMENT "${_hepcad_test_env}"
                         PASS_REGULAR_EXPRESSION "${_message}")
  endforeach()
endif()

if(BUILD_TESTING)
  # The pipe example, open and with vacuum inside; skipped when the converted pipe is not in HEPCAD_TEST_DATA.
  add_test(NAME dd4hep.Example.pipe
           COMMAND sh -c "${PROJECT_SOURCE_DIR}/examples/pipe/check.sh \"$HEPCAD_TEST_DATA/pipe\" ${CMAKE_CURRENT_BINARY_DIR}/pipe-check $<TARGET_FILE:hepcad-dd4hep-scan>")
  set_tests_properties(dd4hep.Example.pipe PROPERTIES LABELS dd4hep ENVIRONMENT "${_hepcad_test_env}" SKIP_RETURN_CODE 77)
endif()
