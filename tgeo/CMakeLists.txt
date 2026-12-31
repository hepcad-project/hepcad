# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# The solids as TGeo shapes (where they come from: docs/UPSTREAM.md).
add_library(HEPCadTGeo SHARED
  src/HEPCadSurfaceSolid.cxx
  src/HEPCadAssembly.cxx
  src/SurfaceSolidIO.cxx
  src/OverlapCheck.cxx
  src/SolidHarness.cxx
  src/HEPCadFlatCSG.cxx
  src/HEPCadTessellated.cxx
  src/Scene.cxx
  src/SceneBuilder.cxx
  src/Scan.cxx
  src/OldNames.cxx)
add_library(HEPCad::TGeo ALIAS HEPCadTGeo)
target_include_directories(HEPCadTGeo
  PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
         $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  PRIVATE src)
target_link_libraries(HEPCadTGeo PUBLIC HEPCadCore ROOT::Geom ROOT::RIO PRIVATE nlohmann_json::nlohmann_json)

root_generate_dictionary(G__HEPCadTGeo
  hepcad/tgeo/HEPCadSurfaceSolid.h
  hepcad/tgeo/HEPCadAssembly.h
  hepcad/tgeo/HEPCadFlatCSG.h
  hepcad/tgeo/HEPCadTessellated.h
  MODULE HEPCadTGeo
  LINKDEF src/HEPCadTGeoLinkDef.h)

# ROOT loads the library for a file that names a class by its old name.
add_custom_command(TARGET HEPCadTGeo POST_BUILD
  COMMAND ${CMAKE_COMMAND} -DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}/src/OldNames.cxx
          -DROOTMAP=$<TARGET_FILE_DIR:HEPCadTGeo>/libHEPCadTGeo.rootmap -P ${PROJECT_SOURCE_DIR}/cmake/OldNamesRootmap.cmake)

set_target_properties(HEPCadTGeo PROPERTIES EXPORT_NAME TGeo)
install(TARGETS HEPCadTGeo EXPORT HEPCadTGeoTargets LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

if(BUILD_TESTING)
  foreach(name BVHSurfaceSolid BVHAssembly FlatCSG FreeFormSolid Scene Classify Triangulation Threads ApproxSafety MeshGolden MeshIO SurfaceGolden SurfaceIO MeshAccel SurfaceAccel TessellatedRays)
    add_executable(test${name} test/test${name}.cxx)
    target_link_libraries(test${name} PRIVATE HEPCadTGeo Boost::unit_test_framework nlohmann_json::nlohmann_json)
    target_link_libraries(test${name} PRIVATE Threads::Threads)
    if(name STREQUAL "Classify")
      hepcad_add_model_test(tgeo.${name} test${name} model-01/thin-wall-facets.bin LABELS tgeo)
    else()
      add_test(NAME tgeo.${name} COMMAND test${name})
      set_tests_properties(tgeo.${name} PROPERTIES LABELS tgeo)
    endif()
  endforeach()
  # our bvh with ROOT's include directory, which holds ROOT's bvh, first on the include path, as -I
  add_executable(testBvhIncludeOrder test/testBvhIncludeOrder.cxx)
  target_include_directories(testBvhIncludeOrder BEFORE PRIVATE ${ROOT_INCLUDE_DIRS})
  target_link_libraries(testBvhIncludeOrder PRIVATE HEPCadCore Boost::unit_test_framework)
  add_test(NAME tgeo.BvhIncludeOrder COMMAND testBvhIncludeOrder)
  set_tests_properties(tgeo.BvhIncludeOrder PROPERTIES LABELS tgeo)
  # files written before the rename: by the library, and by plain ROOT through the rootmap. The second fails on any
  # warning, so it fails where another library's rootmap also names the old classes.
  add_executable(testOldNames test/testOldNames.cxx)
  target_link_libraries(testOldNames PRIVATE HEPCadTGeo Boost::unit_test_framework)
  target_compile_definitions(testOldNames PRIVATE HEPCAD_OLD_NAMES_FILE="${CMAKE_CURRENT_SOURCE_DIR}/test/data/old-names.root")
  add_test(NAME tgeo.OldNames COMMAND testOldNames)
  add_test(NAME tgeo.OldNamesPlainROOT
           COMMAND ${ROOT_BINDIR}/root -l -b -q "${CMAKE_CURRENT_SOURCE_DIR}/test/readOldNames.C(\"${CMAKE_CURRENT_SOURCE_DIR}/test/data/old-names.root\")")
  set_tests_properties(tgeo.OldNames tgeo.OldNamesPlainROOT PROPERTIES LABELS tgeo)
  set_tests_properties(tgeo.OldNamesPlainROOT PROPERTIES
    ENVIRONMENT "LD_LIBRARY_PATH=${CMAKE_LIBRARY_OUTPUT_DIRECTORY}:$ENV{LD_LIBRARY_PATH};ROOT_INCLUDE_PATH=${CMAKE_CURRENT_SOURCE_DIR}/include:${PROJECT_SOURCE_DIR}/core/include:$ENV{ROOT_INCLUDE_PATH}"
    PASS_REGULAR_EXPRESSION "mesh: hepcad::HEPCadTessellated\nsurface: hepcad::HEPCadSurfaceSolid\nflat: hepcad::HEPCadFlatCSG\nassembly: hepcad::HEPCadAssembly"
    FAIL_REGULAR_EXPRESSION "Warning|Error")
  # plain ROOT builds the geom.C that hepcad-convert wrote for the meshed bracket assembly (data/make_brackets_mesh.py)
  set(FOLDER ${CMAKE_CURRENT_BINARY_DIR}/brackets-mesh)  # geom.C.in names its folder @FOLDER@
  file(GLOB BRACKETS_MESH CONFIGURE_DEPENDS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/test/data/brackets-mesh
       ${CMAKE_CURRENT_SOURCE_DIR}/test/data/brackets-mesh/*.bin ${CMAKE_CURRENT_SOURCE_DIR}/test/data/brackets-mesh/*.json)
  foreach(file ${BRACKETS_MESH})
    configure_file(test/data/brackets-mesh/${file} ${FOLDER}/${file} COPYONLY)
  endforeach()
  configure_file(test/data/brackets-mesh/geom.C.in ${FOLDER}/geom.C @ONLY)
  add_test(NAME tgeo.ConvertedMacro
           COMMAND ${ROOT_BINDIR}/root -l -b -q "${CMAKE_CURRENT_SOURCE_DIR}/test/checkConvertedMacro.C(\"${FOLDER}\")")
  set_tests_properties(tgeo.ConvertedMacro PROPERTIES LABELS tgeo
    ENVIRONMENT "HEPCAD_ROOT=${CMAKE_CURRENT_SOURCE_DIR};LD_LIBRARY_PATH=${CMAKE_LIBRARY_OUTPUT_DIRECTORY}:$ENV{LD_LIBRARY_PATH};ROOT_INCLUDE_PATH=${CMAKE_CURRENT_SOURCE_DIR}/include:${PROJECT_SOURCE_DIR}/core/include:$ENV{ROOT_INCLUDE_PATH}"
    PASS_REGULAR_EXPRESSION "converted macro ok"
    FAIL_REGULAR_EXPRESSION "Error|Warning|FAIL")
  # the scan API against analytic lengths; the converted pipe and brackets come from $HEPCAD_TEST_DATA, else skip
  add_executable(testScan test/testScan.cxx)
  target_link_libraries(testScan PRIVATE HEPCadTGeo Boost::unit_test_framework)
  add_test(NAME tgeo.Scan COMMAND testScan --run_test=!@converted)
  add_test(NAME tgeo.Scan.converted
           COMMAND sh -c "[ -d \"$HEPCAD_TEST_DATA/pipe/closed\" ] && [ -d \"$HEPCAD_TEST_DATA/brackets\" ] || { echo 'skipped: needs the converted pipe and brackets in HEPCAD_TEST_DATA'; exit 77; }; exec $<TARGET_FILE:testScan> --run_test=@converted")
  set_tests_properties(tgeo.Scan tgeo.Scan.converted PROPERTIES LABELS tgeo)
  set_tests_properties(tgeo.Scan.converted PROPERTIES SKIP_RETURN_CODE 77)
  # Contains against Contains_Loop on flat-CSG sidecars of the converter (data/make_flat_fixtures.py)
  add_executable(testFlatCSGParity test/testFlatCSGParity.cxx)
  target_link_libraries(testFlatCSGParity PRIVATE HEPCadTGeo Boost::unit_test_framework)
  target_compile_definitions(testFlatCSGParity PRIVATE HEPCAD_FLAT_FIXTURES="${CMAKE_CURRENT_SOURCE_DIR}/test/data")
  add_test(NAME tgeo.FlatCSGParity COMMAND testFlatCSGParity)
  set_tests_properties(tgeo.FlatCSGParity PROPERTIES LABELS tgeo)
  # the hybrid preparation tool's parts, built as the tool is
  add_executable(testHybridPrepare test/testHybridPrepare.cxx)
  target_link_libraries(testHybridPrepare PRIVATE HEPCadTGeo Boost::unit_test_framework
                        nlohmann_json::nlohmann_json Threads::Threads)
  target_compile_definitions(testHybridPrepare PRIVATE HEPCAD_DIAGNOSTIC_COUNTERS
                             HEPCAD_PREPARE_TOOL="$<TARGET_FILE:hepcad-hybrid-prepare>")
  add_dependencies(testHybridPrepare hepcad-hybrid-prepare)
  add_test(NAME tgeo.HybridPrepare COMMAND testHybridPrepare)
  set_tests_properties(tgeo.HybridPrepare PROPERTIES LABELS tgeo)
  target_compile_definitions(testClassify PRIVATE HEPCAD_THIN_WALL_FACETS="model-01/thin-wall-facets.bin"
                             HEPCAD_THIN_WALL_PROBES="model-01/thin-wall-probes.txt")
  target_compile_definitions(testMeshGolden PRIVATE HEPCAD_GOLDEN_FILE="${CMAKE_CURRENT_SOURCE_DIR}/test/data/mesh_golden.txt")
  target_compile_definitions(testSurfaceGolden PRIVATE HEPCAD_SURFACE_GOLDEN_FILE="${CMAKE_CURRENT_SOURCE_DIR}/test/data/surface_golden.txt")
  if(HEPCAD_WITH_EMBREE)
    foreach(name MeshGolden Threads)
      add_test(NAME tgeo.${name}Embree COMMAND test${name})
      set_tests_properties(tgeo.${name}Embree PROPERTIES LABELS tgeo ENVIRONMENT HEPCAD_MESH_ACCEL=embree)
    endforeach()
    hepcad_add_model_test(tgeo.ClassifyEmbree testClassify model-01/thin-wall-facets.bin
                          LABELS tgeo ENVIRONMENT HEPCAD_MESH_ACCEL=embree)
    foreach(name SurfaceGolden BVHSurfaceSolid)
      add_test(NAME tgeo.${name}Embree COMMAND test${name})
      set_tests_properties(tgeo.${name}Embree PROPERTIES LABELS tgeo ENVIRONMENT HEPCAD_SURFACE_ACCEL=embree)
    endforeach()
    add_test(NAME tgeo.ThreadsSurfaceEmbree COMMAND testThreads)
    set_tests_properties(tgeo.ThreadsSurfaceEmbree PROPERTIES LABELS tgeo ENVIRONMENT HEPCAD_SURFACE_ACCEL=embree)
  endif()
endif()

# The hybrid preparation of a converted folder; the converter runs it once at the end of a conversion.
add_executable(hepcad-hybrid-prepare tools/runHybridPrepare.cxx)
target_link_libraries(hepcad-hybrid-prepare PRIVATE HEPCadTGeo nlohmann_json::nlohmann_json)
# the preference counts the hybrid's slab leaves
target_compile_definitions(hepcad-hybrid-prepare PRIVATE HEPCAD_DIAGNOSTIC_COUNTERS)
install(TARGETS hepcad-hybrid-prepare RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

add_executable(hepcad-solid-harness test/runSolidHarness.cxx)
target_link_libraries(hepcad-solid-harness PRIVATE HEPCadTGeo nlohmann_json::nlohmann_json)

# What CloseShape() reports for each exact solid of a converted folder.
add_executable(hepcad-closure-report test/runClosureReport.cxx)
target_link_libraries(hepcad-closure-report PRIVATE HEPCadTGeo)

# First-hit containment of the mesh against parity, per part of a converted folder.
add_executable(hepcad-contains-bench test/runContainsBench.cxx)
target_link_libraries(hepcad-contains-bench PRIVATE HEPCadTGeo)

# The mesh kernels on bvh v2 and on Embree, per part of a converted folder.
add_executable(hepcad-mesh-accel-bench test/runMeshAccelBench.cxx)
target_link_libraries(hepcad-mesh-accel-bench PRIVATE HEPCadTGeo)

# The surface kernels on bvh v2 and on Embree, per surface solid of a converted folder.
add_executable(hepcad-surface-accel-bench test/runSurfaceAccelBench.cxx)
target_link_libraries(hepcad-surface-accel-bench PRIVATE HEPCadTGeo)

# Ordered crossing lists by stepping, against OCCT's xrayOracle.py.
add_executable(hepcad-xray-bench test/runXRayBenchmark.cxx)
target_link_libraries(hepcad-xray-bench PRIVATE HEPCadTGeo nlohmann_json::nlohmann_json)
