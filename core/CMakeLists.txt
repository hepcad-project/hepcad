# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Header-only kernels without ROOT or Geant4.
add_library(HEPCadCore INTERFACE)
add_library(HEPCad::Core ALIAS HEPCadCore)
configure_file(Version.h.in ${CMAKE_CURRENT_BINARY_DIR}/include/hepcad/Version.h @ONLY)
target_include_directories(HEPCadCore INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
if(HEPCAD_WITH_EMBREE)
  target_link_libraries(HEPCadCore INTERFACE hepcad::embree)
  target_compile_definitions(HEPCadCore INTERFACE HEPCAD_HAS_EMBREE)
endif()
set_target_properties(HEPCadCore PROPERTIES EXPORT_NAME Core)
install(TARGETS HEPCadCore EXPORT HEPCadCoreTargets)
# the headers, with the vendored bvh as hepcad/third_party/bvh/v2
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/include/hepcad/Version.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/hepcad)
install(FILES third_party/bvh/LICENSE DESTINATION ${CMAKE_INSTALL_DOCDIR}/bvh)

if(BUILD_TESTING)
  foreach(name Acceleration Core FarRays FreeForm FreeFormCover FreeFormReduced FreeFormSolver FreeFormSurface MeshData MeshKernels QuadricTrims SurfaceCore SurfaceData SurfaceKernels SurfaceWindow TrimChunks)
    add_executable(test${name} test/test${name}.cxx)
    target_link_libraries(test${name} PRIVATE HEPCadCore Boost::unit_test_framework Threads::Threads)
    if(name STREQUAL "MeshKernels")
      hepcad_add_model_test(core.${name} test${name} model-01/thin-wall-facets.bin LABELS core)
    elseif(name STREQUAL "TrimChunks")
      hepcad_add_model_test(core.${name} test${name} model-01/trim-wires.txt LABELS core)
    else()
      add_test(NAME core.${name} COMMAND test${name})
      set_tests_properties(core.${name} PROPERTIES LABELS core)
    endif()
  endforeach()
  target_compile_definitions(testFreeFormSolver PRIVATE
    HEPCAD_FREEFORM_CASES="${CMAKE_CURRENT_SOURCE_DIR}/test/data/freeform_cases.txt"
    HEPCAD_FREEFORM_CASES_HIGH="${CMAKE_CURRENT_SOURCE_DIR}/test/data/freeform_cases_high.txt")
  target_compile_definitions(testMeshKernels PRIVATE HEPCAD_THIN_WALL_FACETS="model-01/thin-wall-facets.bin"
                             HEPCAD_THIN_WALL_PROBES="model-01/thin-wall-probes.txt")
  target_compile_definitions(testTrimChunks PRIVATE HEPCAD_TRIM_WIRES="model-01/trim-wires.txt")
  target_compile_definitions(testFreeFormReduced PRIVATE
    HEPCAD_FREEFORM_CASES_REDUCED="${CMAKE_CURRENT_SOURCE_DIR}/test/data/freeform_cases_reduced.txt"
    HEPCAD_FREEFORM_CASES_REDUCED_EDGES="${CMAKE_CURRENT_SOURCE_DIR}/test/data/freeform_cases_reduced_edges.txt"
    HEPCAD_FREEFORM_CASES_HIGH="${CMAKE_CURRENT_SOURCE_DIR}/test/data/freeform_cases_high.txt")
  # Time per ray of the free-form cell-solver policies.
  add_executable(hepcad-freeform-bench test/runFreeFormBench.cxx)
  target_link_libraries(hepcad-freeform-bench PRIVATE HEPCadCore)
  target_compile_definitions(hepcad-freeform-bench PRIVATE
    HEPCAD_FREEFORM_CASES="${CMAKE_CURRENT_SOURCE_DIR}/test/data/freeform_cases.txt")
  target_include_directories(hepcad-freeform-bench PRIVATE test)
  if(HEPCAD_WITH_EMBREE)
    add_executable(testEmbreeSmoke test/testEmbreeSmoke.cxx)
    target_link_libraries(testEmbreeSmoke PRIVATE HEPCadCore Boost::unit_test_framework)
    add_test(NAME core.EmbreeSmoke COMMAND testEmbreeSmoke)
    set_tests_properties(core.EmbreeSmoke PROPERTIES LABELS core)
    add_executable(testEmbreeBackend test/testEmbreeBackend.cxx)
    target_link_libraries(testEmbreeBackend PRIVATE HEPCadCore Boost::unit_test_framework Threads::Threads)
    add_test(NAME core.EmbreeBackend COMMAND testEmbreeBackend)
    set_tests_properties(core.EmbreeBackend PROPERTIES LABELS core)
  endif()
endif()
