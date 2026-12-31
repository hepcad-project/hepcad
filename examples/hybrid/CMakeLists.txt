# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Tests and benches of the hybrid surface solid; its headers are in core, tgeo and geant4.

if(BUILD_TESTING)
  add_executable(testHybridSolid test/testHybridSolid.cxx)
  target_include_directories(testHybridSolid PRIVATE ${PROJECT_SOURCE_DIR}/core/test)
  target_link_libraries(testHybridSolid PRIVATE HEPCad::Core Boost::unit_test_framework Threads::Threads)
  add_test(NAME hybrid.HybridSolid COMMAND testHybridSolid)
  set_tests_properties(hybrid.HybridSolid PROPERTIES LABELS hybrid)
  add_executable(testHybridSidecar test/testHybridSidecar.cxx)
  target_include_directories(testHybridSidecar PRIVATE ${PROJECT_SOURCE_DIR}/core/test)
  target_link_libraries(testHybridSidecar PRIVATE HEPCad::Core Boost::unit_test_framework Threads::Threads)
  add_test(NAME hybrid.Sidecar COMMAND testHybridSidecar)
  set_tests_properties(hybrid.Sidecar PROPERTIES LABELS hybrid)
  add_executable(testHybridAdversarial test/testHybridAdversarial.cxx)
  target_include_directories(testHybridAdversarial PRIVATE ${PROJECT_SOURCE_DIR}/core/test)
  target_link_libraries(testHybridAdversarial PRIVATE HEPCad::Core Boost::unit_test_framework Threads::Threads)
  add_test(NAME hybrid.Adversarial COMMAND testHybridAdversarial)
  set_tests_properties(hybrid.Adversarial PROPERTIES LABELS hybrid)
  foreach(name HybridReview MeshCrossings HybridEmbree HybridFreeForm)
    add_executable(test${name} test/test${name}.cxx)
    target_include_directories(test${name} PRIVATE ${PROJECT_SOURCE_DIR}/core/test)
    target_link_libraries(test${name} PRIVATE HEPCad::Core Boost::unit_test_framework Threads::Threads)
    add_test(NAME hybrid.${name} COMMAND test${name})
    set_tests_properties(hybrid.${name} PROPERTIES LABELS hybrid)
  endforeach()
  # counts the cells each solid solves per ray
  target_compile_definitions(testHybridFreeForm PRIVATE HEPCAD_DIAGNOSTIC_COUNTERS)
  # the same tests with the hybrid's walks on Embree
  if(HEPCAD_WITH_EMBREE)
    foreach(name HybridSolid Sidecar Adversarial HybridReview HybridFreeForm)
      set(target test${name})
      if(name STREQUAL "Sidecar")
        set(target testHybridSidecar)
      elseif(name STREQUAL "Adversarial")
        set(target testHybridAdversarial)
      endif()
      add_test(NAME hybrid.${name}Embree COMMAND ${target})
      set_tests_properties(hybrid.${name}Embree PROPERTIES LABELS hybrid ENVIRONMENT HEPCAD_HYBRID_ACCEL=embree)
    endforeach()
  endif()
endif()

# The hybrid against the exact solid on every part of a converted folder: answers, epsilon, candidates, timings.
add_executable(hepcad-hybrid-bench bench/runHybridBench.cxx)
target_link_libraries(hepcad-hybrid-bench PRIVATE HEPCad::TGeo)
# the bench's own queries count slab tests and free-form cells; the libraries do not
target_compile_definitions(hepcad-hybrid-bench PRIVATE HEPCAD_DIAGNOSTIC_COUNTERS)

# Every answer of the exact, mesh and hybrid solids at fixed queries, printed exactly, to compare two builds.
add_executable(hepcad-answer-dump bench/runAnswerDump.cxx)
target_link_libraries(hepcad-answer-dump PRIVATE HEPCad::TGeo)

# The hybrid against the exact solid on the OCCT oracle's own queries of a part.
add_executable(hepcad-hybrid-oracle-diff bench/runHybridOracleDiff.cxx)
target_link_libraries(hepcad-hybrid-oracle-diff PRIVATE HEPCad::TGeo nlohmann_json::nlohmann_json)

if(BUILD_TESTING)
  add_executable(testHybridTGeo test/testHybridTGeo.cxx)
  target_include_directories(testHybridTGeo PRIVATE ${PROJECT_SOURCE_DIR}/geant4/test)
  target_link_libraries(testHybridTGeo PRIVATE HEPCad::TGeo Boost::unit_test_framework Threads::Threads)
  add_test(NAME hybrid.TGeo COMMAND testHybridTGeo)
  set_tests_properties(hybrid.TGeo PROPERTIES LABELS hybrid)
  if(HEPCAD_WITH_EMBREE)
    add_test(NAME hybrid.TGeoEmbree COMMAND testHybridTGeo)
    set_tests_properties(hybrid.TGeoEmbree PROPERTIES LABELS hybrid ENVIRONMENT HEPCAD_HYBRID_ACCEL=embree)
  endif()
endif()
