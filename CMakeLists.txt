# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

cmake_minimum_required(VERSION 3.20)
# The one version of the runtime, the core headers and the converter; VERSION is a symlink to it.
file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/converter/hepcad/VERSION HEPCAD_VERSION LIMIT_COUNT 1)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/converter/hepcad/VERSION)
project(HEPCad VERSION ${HEPCAD_VERSION} LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20 CACHE STRING "C++ standard; must match the ROOT build")
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
# Inline member functions stay private to each library.
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)
# No fused multiply-add contraction in what HEPCad builds; not passed on to users.
option(HEPCAD_FP_CONTRACT_OFF "Build HEPCad's libraries, tools and tests with -ffp-contract=off" ON)
if(HEPCAD_FP_CONTRACT_OFF)
  add_compile_options($<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang,IntelLLVM>:-ffp-contract=off>)
endif()
# HEPCad's libraries call their own copies of the header code, not a user's, which may be compiled with other flags.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  add_link_options("$<$<IN_LIST:$<TARGET_PROPERTY:TYPE>,SHARED_LIBRARY;MODULE_LIBRARY>:LINKER:-Bsymbolic-functions>")
endif()
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE RelWithDebInfo)
endif()

include(GNUInstallDirs)
# The installed libraries keep the folders of the libraries they link outside this project, such as Geant4's.
if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)
endif()
install(FILES LICENSE NOTICE DESTINATION ${CMAKE_INSTALL_DOCDIR})
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

option(HEPCAD_BUILD_GEANT4 "Build the Geant4 solids" ON)
option(HEPCAD_WITH_EMBREE "Build the Embree backend of the mesh" OFF)
if(HEPCAD_WITH_EMBREE)
  include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/Embree.cmake)
endif()

find_package(ROOT REQUIRED COMPONENTS Geom RIO)
find_package(nlohmann_json REQUIRED)
find_package(Threads REQUIRED)

include(CTest)
# The tests need Boost.Test; without it the library builds and the tests are left out.
if(BUILD_TESTING)
  find_package(Boost COMPONENTS unit_test_framework)
  if(NOT Boost_FOUND)
    message(WARNING "Boost.Test not found: the tests are not built")
    set(BUILD_TESTING OFF)
  endif()
endif()

# The components that this build installs, for HEPCadConfig.cmake.
set(HEPCAD_COMPONENTS Core TGeo)

# A Boost test whose cases labelled "model" read <file> of the private test models ($HEPCAD_TEST_MODELS): they run in
# <name>.models, which reports SKIP when the variable is unset and fails when it is set but has no <file>, and the other
# cases in <name>. Further arguments are test properties.
function(hepcad_add_model_test name target file)
  add_test(NAME ${name} COMMAND ${target} --run_test=!@model)
  add_test(NAME ${name}.models COMMAND ${PROJECT_SOURCE_DIR}/cmake/run-with-model.sh ${file} $<TARGET_FILE:${target}>
           --run_test=@model)
  set_tests_properties(${name} ${name}.models PROPERTIES ${ARGN})
  set_tests_properties(${name}.models PROPERTIES SKIP_RETURN_CODE 77)
endfunction()

add_subdirectory(core)
add_subdirectory(tgeo)

option(HEPCAD_BUILD_HYBRID "Build the hybrid surface solid prototype" OFF)
if(HEPCAD_BUILD_HYBRID)
  add_subdirectory(examples/hybrid)
endif()
if(HEPCAD_BUILD_GEANT4)
  find_package(Geant4 REQUIRED)
  add_subdirectory(geant4)
  list(APPEND HEPCAD_COMPONENTS G4)
  if(HEPCAD_BUILD_HYBRID)
    add_subdirectory(examples/hybrid/geant4)
  endif()
endif()

option(HEPCAD_BUILD_DD4HEP "Build the DD4hep plugins" ON)
if(HEPCAD_BUILD_DD4HEP AND HEPCAD_BUILD_GEANT4)
  find_package(DD4hep REQUIRED COMPONENTS DDCore DDG4)
  add_subdirectory(dd4hep)
  add_subdirectory(examples/mt)
  list(APPEND HEPCAD_COMPONENTS DD4hep)
endif()

option(HEPCAD_BUILD_GAUDI "Build the Gaudi component for k4SimGeant4" OFF)
if(HEPCAD_BUILD_GAUDI AND TARGET HEPCadDD4hep)
  add_subdirectory(gaudi)
  list(APPEND HEPCAD_COMPONENTS Gaudi)
endif()

# The converter, which needs pythonOCC at run time; with HEPCAD_BUILD_GEANT4=OFF this installs the converter and the
# TGeo runtime it loads, and nothing of Geant4 or DD4hep.
option(HEPCAD_INSTALL_CONVERTER "Install the converter hepcad-convert and the exporter hepcad-export" OFF)
if(HEPCAD_INSTALL_CONVERTER)
  add_subdirectory(converter)
endif()

include(cmake/Package.cmake)

# The libraries call their own hepcad:: functions directly, never through the PLT, where a user's copy could interpose.
if(BUILD_TESTING AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  set(_hepcad_libraries "")
  foreach(_hepcad_target HEPCadTGeo HEPCadG4 HEPCadDD4hep HEPCadDD4hepPlugins HEPCadGaudi)
    if(TARGET ${_hepcad_target})
      list(APPEND _hepcad_libraries $<TARGET_FILE:${_hepcad_target}>)
    endif()
  endforeach()
  add_test(NAME package.OwnCalls COMMAND sh ${PROJECT_SOURCE_DIR}/cmake/check-own-calls.sh ${_hepcad_libraries})
  set_tests_properties(package.OwnCalls PROPERTIES LABELS package SKIP_RETURN_CODE 77)
  unset(_hepcad_libraries)
  unset(_hepcad_target)
endif()

# The tracked tree names none of the projects that use the library, nor their models or parts.
if(BUILD_TESTING)
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME repo.ClientAgnostic
             COMMAND ${Python3_EXECUTABLE} -I ${PROJECT_SOURCE_DIR}/test/repo/check_client_agnostic.py ${PROJECT_SOURCE_DIR})
    set_tests_properties(repo.ClientAgnostic PROPERTIES LABELS repo SKIP_RETURN_CODE 77)
  else()
    message(STATUS "HEPCad: no Python 3, so the test repo.ClientAgnostic is left out")
  endif()
endif()

# An ASan build runs the tests with the LeakSanitizer suppressions of known leaks.
string(TOUPPER "${CMAKE_BUILD_TYPE}" _hepcad_build_type)
if("${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${_hepcad_build_type}}" MATCHES "-fsanitize=[^ ]*(address|leak)"
   AND CMAKE_VERSION VERSION_GREATER_EQUAL 3.28)
  function(hepcad_lsan_suppressions dir)
    get_property(tests DIRECTORY ${dir} PROPERTY TESTS)
    if(tests)
      set_property(TEST ${tests} DIRECTORY ${dir} APPEND PROPERTY ENVIRONMENT_MODIFICATION
                   "LSAN_OPTIONS=string_append::suppressions=${CMAKE_CURRENT_SOURCE_DIR}/cmake/lsan.supp")
    endif()
    get_property(subdirs DIRECTORY ${dir} PROPERTY SUBDIRECTORIES)
    foreach(subdir IN LISTS subdirs)
      hepcad_lsan_suppressions(${subdir})
    endforeach()
  endfunction()
  hepcad_lsan_suppressions(${CMAKE_CURRENT_SOURCE_DIR})
endif()
