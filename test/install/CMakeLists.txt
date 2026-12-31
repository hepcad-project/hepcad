# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# A project outside the HEPCad tree that uses an installed HEPCad, run by scripts/install-test.sh:
# cmake -DCMAKE_PREFIX_PATH=<install> -DPIPE=<converted pipe>.
cmake_minimum_required(VERSION 3.20)
project(HEPCadInstallTest LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(HEPCad REQUIRED COMPONENTS TGeo DD4hep)
message(STATUS "HEPCad ${HEPCad_VERSION} from ${HEPCad_DIR}; libraries in ${HEPCad_LIBRARY_DIR}")

add_executable(downstream downstream.cxx)
target_link_libraries(downstream PRIVATE ROOT::Geom ROOT::RIO HEPCad::TGeo HEPCad::DD4hep DD4hep::DDCore)
# ROOT's include directory, which holds ROOT's bvh, first on purpose: the include order must not matter
target_include_directories(downstream BEFORE PRIVATE ${ROOT_INCLUDE_DIRS})

# the compact of the pipe example, against this DD4hep's elements and materials
if(DEFINED ENV{DD4hepINSTALL})
  set(DD4HEP_INSTALL $ENV{DD4hepINSTALL})
else()
  set(DD4HEP_INSTALL ${DD4hep_ROOT})
endif()
configure_file(pipe.xml.in ${CMAKE_CURRENT_BINARY_DIR}/pipe.xml @ONLY)
configure_file(builder.xml.in ${CMAKE_CURRENT_BINARY_DIR}/builder.xml @ONLY)

# a detector builder of the project's own that places the pipe in its own mother volume (hepcad::importScene)
dd4hep_add_plugin(DownstreamBuilder SOURCES builder.cpp USES HEPCad::DD4hep DD4hep::DDCore)
set_target_properties(DownstreamBuilder PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
add_executable(checkBuilder checkBuilder.cxx)
target_link_libraries(checkBuilder PRIVATE DD4hep::DDCore ROOT::Geom)

enable_testing()
add_test(NAME downstream COMMAND downstream ${PIPE} ${CMAKE_CURRENT_BINARY_DIR}/pipe.xml)
# DD4hep finds HEPCAD_Import through the .components file beside the installed library
set_tests_properties(downstream PROPERTIES ENVIRONMENT "LD_LIBRARY_PATH=${HEPCad_LIBRARY_DIR}:$ENV{LD_LIBRARY_PATH}"
                     PASS_REGULAR_EXPRESSION "downstream: all checks passed")
add_test(NAME builder COMMAND checkBuilder ${CMAKE_CURRENT_BINARY_DIR}/builder.xml)
set_tests_properties(builder PROPERTIES
  ENVIRONMENT "LD_LIBRARY_PATH=${CMAKE_CURRENT_BINARY_DIR}:${HEPCad_LIBRARY_DIR}:$ENV{LD_LIBRARY_PATH}"
  PASS_REGULAR_EXPRESSION "builder: all checks passed")
