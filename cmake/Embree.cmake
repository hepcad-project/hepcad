# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Embree 4 for the mesh's Embree backend: an installed one, or, for development, one downloaded and built from source.
set(HEPCAD_EMBREE_SOURCE "system" CACHE STRING "system: find_package(embree 4); bundled: download and build Embree")
set(HEPCAD_EMBREE_TARBALL "" CACHE FILEPATH "a local copy of the Embree source tarball, for offline builds")

if(HEPCAD_EMBREE_SOURCE STREQUAL "system")
  find_package(embree 4 REQUIRED)
  add_library(hepcad::embree INTERFACE IMPORTED GLOBAL)
  target_link_libraries(hepcad::embree INTERFACE embree)
  return()
endif()

include(ExternalProject)
set(_embree_url "https://github.com/RenderKit/embree/archive/refs/tags/v4.4.0.tar.gz")
if(HEPCAD_EMBREE_TARBALL)
  set(_embree_url "${HEPCAD_EMBREE_TARBALL}")
endif()
set(_embree_prefix "${CMAKE_BINARY_DIR}")
# Embree needs a C compiler: the one next to ours if there is one, else CMake's choice
if(NOT CMAKE_C_COMPILER)
  string(REGEX REPLACE "^(.*)clang\\+\\+(.*)$" "\\1clang\\2" _embree_c_hint "${CMAKE_CXX_COMPILER}")
  string(REGEX REPLACE "^(.*)g\\+\\+(.*)$" "\\1gcc\\2" _embree_c_hint "${_embree_c_hint}")
  string(REGEX REPLACE "^(.*/)c\\+\\+$" "\\1cc" _embree_c_hint "${_embree_c_hint}")
  if(NOT _embree_c_hint STREQUAL CMAKE_CXX_COMPILER AND EXISTS "${_embree_c_hint}")
    set(CMAKE_C_COMPILER "${_embree_c_hint}")
  endif()
endif()
enable_language(C)
# the archive's timestamps, which is what CMake before 3.24 always does
set(_embree_timestamp "")
if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.24)
  set(_embree_timestamp DOWNLOAD_EXTRACT_TIMESTAMP ON)
endif()
set(_embree_library "${_embree_prefix}/lib/${CMAKE_SHARED_LIBRARY_PREFIX}embree4${CMAKE_SHARED_LIBRARY_SUFFIX}")
ExternalProject_Add(embree_external
  URL "${_embree_url}"
  URL_HASH SHA256=acb517b0ea0f4b442235d5331b69f96192c28da6aca5d5dde0cbe40799638d5c
  ${_embree_timestamp}
  CMAKE_ARGS
    -DCMAKE_INSTALL_PREFIX=${_embree_prefix}
    -DCMAKE_INSTALL_LIBDIR=lib
    -DCMAKE_BUILD_TYPE=Release
    -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
    -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
    -DEMBREE_ISPC_SUPPORT=OFF
    -DEMBREE_TASKING_SYSTEM=INTERNAL
    -DEMBREE_TUTORIALS=OFF
    -DEMBREE_GEOMETRY_USER=ON
    -DEMBREE_FILTER_FUNCTION=ON
    -DEMBREE_BACKFACE_CULLING=OFF
    -DEMBREE_GEOMETRY_TRIANGLE=ON
    -DEMBREE_GEOMETRY_QUAD=OFF
    -DEMBREE_GEOMETRY_CURVE=OFF
    -DEMBREE_GEOMETRY_SUBDIVISION=OFF
    -DEMBREE_GEOMETRY_INSTANCE=OFF
    -DEMBREE_GEOMETRY_INSTANCE_ARRAY=OFF
    -DEMBREE_GEOMETRY_GRID=OFF
    -DEMBREE_GEOMETRY_POINT=OFF
  BUILD_BYPRODUCTS "${_embree_library}")

# the include directory must exist at configure time for the imported target
file(MAKE_DIRECTORY "${_embree_prefix}/include")
add_library(hepcad::embree SHARED IMPORTED GLOBAL)
set_target_properties(hepcad::embree PROPERTIES
  IMPORTED_LOCATION "${_embree_library}"
  INTERFACE_INCLUDE_DIRECTORIES "${_embree_prefix}/include")
add_dependencies(hepcad::embree embree_external)

install(FILES "${_embree_library}" "${_embree_library}.4" DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY "${_embree_prefix}/include/embree4" DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
# Embree's licence goes with its library
install(FILES "${_embree_prefix}/share/doc/embree4/LICENSE.txt" DESTINATION ${CMAKE_INSTALL_DOCDIR}/embree4)
