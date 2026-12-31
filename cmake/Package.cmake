# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# The CMake package HEPCad: find_package(HEPCad COMPONENTS ...) against an installation, one export per component.
include(CMakePackageConfigHelpers)
set(HEPCAD_INSTALL_CMAKEDIR ${CMAKE_INSTALL_LIBDIR}/cmake/HEPCad)
foreach(component Core TGeo G4 DD4hep)
  if(component IN_LIST HEPCAD_COMPONENTS)
    install(EXPORT HEPCad${component}Targets NAMESPACE HEPCad:: DESTINATION ${HEPCAD_INSTALL_CMAKEDIR})
  endif()
endforeach()
# What HEPCadConfig.cmake needs to know of this build.
if(HEPCAD_WITH_EMBREE)
  set(HEPCAD_CONFIG_EMBREE ${HEPCAD_EMBREE_SOURCE})
else()
  set(HEPCAD_CONFIG_EMBREE "")
endif()
configure_package_config_file(cmake/HEPCadConfig.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/HEPCadConfig.cmake
  INSTALL_DESTINATION ${HEPCAD_INSTALL_CMAKEDIR}
  PATH_VARS CMAKE_INSTALL_LIBDIR CMAKE_INSTALL_INCLUDEDIR CMAKE_INSTALL_BINDIR)
# 0.x makes no promise across minor versions.
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/HEPCadConfigVersion.cmake COMPATIBILITY SameMinorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/HEPCadConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/HEPCadConfigVersion.cmake
        DESTINATION ${HEPCAD_INSTALL_CMAKEDIR})
