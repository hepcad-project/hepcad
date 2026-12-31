# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# The converter as the Python package hepcad in <prefix>/python, with the commands hepcad-convert and hepcad-export,
# which converter/pyproject.toml also declares. It loads the TGeo library of this installation, or, configured alone
# (cmake -S converter), that of $HEPCAD_ROOT.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  cmake_minimum_required(VERSION 3.20)
  file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/hepcad/VERSION HEPCAD_VERSION LIMIT_COUNT 1)
  project(hepcad-convert VERSION ${HEPCAD_VERSION} LANGUAGES NONE)
  set(CMAKE_INSTALL_BINDIR bin)
  set(CMAKE_INSTALL_FULL_BINDIR ${CMAKE_INSTALL_PREFIX}/bin)
endif()
set(HEPCAD_INSTALL_PYTHONDIR python)
install(DIRECTORY hepcad DESTINATION ${HEPCAD_INSTALL_PYTHONDIR} PATTERN __pycache__ EXCLUDE
        PATTERN compile.sh EXCLUDE PATTERN nist_export_all.cxx EXCLUDE)
file(RELATIVE_PATH RELATIVE_PYTHONDIR ${CMAKE_INSTALL_FULL_BINDIR} ${CMAKE_INSTALL_PREFIX}/${HEPCAD_INSTALL_PYTHONDIR})
foreach(MODULE convert export)
  set(COMMAND hepcad-${MODULE})
  configure_file(hepcad-command.in ${CMAKE_CURRENT_BINARY_DIR}/${COMMAND} @ONLY)
  install(PROGRAMS ${CMAKE_CURRENT_BINARY_DIR}/${COMMAND} DESTINATION ${CMAKE_INSTALL_BINDIR})
endforeach()
