# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Appends the old class names of tgeo/src/OldNames.cxx to a rootmap, once: cmake -DSOURCE=... -DROOTMAP=... -P this file.
file(STRINGS ${SOURCE} calls REGEX "AddClassAlternate\\(")
file(READ ${ROOTMAP} map)
set(lines "")
foreach(call IN LISTS calls)
  string(REGEX REPLACE ".*AddClassAlternate\\(\"[^\"]+\", \"([^\"]+)\"\\).*" "\\1" old "${call}")
  if(NOT map MATCHES "\nclass ${old}\n")
    string(APPEND lines "class ${old}\n")
  endif()
endforeach()
if(lines)
  file(APPEND ${ROOTMAP} "# the names before the rename to HEPCad (tgeo/src/OldNames.cxx)\n${lines}")
endif()
