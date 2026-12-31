# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# A Geant4 multithreaded run of the example geometry, to compare per-event results across thread counts.
add_executable(hepcad-g4mt g4mt.cpp)
target_link_libraries(hepcad-g4mt PRIVATE HEPCadDD4hep)
