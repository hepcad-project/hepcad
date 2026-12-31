#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Configure, build and test in $HEPCAD_TOP/build. Extra arguments go to ctest, $HEPCAD_CMAKE_ARGS to cmake.
set -eo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
source "$here/scripts/env.sh"
cmake -S "$here" -B "$HEPCAD_TOP/build" -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_INSTALL_PREFIX="$HEPCAD_TOP/install" $HEPCAD_CMAKE_ARGS >"$HEPCAD_TOP/build-configure.log" 2>&1 || { tail -40 "$HEPCAD_TOP/build-configure.log"; exit 1; }
ninja -C "$HEPCAD_TOP/build" 2>&1 | tail -${BUILD_TAIL:-40}
cd "$HEPCAD_TOP/build" && ctest --output-on-failure -j 16 "$@" 2>&1 | tail -${TEST_TAIL:-60}
