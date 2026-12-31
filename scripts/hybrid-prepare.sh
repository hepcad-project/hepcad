#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Run hepcad-hybrid-prepare with the arguments given, in the Key4hep environment of env.sh, from an empty environment.
# The tool is that of $HEPCAD_TOP/build when HEPCAD_TOP holds this checkout, else that of the build beside this
# checkout; the build must be of this checkout. Exit 127 without such a tool.
checkout=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
# the build is beside the checkout as reached, which through a link is not beside its target
top=$(dirname "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)")
# HEPCAD_TOP holds this checkout under any name or through a link
for entry in ${HEPCAD_TOP:+"$HEPCAD_TOP"/*/}; do
  if [ "$(cd "$entry" 2>/dev/null && pwd -P)" = "$checkout" ]; then
    top=$HEPCAD_TOP
    break
  fi
done
tool=$top/build/bin/hepcad-hybrid-prepare
source=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$top/build/CMakeCache.txt" 2>/dev/null)
if [ ! -x "$tool" ] || [ "$(cd "$source" 2>/dev/null && pwd -P)" != "$checkout" ]; then
  echo "hybrid-prepare.sh: $top/build holds no hepcad-hybrid-prepare built from $checkout; build it, set HEPCAD_TOP" \
       "to the folder that holds this checkout and its build" >&2
  exit 127
fi
exec env -i HOME="$HOME" USER="${USER:-}" PATH=/usr/bin:/bin HEPCAD_TOP="$top" bash -c '
  source "$0" >/dev/null 2>&1 || { echo "hybrid-prepare.sh: $0 failed" >&2; exit 126; }
  exec "$@"' "$checkout/scripts/env.sh" "$tool" "$@"
