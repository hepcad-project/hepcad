#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Make the example bracket assembly and convert it, as the tests read it from $HEPCAD_TEST_DATA/brackets.
# Usage: convert.sh <output folder>   (the converter environment is set up here)
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
source "$repo/scripts/env-converter.sh"
out=$1
mkdir -p "$out"
python3 "$here/make_brackets.py" "$out/brackets.step" >"$out/make_brackets.log" 2>&1
"$repo/converter/hepcad-convert" "$out/brackets.step" --output-folder "$out" --csg auto --exact-surfaces auto \
  --mesh -o geom.C >"$out/convert.log" 2>&1
grep -h "tiers:\|Placement check" "$out/convert.log"
