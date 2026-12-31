#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Make the example pipe and convert it twice: as it is ("open"), and with the space inside it as vacuum ("closed").
# Usage: convert.sh <output folder>   (the converter environment is set up here)
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
source "$repo/scripts/env-converter.sh"
out=$1
mkdir -p "$out/open" "$out/closed"
python3 "$here/make_pipe.py" "$out/pipe.step" >"$out/make_pipe.log" 2>&1
common=(--csg auto --exact-surfaces auto --mesh -o geom.C --materials-csv "$here/materials.csv"
        --g4-nist-json "$repo/converter/hepcad/data/g4_nist_database/G4_NIST_DB.json")
"$repo/converter/hepcad-convert" "$out/pipe.step" --output-folder "$out/open" "${common[@]}" >"$out/open/convert.log" 2>&1
"$repo/converter/hepcad-convert" "$out/pipe.step" --output-folder "$out/closed" "${common[@]}" \
  --close-interior BeamPipe=G4_Galactic >"$out/closed/convert.log" 2>&1
grep -h "Interior\|tiers:" "$out"/*/convert.log
