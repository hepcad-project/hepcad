#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Run the stage 0 gate over every converted folder below a directory, one process per folder.
# Usage: run-gate.sh <dir with converted folders> <output dir> [rays]
set -eo pipefail
source "$(cd "$(dirname "$0")" && pwd)/env.sh"
dbroot=$1; out=$2; rays=${3:-1000000}
mkdir -p "$out"
for db in "$dbroot"/*/; do
  name=$(basename "$db")
  "$HEPCAD_TOP/build/bin/hepcad-g4-gate" --db "$db" --rays "$rays" --out "$out/$name.json" >"$out/$name.log" 2>&1 &
done
wait
grep -h "^gate:" "$out"/*.log
touch "$out/DONE"
