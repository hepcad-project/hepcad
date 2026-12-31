#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Gaudi test: simulate the example bracket assembly with k4run and require hits in its plate.
# Usage: run_brackets.sh <run folder>; exits with 77 (skipped) when $HEPCAD_TEST_DATA has no brackets scene.
set -o pipefail
here=$(cd "$(dirname "$0")" && pwd)
[ -f "$HEPCAD_TEST_DATA/brackets/scene.json" ] || { echo "no $HEPCAD_TEST_DATA/brackets/scene.json: skipped"; exit 77; }
mkdir -p "$1" && cd "$1" || exit 1
sed -e "s|@DATA@|$HEPCAD_TEST_DATA|g" "$here/brackets.xml.in" >brackets.xml
# DD4hep aborts when a plugin throws, so the log and the hits decide, not the exit code alone.
k4run "$here/k4run_brackets.py" --compact brackets.xml --output sim.edm4hep.root >k4run.log 2>&1 || { tail -40 k4run.log; exit 1; }
grep -q "Application Manager Terminated successfully" k4run.log || { tail -40 k4run.log; exit 1; }
python3 "$here/hits.py" sim.edm4hep.root hits.json | tee hits.txt
grep -Eq "^CADHits: [1-9][0-9]* hits" hits.txt
