#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Load the converted pipe in DD4hep, open and closed, and check what is where and that Geant4 and TGeo agree.
# Usage: check.sh <folder with open/ and closed/> <work folder> <path to hepcad-dd4hep-scan>
# Exit code 77 means the converted pipe is not there.
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
data=$1; work=$2; scan=$3
[ -f "$data/open/scene.json" ] && [ -f "$data/closed/scene.json" ] || { echo "no converted pipe in $data"; exit 77; }
for variant in open closed; do
  mkdir -p "$work/$variant"
  sed "s|@DATA@|$(cd "$data/$variant" && pwd)|" "$here/pipe.xml.in" >"$work/$variant/pipe.xml"
  # on the axis twice, in the wall, in a bolt hole of the flange, outside
  "$scan" --compact "$work/$variant/pipe.xml" --rays 50000 --eta-max 3 --locate 0 0 0 --locate 0 0 250 \
    --locate 21 0 -200 --locate 0 58 295 --locate 100 0 0 --out "$work/$variant/scan.json" >"$work/$variant/scan.log" 2>&1 ||
    { tail -20 "$work/$variant/scan.log"; exit 1; }
done
python3 - "$work" <<'PY'
import json, sys
work = sys.argv[1]
expected = {"open": ["Air", "Air", "Aluminium", "Air", "Air"], "closed": ["Vacuum", "Vacuum", "Aluminium", "Air", "Air"]}
failures = 0
for variant, materials in expected.items():
    report = json.load(open(f"{work}/{variant}/scan.json"))
    for point, material in zip(report["located"], materials):
        for navigator in ("geant4", "tgeo"):
            if point[f"{navigator}_material"] != material:
                print(f"{variant}: {navigator} finds {point[navigator + '_material']} at {point['point_mm']}, expected {material}")
                failures += 1
    for key in ("path_mismatch_rays", "geant4_stuck_rays", "tgeo_unbounded_rays"):
        if report[key] != 0:
            print(f"{variant}: {key} = {report[key]}")
            failures += 1
    print(f"{variant}: x/X0 {report['mean_x_over_x0_geant4']:.6f} (Geant4) {report['mean_x_over_x0_tgeo']:.6f} (TGeo), "
          f"largest path difference {report['largest_path_difference_mm']:.2g} mm")
sys.exit(1 if failures else 0)
PY
