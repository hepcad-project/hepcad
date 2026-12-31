#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# The multithreaded gate: the same events with 1, 4 and 16 threads and the BVH navigation of the world, for the exact,
# hybrid, mesh and auto variants, with 2 GeV pi+ and charged geantinos; and one run with Geant4's voxel navigation.
# Usage: g4mt-gate.sh <compact template> <converted folder> <output folder> [events] [parallel jobs]
#   The template's @DATA@ becomes the converted folder and @SCENE_OPTIONS@ the variant's scene options, as in
#   brackets.xml.in for the bracket assembly of examples/models. The folder needs the hybrid solids of
#   hepcad-hybrid-prepare (convert with --hybrid-mesh); a part without one runs its exact solid, listed in gate.txt.
#   $HEPCAD_G4MT_THREADS overrides the thread counts ("1 4 16"), $HEPCAD_G4MT the application. The script does not
#   pin cores; on a shared host, run it under taskset.
# Writes <output>/<variant>/<particle>/{bvh-t<N>,voxel-t4}.{txt,log} and <output>/gate.txt.
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
[ -f "$1" ] && [ -d "$2" ] && [ -n "$3" ] || { sed -n '6,15p' "$0"; exit 2; }
find "$2" -name 'hybrid_*.bin' | grep -q . || { echo "no hybrid_*.bin in $2: run hepcad-hybrid-prepare on it"; exit 2; }
source "$here/../../scripts/env.sh"
template=$1; data=$(cd "$2" && pwd); out=$3; events=${4:-2000}; jobs=${5:-4}
[ "$jobs" -ge 1 ] || { echo "parallel jobs must be at least 1"; exit 2; }
read -ra threads <<<"${HEPCAD_G4MT_THREADS:-1 4 16}"
app=${HEPCAD_G4MT:-$HEPCAD_TOP/build/bin/hepcad-g4mt}
mkdir -p "$out"; out=$(cd "$out" && pwd)
declare -A options=([mesh]='mesh="own" mesh_only="true"' [exact]='solid="exact"' [hybrid]='solid="hybrid"' [auto]='solid="auto"')
particles=(pi+ chargedgeantino)
one() { # variant particle navigation threads
  local dir=$out/$1/$2 name=$3-t$4; mkdir -p "$dir"
  local nav=world; [ "$3" = voxel ] && nav=none
  if timeout 7200 "$app" --compact "$out/$1/geometry.xml" --out "$dir/$name.txt" --events "$events" --threads "$4" \
       --particle "$2" --momentum 2 --multiplicity 10 --eta-max 1 --seed 4711 --nav $nav >"$dir/$name.log" 2>&1; then
    echo "$1 $2 $name done"
  else
    echo "$1 $2 $name FAILED (exit $?, see $dir/$name.log)"
  fi
}
for variant in exact hybrid mesh auto; do
  mkdir -p "$out/$variant"
  sed -e "s|@DATA@|$data|g" -e "s|@SCENE_OPTIONS@|${options[$variant]}|g" "$template" >"$out/$variant/geometry.xml"
  for particle in "${particles[@]}"; do
    for t in "${threads[@]}"; do
      one $variant $particle bvh $t &
      while [ "$(jobs -rp | wc -l)" -ge "$jobs" ]; do wait -n; done
    done
    one $variant $particle voxel 4 &
    while [ "$(jobs -rp | wc -l)" -ge "$jobs" ]; do wait -n; done
  done
done
wait
set +e
python3 "$here/g4mt-compare.py" "$out" | tee "$out/gate.txt"
status=${PIPESTATUS[0]}
# the parts of the hybrid variant that ran their exact solid instead
grep -ho "no hybrid for '[^']*'" "$out"/hybrid/*/*.log 2>/dev/null | sort -u | sed 's/^/hybrid variant: /' | tee -a "$out/gate.txt"
exit "$status"
