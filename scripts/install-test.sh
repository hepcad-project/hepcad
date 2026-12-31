#!/bin/bash

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# The install test: a copy of an installed HEPCad, moved to <work>/prefix, is used by the project test/install and read
# by plain ROOT and by ddsim, with this source tree, the install and each further folder masked by an empty one:
#   scripts/install-test.sh <install prefix> <new work folder> <converted pipe> [folder to mask ...]
# Give the build folder as a mask when it is not inside this source tree: else cling finds the headers there and the
# test proves less. Run it in the environment the install was built in (ROOT, Geant4, DD4hep). Masking needs a private
# mount namespace, as root or with unprivileged user namespaces; HEPCAD_INSTALL_TEST_NO_MASK=1 runs without it.
# ROOT_INCLUDE_PATH is set to <work>/prefix/include, as every relocated install needs. HEPCAD_INSTALL_TEST_JOBS sets
# the build's jobs (8). Exits 0 when every check passes, 1 when one fails, 2 when the test cannot run.
set -euo pipefail

if [ "${1:-}" = "--masked" ]; then
  # inside the mount namespace: mask, then test
  work=$2
  shift 2
  for folder in "$@"; do
    mount -t tmpfs none "$folder"
    echo "masked $folder"
  done
  exec "$work/run-checks.sh" "$work" masked
fi

if [ $# -lt 3 ]; then
  sed -n '6,13p' "${BASH_SOURCE[0]}" >&2
  exit 2
fi
prefix=$(readlink -f "$1")
work=$(readlink -m "$2")
pipe=$(readlink -f "$3")
shift 3
src=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
if [ -e "$work" ]; then
  echo "install-test: $work exists; give a new folder" >&2
  exit 2
fi
masks=("$src" "$prefix")
for folder in "$@"; do
  if [ ! -d "$folder" ] || [ "$(readlink -f "$folder")" = / ]; then
    echo "install-test: the mask $folder is not a folder that can be masked" >&2
    exit 2
  fi
  masks+=("$(readlink -f "$folder")")
done
for folder in "${masks[@]}"; do
  case "$work/" in "$folder"/*)
    echo "install-test: $work is inside $folder, which is masked" >&2
    exit 2;;
  esac
done
if [ -z "$(find "$prefix" -name libHEPCadTGeo.so -print -quit)" ]; then
  echo "install-test: $prefix holds no libHEPCadTGeo.so" >&2
  exit 2
fi
if [ "${HEPCAD_INSTALL_TEST_NO_MASK:-0}" != 1 ]; then
  unshare_options=-m
  [ "$(id -u)" = 0 ] || unshare_options=-rm
  if ! unshare $unshare_options true 2> /dev/null; then
    echo "install-test: no private mount namespace here (unshare $unshare_options); HEPCAD_INSTALL_TEST_NO_MASK=1" \
         "runs the test without masking" >&2
    exit 2
  fi
fi

# everything the checks read is copied before the masking
mkdir -p "$work"
cp -a "$prefix" "$work/prefix"
cp -a "$src/test/install" "$work/project"
cp -a "$pipe" "$work/pipe"
cp "$src/tgeo/test/readOldNames.C" "$src/tgeo/test/data/old-names.root" "$work/"
cat > "$work/run-checks.sh" <<'CHECKS'
#!/bin/bash
# The checks of scripts/install-test.sh on <work>: run-checks.sh <work> [masked].
set -uo pipefail
work=$1
masked=${2:-}
cd "$work"
libdir=$(dirname "$(find prefix -name libHEPCadTGeo.so -print -quit)")
outside=${ROOT_INCLUDE_PATH-}
export ROOT_INCLUDE_PATH=$work/prefix/include${ROOT_INCLUDE_PATH:+:$ROOT_INCLUDE_PATH}
export LD_LIBRARY_PATH=$work/$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
failures=0
step() {
  local name=$1
  shift
  if "$@" > "$work/$name.log" 2>&1; then
    echo "$name: ok"
  else
    echo "$name: FAILED (log $work/$name.log)"
    failures=$((failures + 1))
  fi
}
step configure cmake -S project -B build -DCMAKE_PREFIX_PATH="$work/prefix" -DPIPE="$work/pipe"
step build cmake --build build -j "${HEPCAD_INSTALL_TEST_JOBS:-8}"
step ctest ctest --test-dir build --output-on-failure
expected=$'mesh: hepcad::HEPCadTessellated\nsurface: hepcad::HEPCadSurfaceSolid\nflat: hepcad::HEPCadFlatCSG\nassembly: hepcad::HEPCadAssembly'
# plain ROOT reads a file with the old class names: the rootmap loads the library, cling finds the headers
oldNames() {
  local out
  out=$(root -l -b -q 'readOldNames.C("old-names.root")' 2>&1)
  echo "$out"
  ! grep -q 'Warning\|Error' <<< "$out" && [ "$(grep -E '^(mesh|surface|flat|assembly): ' <<< "$out")" = "$expected" ]
}
step old-names oldNames
# without our include folder cling must fail to find the headers, else the build's headers are still in reach
headersOutOfReach() {
  local out
  out=$(ROOT_INCLUDE_PATH=$outside root -l -b -q 'readOldNames.C("old-names.root")' 2>&1)
  echo "$out"
  grep -q 'Error' <<< "$out" || { echo "the headers of the build are in reach: mask the build folder"; false; }
}
[ "$masked" = masked ] && step headers-out-of-reach headersOutOfReach
# cling interprets code that names our classes
interpret() {
  local out
  out=$(root -l -b -q -e 'gSystem->Load("libHEPCadTGeo"); hepcad::HEPCadTessellated t("x"); std::cout << "class " << t.ClassName() << std::endl;' 2>&1)
  echo "$out"
  ! grep -q 'Warning\|Error' <<< "$out" && grep -q 'class hepcad::HEPCadTessellated' <<< "$out"
}
step interpret interpret
# ddsim loads the DD4hep plugin and its Geant4 action from the moved install, with only the stack's setup and the
# variables of the README; the plugin finds Geant4 and the libraries it links through its RPATH. The pipe's exact
# solid converts only through hepcad_ddsim's construction action, so the run also shows that the action loads.
ddsimLoad() {
  local out
  printf 'import hepcad_ddsim\nhepcad_ddsim.install()\n' > steer.py
  out=$(PYTHONPATH=$work/prefix/python${PYTHONPATH:+:$PYTHONPATH} timeout 600 ddsim --steeringFile steer.py \
        --compactFile build/pipe.xml --runType batch -N 1 --enableGun --gun.particle geantino --gun.energy '1*GeV' \
        --part.userParticleHandler= --outputConfig.forceDD4HEP --outputFile ddsim.root 2>&1)
  local status=$?
  echo "$out"
  [ $status -eq 0 ] && grep -q 'Converted subdetector:Pipe of type HEPCAD_Import' <<< "$out" \
    && grep -q 'Finished run 0 after 1 events' <<< "$out"
}
step ddsim ddsimLoad
echo "install-test: $failures failures"
[ $failures -eq 0 ]
CHECKS
chmod +x "$work/run-checks.sh"

if [ "${HEPCAD_INSTALL_TEST_NO_MASK:-0}" = 1 ]; then
  echo "install-test: not masked"
  exec "$work/run-checks.sh" "$work"
fi
# a copy of this script runs in the namespace, since the source tree is masked there; mounts made later outside, such
# as CVMFS's, still show inside
cp "${BASH_SOURCE[0]}" "$work/install-test.sh"
exec unshare $unshare_options --propagation slave "$work/install-test.sh" --masked "$work" "${masks[@]}"
