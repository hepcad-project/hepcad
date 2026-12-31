# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Source this to get the pinned Key4hep release the library is built against.
# Key4hep's setup refuses to run twice in one shell, which would stop a script that runs with "set -e".
if [ -z "$KEY4HEP_STACK" ]; then
  source /cvmfs/sw.hsf.org/key4hep/setup.sh -r 2026-04-08 >/dev/null
fi
# The top folder holds this checkout, whatever its name, and its build/; by default it is this checkout's parent,
# never another build's. Scripts that silence this file's output rely on that default, since they do not see the
# warning below.
hepcad_checkout=$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")/.." 2>/dev/null && pwd) || hepcad_checkout=
if [ ! -f "$hepcad_checkout/scripts/env.sh" ]; then
  # sourced from a shell that does not say where this file is: HEPCAD_TOP must hold one checkout
  hepcad_checkout=
  if [ -n "${HEPCAD_TOP:-}" ] && [ -d "$HEPCAD_TOP" ]; then
    # one physical checkout, however many links name it
    hepcad_checkout=$(find -L "$HEPCAD_TOP" -mindepth 3 -maxdepth 3 -path "*/scripts/env.sh" \
      -exec sh -c 'cd "$(dirname "$1")/.." && pwd -P' sh {} \; 2>/dev/null | sort -u)
    case $hepcad_checkout in *$'\n'*) hepcad_checkout= ;; esac
  fi
  if [ -z "$hepcad_checkout" ]; then
    echo "env.sh: set HEPCAD_TOP to the folder that holds one checkout and its build" >&2
    unset hepcad_checkout
    return 1
  fi
elif [ -z "${HEPCAD_TOP:-}" ]; then
  HEPCAD_TOP=$(dirname "$hepcad_checkout")
else
  # HEPCAD_TOP must hold this checkout, under any name or through a link
  hepcad_physical=$(cd "$hepcad_checkout" && pwd -P)
  hepcad_held=
  # find, not a glob, which stops a sourced file in zsh when nothing matches
  while IFS= read -r hepcad_entry; do
    if [ "$(cd "$hepcad_entry" 2>/dev/null && pwd -P)" = "$hepcad_physical" ]; then
      hepcad_held=1
      break
    fi
  done < <(find -H "$HEPCAD_TOP" -mindepth 1 -maxdepth 1 2>/dev/null)
  [ -n "$hepcad_held" ] || echo "env.sh: warning: HEPCAD_TOP=$HEPCAD_TOP does not hold this checkout, $hepcad_checkout" >&2
  unset hepcad_physical hepcad_held hepcad_entry
fi
export HEPCAD_TOP
export LD_LIBRARY_PATH=$HEPCAD_TOP/build/lib:$LD_LIBRARY_PATH
export ROOT_INCLUDE_PATH=$hepcad_checkout/tgeo/include:$ROOT_INCLUDE_PATH
export HEPCAD_TEST_DATA=${HEPCAD_TEST_DATA:-$HEPCAD_TOP/data}
# The DD4hep plugin: its component list sits next to the build's dd4hep folder, and ddsim imports the steering helper.
export LD_LIBRARY_PATH=$HEPCAD_TOP/build/dd4hep:$LD_LIBRARY_PATH
export PYTHONPATH=$hepcad_checkout/dd4hep/python:$PYTHONPATH
# The Gaudi component, when built: its component list and configurables sit in the build folder.
export LD_LIBRARY_PATH=$HEPCAD_TOP/build:$LD_LIBRARY_PATH
export PYTHONPATH=$HEPCAD_TOP/build/gaudi/genConfDir:$PYTHONPATH
unset hepcad_checkout
