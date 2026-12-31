# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Source this to run the converter from an aliBuild stack: it loads that stack's packages with alienv.
# ALIBUILD_WORK_DIR names the stack, as alienv takes it (default: alienv's own, sw below the current folder), and
# HEPCAD_CONVERTER_PACKAGES the packages to load (default: hepcad-convert/latest). A converter that is already set up,
# by alienv enter hepcad-convert/... or by a pip install, needs none of this.
# It is a different environment from scripts/env.sh; do not source both in one shell.
if command -v alienv >/dev/null 2>&1; then
  if hepcad_env=$(alienv ${ALIBUILD_WORK_DIR:+-w "$ALIBUILD_WORK_DIR"} --no-refresh printenv \
      "${HEPCAD_CONVERTER_PACKAGES:-hepcad-convert/latest}"); then
    eval "$hepcad_env"
  else
    echo "env-converter.sh: alienv could not load ${HEPCAD_CONVERTER_PACKAGES:-hepcad-convert/latest}" >&2
  fi
  unset hepcad_env
elif ! command -v hepcad-convert >/dev/null 2>&1; then
  echo "env-converter.sh: no alienv and no hepcad-convert on PATH; use alienv enter hepcad-convert/<version>, or pip" >&2
fi
# The converter loads the TGeo library of the HEPCad installation at $HEPCAD_ROOT, built in this environment.
if [ -n "${HEPCAD_ROOT:-}" ]; then
  for hepcad_lib in "$HEPCAD_ROOT/lib" "$HEPCAD_ROOT/lib64"; do
    if [ -d "$hepcad_lib" ]; then
      export LD_LIBRARY_PATH=$hepcad_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
    fi
  done
  unset hepcad_lib
fi
