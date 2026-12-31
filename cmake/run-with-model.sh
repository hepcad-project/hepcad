#!/bin/sh

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Runs a test that needs a file of the private test models: run-with-model.sh <file> <command...>.
# Exits with 77 (skipped) when $HEPCAD_TEST_MODELS is unset, and fails when it is set but has no <file>.
file=$1
shift
if [ -z "$HEPCAD_TEST_MODELS" ]; then
  echo "skipped: needs \$HEPCAD_TEST_MODELS/$file"
  exit 77
fi
if [ ! -e "$HEPCAD_TEST_MODELS/$file" ]; then
  echo "failed: \$HEPCAD_TEST_MODELS is set but has no $file"
  exit 1
fi
exec "$@"
