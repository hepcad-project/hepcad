#!/bin/sh
# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

# Fails if a library calls one of its own hepcad:: functions through the PLT, where a user's copy could take its place:
# check-own-calls.sh <library>...
command -v readelf > /dev/null || { echo "skipped: no readelf"; exit 77; }
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
status=0
for library in "$@"; do
  if [ ! -f "$library" ]; then
    echo "$library: no such library"
    status=1
    continue
  fi
  readelf -W --dyn-syms "$library" | awk '$7 != "UND" && $8 ~ /^_ZN6hepcad/ {sub(/@.*/, "", $8); print $8}' | sort -u > "$work/defined"
  readelf -W -r "$library" | awk '/JUMP_SLOT/ && $5 ~ /^_ZN6hepcad/ {sub(/@.*/, "", $5); print $5}' | sort -u > "$work/called"
  own=$(comm -12 "$work/defined" "$work/called" | wc -l)
  echo "$(basename "$library"): $own of its own hepcad:: functions called through the PLT"
  [ "$own" -eq 0 ] || status=1
done
exit $status
