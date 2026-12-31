#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Summarise the tracker hits of a ddsim or k4run output file: how many, and at which radius.

Usage: hits.py <file.edm4hep.root> [<out.json>]
"""
import json
import math
import sys

from podio.root_io import Reader


def summarise(path):
  summary = {}
  events = 0
  for frame in Reader(path).get("events"):
    events += 1
    for name in frame.getAvailableCollections():
      collection = frame.get(name)
      if collection.getValueTypeName() != "edm4hep::SimTrackerHit":
        continue
      entry = summary.setdefault(name, {"hits": 0, "per_event": [], "radii_cm": []})
      entry["per_event"].append(len(collection))
      for hit in collection:
        position = hit.getPosition()
        entry["radii_cm"].append(math.hypot(position.x, position.y) / 10.)
      entry["hits"] += len(collection)
  for entry in summary.values():
    radii = sorted(entry.pop("radii_cm"))
    entry["r_min_cm"] = radii[0] if radii else None
    entry["r_max_cm"] = radii[-1] if radii else None
    # Hits per radial band of 1 mm, so that the layers show as separate lines.
    bands = {}
    for radius in radii:
      key = round(radius, 1)
      bands[key] = bands.get(key, 0) + 1
    entry["hits_per_mm_band"] = {f"{key:.1f}": bands[key] for key in sorted(bands)}
  return {"file": path, "events": events, "collections": summary}


if __name__ == "__main__":
  result = summarise(sys.argv[1])
  for name, entry in result["collections"].items():
    print(f"{name}: {entry['hits']} hits in {result['events']} events, r = {entry['r_min_cm']:.2f} - {entry['r_max_cm']:.2f} cm"
          if entry["hits"] else f"{name}: no hits")
  if len(sys.argv) > 2:
    with open(sys.argv[2], "w") as handle:
      json.dump(result, handle, indent=1)
