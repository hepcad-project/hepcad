#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Summarise the JSON files that hepcad-g4-gate wrote into one folder.

Usage: gate-summary.py <folder> [--details]
"""
import glob
import json
import os
import sys


def main():
  folder = sys.argv[1]
  details = "--details" in sys.argv
  totals = {kind: {"PASS": 0, "FAIL": 0, "DEFECT": 0, "rays": 0, "stuck": 0, "zero": 0, "tgeo_unbounded": 0,
                   "mismatch": 0, "g4_ns": 0.0, "tgeo_ns": 0.0} for kind in ("surface", "mesh")}
  failing = []
  for path in sorted(glob.glob(os.path.join(folder, "*.json"))):
    model = os.path.basename(path)[:-5]
    for part in json.load(open(path))["parts"]:
      for kind in ("surface", "mesh"):
        entry = part.get(kind)
        if not entry or not entry.get("loaded"):
          continue
        total = totals[kind]
        total[entry["verdict"]] += 1
        if entry["verdict"] == "DEFECT":
          continue
        total["rays"] += entry["rays"]
        total["stuck"] += entry["g4_stuck_rays"]
        total["zero"] += entry["g4_zero_steps"]
        total["tgeo_unbounded"] += entry["tgeo_unbounded_rays"]
        total["mismatch"] += entry["path_mismatch_rays"]
        total["g4_ns"] += entry["g4_ns_per_ray"] * entry["rays"]
        total["tgeo_ns"] += entry["tgeo_ns_per_ray"] * entry["rays"]
        if entry["verdict"] == "FAIL":
          failing.append((model, part["name"], kind, entry))
  for kind, total in totals.items():
    rays = max(total["rays"], 1)
    print(f"{kind}: {total['PASS']} pass, {total['FAIL']} fail, {total['DEFECT']} defective input; "
          f"{total['rays']} rays, stuck {total['stuck']}, zero steps {total['zero']}, "
          f"TGeo unbounded {total['tgeo_unbounded']}, path mismatches {total['mismatch']}; "
          f"G4 {total['g4_ns'] / rays:.0f} ns/ray, TGeo {total['tgeo_ns'] / rays:.0f} ns/ray")
  for model, name, kind, entry in failing:
    print(f"FAIL {model} {kind} {name}: mismatches {entry['path_mismatch_rays']}, largest "
          f"{entry['largest_path_difference_mm']:.3g} mm, stuck {entry['g4_stuck_rays']}, endless {entry['g4_endless_rays']}")
    if details:
      for ray in entry.get("mismatches", []):
        if ray["tgeo_path_mm"] < 1e20:
          print("   ", json.dumps(ray))


if __name__ == "__main__":
  main()
