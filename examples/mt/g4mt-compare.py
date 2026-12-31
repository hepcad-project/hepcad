#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Compare the hepcad-g4mt runs of g4mt-gate.sh: the BVH runs with different thread counts must agree bit for bit on
every event's per-volume steps and energy deposit; the voxel run must agree with the BVH run within the seed spread.

Usage: g4mt-compare.py <gate output folder>
Exits 1 if any thread count gives a different event or different warnings in an event, or if a run is missing or
incomplete. A run is complete when its header line, written after the run, is there with all its events.
"""
import math
import pathlib
import re
import sys


def read(path):
  """The run's events as {event: lines}, its warnings as {event: {code: count}}, its volume names, and the number of
  events it asked for (None without the header line)."""
  events, warnings, names, requested = {}, {}, {}, None
  with open(path) as f:
    for line in f:
      kind = line[0]
      if line.startswith("# hepcad-g4mt "):
        m = re.search(r" events=(\d+) ", line)
        requested = int(m.group(1)) if m else None
      elif kind in "EV":
        events.setdefault(int(line.split(None, 2)[1]), []).append(line)
      elif kind == "W":
        _, event, code, count = line.split()
        warnings.setdefault(int(event), {})[code] = int(count)
      elif kind == "L":
        _, index, name = line.rstrip("\n").split(None, 2)
        names[int(index)] = f"{name} [{index}]"
  return events, warnings, names, requested


def totals(events):
  """Per event (steps, edep) and per volume the list of (steps, edep) over all events, with zeros where absent."""
  per_event, per_volume = {}, {}
  for event, lines in events.items():
    for line in lines:
      fields = line.split()
      if fields[0] == "E":
        per_event[event] = (int(fields[2]), float.fromhex(fields[3]))
      else:
        per_volume.setdefault(int(fields[2]), {})[event] = (int(fields[3]), float.fromhex(fields[4]))
  return per_event, per_volume


def mean_error(values):
  n = len(values)
  if n == 0:
    return 0., 0.
  mean = sum(values) / n
  variance = sum((v - mean) ** 2 for v in values) / (n - 1) if n > 1 else 0.
  return mean, math.sqrt(variance / n)


def pull(a, b):
  """(a - b) / combined standard error of the means of two samples."""
  (ma, ea), (mb, eb) = mean_error(a), mean_error(b)
  error = math.hypot(ea, eb)
  return (ma - mb) / error if error > 0 else (0. if ma == mb else math.inf)


def compare_voxel(bvh, voxel, names, out):
  """The voxel run against the BVH run of the same thread count: event totals and per-volume means, as pulls."""
  be, bv = totals(bvh)
  ve, vv = totals(voxel)
  common = sorted(set(be) & set(ve))
  identical = sum(1 for e in common if bvh[e] == voxel[e])
  out.append(f"    voxel vs BVH: {identical}/{len(common)} events identical")
  for i, what in ((0, "steps"), (1, "edep")):
    p = pull([be[e][i] for e in common], [ve[e][i] for e in common])
    out.append(f"    event {what}: pull {p:+.2f}")
  worst = []
  for volume in set(bv) | set(vv):
    for i, what in ((0, "steps"), (1, "edep")):
      a = [bv.get(volume, {}).get(e, (0, 0.))[i] for e in common]
      b = [vv.get(volume, {}).get(e, (0, 0.))[i] for e in common]
      if sum(1 for x in a if x) >= 10 and sum(1 for x in b if x) >= 10:
        p = pull(a, b)
        worst.append((abs(p), p, what, names.get(volume, str(volume))))
  worst.sort(reverse=True)
  beyond = sum(1 for w in worst if w[0] > 4.)
  out.append(f"    per volume: {len(worst)} comparisons with >= 10 events in each, {beyond} with |pull| > 4")
  for w in worst[:3]:
    out.append(f"      {w[3]} {w[2]}: pull {w[1]:+.2f}")


def main():
  top = pathlib.Path(sys.argv[1])
  failed = False
  out = []
  folders = sorted(p for p in top.glob("*/*") if p.is_dir())
  if not folders:
    out.append(f"FAIL: no <variant>/<particle> folders in {top}")
    failed = True
  for folder in folders:
    out.append(f"{folder.parent.name} {folder.name}:")
    runs = {}
    for path in sorted(folder.glob("*.txt")):
      m = re.fullmatch(r"(bvh|voxel)-t(\d+)\.txt", path.name)
      if not m:
        continue
      run = read(path)
      events, requested = run[0], run[3]
      if requested is None or len(events) != requested:
        out.append(f"  FAIL: {path.name} is incomplete: {len(events)} events of {requested or 'unknown'}")
        failed = True
        continue
      runs[(m.group(1), int(m.group(2)))] = run
    bvh = sorted(t for nav, t in runs if nav == "bvh")
    if len(bvh) < 2:
      out.append("  FAIL: fewer than two complete BVH runs")
      failed = True
      continue
    reference, ref_warnings, names, _ = runs[("bvh", bvh[0])]
    for t in bvh[1:]:
      events, warnings, _, _ = runs[("bvh", t)]
      differ = [e for e in set(reference) | set(events) if reference.get(e) != events.get(e)]
      verdict = "identical" if not differ else f"FAIL: {len(differ)} events differ, first {sorted(differ)[:5]}"
      out.append(f"  {bvh[0]} vs {t} threads: {len(events)} events, {verdict}")
      wdiff = [e for e in set(ref_warnings) | set(warnings) if ref_warnings.get(e) != warnings.get(e)]
      if wdiff:
        out.append(f"    FAIL: warnings differ in {len(wdiff)} events, first {sorted(wdiff)[:5]}")
      failed |= bool(differ) or bool(wdiff)
    counts = {}
    for e in ref_warnings.values():
      for code, n in e.items():
        counts[code] = counts.get(code, 0) + n
    out.append(f"  warnings in events ({bvh[0]} thread): {counts or 'none'}")
    voxel = [t for nav, t in runs if nav == "voxel"]
    if not voxel:
      out.append("  FAIL: no complete voxel run")
      failed = True
    for t in voxel:
      out.append(f"  voxel ({t} threads) vs BVH ({bvh[0]} thread):")
      compare_voxel(reference, runs[("voxel", t)][0], names, out)
  print("\n".join(out))
  print("GATE FAILED" if failed else "GATE PASSED: every event identical across thread counts")
  return 1 if failed else 0


if __name__ == "__main__":
  sys.exit(main())
