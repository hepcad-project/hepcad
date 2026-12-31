# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Bodies of one part that overlap each other.

A CAD part may consist of several bodies, and a designer may let them run into each other: a chip
drawn into the plate it sits on. Each body becomes a volume of its own, and two volumes that share
space are an error to a particle transport. This module finds such pairs and can remove the shared
space from the larger body of each pair, so that the smaller one, usually the feature, stays whole.
"""

from OCC.Core.Bnd import Bnd_Box
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut
from OCC.Core.BRepBndLib import brepbndlib
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps


def volume(shape):
    props = GProp_GProps()
    brepgprop.VolumeProperties(shape, props)
    return props.Mass()


def _box(shape):
    box = Bnd_Box()
    brepbndlib.Add(shape, box)
    return box


def overlapping_pairs(shapes, min_fraction=1.e-6):
    """Pairs of keys of \\a shapes whose solids share volume, with that volume: [(key, key, volume)].

    A shared volume below \\a min_fraction of the smaller solid is contact, not overlap.
    """
    keys = list(shapes)
    boxes = {key: _box(shapes[key]) for key in keys}
    volumes = {key: volume(shapes[key]) for key in keys}
    pairs = []
    for i, first in enumerate(keys):
        for second in keys[i + 1:]:
            if boxes[first].IsOut(boxes[second]):
                continue
            common = BRepAlgoAPI_Common(shapes[first], shapes[second])
            if not common.IsDone():
                continue
            shared = volume(common.Shape())
            if shared > min_fraction * min(volumes[first], volumes[second]):
                pairs.append((first, second, shared))
    return pairs


def resolve(shapes, min_fraction=1.e-6):
    """Remove every overlap from the larger solid of its pair. Returns (new shapes for the changed keys, the pairs found)."""
    pairs = overlapping_pairs(shapes, min_fraction)
    changed = {}
    for first, second, _ in pairs:
        current = {key: changed.get(key, shapes[key]) for key in (first, second)}
        larger, smaller = (first, second) if volume(current[first]) >= volume(current[second]) else (second, first)
        cut = BRepAlgoAPI_Cut(current[larger], current[smaller])
        if cut.IsDone() and volume(cut.Shape()) > 0.:
            changed[larger] = cut.Shape()
    return changed, pairs
