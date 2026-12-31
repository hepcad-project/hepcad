# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Overlapping bodies of one part; needs pythonOCC."""

import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox  # noqa: E402
from OCC.Core.gp import gp_Pnt  # noqa: E402

from hepcad import overlaps  # noqa: E402


def box(x, y, z, dx, dy, dz):
    return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), dx, dy, dz).Shape()


class Overlaps(unittest.TestCase):
    def setUp(self):
        # a plate, a chip drawn 1 unit into it, a chip that only touches it, and a block far away
        self.shapes = {"plate": box(0, 0, 0, 100, 1, 50), "sunk": box(10, 0, 10, 20, 3, 20),
                       "resting": box(60, 1, 10, 20, 2, 20), "far": box(0, 50, 0, 5, 5, 5)}

    def test_only_shared_volume_counts(self):
        pairs = overlaps.overlapping_pairs(self.shapes)
        self.assertEqual([(a, b) for a, b, _ in pairs], [("plate", "sunk")])
        self.assertAlmostEqual(pairs[0][2], 20 * 1 * 20, places=6)

    def test_the_larger_body_gives_way(self):
        changed, pairs = overlaps.resolve(self.shapes)
        self.assertEqual(list(changed), ["plate"])
        self.assertAlmostEqual(overlaps.volume(changed["plate"]), 100 * 1 * 50 - 400, places=6)
        after = dict(self.shapes, **changed)
        self.assertEqual(overlaps.overlapping_pairs(after), [])

    def test_no_overlap_changes_nothing(self):
        shapes = {key: self.shapes[key] for key in ("plate", "resting", "far")}
        self.assertEqual(overlaps.resolve(shapes), ({}, []))


if __name__ == "__main__":
    unittest.main()
