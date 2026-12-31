# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The recogniser's check that a flat cell's declared box holds the cell, through a face and past an edge."""

import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from hepcad import recognise  # noqa: E402


def plane(normal, offset):
    """The halfspace normal . x <= offset, as a flat-CSG block."""
    return {"kind": "quadric", "sign": 1.0,
            "c": [0, 0, 0, 0, 0, 0, normal[0] / 2, normal[1] / 2, normal[2] / 2, -offset, 0.0]}


# the unit cube, and the box around it
CUBE = [plane((-1, 0, 0), 0), plane((1, 0, 0), 1), plane((0, -1, 0), 0), plane((0, 1, 0), 1),
        plane((0, 0, -1), 0), plane((0, 0, 1), 1)]
BOX = ([-1e-3] * 3, [1 + 1e-3] * 3)


class FlatBox(unittest.TestCase):
    def test_a_closed_cell_fits_its_box(self):
        recognise._flat_box_holds_cell(CUBE, *BOX)

    def test_a_cell_open_through_a_face_is_refused(self):
        with self.assertRaisesRegex(recognise.Declined, "LARGER than the part"):
            recognise._flat_box_holds_cell(CUBE[:-1], *BOX)

    def test_a_cell_leaking_past_an_edge_is_refused(self):
        # a strip along x = y with no cap at its far end, which leaves the box past its corner at (5.6, 5.6)
        strip = [plane((-1, 0, 0), 0), plane((0, -1, 0), 0), plane((0, 0, -1), 0), plane((0, 0, 1), 1),
                 plane((-1, 1, 0), 0.2), plane((1, -1, 0), 0.2)]
        with self.assertRaisesRegex(recognise.Declined, "LARGER than the part"):
            recognise._flat_box_holds_cell(strip, [-1e-3, -1e-3, -1e-3], [5.6 + 1e-3, 5.6 + 1e-3, 1 + 1e-3])


if __name__ == "__main__":
    unittest.main()
