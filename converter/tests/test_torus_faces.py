# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Toroidal faces in the exact-surface extraction: a spindle torus is refused, a horn torus kept; needs pythonOCC."""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace  # noqa: E402
from OCC.Core.Geom import Geom_ToroidalSurface  # noqa: E402
from OCC.Core.gp import gp_Ax3, gp_Dir, gp_Pnt  # noqa: E402

from hepcad import convert as conv  # noqa: E402


def torus_face(major, minor):
    """A quarter-ring, eighth-tube patch of a torus about z, in mm."""
    surface = Geom_ToroidalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), major, minor)
    maker = BRepBuilderAPI_MakeFace(surface, 0.0, 0.5 * math.pi, 0.0, 0.25 * math.pi, 1e-7)
    assert maker.IsDone()
    return maker.Face()


class ToroidalFaces(unittest.TestCase):
    def test_a_spindle_torus_is_refused_and_named(self):
        record, reason = conv.extract_toroidal_face(torus_face(5.0, 20.0), 0.1)
        self.assertIsNone(record)
        self.assertIn("spindle", reason)

    def test_a_horn_and_a_ring_torus_are_extracted(self):
        for major, minor in ((20.0, 20.0), (20.0, 5.0)):
            record, reason = conv.extract_toroidal_face(torus_face(major, minor), 0.1)
            self.assertIsNotNone(record, reason)


if __name__ == "__main__":
    unittest.main()
