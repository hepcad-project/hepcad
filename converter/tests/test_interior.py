# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The interior of a part as a solid; needs pythonOCC."""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder  # noqa: E402
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt  # noqa: E402

from hepcad import interior  # noqa: E402


def cylinder(radius, height, z0=0., x=0., y=0.):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, z0), gp_Dir(0, 0, 1)), radius, height).Shape()


def cut(a, b):
    return BRepAlgoAPI_Cut(a, b).Shape()


def fuse(a, b):
    return BRepAlgoAPI_Fuse(a, b).Shape()


def overlap(a, b):
    return interior.volume(BRepAlgoAPI_Common(a, b).Shape())


class Interior(unittest.TestCase):
    def assertVolume(self, shape, expected):
        self.assertAlmostEqual(interior.volume(shape) / expected, 1., places=6)

    def test_a_tube_has_its_bore(self):
        tube = cut(cylinder(10, 100), cylinder(8, 100))
        solids = interior.interior_solids(tube)
        self.assertEqual(len(solids), 1)
        self.assertVolume(solids[0], math.pi * 64 * 100)
        self.assertLess(overlap(solids[0], tube), 1.e-6)  # the bore and the wall share faces, not volume

    def test_a_solid_block_has_none(self):
        self.assertEqual(interior.interior_solids(BRepPrimAPI_MakeBox(10, 10, 10).Shape()), [])
        self.assertEqual(interior.interior_solids(cylinder(5, 20)), [])

    def test_bolt_holes_of_a_flange_are_left_to_the_surroundings(self):
        pipe = fuse(cylinder(10, 100), cylinder(20, 5))
        for index in range(6):
            angle = index * math.pi / 3
            pipe = cut(pipe, cylinder(1, 5, 0, 15 * math.cos(angle), 15 * math.sin(angle)))
        pipe = cut(pipe, cylinder(8, 100))
        solids = interior.interior_solids(pipe)
        self.assertEqual(len(solids), 1)
        self.assertVolume(solids[0], math.pi * 64 * 100)
        everything = interior.interior_solids(pipe, keep_fraction=0.)
        self.assertEqual(len(everything), 7)
        self.assertVolume(everything[-1], math.pi * 5)

    def test_a_stepped_and_conical_bore(self):
        outer = cylinder(30, 60)
        bore = fuse(fuse(cylinder(10, 20), BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0, 0, 20), gp_Dir(0, 0, 1)), 10, 20, 20).Shape()),
                    cylinder(20, 20, 40))
        pipe = cut(outer, bore)
        solids = interior.interior_solids(pipe)
        self.assertEqual(len(solids), 1)
        self.assertVolume(solids[0], interior.volume(bore))

    def test_a_blind_hole_is_a_cavity_with_one_opening(self):
        block = cut(BRepPrimAPI_MakeBox(gp_Pnt(-10, -10, 0), 20, 20, 20).Shape(), cylinder(3, 10, 10))
        solids = interior.interior_solids(block)
        self.assertEqual(len(solids), 1)
        self.assertVolume(solids[0], math.pi * 9 * 10)

    def test_a_step_in_the_bore_gives_two_solids_of_the_same_space(self):
        pipe = cut(cut(cylinder(30, 60), cylinder(20, 25)), cylinder(10, 60))
        solids = interior.interior_solids(pipe, keep_fraction=0.)
        self.assertEqual(len(solids), 2)
        self.assertVolume(solids[0], math.pi * 400 * 25)
        self.assertVolume(solids[1], math.pi * 100 * 35)
        self.assertLess(overlap(solids[0], solids[1]), 1.e-6)

    def test_something_standing_on_a_face_is_not_a_hole(self):
        plate = fuse(BRepPrimAPI_MakeBox(gp_Pnt(-20, -20, 0), 40, 40, 5).Shape(), cylinder(6, 20, 5))
        self.assertEqual(interior.interior_solids(plate), [])

    def test_two_separate_bores(self):
        block = BRepPrimAPI_MakeBox(gp_Pnt(-20, -10, 0), 40, 20, 30).Shape()
        block = cut(cut(block, cylinder(5, 30, 0, -10, 0)), cylinder(4, 30, 0, 10, 0))
        solids = interior.interior_solids(block)
        self.assertEqual(len(solids), 2)
        self.assertVolume(solids[0], math.pi * 25 * 30)
        self.assertVolume(solids[1], math.pi * 16 * 30)


if __name__ == "__main__":
    unittest.main()
