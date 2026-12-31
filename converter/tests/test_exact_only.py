# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The exact-only conversion, which refuses the mesh fallback, and the representation of each part; needs pythonOCC."""

import filecmp
import json
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder  # noqa: E402
from OCC.Core.IFSelect import IFSelect_RetDone  # noqa: E402
from OCC.Core.STEPControl import STEPControl_AsIs, STEPControl_Writer  # noqa: E402
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt  # noqa: E402

from hepcad import convert as conv  # noqa: E402
from test_freeform import revolved_profile  # noqa: E402

CONVERTER = os.path.join(os.path.dirname(__file__), "..", "hepcad", "convert.py")


def write_step(path, *shapes):
    writer = STEPControl_Writer()
    for shape in shapes:
        writer.Transfer(shape, STEPControl_AsIs)
    assert writer.Write(str(path)) == IFSelect_RetDone


def convert(step, out, *options):
    """Run the converter; its exit code and its output."""
    res = subprocess.run([sys.executable, CONVERTER, str(step), "--output-folder", str(out), "--jobs", "1",
                          "--exact-surfaces", "auto", *options], capture_output=True, text=True)
    return res.returncode, res.stdout + res.stderr


class Categories(unittest.TestCase):
    def test_the_decisive_attempt_names_the_category(self):
        cases = {
            "revolution face extraction not implemented yet; as B-spline: B-spline face of degree 2x8 (cell solver "
            "handles up to 7)": "degree",
            "bspline face extraction not implemented yet; recognition attempted: not a cylinder; as B-spline: "
            "B-spline face trim is 0.002 cm from its edges": "gap",
            "extrusion face extraction not implemented yet; as B-spline: B-spline face trim: quadric boundary edge "
            "has no 2D pcurve": "trim",
            "bezier face extraction not implemented yet; as B-spline: bezier face NURBS conversion failed (x)":
                "conversion",
            "offset face extraction not implemented yet": "kind",
        }
        for reason, category in cases.items():
            self.assertEqual(conv.blocking_category(reason, "bspline", True), category, reason)
        # without free-form faces, a free-form face is refused for that alone
        self.assertEqual(conv.blocking_category("bspline face extraction not implemented yet", "bspline", False),
                         "free-form off")


class ExactOnly(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        root = cls.tmp.name
        cls.blocked = os.path.join(root, "blocked.stp")  # a revolution face of degree 2 x 8 and a box
        write_step(cls.blocked, revolved_profile(8), BRepPrimAPI_MakeBox(gp_Pnt(100., 0., 0.), 10., 10., 10.).Shape())
        cls.clean = os.path.join(root, "clean.stp")
        write_step(cls.clean, BRepPrimAPI_MakeBox(10., 20., 30.).Shape(),
                   BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(50., 0., 0.), gp_Dir(0., 0., 1.)), 5., 10.).Shape())

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def out(self, name):
        path = os.path.join(self.tmp.name, name)
        os.makedirs(path, exist_ok=True)
        return path

    def test_a_part_that_would_be_meshed_fails_with_its_census(self):
        out = self.out("blocked-exact-only")
        code, log = convert(self.blocked, out, "--freeform-surfaces", "on", "--exact-only")
        self.assertEqual(code, 3, log)
        self.assertIn("--exact-only: 1/2 part(s) would fall back to the mesh", log)
        self.assertIn("(revolution): degree: ", log)
        self.assertIn("degree 2x8", log)
        self.assertFalse(os.path.exists(os.path.join(out, "geom.C")))
        with open(os.path.join(out, "representations.json")) as handle:
            representations = json.load(handle)
        kinds = sorted(r["representation"] for r in representations.values())
        self.assertEqual(kinds, ["exact", "mesh"])
        meshed = next(r for r in representations.values() if r["representation"] == "mesh")
        self.assertTrue(meshed["blocking_faces"])
        self.assertEqual({f["category"] for f in meshed["blocking_faces"]}, {"degree"})
        self.assertTrue(all(isinstance(f["face"], int) for f in meshed["blocking_faces"]))

    def test_without_free_form_faces_the_census_says_so(self):
        code, log = convert(self.blocked, self.out("blocked-ff-off"), "--exact-only")
        self.assertEqual(code, 3, log)
        self.assertIn("(revolution): free-form off: ", log)

    def test_without_exact_only_the_part_is_meshed_and_the_summary_says_why(self):
        out = self.out("blocked-auto")
        code, log = convert(self.blocked, out, "--freeform-surfaces", "on")
        self.assertEqual(code, 0, log)
        self.assertIn("Representation per part (2): 1 exact, 1 mesh", log)
        # one summary line by default; the parts are in representations.json, and printed with --verbose
        self.assertNotRegex(log, r"\n  mesh +[^\n]+ \[[^]]+\]")
        self.assertIn("representations.json", log)
        code, log = convert(self.blocked, self.out("blocked-auto-verbose"), "--freeform-surfaces", "on", "--verbose")
        self.assertEqual(code, 0, log)
        self.assertRegex(log, r"\n  mesh +[^\n]+ \[[^]]+\]: 1 blocking face\(s\): 1 degree\n")
        self.assertRegex(log, r"\n  exact +[^\n]+ \[[^]]+\]\n")

    def test_exact_only_with_exact_surfaces_required_reports_the_census(self):
        out = self.out("blocked-required")
        code, log = convert(self.blocked, out, "--freeform-surfaces", "on", "--exact-only", "--exact-surfaces",
                            "required")
        self.assertEqual(code, 3, log)
        self.assertNotIn("Traceback", log)
        self.assertIn("--exact-only: 1/2 part(s) would fall back to the mesh", log)
        self.assertIn("degree 2x8", log)
        with open(os.path.join(out, "representations.json")) as handle:
            representations = json.load(handle)
        self.assertEqual(sorted(r["representation"] for r in representations.values()), ["exact", "mesh"])
        self.assertFalse(os.path.exists(os.path.join(out, "geom.C")))

    def test_the_help_names_exit_code_3(self):
        res = subprocess.run([sys.executable, CONVERTER, "--help"], capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("exit code 3", " ".join(res.stdout.split()))

    def test_a_model_that_converts_is_unchanged_by_the_option(self):
        plain, strict = self.out("clean-plain"), self.out("clean-strict")
        code, log = convert(self.clean, plain, "--freeform-surfaces", "on")
        self.assertEqual(code, 0, log)
        code, log = convert(self.clean, strict, "--freeform-surfaces", "on", "--exact-only")
        self.assertEqual(code, 0, log)
        self.assertIn("--exact-only: all 2 part(s) are CSG or exact", log)
        names = sorted(n for n in os.listdir(plain) if n.endswith(".bin") or n.endswith(".json"))
        self.assertEqual(names, sorted(n for n in os.listdir(strict) if n.endswith(".bin") or n.endswith(".json")))
        self.assertTrue(any(n.startswith("surfaces_") for n in names))
        match, mismatch, errors = filecmp.cmpfiles(plain, strict, names, shallow=False)
        self.assertEqual((mismatch, errors), ([], []))
        macro = []
        for folder in (plain, strict):
            with open(os.path.join(folder, "geom.C")) as handle:
                macro.append(handle.read().replace(folder, "OUT"))
        self.assertEqual(macro[0], macro[1])

    def test_exact_only_needs_exact_surfaces(self):
        res = subprocess.run([sys.executable, CONVERTER, self.clean, "--output-folder", self.out("off"),
                              "--exact-only"], capture_output=True, text=True)
        self.assertEqual(res.returncode, 3, res.stdout + res.stderr)
        self.assertIn("--exact-only needs --exact-surfaces auto or required", res.stderr)


if __name__ == "__main__":
    unittest.main()
