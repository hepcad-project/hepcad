# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Two conversions of the same model give the same simulation inputs, byte for byte; needs pythonOCC and ROOT."""

import json
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut  # noqa: E402
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeFillet  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeTorus  # noqa: E402
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt  # noqa: E402
from OCC.Extend.TopologyUtils import TopologyExplorer  # noqa: E402

from hepcad import scene  # noqa: E402
from test_exact_only import write_step  # noqa: E402
from test_freeform import revolved_profile  # noqa: E402

CONVERTER = os.path.join(os.path.dirname(__file__), "..", "hepcad", "convert.py")
OPTIONS = ["--csg", "auto", "--exact-surfaces", "auto", "--mesh", "--freeform-surfaces", "on", "--hybrid-mesh",
           "-o", "geom.C", "--mesh-prec", "0.5"]


def model():
    """A CSG box and tube, a bored plate, a filleted block (exact surfaces and a hybrid mesh) and a free-form part.

    No part becomes a flat-CSG solid; that kind is not exercised here.
    """
    tube = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(60, 0, 0), gp_Dir(0, 0, 1)), 5, 10).Shape()
    plate = BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(gp_Pnt(-20, 40, 0), 40, 40, 10).Shape(),
                            BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 60, -1), gp_Dir(0, 0, 1)), 8, 12).Shape()).Shape()
    block = BRepPrimAPI_MakeBox(gp_Pnt(40, 40, 0), 20, 30, 15).Shape()
    fillet = BRepFilletAPI_MakeFillet(block)
    for edge in TopologyExplorer(block).edges():
        fillet.Add(2.0, edge)
    torus = BRepPrimAPI_MakeTorus(gp_Ax2(gp_Pnt(0, -60, 0), gp_Dir(0, 0, 1)), 20, 5).Shape()
    return [BRepPrimAPI_MakeBox(10, 20, 30).Shape(), tube, plate, fillet.Shape(), torus, revolved_profile(8)]


class Reproducible(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.TemporaryDirectory()
        step = os.path.join(cls.root.name, "model.stp")
        write_step(step, *model())
        cls.digests, cls.kinds, cls.logs, cls.outputs = {}, {}, {}, {}
        # A different, fixed hash seed per run, so that an order taken from a set shows up every time.
        # "default" leaves --jobs out: one worker per available core, at most one per part
        for seed, (run, jobs) in enumerate((("first", 1), ("second", 1), ("parallel", 2), ("default", None)), start=1):
            out = os.path.join(cls.root.name, run)
            res = subprocess.run([sys.executable, CONVERTER, step, "--output-folder", out,
                                  *(["--jobs", str(jobs)] if jobs else []), *OPTIONS],
                                 capture_output=True, text=True, timeout=600,
                                 env=dict(os.environ, PYTHONHASHSEED=str(seed)))
            if res.returncode != 0:
                raise RuntimeError(f"the {run} conversion failed:\n{res.stdout[-2000:]}{res.stderr[-2000:]}")
            cls.digests[run] = scene.simulation_inputs(out)
            cls.logs[run] = res.stdout
            cls.outputs[run] = out
            with open(os.path.join(out, "scene.json")) as handle:
                cls.kinds[run] = sorted({solid["kind"] for solid in json.load(handle)["solids"]})

    @classmethod
    def tearDownClass(cls):
        cls.root.cleanup()

    def test_the_model_exercises_every_kind_of_input(self):
        self.assertEqual(self.kinds["first"], ["mesh", "shape", "surface"])
        names = self.digests["first"]
        for prefix in ("scene.json", "geom.C", "shape_", "surfaces_", "facets_", "hybridmesh_"):
            self.assertTrue(any(name.startswith(prefix) for name in names), f"no {prefix} file in {sorted(names)}")

    def test_the_parallel_run_meshes_extracts_and_recognises_in_two_processes(self):
        for phase in ("Meshing and extracting exact surfaces", "Recognising CSG"):
            self.assertRegex(self.logs["parallel"], phase + r".* in 2 processes")

    def test_the_converter_leaves_the_preparation_to_the_runtime(self):
        for run, out in self.outputs.items():
            names = os.listdir(out)
            self.assertTrue(any(name.startswith("hybridmesh_") for name in names), run)
            self.assertFalse(any(name.startswith("hybrid_") for name in names), run)
            self.assertRegex(self.logs[run], r"run hepcad-hybrid-prepare \S*" + os.path.basename(out))

    def differing(self, run):
        first, other = self.digests["first"], self.digests[run]
        return sorted(name for name in first.keys() | other.keys() if first.get(name) != other.get(name))

    def test_two_serial_conversions_give_the_same_inputs(self):
        self.assertEqual(self.differing("second"), [])

    def test_two_processes_give_the_serial_inputs(self):
        self.assertEqual(self.differing("parallel"), [])

    def test_the_default_number_of_processes_gives_the_serial_inputs(self):
        self.assertEqual(self.differing("default"), [])


if __name__ == "__main__":
    unittest.main()
