# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The old materials emitter stays as it is: a golden of emit_materials_cpp for the material set of
model-01's bill of materials, without OCC.

The golden is in the private test models ($HEPCAD_TEST_MODELS).
"""

import ast
import json
import os
import re
import unittest
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
CONVERTER = os.path.join(HERE, "..", "hepcad", "convert.py")
FIXTURES = os.path.join(os.environ.get("HEPCAD_TEST_MODELS", ""), "model-01", "legacy-materials")
WANTED = {"sanitize_cpp_name", "emit_materials_cpp", "_in_field_setparams", "MEDIUM_PARAM_ORDER"}


def load_emitter(path=CONVERTER):
    """The emitter and its helpers, taken from the converter's source so that OCC need not import."""
    with open(path, encoding="utf-8") as handle:
        tree = ast.parse(handle.read())
    keep = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in WANTED:
            keep.append(node)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in WANTED for t in node.targets):
            keep.append(node)
    namespace = {"re": re, "Dict": Dict, "List": List, "Optional": Optional, "Tuple": Tuple,
                 "ResolvedMaterial": object}
    exec(compile(ast.Module(keep, []), path, "exec"), namespace)
    return namespace["emit_materials_cpp"]


@dataclass
class Resolved:
    bom_name: str
    nist_name: Optional[str]
    score: float
    rho_used_g_cm3: Optional[float]
    radlen_cm: Optional[float]
    intlen_cm: Optional[float]
    elements: Optional[List[dict]]
    note: str
    source: str = "BOM"


def model_materials():
    with open(os.path.join(FIXTURES, "materials.json"), encoding="utf-8") as handle:
        return {name: Resolved(**record) for name, record in json.load(handle).items()}


@unittest.skipUnless(os.environ.get("HEPCAD_TEST_MODELS"), "needs $HEPCAD_TEST_MODELS/model-01/legacy-materials")
class LegacyEmitter(unittest.TestCase):
    def setUp(self):
        self.assertTrue(os.path.isdir(FIXTURES), f"$HEPCAD_TEST_MODELS is set but has no {FIXTURES}")

    def check(self, fixture, **arguments):
        code, variables = load_emitter()(model_materials(), **arguments)
        with open(os.path.join(FIXTURES, fixture), encoding="utf-8") as handle:
            self.assertEqual(code, handle.read())
        self.assertIn("Default", variables)

    def test_model_material_set(self):
        self.check("materials.cpp")

    def test_model_material_set_in_field(self):
        self.check("materials_in_field.cpp", in_field=(2, 10.))


if __name__ == "__main__":
    unittest.main()
