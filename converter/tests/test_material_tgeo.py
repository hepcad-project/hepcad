# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The TGeo C++ header reader: it runs in a subprocess, so a broken header gives a message and not a crash here."""

import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import material_tgeo  # noqa: E402
from hepcad.materials import DefinitionSet, MaterialsError, NistDatabase  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NIST = NistDatabase.load(os.path.join(REPO, "converter", "hepcad", "data", "g4_nist_database", "G4_NIST_DB.json"))
HEADER = os.path.join(REPO, "examples", "materials", "DemoMaterials.h")

try:
    import ROOT  # noqa: F401
    HAVE_ROOT = True
except ImportError:
    HAVE_ROOT = False


class Spec(unittest.TestCase):
    def test_split(self):
        self.assertEqual(material_tgeo.split_spec("a/b.h:fn"), ("a/b.h", "fn"))
        self.assertEqual(material_tgeo.split_spec("a/b.h:ns::fn"), ("a/b.h", "ns::fn"))
        self.assertIsNone(material_tgeo.split_spec("a/b.csv"))
        self.assertIsNone(material_tgeo.split_spec("a/b.xml"))
        self.assertEqual(material_tgeo.split_spec("a/b.h"), ("a/b.h", ""))


@unittest.skipUnless(HAVE_ROOT, "no PyROOT in this interpreter")
class Reader(unittest.TestCase):
    def read(self, path, function):
        defs = DefinitionSet(NIST)
        material_tgeo.read_definitions(path, function, defs)
        return defs

    def test_demo_header(self):
        defs = self.read(HEADER, "defineDemoMaterials")
        defs.require_valid()
        self.assertEqual(len(defs.names()), 6)
        m46j = defs.resolve("CARBONFIBERM46J")
        self.assertEqual(m46j.density, 1.48)
        self.assertEqual(m46j.origin, "DemoMaterials.h:defineDemoMaterials")
        self.assertEqual(m46j.medium, [0., 2., 10., -20., -0.01, -0.3, 0.1, -0.8])
        self.assertEqual(m46j.medium_name, "DEMO_CARBONFIBERM46J")
        self.assertEqual(sorted(e.symbol for e in m46j.elements), ["C", "H", "O"])
        self.assertEqual(next(e.a for e in m46j.elements if e.symbol == "C"), 12.0107, "the header's A is kept")
        self.assertEqual(defs.resolve("Air").medium, [0., 1., 15., 10., -1., -0.1, 0.1, -10.])
        self.assertEqual(defs.resolve("DEMO_Air").name, "Air", "the medium name is an alias")

    def write(self, folder, text):
        path = os.path.join(folder, "h.h")
        with open(path, "w") as handle:
            handle.write(text)
        return path

    ONE_OF_TWO = """inline void oneOfTwo() {
  auto* a = new TGeoMaterial("A", 12., 6., 1.);
  a->SetTemperature(300.);
  a->SetPressure(2. * 101325. * 6241.509074460763);
  new TGeoMaterial("B", 12., 6., 1.);
}
"""

    STATED_DEFAULT = """inline void statedDefault() {
  auto* a = new TGeoMaterial("A", 12., 6., 1.);
  a->SetTemperature(STP_temperature);
  a->SetPressure(STP_pressure);
  new TGeoMaterial("C", 12., 6., 1., TGeoMaterial::kMatStateGas, STP_temperature, STP_pressure);
}
"""

    def test_a_material_that_sets_nothing_carries_nothing_next_to_one_that_does(self):
        with tempfile.TemporaryDirectory() as folder:
            defs = self.read(self.write(folder, self.ONE_OF_TWO), "oneOfTwo")
        a, b = defs.resolve("A"), defs.resolve("B")
        self.assertEqual(a.temperature_K, 300.)
        self.assertAlmostEqual(a.pressure_Pa, 2. * 101325., delta=1e-3)
        self.assertIsNone(b.temperature_K)
        self.assertIsNone(b.pressure_Pa)

    def test_a_value_equal_to_the_default_carries_nothing(self):
        with tempfile.TemporaryDirectory() as folder:
            defs = self.read(self.write(folder, self.STATED_DEFAULT), "statedDefault")
        for name in ("A", "C"):
            self.assertIsNone(defs.resolve(name).temperature_K, name)
            self.assertIsNone(defs.resolve(name).pressure_Pa, name)
        self.assertEqual(defs.resolve("C").state, "gas")

    def test_a_header_that_states_neither_carries_neither(self):
        material = self.read(HEADER, "defineDemoMaterials").resolve("Air")
        self.assertIsNone(material.temperature_K)
        self.assertIsNone(material.pressure_Pa)

    def test_missing_function(self):
        with self.assertRaises(MaterialsError) as caught:
            self.read(HEADER, "noSuchFunction")
        self.assertIn("noSuchFunction", str(caught.exception))
        self.assertIn("DemoMaterials.h", str(caught.exception))

    def test_missing_file(self):
        with self.assertRaises(MaterialsError) as caught:
            self.read("/no/such/file.h", "f")
        self.assertIn("/no/such/file.h", str(caught.exception))

    def test_header_that_does_not_compile(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(MaterialsError) as caught:
                self.read(self.write(folder, "inline void f() { this is not C++; }\n"), "f")
        self.assertIn("h.h", str(caught.exception))

    def test_header_that_crashes(self):
        with tempfile.TemporaryDirectory() as folder:
            path = self.write(folder, "inline void crashes() { int* p = nullptr; *p = 1; }\n")
            with self.assertRaises(MaterialsError) as caught:
                self.read(path, "crashes")
        self.assertIn("crashes", str(caught.exception))

    def test_header_that_defines_nothing(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(MaterialsError) as caught:
                self.read(self.write(folder, "inline void empty() {}\n"), "empty")
        self.assertIn("no material", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
