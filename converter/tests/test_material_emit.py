# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The emitters of the explicit mode: geom.C text, materials.gdml and the manifest records."""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import material_assign, material_emit, material_gdml, material_tables, scene  # noqa: E402
from hepcad.materials import DefinitionSet, NistDatabase  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NIST = NistDatabase.load(os.path.join(REPO, "converter", "hepcad", "data", "g4_nist_database", "G4_NIST_DB.json"))
EXAMPLE = os.path.join(REPO, "examples", "materials")
STD = [0., 2., 10., -20., -0.01, -0.3, 0.1, -0.8]
AIR = [0., 1., 15., 10., -1., -0.1, 0.1, -10.]


def demo():
    defs = DefinitionSet(NIST)
    material_tables.read_definitions(os.path.join(EXAMPLE, "materials.csv"), defs)
    resolved = {name: defs.resolve(name) for name in ("CARBONFIBERM46J", "TECAPEEKCF30", "Kapton", "WATER", "Air", "Steel304L", "G4_Si")}
    material_assign.apply_media(resolved, {"default": STD, "Air": AIR}, None)
    return defs, resolved


def stated_mee():
    """A GDML that states state, T, P and <MEE> on one material, next to one that states nothing."""
    defs = DefinitionSet(NIST)
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "t.xml")
        with open(path, "w") as handle:
            handle.write('''<materials><material name="S" state="liquid"><T unit="K" value="300"/><P unit="bar" value="1"/>
              <MEE unit="eV" value="75"/><D value="1"/><fraction n="1" ref="G4_WATER"/></material>
              <material name="N"><D value="1"/><fraction n="1" ref="G4_WATER"/></material></materials>''')
        material_gdml.read_definitions(path, defs)
        defs.require_valid()
        resolved = {name: defs.resolve(name) for name in "SN"}
        material_assign.apply_media(resolved, {}, None)
        out = os.path.join(folder, "m.gdml")
        material_emit.write_gdml(out, resolved)
        with open(out) as handle:
            return resolved, handle.read()


class GeomC(unittest.TestCase):
    def test_mixture_block(self):
        _, resolved = demo()
        code, variables = material_emit.emit_tgeo(resolved)
        self.assertIn('// CARBONFIBERM46J  [materials.csv:2]', code)
        self.assertIn('TGeoMixture *mat_CARBONFIBERM46J = new TGeoMixture("CARBONFIBERM46J", 3, 1.48);', code)
        self.assertRegex(code, r"mat_CARBONFIBERM46J->DefineElement\(0, 12\.01\d*, 6\., 0\.89335\);")
        self.assertRegex(code, r"mat_CARBONFIBERM46J->SetRadLen\(-[0-9.]+, -[0-9.]+\);")
        self.assertIn('new TGeoMedium("CARBONFIBERM46J", 2, mat_CARBONFIBERM46J, ', code)
        self.assertEqual(variables["Air"], "med_Air")
        self.assertNotIn("Default", code)

    def test_single_element_is_a_plain_material(self):
        _, resolved = demo()
        code, _ = material_emit.emit_tgeo(resolved)
        self.assertRegex(code, r'TGeoMaterial \*mat_G4_Si = new TGeoMaterial\("G4_Si", 28\.0\d*, 14\., 2\.33\);')
        self.assertIn("// G4_Si  [nist:G4_Si]", code)
        record = NIST.record("G4_Si")
        self.assertIn(f"mat_G4_Si->SetRadLen({material_emit._n(-record['radlen_cm'])}, {material_emit._n(-record['intlen_cm'])});", code)

    def test_parameters(self):
        _, resolved = demo()
        code, _ = material_emit.emit_tgeo(resolved)
        self.assertIn("Double_t mediumParams1[8] = {0, 1, 15, 10, -1, -0.1, 0.1, -10};", code)
        self.assertIn('new TGeoMedium("Air", 1, mat_Air, mediumParams1);', code)
        self.assertEqual(len(re.findall(r"Double_t mediumParams\d+\[8\]", code)), 2, "shared arrays per distinct set")

    def test_in_field_block_and_no_params(self):
        defs = DefinitionSet(NIST)
        resolved = {"G4_Si": defs.resolve("G4_Si")}
        material_assign.apply_media(resolved, {}, (2., 10.))
        code, _ = material_emit.emit_tgeo(resolved, in_field=(2., 10.))
        self.assertIn("cadFieldTrackingParams(cad_ifield, cad_fieldm);", code)
        self.assertIn("med_G4_Si->SetParam(1, cad_ifield);", code)
        resolved = {"G4_Si": defs.resolve("G4_Si")}
        material_assign.apply_media(resolved, {}, None)
        code, _ = material_emit.emit_tgeo(resolved)
        self.assertIn('new TGeoMedium("G4_Si", 1, mat_G4_Si);', code)
        self.assertNotIn("cad_ifield", code)

    def test_state_temperature_pressure(self):
        defs = DefinitionSet(NIST)
        material_tables_row = "name,density_g_cm3,composition,also_known_as,state\nW,1,H2 O,,liquid\n"
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "t.csv")
            with open(path, "w") as handle:
                handle.write(material_tables_row)
            material_tables.read_definitions(path, defs)
        resolved = {"W": defs.resolve("W")}
        resolved["W"].temperature_K = 300.
        resolved["W"].pressure_Pa = 1e5
        material_assign.apply_media(resolved, {}, None)
        code, _ = material_emit.emit_tgeo(resolved)
        self.assertIn("mat_W->SetState(TGeoMaterial::kMatStateLiquid);", code)
        self.assertIn("mat_W->SetTemperature(300);", code)
        self.assertIn(f"mat_W->SetPressure({material_emit._n(1e5 * material_emit.TGEO_PASCAL)});", code)

    def test_names_that_are_not_cpp_identifiers(self):
        defs = DefinitionSet(NIST)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "t.csv")
            with open(path, "w") as handle:
                handle.write('name,density_g_cm3,composition,also_known_as\n"Al 5083 (H1)",2.7,Al:1,\n"Al 5083 (H2)",2.7,Al:1,\n')
            material_tables.read_definitions(path, defs)
        resolved = {n: defs.resolve(n) for n in ("Al 5083 (H1)", "Al 5083 (H2)")}
        material_assign.apply_media(resolved, {}, None)
        code, variables = material_emit.emit_tgeo(resolved)
        self.assertEqual(len(set(variables.values())), 2)
        for variable in variables.values():
            self.assertRegex(variable, r"^\w+$")
        self.assertIn('new TGeoMedium("Al 5083 (H1)"', code)


class Gdml(unittest.TestCase):
    def test_round_trip_through_our_reader(self):
        defs, resolved = demo()
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "materials.gdml")
            names = material_emit.write_gdml(path, resolved)
            again = DefinitionSet(NIST)
            material_gdml.read_definitions(path, again)
            again.require_valid()
            for name, material in resolved.items():
                other = again.resolve(names[name])
                self.assertAlmostEqual(other.density, material.density, delta=1e-12)
                ours = {e.z: e.fraction for e in material.elements}
                for element in other.elements:
                    self.assertAlmostEqual(element.fraction, ours[element.z], delta=1e-12)
            with open(path) as handle:
                text = handle.read()
        self.assertEqual(names["Air"], "CAD_Air")
        self.assertNotIn('ref="G4_', text)
        self.assertNotIn('name="Air"', text)
        self.assertIn('<element name="CAD_C" formula="C" Z="6">', text)
        self.assertIn('ref="CAD_C"', text)
        for name in re.findall(r'name="([^"]+)"', text):
            self.assertTrue(name.startswith("CAD_"), name)
        self.assertEqual(len(re.findall(r"<atom ", text)), len(re.findall(r'unit="g/mole"', text)))
        self.assertIn("elements.xml", text, "the file says what must be included before it")

    def test_a_nist_name_writes_only_its_composition(self):
        defs = DefinitionSet(NIST)
        resolved = {"G4_WATER": defs.resolve("G4_WATER")}
        material_assign.apply_media(resolved, {}, None)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "m.gdml")
            material_emit.write_gdml(path, resolved)
            with open(path) as handle:
                text = handle.read()
        self.assertIn('name="CAD_G4_WATER"', text)
        for absent in ("<MEE", "state=", "<T ", "<P "):
            self.assertNotIn(absent, text)

    def test_stated_values_from_a_gdml_reach_materials_gdml(self):
        resolved, text = stated_mee()
        self.assertIn('<material name="CAD_S" state="liquid">', text)
        self.assertIn('<MEE unit="eV" value="75"/>', text)
        self.assertIn('<T unit="K" value="300"/>', text)
        self.assertIn('<P unit="pascal" value="100000"/>', text)
        self.assertEqual(text.count("<MEE"), 1, "only the material that states it")

    def test_names_are_made_safe_and_unique(self):
        names = material_emit.gdml_names(["Al 5083", "Al_5083", "Ok-1.2"])
        self.assertEqual(names["Ok-1.2"], "CAD_Ok-1.2")
        self.assertEqual(len(set(names.values())), 3)
        for name in names.values():
            self.assertRegex(name, r"^CAD_[\w.+-]+$")

    def test_a_differing_atomic_mass_is_reported(self):
        defs = DefinitionSet(NIST)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "t.xml")
            with open(path, "w") as handle:
                handle.write("""<materials><element name="X" formula="H" Z="1"><atom value="2.014"/></element>
                <material name="A"><D value="1"/><fraction n="1" ref="X"/></material>
                <material name="B"><D value="1"/><fraction n="1" ref="G4_H"/></material></materials>""")
            material_gdml.read_definitions(path, defs)
            resolved = {n: defs.resolve(n) for n in "AB"}
            material_assign.apply_media(resolved, {}, None)
            messages = []
            material_emit.write_gdml(os.path.join(folder, "m.gdml"), resolved, warn=messages.append)
        self.assertEqual(len(messages), 1)
        self.assertIn("A", messages[0])


class MeanExcitationEnergy(unittest.TestCase):
    """<MEE> is only ever stated in a GDML and copied to materials.gdml; the routes without it say so."""

    def test_no_route_but_materials_gdml_carries_it(self):
        resolved, _ = stated_mee()
        code, _ = material_emit.emit_tgeo(resolved)
        self.assertNotIn("MeanExcitation", code)
        records = {r["name"]: r for r in material_emit.scene_records(resolved)}
        self.assertNotIn("mee_eV", records["S"])
        self.assertEqual(records["S"]["state"], "liquid")
        self.assertEqual(records["S"]["temperature_K"], 300.)
        self.assertEqual(records["S"]["pressure_Pa"], 1e5)
        self.assertNotIn("state", records["N"])

    def test_the_report_says_so_once_per_material(self):
        resolved, _ = stated_mee()
        defs = DefinitionSet(NIST)
        assignments = material_assign.assign([material_assign.Part("1", "p", [["p"]]), material_assign.Part("2", "q", [["q"]])],
                                              material_assign.Sources(rules=[material_assign.parse_assign("^p$=S"), material_assign.parse_assign("^q$=N")]))
        report = material_assign.build_report(assignments, resolved, defs, {})
        lines = [note for note in report["notes"] if "<MEE>" in note]
        self.assertEqual(len(lines), 1, report["notes"])
        self.assertIn("S", lines[0])
        self.assertIn("materials.gdml", lines[0])
        self.assertIn("geom.C", lines[0])
        self.assertIn("scene.json", lines[0])
        self.assertIn(lines[0], material_assign.format_report(report))
        self.assertNotIn("mee_eV", json.dumps(report))

    def test_a_nist_material_gets_no_such_line(self):
        defs = DefinitionSet(NIST)
        resolved = {"G4_WATER": defs.resolve("G4_WATER")}
        material_assign.apply_media(resolved, {}, None)
        assignments = material_assign.assign([material_assign.Part("1", "p", [["p"]])], material_assign.Sources(default="G4_WATER"))
        report = material_assign.build_report(assignments, resolved, defs, {})
        self.assertFalse([note for note in report["notes"] if "<MEE>" in note])
        self.assertNotIn("mee", json.dumps(report).lower())


class Manifest(unittest.TestCase):
    def test_records_have_the_new_fields(self):
        defs, resolved = demo()
        records = material_emit.scene_records(resolved)
        by_name = {r["name"]: r for r in records}
        self.assertEqual(sorted(by_name), sorted(m for m in resolved))
        air = by_name["Air"]
        self.assertTrue(air["resolved"])
        self.assertEqual(air["compact_name"], "CAD_Air")
        self.assertEqual(air["origin"], "materials.csv:6")
        self.assertEqual(air["medium"], dict(zip(material_assign.PARAM_NAMES, AIR)))
        self.assertIsNone(air["nist"])
        self.assertAlmostEqual(sum(e["mass_fraction"] for e in air["elements"]), 1.)
        self.assertGreater(air["radlen_cm"], 0.)
        self.assertEqual(by_name["G4_Si"]["nist"], "G4_Si")

    def test_build_scene_takes_records_and_sources(self):
        folder = "/out"
        built = scene.build_scene(
            source={"step": "m.step"}, out_folder=folder, leaf_triangle_counts={"0:1": 0}, names={"0:1": "plate"},
            assemblies=set(), placements=[], tops={"0:1"}, flat_files={}, csg_files={}, surface_files={}, facet_files={},
            leaf_materials={"0:1": "Air"}, materials={},
            material_records=[{"name": "Air", "resolved": True}], material_sources={"0:1": "bom:row 2"})
        self.assertEqual(built["version"], 2)
        self.assertEqual([m["name"] for m in built["materials"]], ["Air"], "no Default in the explicit mode")
        self.assertEqual(built["solids"][0]["material_source"], "bom:row 2")

    def test_build_scene_without_them_is_unchanged(self):
        built = scene.build_scene(
            source={"step": "m.step"}, out_folder="/out", leaf_triangle_counts={"0:1": 0}, names={"0:1": "plate"},
            assemblies=set(), placements=[], tops={"0:1"}, flat_files={}, csg_files={}, surface_files={}, facet_files={},
            leaf_materials={}, materials={})
        self.assertEqual([m["name"] for m in built["materials"]], ["Default"])
        self.assertNotIn("material_source", built["solids"][0])


ROOT_BIN = shutil.which("root")


@unittest.skipIf(ROOT_BIN is None, "no root on the PATH")
class Loaded(unittest.TestCase):
    """geom.C's block in ROOT: density, parameters and the negative SetRadLen arrive as written."""

    def test_block_loads_and_keeps_x0(self):
        _, resolved = demo()
        code, _ = material_emit.emit_tgeo(resolved)
        macro = ('#include <TGeoManager.h>\n#include <TGeoMaterial.h>\n#include <TGeoMedium.h>\n#include <cstdio>\nvoid blockmacro() {\n'
                 '  new TGeoManager("t", "t");\n' + code + '\n'
                 '  TIter next(gGeoManager->GetListOfMedia());\n'
                 '  while (auto* med = (TGeoMedium*)next()) { auto* m = med->GetMaterial();\n'
                 '    printf("RESULT %s %.9g %.9g %.9g %.6g %.6g\\n", med->GetName(), m->GetDensity(), m->GetRadLen(), m->GetIntLen(), med->GetParam(1), med->GetParam(7)); }\n}\n')
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "blockmacro.C")
            with open(path, "w") as handle:
                handle.write(macro)
            result = subprocess.run([ROOT_BIN, "-l", "-b", "-q", path], capture_output=True, text=True, timeout=300, cwd=folder)
        rows = {f[1]: f[2:] for f in (line.split() for line in result.stdout.splitlines() if line.startswith("RESULT"))}
        self.assertEqual(len(rows), 7, result.stdout + result.stderr)
        for name, material in resolved.items():
            self.assertAlmostEqual(float(rows[name][0]), material.density, delta=1e-7 * material.density)
            self.assertAlmostEqual(float(rows[name][1]) / material.radlen, 1., delta=1e-7, msg=name)
            self.assertAlmostEqual(float(rows[name][2]) / material.intlen, 1., delta=1e-7, msg=name)
        self.assertEqual(float(rows["Air"][3]), 1.)
        self.assertEqual(float(rows["Kapton"][3]), 2.)
        self.assertEqual(float(rows["Air"][4]), -10.)


if __name__ == "__main__":
    unittest.main()
