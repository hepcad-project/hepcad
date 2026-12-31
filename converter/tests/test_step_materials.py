# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The material names and densities of a STEP file (--materials-from-step), on the generated bracket assembly."""

import json
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import step_materials  # noqa: E402
from hepcad.step_materials import StepMaterial  # noqa: E402

try:
    import OCC  # noqa: F401
    HAVE_OCC = True
except ImportError:
    HAVE_OCC = False

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
CONVERTER = os.path.join(REPO, "converter", "hepcad", "convert.py")
MAKE_BRACKETS = os.path.join(REPO, "examples", "models", "make_brackets.py")
# what make_brackets.py states: part -> material name and density in g/cm3; the hex nut states none
STATED = {"baseplate": ("Aluminum 6061", 2.7), "angle": ("Steel", 7.85), "screw": ("Stainless Steel, 440C", 7.75),
          "shaft": ("Generic", 1.)}

# a density item of 7.75 in the unit #20, as Inventor writes it (a gram based on the kilogram, per cubic centimetre)
INVENTOR = """ISO-10303-21;
DATA;
#10=MEASURE_REPRESENTATION_ITEM('density measure',
POSITIVE_RATIO_MEASURE(7.75),#20);
#20=DERIVED_UNIT((#21,#22));
#21=DERIVED_UNIT_ELEMENT(#30,1.);
#22=DERIVED_UNIT_ELEMENT(#40,-3.);
#30=( CONVERSION_BASED_UNIT('gram',#31) MASS_UNIT() NAMED_UNIT(#33) );
#31=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.001),#32);
#32=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) );
#33=DIMENSIONAL_EXPONENTS(0.,1.,0.,0.,0.,0.,0.);
#40=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );
ENDSEC;
END-ISO-10303-21;
"""


class DensityUnit(unittest.TestCase):
    def problem(self, text):
        with tempfile.NamedTemporaryFile("w", suffix=".step", delete=False) as handle:
            handle.write(text)
        try:
            return step_materials.density_unit_problem(handle.name)
        finally:
            os.unlink(handle.name)

    def test_gram_per_cubic_centimetre_is_read(self):
        self.assertIsNone(self.problem(INVENTOR))
        self.assertIsNone(self.problem(INVENTOR.replace("( CONVERSION_BASED_UNIT('gram',#31) MASS_UNIT() NAMED_UNIT(#33) )",
                                                        "( MASS_UNIT() NAMED_UNIT(*) SI_UNIT($,.GRAM.) )")))
        for prefix in ("$", ".MILLI."):
            self.assertIsNone(self.problem(INVENTOR.replace(".CENTI.,.METRE.", prefix + ",.METRE.")))

    def test_other_units_are_not_read(self):
        # OCCT ignores a prefix on the gram, so kg/m3 would come out a thousand times too small
        kilogram = INVENTOR.replace("MASS_MEASURE(0.001)", "MASS_MEASURE(1.)")
        self.assertIn("are not grams per cubic metre, centimetre or millimetre, for example #20 "
                      "(gram (1 kilogram)^1 centimetre^-3)", self.problem(kilogram))
        self.assertIsNotNone(self.problem(INVENTOR.replace("DERIVED_UNIT_ELEMENT(#40,-3.)", "DERIVED_UNIT_ELEMENT(#40,2.)")))
        self.assertIsNotNone(self.problem(INVENTOR.replace(".CENTI.,.METRE.", ".KILO.,.METRE.")))
        self.assertIsNotNone(self.problem(INVENTOR.replace("#20=DERIVED_UNIT((#21,#22));", "#20=DERIVED_UNIT((#21));")))

    def test_a_file_without_density_has_no_problem(self):
        self.assertIsNone(self.problem("ISO-10303-21;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\n"))


class Helpers(unittest.TestCase):
    def test_densities_agree_or_none(self):
        parts = {"a": StepMaterial("Steel", 7.85), "b": StepMaterial("Steel", 7.85), "c": StepMaterial("Al", 2.7),
                 "d": StepMaterial("Al", 2.71), "e": StepMaterial("Bare", None)}
        self.assertEqual(step_materials.densities(parts), {"Al": None, "Bare": None, "Steel": 7.85})

    def test_generic_and_entries(self):
        self.assertTrue(step_materials.is_generic(" generic"))
        self.assertFalse(step_materials.is_generic("Generic Steel"))
        self.assertEqual(step_materials.base_entry("0:1:1:4#b2"), "0:1:1:4")
        self.assertEqual(step_materials.base_entry("0:1:1:4@r1/2"), "0:1:1:4")
        self.assertEqual(step_materials.base_entry("0:1:1:4@pruned"), "0:1:1:4")


class Report(unittest.TestCase):
    def test_names_parts_densities_and_flags(self):
        parts = {"1": StepMaterial("Aluminum 6061", 2.7), "2#b1": StepMaterial("Aluminum 6061", 2.7),
                 "2#b2": StepMaterial("Aluminum 6061", 2.71), "3": StepMaterial("Generic", 1.),
                 "4": StepMaterial("Copper", None)}
        names = {"1": "plate", "2#b1": "bar", "2#b2": "bar", "3": "cover", "4": "wire", "5": "nut"}
        data = step_materials.report(parts, ["1", "2#b1", "2#b2", "3", "4", "5"], names, ["a note"])
        self.assertEqual(data["summary"], {"parts": 5, "solids": 6, "stating": 4, "names": 3, "generic": 1,
                                           "without_material": 1})
        aluminium = data["materials"][0]
        self.assertEqual((aluminium["name"], aluminium["density_g_cm3"], aluminium["densities_g_cm3"],
                          aluminium["parts"], aluminium["solids"], aluminium["part_names"]),
                         ("Aluminum 6061", None, [2.7, 2.71], 2, 3, ["bar", "plate"]))
        self.assertEqual([m["name"] for m in data["materials"]], ["Aluminum 6061", "Copper", "Generic"])
        self.assertEqual((data["generic"], data["without_material"], data["notes"]), (["cover"], ["nut"], ["a note"]))
        text = step_materials.format_report(data)
        self.assertIn('STEP materials: 4 of 5 parts (6 solids) state one of 3 names; "Generic" on 1, nothing on 1', text)
        self.assertRegex(text, r"Aluminum 6061\s+-\s+2\s+bar, plate\s+<- its parts state 2\.70, 2\.71")
        self.assertRegex(text, r"Copper\s+-\s+1\s+wire\n")
        self.assertRegex(text, r"Generic\s+1\.00\s+1\s+cover\s+<- Generic: Inventor's placeholder at 1 g/cm3")
        self.assertRegex(text, r"\(none\)\s+-\s+1\s+nut\s+<- no material")

    def test_a_generic_name_with_two_densities_keeps_both_flags(self):
        parts = {"1": StepMaterial("Generic", 1.), "2": StepMaterial("Generic", 1.1)}
        text = step_materials.format_report(step_materials.report(parts, ["1", "2"], {"1": "a", "2": "b"}))
        self.assertRegex(text, r"Generic\s+-\s+2\s+a, b\s+<- Generic: Inventor's placeholder at 1 g/cm3, not a "
                               r"material; its parts state 1\.00, 1\.10")

    def test_an_unnamed_part_is_listed_once(self):
        data = step_materials.report({"4#b1": StepMaterial("Copper", 8.96), "4#b2": StepMaterial("Copper", 8.96)},
                                     ["4#b1", "4#b2", "5#b1", "5#b2"], {})
        self.assertEqual((data["materials"][0]["part_names"], data["without_material"]), (["4"], ["5"]))


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class SubShape(unittest.TestCase):
    """Inventor puts some materials on the label of the part's one solid, not on the part."""

    def test_a_part_takes_the_material_of_its_sub_shapes(self):
        from OCC.Core.BRep import BRep_Builder
        from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox
        from OCC.Core.TCollection import TCollection_HAsciiString
        from OCC.Core.TDocStd import TDocStd_Document
        from OCC.Core.TopoDS import TopoDS_Compound
        from OCC.Core.XCAFDoc import XCAFDoc_DocumentTool
        from hepcad.convert import label_id

        document = TDocStd_Document("MDTV-XCAF")
        tool = XCAFDoc_DocumentTool.ShapeTool(document.Main())
        materials = XCAFDoc_DocumentTool.MaterialTool(document.Main())

        def compound(*solids):
            shape, builder = TopoDS_Compound(), BRep_Builder()
            builder.MakeCompound(shape)
            for solid in solids:
                builder.Add(shape, solid)
            return shape

        def state(label, name, density):
            materials.SetMaterial(label, TCollection_HAsciiString(name), TCollection_HAsciiString(""), density,
                                  TCollection_HAsciiString("density measure"),
                                  TCollection_HAsciiString("POSITIVE_RATIO_MEASURE"))

        one, two, three, four, five = (BRepPrimAPI_MakeBox(float(k), 1., 1.).Shape() for k in (1, 2, 3, 4, 5))
        single = tool.AddShape(compound(one), False)
        state(tool.AddSubShape(single, one), "Copper", 8.96)
        double = tool.AddShape(compound(two, three), False)
        state(tool.AddSubShape(double, two), "Copper", 8.96)
        state(tool.AddSubShape(double, three), "Steel", 7.85)
        plain = tool.AddShape(BRepPrimAPI_MakeBox(1., 1., 1.).Shape(), False)
        state(plain, "Steel", 7.85)
        # the part's material, which OCCT puts on its first solid, reaches its other body too
        half = tool.AddShape(compound(four, five), False)
        state(tool.AddSubShape(half, four), "Copper", 8.96)
        tool.AddSubShape(half, five)
        a, b, c, d = label_id(single), label_id(double), label_id(plain), label_id(half)

        with tempfile.NamedTemporaryFile("w", suffix=".step", delete=False) as handle:
            handle.write(INVENTOR)
        try:
            found, notes = step_materials.read(tool, handle.name, [a, b, f"{b}#b1", f"{b}#b2", c, f"{c}@pruned",
                                                                   f"{d}#b1", f"{d}#b2"],
                                               {f"{b}#b1": two, f"{b}#b2": three, f"{d}#b1": four, f"{d}#b2": five})
        finally:
            os.unlink(handle.name)
        self.assertEqual(found, {a: StepMaterial("Copper", 8.96), f"{b}#b1": StepMaterial("Copper", 8.96),
                                 f"{b}#b2": StepMaterial("Steel", 7.85), c: StepMaterial("Steel", 7.85),
                                 f"{c}@pruned": StepMaterial("Steel", 7.85), f"{d}#b1": StepMaterial("Copper", 8.96),
                                 f"{d}#b2": StepMaterial("Copper", 8.96)})
        self.assertEqual(notes, [f"{b}: its sub-shapes state 2 different materials; none is carried"])


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class Brackets(unittest.TestCase):
    """The generated bracket assembly, converted with and without --materials-from-step."""

    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix="hepcad_step_materials")
        cls.folder = cls.temporary.name
        cls.step = os.path.join(cls.folder, "brackets.step")
        made = subprocess.run([sys.executable, MAKE_BRACKETS, cls.step], capture_output=True, text=True, timeout=600)
        assert made.returncode == 0, made.stderr[-2000:]

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def convert(self, tag, *options):
        out = os.path.join(self.folder, tag)
        command = [sys.executable, CONVERTER, self.step, "--output-folder", out, "--jobs", "1", *options]
        result = subprocess.run(command, capture_output=True, text=True, timeout=900)
        self.assertEqual(result.returncode, 0, result.stdout[-2000:] + result.stderr[-3000:])
        with open(os.path.join(out, "scene.json")) as handle:
            scene = json.load(handle)
        with open(os.path.join(out, "geom.C")) as handle:
            macro = handle.read()
        return scene, macro, result.stdout

    def test_names_and_densities_as_stated(self):
        scene, macro, stdout = self.convert("step", "--materials-from-step")
        self.assertIn("--materials-from-step: 4 of 5 solids state a material", stdout)
        solids = {s["name"]: s for s in scene["solids"] if s["kind"] != "assembly"}
        for part, (name, density) in STATED.items():
            self.assertEqual(solids[part]["material"], name)
            self.assertEqual(solids[part]["material_source"], "step")
            self.assertEqual((solids[part]["cad_material"], solids[part]["cad_density_g_cm3"]), (name, density))
        self.assertEqual(solids["hex-nut"]["material"], "Default")
        self.assertNotIn("cad_material", solids["hex-nut"])
        materials = {m["name"]: m for m in scene["materials"]}
        for name, density in STATED.values():
            self.assertEqual(materials[name], {
                "name": name, "resolved": False, "nist": None, "density_g_cm3": density, "radlen_cm": None,
                "intlen_cm": None, "note": "Name and density as the STEP file states them; no composition.",
                "cad_material": name, "origin": "step"})
        self.assertIn('new TGeoMaterial("Stainless Steel, 440C", 0., 0., 7.75);', macro)
        self.assertIn("// STEP material: Aluminum 6061", macro)
        self.assertIn('STEP materials: 4 of 5 parts (5 solids) state one of 4 names; "Generic" on 1, nothing on 1',
                      stdout)
        self.assertRegex(stdout, r"shaft\s+<- Generic: Inventor's placeholder")
        with open(os.path.join(self.folder, "step", "step_materials.json")) as handle:
            report = json.load(handle)
        self.assertEqual({m["name"]: (m["density_g_cm3"], m["part_names"]) for m in report["materials"]},
                         {name: (density, [part]) for part, (name, density) in STATED.items()})
        self.assertEqual((report["generic"], report["without_material"]), (["shaft"], ["hex-nut"]))

    def test_a_bom_row_ranks_above_the_step(self):
        bom = os.path.join(self.folder, "bom.csv")
        with open(bom, "w") as handle:
            handle.write("type,kind,number,revision,name,mass,material\nCAD,Mechanical/Part,,,shaft,,G4_Fe\n")
        scene, _, _ = self.convert("bom", "--materials-from-step", "--materials-csv", bom)
        solids = {s["name"]: s for s in scene["solids"] if s["kind"] != "assembly"}
        self.assertEqual(solids["shaft"]["material"], "G4_Fe")
        self.assertNotIn("material_source", solids["shaft"])
        self.assertEqual(solids["shaft"]["cad_material"], "Generic")  # still what the file states
        self.assertEqual(solids["baseplate"]["material"], "Aluminum 6061")
        self.assertNotIn("Generic", {m["name"] for m in scene["materials"]})

    def test_a_step_name_that_is_also_a_bom_material_takes_the_boms_meaning(self):
        bom = os.path.join(self.folder, "bom_steel.csv")
        with open(bom, "w") as handle:
            handle.write("type,kind,number,revision,name,mass,material\nCAD,Mechanical/Part,,,hex-nut,,Steel\n")
        scene, _, stdout = self.convert("bom_steel", "--materials-from-step", "--materials-csv", bom)
        self.assertIn("WARNING: --materials-from-step: 'Steel' is also a BOM material, and its parts take the BOM's "
                      "meaning of it", stdout)
        materials = {m["name"]: m for m in scene["materials"]}
        self.assertNotIn("origin", materials["Steel"])

    def test_without_the_option_the_file_names_nothing(self):
        scene, macro, stdout = self.convert("plain")
        self.assertNotIn("--materials-from-step", stdout)
        self.assertEqual({s.get("material") for s in scene["solids"] if s["kind"] != "assembly"}, {"Default"})
        self.assertFalse(any("cad_material" in s or "material_source" in s for s in scene["solids"]))
        self.assertEqual([m["name"] for m in scene["materials"]], ["Default"])
        self.assertNotIn("STEP material", macro)
        self.assertFalse(os.path.exists(os.path.join(self.folder, "plain", "step_materials.json")))

    # --- the explicit materials mode: the STEP name ranks just above --materials-default

    def definitions(self):
        """A table that says what three of the STEP names mean, and a GDML map that gives the shaft another material."""
        table = os.path.join(self.folder, "step_defs.csv")
        with open(table, "w") as handle:
            handle.write("name,density_g_cm3,composition,also_known_as\n"
                         "Aluminum 6061,2.7,Al:0.98 Mg:0.01 Si:0.006 Cu:0.004,\n"
                         "Steel,7.85,Fe:0.998 C:0.002,\n"
                         "\"Stainless Steel, 440C\",7.75,Fe:0.8 Cr:0.17 C:0.01 Mn:0.01 Si:0.01,\n")
        gdml = os.path.join(self.folder, "step_map.gdml")
        with open(gdml, "w") as handle:
            handle.write('<?xml version="1.0" encoding="UTF-8"?>\n<gdml>\n<materials>\n'
                         '  <material name="Shaft_Steel"><D value="7.9" unit="g/cm3"/>'
                         '<fraction n="0.99" ref="G4_Fe"/><fraction n="0.01" ref="G4_C"/></material>\n'
                         '</materials>\n<structure>\n'
                         '  <volume name="shaft"><materialref ref="Shaft_Steel"/><solidref ref="s"/></volume>\n'
                         '</structure>\n</gdml>\n')
        return ["--materials-defs", table, "--materials-defs", gdml, "--assign-from-gdml", gdml]

    def test_a_gdml_map_overrides_the_step_name(self):
        out = os.path.join(self.folder, "map")
        scene, macro, stdout = self.convert("map", "--materials-from-step", *self.definitions(),
                                            "--assign", "^hex-nut$=G4_Fe")
        solids = {s["name"]: s for s in scene["solids"] if s["kind"] != "assembly"}
        self.assertEqual((solids["shaft"]["material"], solids["shaft"]["material_source"]), ("Shaft_Steel", "gdml:shaft"))
        self.assertEqual(solids["shaft"]["cad_material"], "Generic")
        for part in ("baseplate", "angle", "screw"):
            self.assertEqual((solids[part]["material"], solids[part]["material_source"]), (STATED[part][0], "step"))
        with open(os.path.join(out, "materials_report.json")) as handle:
            rows = {row["part"]: row for row in json.load(handle)["parts"]}
        self.assertEqual(rows["shaft"]["overrides"], [{"by": "step", "material": "Generic"}])
        self.assertEqual(rows["baseplate"]["defined_by"], "step_defs.csv:2")
        self.assertEqual(rows["shaft"]["defined_by"], "step_map.gdml:4")
        self.assertRegex(stdout, r"shaft\s+Shaft_Steel\s+gdml:shaft.*\(overrides step = Generic\)")
        self.assertIn('new TGeoMixture("Stainless Steel, 440C", 5, 7.75)', macro)

    def test_the_standard_library_names_its_entry_and_an_assign_overrides_it(self):
        out = os.path.join(self.folder, "library")
        scene, macro, stdout = self.convert("library", "--materials-from-step", "--materials-library", "standard",
                                            "--assign", "^angle$=S235JR", "--assign", "^shaft$=AISI316L",
                                            "--assign", "^hex-nut$=AISI304", "--assign", "^screw$=AISI304")
        solids = {s["name"]: s for s in scene["solids"] if s["kind"] != "assembly"}
        self.assertEqual({p: solids[p]["material"] for p in STATED},
                         {"baseplate": "AA6061", "angle": "S235JR", "screw": "AISI304", "shaft": "AISI316L"})
        with open(os.path.join(out, "materials_report.json")) as handle:
            report = json.load(handle)
        rows = {row["part"]: row for row in report["parts"]}
        self.assertEqual((rows["baseplate"]["assigned_by"], rows["baseplate"]["defined_by"]), ("step", "library standard"))
        self.assertEqual(rows["screw"]["overrides"], [{"by": "step", "material": "Stainless Steel, 440C"}])
        self.assertIn("Aluminum 6061 is AA6061 of the standard library", report["notes"])
        self.assertIn('new TGeoMixture("AA6061", 5, 2.7)', macro)
        self.assertEqual(scene["converter"]["options"].get("materials_library"), "standard")
        # the STEP density against the definition's: 7.75 for the screw is 3.1 % from AISI304's 8.00
        self.assertEqual((rows["screw"]["step_density_g_cm3"], rows["screw"]["step_density_apart_percent"]), (7.75, 3.1))
        self.assertEqual((rows["baseplate"]["step_density_g_cm3"], rows["baseplate"]["step_density_apart_percent"]), (2.7, None))
        self.assertEqual((rows["shaft"]["step_density_g_cm3"], rows["hex-nut"]["step_density_g_cm3"]), (None, None))
        self.assertEqual(report["warnings"], ["screw: the STEP file states 7.75 g/cm3 for Stainless Steel, 440C, "
                                              "3.1 % from AISI304 at 8 g/cm3"])
        self.assertRegex(stdout, r"screw\s+AISI304\s+--assign \^screw\$.*<- STEP 7.75, 3.1 % apart")

    def test_a_step_name_without_definition_stops(self):
        out = os.path.join(self.folder, "undefined")
        result = subprocess.run([sys.executable, CONVERTER, self.step, "--output-folder", out, "--materials-from-step",
                                 "--materials-default", "G4_Galactic"], capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 4)
        self.assertIn("ERROR: 4 material names have no definition:", result.stderr)
        self.assertRegex(result.stderr, r"Aluminum 6061\s+no such NIST material.*; the STEP file states it: define it "
                                        r"with --materials-defs, or name another with --assign or --assign-from-gdml")
        self.assertRegex(result.stderr, r"Generic\s+no such NIST material; the STEP file states it:")

    def test_a_part_that_states_nothing_is_named(self):
        out = os.path.join(self.folder, "nothing")
        result = subprocess.run([sys.executable, CONVERTER, self.step, "--output-folder", out, "--materials-from-step",
                                 *self.definitions()], capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 4)
        self.assertRegex(result.stderr, r"hex-nut\s+nothing names it, and the STEP file states none\. Add:")

    def test_the_starter_takes_the_step_names(self):
        out = os.path.join(self.folder, "starter")
        result = subprocess.run([sys.executable, CONVERTER, self.step, "--output-folder", out, "--materials-from-step",
                                 "--materials-init", out], capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 0, result.stderr[-2000:])
        with open(os.path.join(out, "parts.csv")) as handle:
            parts = handle.read()
        self.assertIn("baseplate,Aluminum 6061,step", parts)
        self.assertIn('screw,"Stainless Steel, 440C",step', parts)
        with open(os.path.join(out, "materials.csv")) as handle:
            materials = handle.read().splitlines()
        for start in ("Aluminum 6061,,,,density 2.7 from the STEP file?; AA6061 of --materials-library standard?",
                      '"Stainless Steel, 440C",,,,density 7.75 from the STEP file?; AISI440C of --materials-library standard?',
                      "Steel,,,,density 7.85 from the STEP file?; G4_"):
            self.assertTrue(any(line.startswith(start) for line in materials), (start, materials))
        self.assertTrue(any(line.startswith("Generic,,,,") and "density" not in line for line in materials), materials)

    def test_media_sidecar_alone_is_refused(self):
        out = os.path.join(self.folder, "media")
        result = subprocess.run([sys.executable, CONVERTER, self.step, "--output-folder", out, "--materials-from-step",
                                 "--media-json", os.path.join(HERE, "fixtures", "materials", "roundtrip_media.json")],
                                capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 2)
        self.assertIn("--materials-from-step with --media-json needs the explicit materials mode", result.stderr)


if __name__ == "__main__":
    unittest.main()
