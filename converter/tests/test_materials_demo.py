# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The tutorial's demo stave through the converter's new options: every planned command and error. Needs pythonOCC."""

import json
import os
import subprocess
import sys
import tempfile
import unittest

try:
    import OCC  # noqa: F401
    HAVE_OCC = True
except ImportError:
    HAVE_OCC = False

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
CONVERTER = os.path.join(REPO, "converter", "hepcad", "convert.py")
EX = os.path.join(REPO, "examples", "materials")
STEP = os.path.join(EX, "demo_stave.step")
BOM = os.path.join(EX, "bom.csv")
DEFS = os.path.join(EX, "materials.csv")
PARTS = os.path.join(EX, "parts.csv")
HEADER = os.path.join(EX, "DemoMaterials.h")
STD = "default=2,10,-20,-0.01,-0.3,0.1,-0.8"
AIRP = "Air=1,15,10,-1,-0.1,0.1,-10"
ROUTE_A = ["--materials-csv", BOM, "--materials-defs", DEFS, "--assign", "Shim=TECAPEEKCF30", "--close-interior", "Pipe=WATER",
           "--medium", STD, "--medium", AIRP]


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class Demo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix="hepcad_materials_demo")
        cls.folder = cls.temporary.name

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def convert(self, tag, *options, step=STEP):
        out = os.path.join(self.folder, tag)
        command = [sys.executable, CONVERTER, step, "--output-folder", out, "--csg", "auto", "--jobs", "1", *options]
        result = subprocess.run(command, capture_output=True, text=True, timeout=900)
        return out, result

    def report(self, out):
        with open(os.path.join(out, "materials_report.json")) as handle:
            return json.load(handle)

    def scene(self, out):
        with open(os.path.join(out, "scene.json")) as handle:
            return json.load(handle)

    def test_route_a(self):
        out, result = self.convert("a", *ROUTE_A)
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertIn("Materials: 8 parts, 0 from default, 0 guessed", result.stdout)
        self.assertRegex(result.stdout, r"Screw_M2\s+Steel304L\s+bom:row 7\s+materials\.csv:7\s+7\.90\s+12\.63\s+<- 60 % apart")
        report = self.report(out)
        self.assertEqual(report["summary"], {"parts": 8, "from_default": 0, "guessed": 0})
        rows = {r["part"]: r for r in report["parts"]}
        self.assertEqual(rows["Pipe_interior"]["assigned_by"], "--close-interior Pipe")
        self.assertEqual(rows["Shim"]["assigned_by"], "--assign Shim")
        scene = self.scene(out)
        self.assertEqual(scene["version"], 2)
        materials = {m["name"]: m for m in scene["materials"]}
        self.assertNotIn("Default", materials)
        self.assertEqual(materials["Air"]["medium"]["ifield"], 1.)
        self.assertEqual(materials["Kapton"]["medium"]["tmaxfd"], -20.)
        self.assertEqual(materials["G4_Si"]["nist"], "G4_Si")
        self.assertEqual({s["name"]: s.get("material_source") for s in scene["solids"]}["Shim"], "--assign Shim")
        with open(os.path.join(out, "geom.C")) as handle:
            macro = handle.read()
        self.assertIn('new TGeoMixture("CARBONFIBERM46J", 3, 1.48)', macro)
        self.assertNotIn("med_Default", macro)
        self.assertNotIn("FIXME", macro)
        self.assertTrue(os.path.exists(os.path.join(out, "materials.gdml")))

    def test_part_without_material(self):
        _, result = self.convert("noassign", "--materials-csv", BOM, "--materials-defs", DEFS, "--close-interior", "Pipe=WATER")
        self.assertEqual(result.returncode, 4)
        self.assertIn("ERROR: 1 part has no material:", result.stderr)
        self.assertRegex(result.stderr, r"Shim\s+no BOM row\. Add:\s+--assign '\^Shim\$=<MATERIAL>'")
        self.assertIn("--materials-default G4_Galactic", result.stderr)

    def test_materials_default_selects_and_is_reported(self):
        out, result = self.convert("default", "--materials-csv", BOM, "--materials-defs", DEFS, "--close-interior", "Pipe=WATER",
                                   "--materials-default", "G4_Galactic")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertIn("Materials: 8 parts, 1 from default, 0 guessed", result.stdout)
        rows = {r["part"]: r for r in self.report(out)["parts"]}
        self.assertEqual(rows["Shim"]["material"], "G4_Galactic")
        self.assertEqual(rows["Shim"]["defined_by"], "nist:G4_Galactic")

    def test_vacuum_is_a_name_without_definition(self):
        _, result = self.convert("vacuum", "--materials-csv", BOM, "--materials-defs", DEFS, "--close-interior", "Pipe=WATER",
                                 "--materials-default", "Vacuum")
        self.assertEqual(result.returncode, 4)
        self.assertRegex(result.stderr, r"Vacuum\s+no such NIST material")

    def test_materials_gdml_warnings_are_printed(self):
        heavy = os.path.join(self.folder, "heavy.xml")
        with open(heavy, "w") as handle:
            handle.write('''<materials><element name="Hx" formula="H" Z="1"><atom value="2.014"/></element>
                <material name="Heavy"><D value="1"/><fraction n="1" ref="Hx"/></material></materials>''')
        out, result = self.convert("heavy", "--materials-defs", heavy, "--materials-defs", DEFS, "--assign", "Frame=Heavy",
                                   "--assign", "Clip=WATER", "--materials-default", "G4_Galactic")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertRegex(result.stdout, r"WARNING: .*element H has A = ")
        self.assertTrue(self.report(out)["warnings"])

    def test_materials_init_takes_assign_into_account(self):
        starter = os.path.join(self.folder, "starter_assign")
        _, result = self.convert("init2", "--materials-init", starter, "--materials-csv", BOM, "--assign", "Shim=TECAPEEKCF30")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        with open(os.path.join(starter, "parts.csv")) as handle:
            self.assertIn("Shim,TECAPEEKCF30,--assign Shim", handle.read())

    def test_assign_typo(self):
        _, result = self.convert("typo", *ROUTE_A, "--assign", "Shmi=Kapton")
        self.assertEqual(result.returncode, 4)
        self.assertIn("--assign Shmi=Kapton matches no part", result.stderr)

    def test_close_interior_typo(self):
        _, result = self.convert("typo2", "--materials-defs", DEFS, "--materials-csv", BOM, "--assign", "Shim=Kapton",
                                 "--close-interior", "Pipee=WATER")
        self.assertEqual(result.returncode, 4)
        self.assertIn("--close-interior Pipee=WATER matches no part", result.stderr)

    def test_close_interior_looks_at_the_part_itself_and_not_its_parents(self):
        _, result = self.convert("parent", "--materials-csv", PARTS, "--materials-defs", DEFS, "--close-interior", "DemoStave=WATER")
        self.assertEqual(result.returncode, 4)
        self.assertIn("--close-interior DemoStave=WATER matches no part", result.stderr)
        self.assertNotIn("Interior of", result.stdout)

    def test_route_b(self):
        out, result = self.convert("b", "--materials-csv", PARTS, "--materials-defs", DEFS, "--close-interior", "Pipe=WATER")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        rows = {r["part"]: r for r in self.report(out)["parts"]}
        self.assertEqual(rows["Shim"]["assigned_by"], "parts:row 8")
        self.assertEqual(rows["Frame"]["material"], "CARBONFIBERM46J")

    def test_route_d_header(self):
        out, result = self.convert("d", "--materials-csv", BOM, "--materials-defs", HEADER + ":defineDemoMaterials",
                                   "--materials-defs", DEFS,
                                   "--assign", "Shim=TECAPEEKCF30", "--close-interior", "Pipe=WATER", "--medium", STD)
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        materials = {m["name"]: m for m in self.scene(out)["materials"]}
        self.assertEqual(materials["Air"]["medium"]["fieldm"], 15.)
        self.assertEqual(materials["Air"]["medium_source"], "source")
        self.assertEqual(materials["G4_Si"]["medium_source"], "--medium default")

    def test_route_e_stops_on_names_without_definition(self):
        _, result = self.convert("e", "--materials-csv", BOM, "--materials-default", "G4_Galactic")
        self.assertEqual(result.returncode, 4)
        self.assertIn("material names have no definition", result.stderr)
        self.assertRegex(result.stderr, r"Air\s+no such NIST material; closest is G4_AIR \(not used unless named\)")
        self.assertRegex(result.stderr, r"Kapton\s+no such NIST material; closest is G4_KAPTON")
        self.assertRegex(result.stderr, r"St\. Steel EN 1\.4306 \(304L\)\s+no such NIST material; closest is G4_STAINLESS-STEEL")

    def test_allow_guessed_marks_guesses(self):
        out, result = self.convert("guess", "--materials-csv", BOM, "--materials-defs", DEFS, "--materials-default", "Stainless Steel 304",
                                   "--allow-guessed-materials", "--close-interior", "Pipe=WATER")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertIn("1 guessed", result.stdout)
        self.assertIn("GUESSED", result.stdout)

    def test_allow_guessed_never_guesses_a_family_name(self):
        _, result = self.convert("guess-family", "--materials-csv", BOM, "--materials-defs", DEFS, "--materials-default",
                                 "Stainless Steel", "--allow-guessed-materials", "--close-interior", "Pipe=WATER")
        self.assertEqual(result.returncode, 4)
        self.assertIn("Stainless Steel  it names a material family, not one material; candidates:", result.stderr)

    def test_materials_init_then_fill_in(self):
        starter = os.path.join(self.folder, "starter")
        _, result = self.convert("init", "--materials-init", starter, "--materials-csv", BOM)
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertFalse(os.path.exists(os.path.join(self.folder, "init", "geom.C")), "nothing is converted")
        with open(os.path.join(starter, "parts.csv")) as handle:
            parts = handle.read()
        with open(os.path.join(starter, "materials.csv")) as handle:
            materials = handle.read()
        self.assertIn("part,material,source", parts)
        self.assertIn("Frame,CARBONFIBERM46J,bom row 2", parts)
        self.assertIn("Shim,,NO BOM ROW", parts)
        self.assertIn("name,density_g_cm3,composition,also_known_as,suggestion", materials)
        self.assertIn("Kapton,,,,Kapton of --materials-library standard?; G4_KAPTON?", materials)
        self.assertIn("Air,,,,Air of --materials-library standard?; G4_AIR?", materials)
        self.assertIn("St. Steel EN 1.4306 (304L),,,,AISI304L of --materials-library standard?; G4_STAINLESS-STEEL?", materials)
        self.assertIn("CARBONFIBERM46J,,,,", materials)
        self.assertNotIn("G4_Si", materials)
        filled = os.path.join(starter, "parts_filled.csv")
        with open(filled, "w") as handle:
            handle.write(parts.replace("Shim,,NO BOM ROW", "Shim,TECAPEEKCF30,by hand"))
        out, result = self.convert("fromstarter", "--materials-csv", filled, "--materials-defs", DEFS, "--close-interior", "Pipe=WATER")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertIn("Materials: 8 parts, 0 from default, 0 guessed", result.stdout)

    def test_overrides(self):
        out, result = self.convert("over", *ROUTE_A, "--assign", "Clip=Kapton")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertIn("(overrides bom:row 6 = TECAPEEKCF30)", result.stdout)

    def test_media_sidecar_ranks_below_assign_in_the_explicit_mode(self):
        media = os.path.join(HERE, "fixtures", "materials", "roundtrip_media.json")
        out, result = self.convert("media", "--media-json", media, "--materials-default", "G4_Galactic", "--assign", "Clip=G4_Si",
                                   "--close-interior", "Pipe=WATER")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        rows = {r["part"]: r for r in self.report(out)["parts"]}
        self.assertEqual(rows["Frame"]["assigned_by"], "--media-json")
        self.assertEqual(rows["Frame"]["material"], "CARBONFIBERM46J")
        self.assertEqual(rows["Clip"]["assigned_by"], "--assign Clip")
        materials = {m["name"]: m for m in self.scene(out)["materials"]}
        self.assertEqual(materials["Air"]["medium"]["fieldm"], 15.)

    def test_the_bom_matcher_is_selected_by_nothing_explicit(self):
        out, result = self.convert("old", "--materials-csv", BOM, "--close-interior", "Pipe=G4_WATER")
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertFalse(os.path.exists(os.path.join(out, "materials_report.json")))
        self.assertFalse(os.path.exists(os.path.join(out, "materials.gdml")))
        self.assertIn("med_Default", open(os.path.join(out, "geom.C")).read())
        self.assertIn("FIXME", open(os.path.join(out, "geom.C")).read())
        self.assertIn("Default", {m["name"] for m in self.scene(out)["materials"]})

    def test_the_bom_matcher_with_a_part_column_in_the_bom(self):
        """On main a header naming a Part column means nothing; the same command line must give the same files."""
        with open(BOM) as handle:
            text = handle.read()
        self.assertIn("PartNumber", text)
        renamed = os.path.join(self.folder, "bom_part_column.csv")
        with open(renamed, "w") as handle:
            handle.write(text.replace("PartNumber", "Part", 1))
        plain, first = self.convert("old_plain", "--materials-csv", BOM)
        out, second = self.convert("old_part", "--materials-csv", renamed)
        self.assertEqual(first.returncode, 0, first.stderr[-3000:])
        self.assertEqual(second.returncode, 0, second.stderr[-3000:])
        self.assertIn("Matched 6 CAD logical volumes", second.stdout)
        self.assertFalse(os.path.exists(os.path.join(out, "materials_report.json")))
        with open(os.path.join(plain, "geom.C")) as a, open(os.path.join(out, "geom.C")) as b:
            self.assertEqual(a.read().replace(plain, ""), b.read().replace(out, ""))

    def test_a_parts_table_in_the_bom_matcher_stops_before_any_geometry(self):
        out, result = self.convert("parts_bom_matcher", "--materials-csv", PARTS, "--close-interior", "Pipe=G4_WATER")
        self.assertEqual(result.returncode, 2)
        self.assertIn("parts.csv is a part,material table, which needs the explicit mode", result.stderr)
        self.assertFalse(os.path.exists(os.path.join(out, "geom.C")))

    def test_the_mode_line(self):
        _, result = self.convert("mode_line", *ROUTE_A)
        self.assertIn("Materials: explicit mode (selected by --materials-defs)", result.stdout)


CARD = os.path.join(HERE, "fixtures", "materials", "card")


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class Card(unittest.TestCase):
    """The invented card through the converter, with its STEP written at test time."""

    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix="hepcad_materials_card")
        cls.folder = cls.temporary.name
        cls.step = os.path.join(cls.folder, "card.step")
        subprocess.run([sys.executable, os.path.join(CARD, "make_card_step.py"), os.path.join(CARD, "card.gdml"), cls.step],
                       check=True, capture_output=True, timeout=300)

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def convert(self, tag, *options):
        out = os.path.join(self.folder, tag)
        command = [sys.executable, CONVERTER, self.step, "--output-folder", out, "--csg", "auto", "--jobs", "1", *options]
        return out, subprocess.run(command, capture_output=True, text=True, timeout=900)

    def test_first_run_stops_with_every_trap(self):
        _, result = self.convert("first", "--materials-defs", os.path.join(CARD, "card_materials.xml"),
                                 "--assign-from-gdml", os.path.join(CARD, "card.gdml"))
        self.assertEqual(result.returncode, 4)
        for needle in ("15 materials use lowercase <d>", "Socket_Body (line 79): fractions sum to 0.9900",
                       "Optic_Module (line 95): references Lens_mount; closest is Lens_Mount (case differs)",
                       "Logic_Block (line 65): references Bond_Alloy, which is defined nowhere", "--gdml-lenient"):
            self.assertIn(needle, result.stderr)

    def test_second_run_finds_the_names_on_the_parents(self):
        out, result = self.convert("second", "--gdml-lenient", "--materials-defs", os.path.join(CARD, "card_materials.xml"),
                                   "--materials-defs", os.path.join(CARD, "card_extra.csv"),
                                   "--assign-from-gdml", os.path.join(CARD, "card.gdml"))
        self.assertEqual(result.returncode, 0, result.stderr[-3000:])
        self.assertIn("Materials: 12 parts, 0 from default, 0 guessed", result.stdout)
        self.assertIn('<composite ref="G4_C"> read as the element', result.stdout)
        self.assertIn("volumes not in the STEP: trayWorld", result.stdout)
        with open(os.path.join(out, "materials_report.json")) as handle:
            report = json.load(handle)
        rows = {r["matched_name"]: r for r in report["parts"]}
        self.assertEqual(len(rows), 12)
        self.assertEqual(rows["Base_Layer"]["material"], "Laminate_Core")
        self.assertEqual(rows["Base_Layer"]["part"], "Plain_Block")
        self.assertEqual(rows["Base_Layer"]["assigned_by"], "gdml:Base_Layer")
        self.assertEqual(rows["filter_bank_02"]["material"], "Under_Fill")
        self.assertEqual(rows["optic_00"]["material"], "Optic_Module")
        self.assertTrue(all(r["part"].startswith("Plain_Block") for r in report["parts"]))
        self.assertTrue(any("lowercase <d> read as <D>" in w for w in report["warnings"]))
        self.assertTrue(any("Lens_mount read as Lens_Mount" in w for w in report["warnings"]))
        self.assertTrue(any("fractions sum to 0.9900, normalised" in w for w in report["warnings"]))


if __name__ == "__main__":
    unittest.main()
