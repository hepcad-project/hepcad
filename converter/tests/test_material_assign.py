# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Which part gets which material name, and the report: synthetic part lists, neither OCC nor ROOT."""

import json
import math
import os
import re
import shlex
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import material_assign, material_gdml, material_tables  # noqa: E402
from hepcad.material_assign import Part, Sources, parse_assign  # noqa: E402
from hepcad.materials import DefinitionSet, MaterialsError, NistDatabase  # noqa: E402
from hepcad.step_materials import StepMaterial  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NIST = NistDatabase.load(os.path.join(REPO, "converter", "hepcad", "data", "g4_nist_database", "G4_NIST_DB.json"))
EXAMPLE = os.path.join(REPO, "examples", "materials")
CARD = os.path.join(HERE, "fixtures", "materials", "card")


def part(name, *levels, generated_from=None, lid=None):
    return Part(id=lid or name, name=name, chain=[[name]] + [list(level) for level in levels],
                generated_from=generated_from)


def demo_parts():
    top = ["DemoStave"]
    return [part(n, top) for n in ("Frame", "AirGap", "Sensor", "Shim", "Pipe", "Clip", "Screw_M2")] + \
        [part("Pipe_interior", top, generated_from="Pipe", lid="Pipe#i1")]


def demo_defs():
    defs = DefinitionSet(NIST)
    material_tables.read_definitions(os.path.join(EXAMPLE, "materials.csv"), defs)
    return defs


def demo_sources(**overrides):
    arguments = dict(rows=material_tables.read_bom(os.path.join(EXAMPLE, "bom.csv")),
                     interiors={"Pipe#i1": ("WATER", "Pipe")})
    arguments.update(overrides)
    return Sources(**arguments)


class Ranks(unittest.TestCase):
    def test_bom_rows_and_interior(self):
        rows = {a.part.name: a for a in material_assign.assign(demo_parts(), demo_sources(
            rules=[parse_assign("Shim=TECAPEEKCF30")]))}
        self.assertEqual(rows["Frame"].material, "CARBONFIBERM46J")
        self.assertEqual(rows["Frame"].assigned_by, "bom:row 2")
        self.assertEqual(rows["Screw_M2"].assigned_by, "bom:row 7")
        self.assertEqual(rows["Shim"].assigned_by, "--assign Shim")
        self.assertEqual(rows["Pipe_interior"].material, "WATER")
        self.assertEqual(rows["Pipe_interior"].assigned_by, "--close-interior Pipe")

    def test_assign_beats_the_bom_and_shows_what_it_overrode(self):
        rows = {a.part.name: a for a in material_assign.assign(demo_parts(), demo_sources(
            rules=[parse_assign("Shim=TECAPEEKCF30"), parse_assign("Clip=Kapton")]))}
        clip = rows["Clip"]
        self.assertEqual(clip.material, "Kapton")
        self.assertEqual(clip.assigned_by, "--assign Clip")
        self.assertEqual(clip.overrides, [("bom:row 6", "TECAPEEKCF30")])
        self.assertEqual(rows["Frame"].overrides, [])

    def test_all_ranks(self):
        one = [part("P", ["Up"])]
        rows = lambda **k: material_assign.assign(one, Sources(**k))[0]
        table = [material_tables.TableRow(3, "P", "P", "Tab", math.nan, "parts")]
        gdml = {"P": material_gdml.VolumeMaterial("Gd", "x.gdml", 9)}
        media = {"P": "Med"}
        rule = [parse_assign("P=Asg")]
        everything = dict(rules=rule, media_parts=media, gdml_volumes=gdml, rows=table, default="Def")
        self.assertEqual(rows(**everything).assigned_by, "--assign P")
        everything.pop("rules")
        self.assertEqual(rows(**everything).assigned_by, "--media-json")
        everything.pop("media_parts")
        self.assertEqual(rows(**everything).assigned_by, "gdml:P")
        everything.pop("gdml_volumes")
        self.assertEqual(rows(**everything).assigned_by, "parts:row 3")
        everything.pop("rows")
        self.assertEqual(rows(**everything).assigned_by, "--materials-default")
        self.assertTrue(rows(**everything).from_default)
        with self.assertRaises(MaterialsError):
            rows()

    def test_default_is_not_an_override(self):
        rows = material_assign.assign([part("P")], Sources(rules=[parse_assign("P=A")], default="Vacuum"))
        self.assertEqual(rows[0].overrides, [])


class ParentNames(unittest.TestCase):
    def test_gdml_walks_up_nearest_first(self):
        parts = [part("Plain_Block", ["Base_Layer"], ["sampleCard"], lid="1"),
                 part("Plain_Block001", ["filter_bank_02"], ["sampleCard"], lid="2")]
        gdml = material_gdml.read_structure(os.path.join(CARD, "card.gdml"))
        rows = material_assign.assign(parts, Sources(gdml_volumes=gdml))
        self.assertEqual(rows[0].material, "Laminate_Core")
        self.assertEqual(rows[0].assigned_by, "gdml:Base_Layer")
        self.assertEqual(rows[0].matched_name, "Base_Layer")
        self.assertEqual(rows[1].assigned_by, "gdml:filter_bank_02")

    def test_nearest_parent_wins_for_every_source(self):
        parts = [part("Leaf", ["Near"], ["Far"])]
        rules = [parse_assign("Far=F"), parse_assign("Near=N")]
        row = material_assign.assign(parts, Sources(rules=rules))[0]
        self.assertEqual(row.material, "N")
        self.assertEqual(row.assigned_by, "--assign Near (via Near)")
        table = [material_tables.TableRow(2, "Far", "Far", "F", math.nan, "parts"),
                 material_tables.TableRow(3, "Near", "Near", "N", math.nan, "parts")]
        row = material_assign.assign(parts, Sources(rows=table))[0]
        self.assertEqual(row.assigned_by, "parts:row 3 (via Near)")
        self.assertEqual(row.material, "N")

    def test_two_parents_at_one_level_that_disagree_stop(self):
        parts = [part("Leaf", ["A", "B"])]
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign(parts, Sources(rules=[parse_assign("^A$=X"), parse_assign("^B$=Y")]))
        self.assertIn("Leaf", str(caught.exception))
        self.assertIn("A", str(caught.exception))

    def test_two_parents_that_agree_are_fine(self):
        parts = [part("Leaf", ["A", "B"])]
        rows = material_assign.assign(parts, Sources(rules=[parse_assign("^A$=X"), parse_assign("^B$=X")]))
        self.assertEqual(rows[0].material, "X")


class Generated(unittest.TestCase):
    def test_assign_does_not_capture_interiors(self):
        rows = {a.part.name: a for a in material_assign.assign(demo_parts(), demo_sources(
            rules=[parse_assign("Pipe=Kapton"), parse_assign("Shim=Kapton")]))}
        self.assertEqual(rows["Pipe"].material, "Kapton")
        self.assertEqual(rows["Pipe_interior"].material, "WATER")
        self.assertEqual(rows["Pipe_interior"].overrides, [])

    def test_assign_aimed_only_at_an_interior_matches_nothing(self):
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign(demo_parts(), demo_sources(rules=[parse_assign("Pipe_interior=Air"),
                                                                     parse_assign("Shim=Kapton")]))
        self.assertIn("Pipe_interior", str(caught.exception))
        self.assertIn("matches no part", str(caught.exception))

    def test_bom_row_does_not_capture_an_interior(self):
        rows = material_assign.assign([part("Pipe_interior", generated_from="Pipe", lid="i")],
                                      Sources(rows=[material_tables.TableRow(2, "Pipe", "Pipe", "Kapton", 1., "bom")],
                                              interiors={"i": ("WATER", "Pipe")}))
        self.assertEqual(rows[0].material, "WATER")


class Errors(unittest.TestCase):
    def test_part_without_material_prints_the_line_to_add(self):
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign(demo_parts(), demo_sources())
        text = str(caught.exception)
        self.assertIn("ERROR: 1 part has no material:", text)
        self.assertRegex(text, r"Shim\s+no BOM row\. Add:\s+--assign '\^Shim\$=<MATERIAL>'")
        self.assertIn("--materials-default G4_Galactic", text)

    def test_every_such_part_is_listed(self):
        parts = [part("A"), part("B"), part("C")]
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign(parts, Sources())
        text = str(caught.exception)
        self.assertIn("ERROR: 3 parts have no material:", text)
        for name in ("--assign '^A$=", "--assign '^B$=", "--assign '^C$="):
            self.assertIn(name, text)

    def test_the_printed_hint_pasted_back_matches_the_part(self):
        for name in ("Bracket(1)", "Pin+Socket", "Clip_D2_H3,5", "St. Steel 1.4306", "a=b", "it's", "x[2]*"):
            with self.assertRaises(MaterialsError) as caught:
                material_assign.assign([part(name)], Sources())
            line = next(l for l in str(caught.exception).splitlines() if "--assign" in l)
            argument = shlex.split(line.split("--assign", 1)[1])[0]
            rule = parse_assign(argument.replace("<MATERIAL>", "Kapton"))
            found = material_assign.assign([part(name), part("other" + name)], Sources(rules=[rule], default="Air"))
            self.assertEqual([a.material for a in found], ["Kapton", "Air"], name)

    def test_two_parts_of_one_name_print_one_hint(self):
        parts = [part("Clip", lid="1"), part("Clip", lid="2"), part("Shim", lid="3")]
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign(parts, Sources())
        text = str(caught.exception)
        self.assertIn("ERROR: 3 parts have no material:", text)
        self.assertEqual(text.count("--assign"), 2, text)

    def test_assign_that_matches_nothing_is_an_error(self):
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign(demo_parts(), demo_sources(rules=[parse_assign("Shim=Kapton"), parse_assign("Shmi=Kapton")]))
        self.assertIn("--assign Shmi=Kapton matches no part", str(caught.exception))

    def test_empty_bom_material_is_no_material(self):
        table = [material_tables.TableRow(4, "P", "P", "", 1., "bom")]
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign([part("P")], Sources(rows=table))
        self.assertIn("row 4", str(caught.exception))

    def test_empty_bom_material_takes_the_default_when_there_is_one(self):
        table = [material_tables.TableRow(4, "P", "P", "", 1., "bom")]
        row = material_assign.assign([part("P")], Sources(rows=table, default="Vacuum"))[0]
        self.assertEqual(row.material, "Vacuum")
        self.assertTrue(row.from_default)

    def test_duplicate_rows_that_disagree_stop(self):
        table = [material_tables.TableRow(2, "P", "P", "A", 1., "bom"), material_tables.TableRow(3, "P", "P", "B", 1., "bom")]
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign([part("P")], Sources(rows=table))
        self.assertIn("row 2", str(caught.exception))
        self.assertIn("row 3", str(caught.exception))
        agree = [material_tables.TableRow(2, "P", "P", "A", 1., "bom"), material_tables.TableRow(3, "P", "P", "A", 1., "bom")]
        self.assertEqual(material_assign.assign([part("P")], Sources(rows=agree))[0].material, "A")

    def test_bad_assign_syntax(self):
        for bad in ("nothing", "=A", "B=", "(unclosed=A"):
            with self.assertRaises(ValueError, msg=bad):
                parse_assign(bad)


class BomMatching(unittest.TestCase):
    def test_part_number_then_name_then_substring_on_the_part_itself(self):
        table = [material_tables.TableRow(2, "PN-1", "Other", "A", 0., "bom"),
                 material_tables.TableRow(3, "X", "Named", "B", 0., "bom"),
                 material_tables.TableRow(4, "PN0", "Y", "C", 0., "bom"),
                 material_tables.TableRow(5, "PN02", "Y", "D", 0., "bom")]
        rows = material_assign.assign([part("PN-1"), part("Named"), part("PN02_004")], Sources(rows=table))
        self.assertEqual(rows[0].material, "A")
        self.assertEqual(rows[1].material, "B")
        self.assertEqual(rows[2].material, "D", "the longest part number found in the name")
        self.assertEqual(rows[2].assigned_by, "bom:row 5 (part number in name)")

    def test_substring_does_not_walk_up(self):
        table = [material_tables.TableRow(2, "Stave", "Stave", "A", 0., "bom")]
        with self.assertRaises(MaterialsError):
            material_assign.assign([part("Leaf", ["Outer_Stave_top"])], Sources(rows=table))

    def test_exact_on_a_parent_beats_substring_on_the_part(self):
        table = [material_tables.TableRow(2, "Lea", "Lea", "S", 0., "bom"), material_tables.TableRow(3, "Up", "Up", "U", 0., "bom")]
        rows = material_assign.assign([part("Leaf", ["Up"])], Sources(rows=table))
        self.assertEqual(rows[0].material, "U")


class Resolution(unittest.TestCase):
    def assigned(self, **k):
        return material_assign.assign(demo_parts(), demo_sources(rules=[parse_assign("Shim=TECAPEEKCF30")], **k))

    def test_names_without_definition_stop_with_their_closest_nist(self):
        assignments = self.assigned()
        with self.assertRaises(MaterialsError) as caught:
            material_assign.resolve_names(assignments, DefinitionSet(NIST))
        text = str(caught.exception)
        self.assertIn("ERROR: 6 material names have no definition:", text)
        self.assertRegex(text, r"Air\s+no such NIST material; closest is G4_AIR \(not used unless named\)")
        self.assertRegex(text, r"Kapton\s+no such NIST material; closest is G4_KAPTON")
        self.assertRegex(text, r"St\. Steel EN 1\.4306 \(304L\)\s+no such NIST material; closest is G4_STAINLESS-STEEL")
        self.assertRegex(text, r"CARBONFIBERM46J\s+no such NIST material")
        self.assertNotIn("G4_Si ", text)

    def test_guesses_need_the_flag_and_are_marked(self):
        assignments = material_assign.assign([part("P")], Sources(default="Kapton"))
        guessed = lambda name: ("G4_KAPTON", 0.9) if name == "Kapton" else None
        with self.assertRaises(MaterialsError):
            material_assign.resolve_names(assignments, DefinitionSet(NIST), guess=None)
        resolved = material_assign.resolve_names(assignments, DefinitionSet(NIST), guess=guessed)
        self.assertEqual(resolved["Kapton"].nist, "G4_KAPTON")
        self.assertTrue(resolved["Kapton"].guessed)
        self.assertEqual(resolved["Kapton"].origin, "guess:G4_KAPTON score 0.90")

    def test_unusable_guess_still_stops(self):
        assignments = material_assign.assign([part("P")], Sources(default="Nonsense"))
        with self.assertRaises(MaterialsError):
            material_assign.resolve_names(assignments, DefinitionSet(NIST), guess=lambda name: None)


class Media(unittest.TestCase):
    STD = [0., 2., 10., -20., -0.01, -0.3, 0.1, -0.8]
    AIR = [0., 1., 15., 10., -1., -0.1, 0.1, -10.]

    def resolved(self):
        defs = demo_defs()
        return {name: defs.resolve(name) for name in ("Air", "Kapton", "G4_Si")}

    def test_parse(self):
        self.assertEqual(material_assign.parse_medium("default=2,10,-20,-0.01,-0.3,0.1,-0.8"), ("default", self.STD))
        self.assertEqual(material_assign.parse_medium("Air=1,15,10,-1,-0.1,0.1,-10"), ("Air", self.AIR))
        self.assertEqual(material_assign.parse_medium("A=1,0,2,3,4,5,6,7"), ("A", [1., 0., 2., 3., 4., 5., 6., 7.]))
        for bad in ("A=1,2", "default", "A=x,1,2,3,4,5,6"):
            with self.assertRaises(ValueError, msg=bad):
                material_assign.parse_medium(bad)

    def test_precedence(self):
        resolved = self.resolved()
        resolved["Kapton"].medium = list(self.AIR)
        material_assign.apply_media(resolved, {"default": self.STD, "G4_Si": [0.] + self.STD[1:-1] + [-9.]}, in_field=(2., 10.))
        self.assertEqual(resolved["Air"].medium, self.STD)
        self.assertEqual(resolved["Air"].medium_source, "--medium default")
        self.assertEqual(resolved["Kapton"].medium, self.AIR, "the source's own parameters stay")
        self.assertEqual(resolved["Kapton"].medium_source, "source")
        self.assertEqual(resolved["G4_Si"].medium_source, "--medium G4_Si")

    def test_in_field_and_nothing(self):
        resolved = self.resolved()
        material_assign.apply_media(resolved, {}, in_field=(2., 10.))
        self.assertIsNone(resolved["Air"].medium)
        self.assertEqual(resolved["Air"].medium_source, "--in-field")
        resolved = self.resolved()
        material_assign.apply_media(resolved, {}, in_field=None)
        self.assertEqual(resolved["Air"].medium_source, "none")

    def test_unknown_medium_name_stops(self):
        with self.assertRaises(MaterialsError) as caught:
            material_assign.apply_media(self.resolved(), {"Airr": self.STD}, in_field=None)
        self.assertIn("Airr", str(caught.exception))


class Report(unittest.TestCase):
    def report(self):
        parts = demo_parts()
        defs = demo_defs()
        assignments = material_assign.assign(parts, demo_sources(rules=[parse_assign("Shim=TECAPEEKCF30")]))
        resolved = material_assign.resolve_names(assignments, defs)
        material_assign.apply_media(resolved, {}, in_field=None)
        volumes = {"Frame": 8., "Sensor": 0.16, "Shim": 0.08, "Pipe": 0.879646, "Clip": 2.4, "AirGap": 3.2, "Screw_M2": 0.00942478}
        return material_assign.build_report(assignments, resolved, defs, volumes)

    def test_rows_match_the_tutorial(self):
        report = self.report()
        self.assertEqual(report["summary"], {"parts": 8, "from_default": 0, "guessed": 0})
        rows = {r["part"]: r for r in report["parts"]}
        frame = rows["Frame"]
        self.assertEqual((frame["material"], frame["assigned_by"], frame["defined_by"]),
                         ("CARBONFIBERM46J", "bom:row 2", "materials.csv:2"))
        self.assertEqual(rows["Sensor"]["defined_by"], "nist:G4_Si")
        self.assertEqual(rows["Air" + "Gap"]["defined_by"], "materials.csv:6")
        self.assertEqual(rows["Pipe_interior"]["defined_by"], "materials.csv:5")
        self.assertEqual(rows["Screw_M2"]["material"], "Steel304L")
        self.assertAlmostEqual(rows["Screw_M2"]["bom_density_g_cm3"], 12.63, places=2)
        self.assertEqual(rows["Screw_M2"]["density_apart_percent"], 60)
        self.assertIsNone(rows["Frame"]["density_apart_percent"])
        self.assertAlmostEqual(rows["Frame"]["bom_density_g_cm3"], 1.48, places=2)
        self.assertEqual(rows["Shim"]["bom_row"], "no row")
        self.assertIsNone(rows["AirGap"]["bom_density_g_cm3"], "a mass of 0 gives no density")

    def test_printed_table(self):
        text = material_assign.format_report(self.report())
        self.assertIn("Materials: 8 parts, 0 from default, 0 guessed", text)
        lines = text.splitlines()
        header = next(line for line in lines if line.startswith("part"))
        for column in ("material", "assigned by", "defined by", "g/cm3", "BOM g/cm3"):
            self.assertIn(column, header)
        self.assertRegex(text, r"Frame\s+CARBONFIBERM46J\s+bom:row 2\s+materials\.csv:2\s+1\.48\s+1\.48")
        self.assertRegex(text, r"AirGap\s+Air\s+bom:row 3\s+materials\.csv:6\s+0\.00114\s+-")
        self.assertRegex(text, r"Shim\s+TECAPEEKCF30\s+--assign Shim\s+materials\.csv:3\s+1\.38\s+no row")
        self.assertRegex(text, r"Pipe_interior\s+WATER\s+--close-interior Pipe\s+materials\.csv:5\s+1\.00\s+-")
        self.assertRegex(text, r"Screw_M2\s+Steel304L\s+bom:row 7\s+materials\.csv:7\s+7\.90\s+12\.63\s+<- 60 % apart")
        names = [line.split()[0] for line in lines if line and line.split()[0] in
                 ("Frame", "AirGap", "Sensor", "Shim", "Pipe", "Pipe_interior", "Clip", "Screw_M2")]
        self.assertEqual(names, ["Frame", "AirGap", "Sensor", "Shim", "Pipe", "Pipe_interior", "Clip", "Screw_M2"])

    def test_overrides_are_printed(self):
        parts = demo_parts()
        defs = demo_defs()
        assignments = material_assign.assign(parts, demo_sources(rules=[parse_assign("Shim=TECAPEEKCF30"), parse_assign("Clip=Kapton")]))
        resolved = material_assign.resolve_names(assignments, defs)
        material_assign.apply_media(resolved, {}, in_field=None)
        text = material_assign.format_report(material_assign.build_report(assignments, resolved, defs, {}))
        self.assertIn("(overrides bom:row 6 = TECAPEEKCF30)", text)

    def test_override_by_another_name_of_the_same_material_is_not_shown(self):
        defs = demo_defs()
        table = [material_tables.TableRow(2, "P", "P", "St. Steel EN 1.4306 (304L)", 0., "bom")]
        assignments = material_assign.assign([part("P")], Sources(rules=[parse_assign("P=Steel304L")], rows=table))
        resolved = material_assign.resolve_names(assignments, defs)
        material_assign.apply_media(resolved, {}, in_field=None)
        report = material_assign.build_report(assignments, resolved, defs, {})
        self.assertEqual(report["parts"][0]["overrides"], [])

    def test_identical_compositions_and_nist_neighbours_are_noted(self):
        defs = DefinitionSet(NIST)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "t.csv")
            with open(path, "w") as handle:
                handle.write("name,density_g_cm3,composition,also_known_as\nWATER,1.0,H:0.1118983 O:0.8881017,\nK,1.4,C:0.5 H:0.5,\nAcr,1.2,C:0.5 H:0.5,\n")
            material_tables.read_definitions(path, defs)
        assignments = material_assign.assign([part("P"), part("Q")],
                                             Sources(rules=[parse_assign("^P$=G4_WATER"), parse_assign("^Q$=WATER")]))
        resolved = material_assign.resolve_names(assignments, defs)
        material_assign.apply_media(resolved, {}, in_field=None)
        report = material_assign.build_report(assignments, resolved, defs, {})
        self.assertEqual(report["same_composition"], [["Acr", "K"]])
        neighbours = {n["nist"]: n for n in report["nist_neighbours"]}
        self.assertEqual(neighbours["G4_WATER"]["defined"], "WATER")
        self.assertIn("G4_WATER", json.dumps(report))


class StepDensity(unittest.TestCase):
    """The STEP density of each part against its material's, with --materials-from-step."""

    def report(self, step):
        parts = [part("near"), part("far", lid="far#b1"), part("far", lid="far#b2"), part("generic"), part("none"),
                 part("unstated")]
        assignments = material_assign.assign(parts, Sources(rules=[parse_assign(".=G4_Al")]))
        defs = DefinitionSet(NIST)
        resolved = material_assign.resolve_names(assignments, defs)
        material_assign.apply_media(resolved, {}, in_field=None)
        return material_assign.build_report(assignments, resolved, defs, {}, step=step)

    def test_beyond_two_percent_warns_once(self):
        step = {"near": StepMaterial("Al", 2.72), "far#b1": StepMaterial("Al 7075", 2.81),
                "far#b2": StepMaterial("Al 7075", 2.81), "generic": StepMaterial("Generic", 1.),
                "none": StepMaterial("Al", None)}
        report = self.report(step)
        rows = {r["id"]: r for r in report["parts"]}
        self.assertEqual((rows["near"]["step_density_g_cm3"], rows["near"]["step_density_apart_percent"]), (2.72, None))
        self.assertEqual((rows["far#b1"]["step_density_g_cm3"], rows["far#b1"]["step_density_apart_percent"]), (2.81, 4.1))
        for lid in ("generic", "none", "unstated"):
            self.assertEqual((rows[lid]["step_density_g_cm3"], rows[lid]["step_density_apart_percent"]), (None, None))
        far = [w for w in report["warnings"] if w.startswith("far:")]
        self.assertEqual(far, ["far: the STEP file states 2.81 g/cm3 for Al 7075, 4.1 % from G4_Al at 2.699 g/cm3"])
        self.assertEqual(len([w for w in report["warnings"] if "STEP file" in w]), 1)
        self.assertIn("<- STEP 2.81, 4.1 % apart", material_assign.format_report(report))

    def test_no_keys_without_the_step_names(self):
        report = self.report(None)
        self.assertFalse([key for row in report["parts"] for key in row if key.startswith("step_")])


class Chains(unittest.TestCase):
    def test_build_parts_walks_placements_breadth_first(self):
        names = {"t": "Top", "a": "A", "b": "B", "l": "Leaf", "m": "Shared"}
        placements = [("t", "a", None), ("a", "b", None), ("b", "l", None), ("t", "m", None), ("a", "m", None)]
        parts = {p.id: p for p in material_assign.build_parts(["l", "m"], names, placements, {})}
        self.assertEqual(parts["l"].chain, [["Leaf"], ["B"], ["A"], ["Top"]])
        self.assertEqual(parts["m"].chain, [["Shared"], ["Top", "A"]])

    def test_generated_parts_sit_behind_their_part(self):
        names = {"t": "Top", "l": "Pipe", "l#i1": "Pipe_interior", "z": "Zed"}
        placements = [("t", "l", None), ("t", "l#i1", None), ("t", "z", None)]
        parts = material_assign.build_parts(["l", "z", "l#i1"], names, placements, {"l#i1": "l"})
        self.assertEqual([p.name for p in parts], ["Pipe", "Pipe_interior", "Zed"])
        self.assertEqual(parts[1].generated_from, "l")

    def test_a_shared_name_at_two_depths_appears_once(self):
        names = {"t": "S", "a": "S", "l": "S"}
        parts = material_assign.build_parts(["l"], names, [("t", "a", None), ("a", "l", None)], {})
        self.assertEqual(parts[0].chain, [["S"]])


if __name__ == "__main__":
    unittest.main()
