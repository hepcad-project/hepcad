# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""What selects the explicit materials mode, and how --materials-csv tells a BOM from a parts table: pure Python."""

import os
import re
import sys
import tempfile
import unittest
from types import SimpleNamespace

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import material_assign, material_channel, material_tables  # noqa: E402
from hepcad.material_assign import Part, Sources  # noqa: E402
from hepcad.materials import MaterialsError  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NIST_JSON = os.path.join(REPO, "converter", "hepcad", "data", "g4_nist_database", "G4_NIST_DB.json")
BOM_WITH_PART = "Type,Subtype,Part,Rev,Name,Mass,Material\nCAD,Mechanical/Part,Frame,1,Frame,0.01,Kapton\n"
OPTIONS = ("materials_defs", "materials_library", "assign", "assign_from_gdml", "materials_default", "medium", "gdml_lenient",
           "allow_guessed_materials", "materials_init")


def arguments(**overrides):
    values = dict(materials_csv=None, media_json=None, g4_nist_json=None, bom_mass_unit="kg")
    values.update({option: None for option in OPTIONS})
    values.update(overrides)
    return SimpleNamespace(**values)


def write(folder, name, text):
    path = os.path.join(folder, name)
    with open(path, "w") as handle:
        handle.write(text)
    return path


class Selection(unittest.TestCase):
    def test_a_bom_with_a_part_column_stays_in_the_bom_matcher(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "bom.csv", BOM_WITH_PART)
            self.assertFalse(material_channel.selects_explicit_mode(arguments(materials_csv=path)))

    def test_a_parts_table_selects_nothing_and_stops_in_the_bom_matcher(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "parts.csv", "part,material\nFrame,Kapton\n")
            self.assertFalse(material_channel.selects_explicit_mode(arguments(materials_csv=path)))
            message = material_channel.check_bom_matcher_table(arguments(materials_csv=path))
        self.assertEqual(message, "parts.csv is a part,material table, which needs the explicit mode: "
                                  "add --materials-defs or --materials-default")

    def test_a_parts_table_with_a_byte_order_mark_is_a_parts_table(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "parts.csv")
            with open(path, "w", encoding="utf-8-sig") as handle:
                handle.write("part,material\nFrame,Kapton\n")
            self.assertIsNotNone(material_channel.check_bom_matcher_table(arguments(materials_csv=path)))
            rows = material_tables.read_parts(path)
        self.assertEqual([(r.line, r.name) for r in rows], [(2, "Frame")])

    def test_the_bom_matcher_keeps_a_bom_and_a_file_that_is_neither(self):
        with tempfile.TemporaryDirectory() as folder:
            for text in (BOM_WITH_PART, "part,material\nCAD,Mechanical/Part,Frame,1,Frame,0.01,Kapton\n", "a,b\n1,2\n", ""):
                path = write(folder, "t.csv", text)
                self.assertIsNone(material_channel.check_bom_matcher_table(arguments(materials_csv=path)), text)
        self.assertIsNone(material_channel.check_bom_matcher_table(arguments(materials_csv="/no/such/file.csv")))

    def test_the_mode_line_names_the_option_that_selected_it(self):
        self.assertTrue(material_channel.mode_line(arguments()).startswith("Materials: BOM matcher;"))
        self.assertEqual(material_channel.mode_line(arguments(medium=["default=1,2,3,4,5,6,7"])),
                         "Materials: explicit mode (selected by --medium)")

    def test_materials_csv_is_not_read_to_choose_the_mode(self):
        self.assertFalse(material_channel.selects_explicit_mode(arguments(materials_csv="/no/such/file.csv")))

    def test_every_explicit_option_selects_it(self):
        for option in OPTIONS:
            self.assertTrue(material_channel.selects_explicit_mode(arguments(**{option: "x"})), option)


class PartsTable(unittest.TestCase):
    def test_rows_and_line_numbers(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "p.csv", "# comment\npart,material,source\nFrame,Kapton,by hand\nShim,,\n")
            rows = material_tables.read_parts(path)
        self.assertEqual([(r.line, r.name, r.material, r.source) for r in rows],
                         [(3, "Frame", "Kapton", "parts"), (4, "Shim", "", "parts")])

    def test_a_file_without_the_columns_stops(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "bom.csv", "Type,Subtype,PartNumber,Rev,Name,Mass,Material\n")
            with self.assertRaises(MaterialsError) as caught:
                material_tables.read_parts(path)
        self.assertIn("part", str(caught.exception))
        self.assertIn("material", str(caught.exception))

    def test_a_row_names_a_part_exactly_and_never_a_substring(self):
        with tempfile.TemporaryDirectory() as folder:
            rows = material_tables.read_parts(write(folder, "p.csv", "part,material\nClip,Kapton\n"))
        with self.assertRaises(MaterialsError) as caught:
            material_assign.assign([Part("1", "Clip_Holder", [["Clip_Holder"]])], Sources(rows=rows))
        self.assertIn("Clip_Holder", str(caught.exception))
        found = material_assign.assign([Part("1", "Clip", [["Clip"]])], Sources(rows=rows))[0]
        self.assertEqual(found.assigned_by, "parts:row 2")

    def test_a_bom_row_still_matches_inside_the_name(self):
        with tempfile.TemporaryDirectory() as folder:
            rows = material_tables.read_bom(write(folder, "bom.csv", BOM_WITH_PART))
        found = material_assign.assign([Part("1", "Frame_004", [["Frame_004"]])], Sources(rows=rows))[0]
        self.assertEqual(found.assigned_by, "bom:row 2 (part number in name)")


class ChannelInputs(unittest.TestCase):
    def channel(self, **overrides):
        return material_channel.Channel(arguments(**overrides), NIST_JSON)

    def test_a_parts_table_fills_the_rows(self):
        with tempfile.TemporaryDirectory() as folder:
            channel = self.channel(materials_csv=write(folder, "p.csv", "# hand-made\npart,material\nFrame,Kapton\n"),
                                   materials_default="G4_Galactic")
        self.assertEqual([(r.source, r.line) for r in channel.sources.rows], [("parts", 3)])

    def test_a_bom_with_a_part_column_is_a_bom_in_the_explicit_mode(self):
        with tempfile.TemporaryDirectory() as folder:
            channel = self.channel(materials_csv=write(folder, "bom.csv", BOM_WITH_PART), materials_default="G4_Galactic")
        self.assertEqual([r.source for r in channel.sources.rows], ["bom"])

    def test_any_bom_row_makes_a_bom_whatever_the_header(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "part,material\nCAD,Mechanical/Part,Frame,1,Frame,0.01,Kapton\n")
            channel = self.channel(materials_csv=path, materials_default="G4_Galactic")
        self.assertEqual([r.source for r in channel.sources.rows], ["bom"])

    def test_a_table_that_is_neither_stops(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "name,mass\nFrame,1\n")
            with self.assertRaises(MaterialsError) as caught:
                self.channel(materials_csv=path, materials_default="G4_Galactic")
        self.assertIn("neither a BOM", str(caught.exception))
        self.assertIn(path, str(caught.exception))

    def test_a_missing_file_stops(self):
        with self.assertRaises(MaterialsError) as caught:
            self.channel(materials_csv="/no/such/file.csv", materials_default="G4_Galactic")
        self.assertIn("/no/such/file.csv", str(caught.exception))

    def test_a_name_only_a_gdml_map_gives_says_to_pass_the_file_as_definitions(self):
        gdml = ('<gdml><materials><material name="Map_Steel"><D value="7.9"/><fraction n="1" ref="G4_Fe"/></material>'
                '</materials><structure><volume name="Box"><materialref ref="Map_Steel"/></volume></structure></gdml>')
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "map.gdml", gdml)
            channel = self.channel(assign_from_gdml=[path])
            with self.assertRaises(MaterialsError) as caught:
                channel.run(["1"], {"1": "Box"}, [], {"1": 1.})
            self.assertIn(f"--assign-from-gdml {path} names it but is not read for definitions", str(caught.exception))
            channel = self.channel(assign_from_gdml=[path], materials_defs=[path])
            channel.run(["1"], {"1": "Box"}, [], {"1": 1.})
        self.assertEqual(channel.material_of("1"), "Map_Steel")

    def test_close_interior_matches_the_own_name_and_a_rule_without_a_part_stops(self):
        channel = self.channel(materials_default="G4_Galactic")
        match = channel.interior_matcher([(re.compile("Pipe"), "WATER"), (re.compile("Pipee"), "WATER")])
        self.assertEqual(match("1", "Pipe_outer"), "WATER")
        self.assertIsNone(match("2", "Frame"))
        with self.assertRaises(MaterialsError) as caught:
            channel.record_interiors({})
        self.assertIn("--close-interior Pipee=WATER matches no part", str(caught.exception))


class Starter(unittest.TestCase):
    """--materials-init applies every assignment source and writes what is still missing."""

    NAMES = {"t": "Top", "a": "ByAssign", "g": "ByGdml", "b": "ByTable", "n": "Nothing", "m": "ByMedia"}
    PLACED = [("t", key, None) for key in "agbnm"]

    def start(self, folder, **overrides):
        channel = material_channel.Channel(arguments(**overrides), NIST_JSON)
        channel.write_starter(os.path.join(folder, "s"), list("agbnm"), self.NAMES, self.PLACED)
        with open(os.path.join(folder, "s", "parts.csv")) as handle:
            parts = handle.read()
        with open(os.path.join(folder, "s", "materials.csv")) as handle:
            return parts, handle.read()

    def test_every_source_counts(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "p.csv", "part,material\nByTable,G4_Cu\nByAssign,G4_Al\n")
            gdml = write(folder, "g.gdml", '<gdml><structure><volume name="ByGdml"><materialref ref="Unknown_G"/></volume></structure></gdml>')
            media = write(folder, "m.json", '{"media": {}, "parts": {"ByMedia": "Unknown_M"}}')
            parts, materials = self.start(folder, materials_csv=table, assign=["^ByAssign$=G4_Si"], assign_from_gdml=[gdml], media_json=media)
        self.assertIn("ByAssign,G4_Si,--assign ^ByAssign$", parts)
        self.assertIn("ByGdml,Unknown_G,gdml:ByGdml", parts)
        self.assertIn("ByTable,G4_Cu,parts row 2", parts)
        self.assertIn("ByMedia,Unknown_M,--media-json", parts)
        self.assertIn("Nothing,,NO ROW IN THE PARTS TABLE", parts)
        self.assertIn("Unknown_G,,,,", materials)
        self.assertIn("Unknown_M,,,,", materials)
        self.assertNotIn("G4_Si", materials)

    def test_a_rule_that_matches_nothing_does_not_stop_the_starter(self):
        with tempfile.TemporaryDirectory() as folder:
            parts, _ = self.start(folder, assign=["^Nope$=G4_Si"])
        self.assertIn("ByTable,,NOTHING NAMES IT", parts)

    def test_an_empty_material_cell_is_named_as_that_row(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "p.csv", "part,material\nByTable,\nByAssign,G4_Al\n")
            parts, _ = self.start(folder, materials_csv=table)
        self.assertIn("ByTable,,PARTS ROW 2 GIVES NO MATERIAL", parts)
        self.assertIn("Nothing,,NO ROW IN THE PARTS TABLE", parts)

    def test_parents_that_disagree_are_named_as_a_conflict(self):
        names = {"a": "Left", "b": "Right", "l": "Leaf"}
        placed = [("a", "l", None), ("b", "l", None)]
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "p.csv", "part,material\nLeft,G4_Cu\nRight,G4_Al\n")
            channel = material_channel.Channel(arguments(materials_csv=table, materials_default=None), NIST_JSON)
            channel.write_starter(os.path.join(folder, "s"), ["l"], names, placed)
            with open(os.path.join(folder, "s", "parts.csv")) as handle:
                parts = handle.read()
        self.assertIn("Leaf,,CONFLICT: its parents disagree: Left says G4_Cu and Right says G4_Al", parts)
        self.assertNotIn("NO ROW", parts)


if __name__ == "__main__":
    unittest.main()
