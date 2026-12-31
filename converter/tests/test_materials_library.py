# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The standard materials library (--materials-library standard): its entries, its aliases and their rank; pure Python."""

import csv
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
from hepcad import material_assign, material_channel, material_emit, material_library  # noqa: E402
from hepcad.materials import MaterialsError, NistDatabase  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NIST_JSON = os.path.join(REPO, "converter", "hepcad", "data", "g4_nist_database", "G4_NIST_DB.json")
NIST = NistDatabase.load(NIST_JSON)
OPTIONS = ("materials_defs", "materials_library", "assign", "assign_from_gdml", "materials_default", "medium",
           "gdml_lenient", "allow_guessed_materials", "materials_init")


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


class Entries(unittest.TestCase):
    def setUp(self):
        self.library, self.aliases = material_library.load("standard", NIST)

    def test_twenty_to_thirty_entries_each_naming_its_standard_and_source(self):
        self.assertTrue(20 <= len(self.library.definitions) <= 30, len(self.library.definitions))
        with open(material_library.paths("standard")[0]) as handle:
            text = handle.read()
        for name in self.library.definitions:
            self.assertRegex(text, rf"<!-- {re.escape(name)}: .+\. .+ -->\n    <material name=\"{re.escape(name)}\"", name)

    def test_every_entry_resolves_with_a_density_and_fractions_that_sum_to_one(self):
        for name in self.library.definitions:
            resolved = self.library.resolve(name)
            self.assertGreater(resolved.density, 0., name)
            self.assertAlmostEqual(sum(e.fraction for e in resolved.elements), 1., places=5, msg=name)
            self.assertIsNone(resolved.nist, name)

    def test_aliases_name_entries_and_never_generic_a_nist_name_or_a_vague_one(self):
        names = [alias for alias, _, _ in self.aliases]
        self.assertEqual(len(names), len(set(names)))
        for alias, entry, _ in self.aliases:
            self.assertIn(entry, self.library.definitions)
            self.assertFalse(alias.lower() == "generic" or alias.startswith("G4_"), alias)
        for vague in ("Generic", "Steel", "Aluminum", "Aluminium", "Stainless Steel", "Copper", "Titanium"):
            self.assertNotIn(vague, names)

    def test_a_broken_alias_table_stops(self):
        gdml = material_library.paths("standard")[0]
        for table, message in (("alias,entry\nGeneric,AA6061\n", "is Generic, a G4_* name or an entry's own name"),
                               ("alias,entry\nG4_Al,AA6061\n", "is Generic, a G4_* name or an entry's own name"),
                               ("alias,entry\nAA7075,AA6061\n", "is Generic, a G4_* name or an entry's own name"),
                               ("alias,entry\nAl,AA6061\nAl,AA6061\n", "is listed twice"),
                               ("alias,entry\nAl 6061,AA6061\nal_6061,AA6061\n", "is listed twice, as Al 6061 up to case"),
                               ("alias,entry\naa6061,AA6082\n", "is the entry AA6061 up to case and separators"),
                               ("alias,entry\ng4-al,AA6061\n", "is Generic, a G4_* name or an entry's own name"),
                               ("alias,entry\nAl,AA9999\n", "names no entry AA9999")):
            with tempfile.TemporaryDirectory() as folder:
                shutil.copy(gdml, os.path.join(folder, "standard.gdml"))
                write(folder, "standard_aliases.csv", table)
                with self.assertRaises(MaterialsError) as caught:
                    material_library.load("standard", NIST, folder)
            self.assertIn(message, str(caught.exception), table)


class Families(unittest.TestCase):
    def channel(self, **overrides):
        return material_channel.Channel(arguments(**overrides), NIST_JSON)

    def error(self, material, **overrides):
        channel = self.channel(assign=[f"^X$={material}"], **overrides)
        with self.assertRaises(MaterialsError) as caught:
            channel.run(["1"], {"1": "X"}, [], {"1": 1.})
        return str(caught.exception)

    def test_every_vague_name_is_a_family_of_entries_and_nist_names(self):
        library, _ = material_library.load("standard", NIST)
        families = material_library.load_families("standard", NIST)
        for vague in ("Steel", "Aluminum", "Aluminium", "Stainless Steel", "Copper", "Titanium"):
            self.assertIn(material_library.fold_name(vague), families)
        for family, candidates, _ in families.values():
            for candidate in candidates:
                self.assertTrue(candidate in library.definitions or NIST.has(candidate), (family, candidate))

    def test_a_family_name_stops_and_lists_its_candidates(self):
        for overrides in ({"materials_library": "standard"}, {"materials_default": "G4_Fe"}):
            message = self.error("copper", **overrides)
            self.assertIn("copper  it names a material family, not one material; candidates: Cu_OFE, CuCrZr", message)
            self.assertIn("G4_Cu. Pick one with --assign, a row of a parts table, or <material cad=...>", message)
            self.assertEqual("(with --materials-library standard)" in message, "materials_library" not in overrides)

    def test_a_family_name_from_step_says_so(self):
        assignments = [material_assign.Assignment(material_assign.Part("1", "X", [["X"]]), "Steel", "step", "X")]
        with self.assertRaises(MaterialsError) as caught:
            material_assign.resolve_names(assignments, self.channel(materials_library="standard").defs,
                                          family=lambda name: material_library.family_hint(name, NIST, "standard"))
        self.assertIn("Steel  the STEP file states it, and it names a material family", str(caught.exception))

    def test_your_definition_of_a_family_name_wins(self):
        with tempfile.TemporaryDirectory() as folder:
            defs = write(folder, "mine.csv", "name,density_g_cm3,composition,also_known_as\nSteel,7.85,Fe:0.99 C:0.01,\n")
            channel = self.channel(materials_defs=[defs], assign=["^X$=Steel"])
            channel.run(["1"], {"1": "X"}, [], {"1": 1.})
        self.assertEqual(channel.material_of("1"), "Steel")

    def test_a_nist_database_of_your_own_never_makes_the_library_the_error(self):
        with open(NIST_JSON) as handle:
            database = json.load(handle)
        for name in ("G4_Fe", "G4_Cu"):
            del database["materials"][name]
        with tempfile.TemporaryDirectory() as folder:
            small = write(folder, "nist.json", json.dumps(database))
            unknown = self.error("Foo", g4_nist_json=small, materials_default="G4_Al")
            family = self.error("Copper", g4_nist_json=small, materials_default="G4_Al")
        self.assertIn("Foo  no such NIST material", unknown)
        self.assertNotIn("standard.gdml", unknown + family)
        self.assertIn("candidates: Cu_OFE, CuCrZr (with --materials-library standard). Pick one", family)

    def test_a_name_only_assign_from_gdml_gives_keeps_its_note(self):
        with tempfile.TemporaryDirectory() as folder:
            placed = write(folder, "placed.gdml", '<gdml><structure><volume name="X"><materialref ref="Steel"/>'
                                                  '</volume></structure></gdml>')
            channel = self.channel(assign_from_gdml=[placed], materials_default="G4_Al")
            with self.assertRaises(MaterialsError) as caught:
                channel.run(["1"], {"1": "X"}, [], {"1": 1.})
        self.assertIn("names a material family", str(caught.exception))
        self.assertIn("names it but is not read for definitions", str(caught.exception))

    def test_a_family_name_is_never_guessed(self):
        guess = lambda name: ("G4_STAINLESS-STEEL", 0.9)  # noqa: E731
        channel = self.channel(assign=["^X$=Stainless Steel", "^Y$=St. Steel 304L"], allow_guessed_materials=True)
        with self.assertRaises(MaterialsError) as caught:
            channel.run(["1", "2"], {"1": "X", "2": "Y"}, [], {"1": 1., "2": 1.}, guess=guess)
        message = str(caught.exception)
        self.assertIn("1 material name has no definition", message)
        self.assertIn("Stainless Steel  it names a material family, not one material; candidates: AISI304", message)

    def test_a_family_without_candidates_in_the_database_stays_an_error(self):
        with open(NIST_JSON) as handle:
            database = json.load(handle)
        del database["materials"]["G4_BRONZE"]
        with tempfile.TemporaryDirectory() as folder:
            small = write(folder, "nist.json", json.dumps(database))
            channel = self.channel(assign=["^X$=Bronze"], g4_nist_json=small, allow_guessed_materials=True)
            with self.assertRaises(MaterialsError) as caught:
                channel.run(["1"], {"1": "X"}, [], {"1": 1.}, guess=lambda name: ("G4_Cu", 0.9))
        self.assertIn("Bronze  it names a material family, not one material; its candidates G4_BRONZE are not in the "
                      "NIST database. Name a material with --assign", str(caught.exception))

    def test_a_family_name_matches_with_separators_and_case_folded(self):
        for spelling in ("Stainless_Steel", "stainless-steel", " STAINLESS  steel "):
            message = self.error(spelling, materials_library="standard")
            self.assertIn(f"{spelling}  it names a material family, not one material; candidates: AISI304", message)

    def test_the_starter_suggests_an_entry_up_to_case_and_separators(self):
        with tempfile.TemporaryDirectory() as folder:
            channel = self.channel(assign=["^X$=al_6061", "^Y$=Invar-36", "^Z$=aa-6082"])
            channel.write_starter(folder, ["1", "2", "3"], {"1": "X", "2": "Y", "3": "Z"}, [])
            with open(os.path.join(folder, "materials.csv")) as handle:
                materials = handle.read()
        for row in ("al_6061,,,,AA6061 of --materials-library standard?", "Invar-36,,,,Invar36 of --materials-library standard?",
                    "aa-6082,,,,AA6082 of --materials-library standard?"):
            self.assertIn(row, materials)

    def test_other_names_keep_their_message(self):
        self.assertNotIn("family", self.error("Generic", materials_library="standard"))
        self.assertIn("no such NIST material", self.error("Steel_S355", materials_library="standard"))

    def test_a_broken_family_table_stops(self):
        gdml, aliases = material_library.paths("standard")
        for table, message in (("name,candidates\nGeneric,AA6061\n", "which a family name never is"),
                               ("name,candidates\naa6061,AA6061\n", "which a family name never is"),
                               ("name,candidates\nTungsten,W_pure\n", "which a family name never is"),
                               ("name,candidates\nSteel,S235JR\nsteel,S235JR\n", "is listed twice"),
                               ("name,candidates\nMild Steel,S235JR\nmild_steel,S235JR\n", "is listed twice"),
                               ("name,candidates\naluminum-6061,AA6061\n", "which a family name never is"),
                               ("name,candidates\nG4_Al,AA6061\n", "which a family name never is"),
                               ("name,candidates\nSteel,S999\n", "names no entry S999"),
                               ("name,candidates\nSteel,\n", "needs name,candidates"),
                               ("name,candidates\nSteel,G4_NOSUCH\n", "names no entry G4_NOSUCH")):
            with tempfile.TemporaryDirectory() as folder:
                shutil.copy(gdml, os.path.join(folder, "standard.gdml"))
                shutil.copy(aliases, os.path.join(folder, "standard_aliases.csv"))
                write(folder, "standard_families.csv", table)
                with self.assertRaises(MaterialsError) as caught:
                    material_library.load_families("standard", NIST, folder)
            self.assertIn(message, str(caught.exception), table)


class Rank(unittest.TestCase):
    def channel(self, **overrides):
        return material_channel.Channel(arguments(**overrides), NIST_JSON)

    def test_the_option_selects_the_explicit_mode(self):
        self.assertTrue(material_channel.selects_explicit_mode(arguments(materials_library="standard")))

    def test_without_the_option_no_entry_is_known(self):
        self.assertIsNone(self.channel(materials_default="G4_Galactic").defs.resolve("Aluminum 6061"))

    def test_an_alias_gives_the_entry_and_the_report_names_both(self):
        channel = self.channel(materials_library="standard", assign=["^Plate$=Aluminum 6061"])
        report = channel.run(["1"], {"1": "Plate"}, [], {"1": 1.})
        self.assertEqual(channel.material_of("1"), "AA6061")
        self.assertEqual(report["parts"][0]["defined_by"], "library standard")
        self.assertIn("Aluminum 6061 is AA6061 of the standard library", report["notes"])

    def test_an_alias_matches_with_separators_and_case_folded(self):
        channel = self.channel(materials_library="standard",
                               assign=["^A$=aluminum_6061", "^B$=STAINLESS-STEEL-304", "^C$=cu_ofe", "^D$=G4_Al"])
        report = channel.run(["1", "2", "3", "4"], {"1": "A", "2": "B", "3": "C", "4": "D"}, [], {k: 1. for k in "1234"})
        self.assertEqual([channel.material_of(i) for i in "1234"], ["AA6061", "AISI304", "Cu_OFE", "G4_Al"])
        self.assertIn("aluminum_6061 is AA6061 of the standard library", report["notes"])
        self.assertIn("STAINLESS-STEEL-304 is AISI304 of the standard library", report["notes"])

    def test_an_entry_matches_with_separators_and_case_folded(self):
        channel = self.channel(materials_library="standard", assign=["^A$=aa6061", "^B$=AA-6061", "^C$=ti_grade_2"])
        channel.run(["1", "2", "3"], {"1": "A", "2": "B", "3": "C"}, [], {k: 1. for k in "123"})
        self.assertEqual([channel.material_of(i) for i in "123"], ["AA6061", "AA6061", "Ti_Grade2"])

    def test_your_names_win_over_the_library_up_to_folding(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\n"
                                           "My_Steel,7.9,Fe:1,stainless steel 304\nInconel-718,8.2,Ni:1,\n")
            channel = self.channel(materials_library="standard", materials_defs=[table],
                                   assign=["^A$=stainless steel 304", "^B$=Stainless Steel 304", "^C$=STAINLESS_STEEL_304",
                                           "^D$=inconel 718", "^E$=Inconel 718"])
            report = channel.run(["1", "2", "3", "4", "5"], {"1": "A", "2": "B", "3": "C", "4": "D", "5": "E"}, [],
                                 {k: 1. for k in "12345"})
        # an exact spelling means what it names; the other spellings take the user's name first
        self.assertEqual([channel.material_of(i) for i in "12345"],
                         ["My_Steel", "AISI304", "My_Steel", "Inconel-718", "Inconel-718"])
        self.assertIn("Stainless Steel 304: the standard library's AISI304 by this exact spelling; stainless steel 304 "
                      "keeps your meaning in the others", report["notes"])
        self.assertIn("Inconel718: the standard library's Inconel718 by this exact spelling; Inconel-718 keeps your "
                      "meaning in the others", report["notes"])
        self.assertFalse([n for n in report["notes"] if n.startswith(("stainless", "STAINLESS", "inconel"))], report["notes"])

    def test_your_names_that_refer_to_an_entry_up_to_folding_keep_working(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\n"
                                           "aa-6082,,AA6082,\nTi-6Al-4V,4.43,Ti6Al4V:1,\nAIR,,G4_AIR,\n")
            channel = self.channel(materials_library="standard", materials_defs=[table],
                                   assign=["^A$=aa-6082", "^B$=AA6082", "^C$=Ti-6Al-4V", "^D$=Dry air", "^E$=air"])
            report = channel.run(["1", "2", "3", "4", "5"], {"1": "A", "2": "B", "3": "C", "4": "D", "5": "E"}, [],
                                 {k: 1. for k in "12345"})
        self.assertEqual([channel.material_of(i) for i in "12345"], ["AA6082", "AA6082", "Ti-6Al-4V", "Air", "AIR"])
        self.assertFalse([n for n in report["notes"] if n.startswith("AA6082")], report["notes"])
        self.assertIn("Air: the standard library's Air by this exact spelling; AIR keeps your meaning in the others",
                      report["notes"])

    def test_an_exact_alias_survives_two_of_your_names_that_fold_onto_it(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\nalloy-718,8.2,Ni:1,\n"
                                           "ALLOY 718,8.1,Ni:1,\n")
            channel = self.channel(materials_library="standard", materials_defs=[table], assign=["^A$=Alloy 718"])
            channel.run(["1"], {"1": "A"}, [], {"1": 1.})
        self.assertEqual(channel.material_of("1"), "Inconel718")

    def test_a_folded_spelling_of_an_entry_and_of_your_composition_are_noted(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\nMyMix,2.0,AA6061:0.5 G4_Si:0.5,\n")
            channel = self.channel(materials_library="standard", materials_defs=[table],
                                   assign=["^A$=aa6061", "^B$=my-mix"])
            report = channel.run(["1", "2"], {"1": "A", "2": "B"}, [], {"1": 1., "2": 1.})
        self.assertIn("aa6061 is AA6061 of the standard library", report["notes"])
        self.assertIn("MyMix: its component AA6061 is AA6061 of the standard library", report["notes"])

    def test_two_of_your_names_that_fold_together_match_only_as_written(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\nSteel-A,7.9,Fe:1,\nsteel a,7.8,Fe:1,\n")
            channel = self.channel(materials_library="standard", materials_defs=[table])
            two = write(folder, "two.csv", "name,density_g_cm3,composition,also_known_as\nInconel-718,8.2,Ni:1,\n"
                                           "inconel 718,8.1,Ni:1,\n")
            notes = self.channel(materials_library="standard", materials_defs=[two]).defs.notes
        self.assertIn("Inconel718: the standard library's Inconel718 by this exact spelling; Inconel-718 and inconel 718 "
                      "keep your meaning in the others", notes)
        self.assertEqual(channel.defs.resolve("Steel-A").name, "Steel-A")
        self.assertEqual(channel.defs.resolve("steel a").name, "steel a")
        self.assertIsNone(channel.defs.resolve("STEEL_A"))

    def test_your_definition_and_your_alias_win(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\n"
                                           "AA6061,2.71,Al:0.98 Mg:0.02,\nMy_Steel,7.9,Fe:1,Stainless Steel 304\n")
            channel = self.channel(materials_library="standard", materials_defs=[table],
                                   assign=["^A$=AA6061", "^B$=Stainless Steel 304", "^C$=AL6061"])
            report = channel.run(["1", "2", "3"], {"1": "A", "2": "B", "3": "C"}, [], {"1": 1., "2": 1., "3": 1.})
        self.assertEqual([channel.material_of(i) for i in "123"], ["AA6061", "My_Steel", "AA6061"])
        self.assertEqual({r["part"]: r["defined_by"] for r in report["parts"]}, {"A": "m.csv:2", "B": "m.csv:3", "C": "m.csv:2"})
        self.assertIn("AA6061: your definition overrides the entry of the standard library", report["notes"])
        self.assertIn("Stainless Steel 304: your meaning is kept; the standard library would map it to AISI304", report["notes"])
        self.assertIn("AL6061 is AA6061 of the standard library; your definition of AA6061 is used", report["notes"])

    def test_a_composition_that_names_an_entry_is_noted(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\nMyMix,1.5,Epoxy_DGEBA:0.5 G4_Si:0.5,\n")
            channel = self.channel(materials_library="standard", materials_defs=[table], assign=["^X$=MyMix"])
            report = channel.run(["1"], {"1": "X"}, [], {"1": 1.})
        self.assertIn("MyMix: its component Epoxy_DGEBA is Epoxy_DGEBA of the standard library", report["notes"])

    def test_a_sidecar_medium_overrides_the_entry_of_its_name(self):
        media = os.path.join(HERE, "fixtures", "materials", "roundtrip_media.json")
        channel = self.channel(materials_library="standard", media_json=media)
        self.assertIn("Air: your definition overrides the entry of the standard library", channel.defs.notes)
        self.assertIsNone(channel.defs.definitions["Air"].library)

    def test_your_alias_of_an_entry_and_an_alias_of_an_overridden_entry(self):
        with tempfile.TemporaryDirectory() as folder:
            table = write(folder, "m.csv", "name,density_g_cm3,composition,also_known_as\n"
                                           "Plate_Al,,AA6061,\nMyPEEK,1.32,C19H12O3,PEEK\n")
            channel = self.channel(materials_library="standard", materials_defs=[table],
                                   assign=["^A$=Plate_Al", "^B$=Victrex PEEK"])
            report = channel.run(["1", "2"], {"1": "A", "2": "B"}, [], {"1": 1., "2": 1.})
        self.assertEqual([channel.material_of(i) for i in "12"], ["AA6061", "MyPEEK"])
        self.assertIn("Victrex PEEK is MyPEEK: the standard library spells PEEK so, and your definitions give PEEK as MyPEEK",
                      report["notes"])

    def test_generic_stays_without_definition(self):
        channel = self.channel(materials_library="standard", assign=["^X$=Generic"])
        with self.assertRaises(Exception) as caught:
            channel.run(["1"], {"1": "X"}, [], {"1": 1.})
        self.assertIn("Generic", str(caught.exception))

    def test_unused_entries_add_no_notes(self):
        channel = self.channel(materials_library="standard", assign=["^X$=G4_Cu"])
        report = channel.run(["1"], {"1": "X"}, [], {"1": 1.})
        self.assertEqual(report["same_composition"], [])
        self.assertEqual([n for n in report["nist_neighbours"] if n["defined"] == "Cu_OFE"], [])


def _rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(line for line in handle if not line.startswith("#")))


REFERENCE = {row["entry"]: row for row in _rows(os.path.join(material_library.FOLDER, "standard_reference.csv"))}


class Validation(unittest.TestCase):
    """Every entry's density, X0 and lambda_I against its reference, within the tolerance stated per entry."""

    def setUp(self):
        self.library, _ = material_library.load("standard", NIST)
        self.resolved = {name: self.library.resolve(name) for name in self.library.definitions}

    def check(self, name, density, x0_cm, lambda_cm, where):
        row = REFERENCE[name]
        self.assertAlmostEqual(density / float(row["density_g_cm3"]), 1., delta=1e-6, msg=f"{where} {name} density")
        for value, column in ((x0_cm * density, "x0"), (lambda_cm * density, "lambda")):
            self.assertLess(abs(100. * (value / float(row[f"{column}_g_cm2"]) - 1.)), float(row[f"{column}_tolerance_percent"]),
                            f"{where} {name} {column}")

    def test_every_entry_has_one_reference(self):
        self.assertEqual(set(REFERENCE), set(self.library.definitions))

    def test_a_reference_is_fixed_and_catches_a_wrong_composition(self):
        material = self.resolved["AISI304"]
        wrong = [type(e)(e.symbol, e.z, e.a, {"Fe": 0.3, "Ni": 0.7}.get(e.symbol, 0.)) for e in material.elements]
        pairs = [(e.z, e.fraction) for e in wrong]
        with self.assertRaises(AssertionError):
            self.check("AISI304", material.density, NIST.radlen(pairs, material.density), NIST.intlen(pairs, material.density), "test")

    def test_the_converter_values(self):
        """What geom.C's negative SetRadLen, scene.json and the report carry."""
        for name, material in self.resolved.items():
            self.check(name, material.density, material.radlen, material.intlen, "converter")

    @unittest.skipIf(shutil.which("root") is None, "no root on the PATH")
    def test_as_root_builds_them_from_geom_c(self):
        """ROOT keeps the values of the negative SetRadLen as given, so this checks that geom.C carries them intact."""
        code, _ = material_emit.emit_tgeo(self.resolved)
        macro = ('#include <TGeoManager.h>\n#include <TGeoMaterial.h>\n#include <TGeoMedium.h>\n#include <cstdio>\n'
                 'void librarymacro() {\n  new TGeoManager("t", "t");\n' + code + '\n'
                 '  TIter next(gGeoManager->GetListOfMedia());\n'
                 '  while (auto* med = (TGeoMedium*)next()) { auto* m = med->GetMaterial();\n'
                 '    printf("RESULT %s %.9g %.9g %.9g\\n", m->GetName(), m->GetDensity(), m->GetRadLen(), m->GetIntLen()); }\n}\n')
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "librarymacro.C")
            with open(path, "w") as handle:
                handle.write(macro)
            result = subprocess.run([shutil.which("root"), "-l", "-b", "-q", path], capture_output=True, text=True,
                                    timeout=300, cwd=folder)
        rows = {f[1]: [float(v) for v in f[2:]] for f in (line.split() for line in result.stdout.splitlines())
                if f and f[0] == "RESULT"}
        self.assertEqual(set(rows), set(self.resolved), result.stdout[-2000:] + result.stderr[-2000:])
        for name, (density, x0, lam) in rows.items():
            self.check(name, density, x0, lam, "ROOT")


if __name__ == "__main__":
    unittest.main()
