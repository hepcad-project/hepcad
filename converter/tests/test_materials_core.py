# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The materials model and its readers: pure Python, neither OCC nor ROOT."""

import json
import math
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import material_gdml, material_tables, materials  # noqa: E402
from hepcad.materials import DefinitionSet, Definition, MaterialsError, NistDatabase  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NIST_JSON = os.path.join(REPO, "converter", "hepcad", "data", "g4_nist_database", "G4_NIST_DB.json")
EXAMPLE = os.path.join(REPO, "examples", "materials")
FIXTURES = os.path.join(HERE, "fixtures", "materials")
TRAPS = os.path.join(FIXTURES, "traps")
CARD = os.path.join(FIXTURES, "card")
NIST = NistDatabase.load(NIST_JSON)


def fresh(lenient=False):
    return DefinitionSet(NIST, lenient=lenient)


def write(folder, name, text):
    path = os.path.join(folder, name)
    with open(path, "w") as handle:
        handle.write(text)
    return path


class Expressions(unittest.TestCase):
    def test_numbers_units_and_constants(self):
        self.assertAlmostEqual(materials.evaluate("1.2*g/cm3"), 1.2)
        self.assertAlmostEqual(materials.evaluate("1200*kg/m3"), 1.2)
        self.assertAlmostEqual(materials.evaluate("(1+2)*2"), 6.)
        self.assertAlmostEqual(materials.evaluate("rho*2", {"rho": 1.5}), 3.)
        self.assertAlmostEqual(materials.evaluate("2**3"), 8.)

    def test_a_complex_result_is_refused(self):
        for bad in ("(-8)**0.5", "2*(-8)**0.5", "(-1)**0.5*(-1)**0.5"):
            with self.assertRaises(ValueError, msg=bad):
                materials.evaluate(bad)

    def test_nothing_but_arithmetic_is_evaluated(self):
        for bad in ("__import__('os').system('true')", "(1).real", "[1,2]", "open('x')", "nosuchname"):
            with self.assertRaises(ValueError, msg=bad):
                materials.evaluate(bad)


class Nist(unittest.TestCase):
    def test_elements_come_from_the_single_element_entries(self):
        carbon = NIST.element("C")
        self.assertEqual(carbon.z, 6)
        self.assertAlmostEqual(carbon.a, 12.0107, places=3)
        self.assertEqual(NIST.element_by_z(26).symbol, "Fe")
        self.assertIsNone(NIST.element("Xx"))

    def test_mass_weighted_x0_reproduces_a_nist_compound(self):
        water = NIST.record("G4_WATER")
        fractions = [(e["Z"], e["mass_fraction"]) for e in water["elements"]]
        self.assertAlmostEqual(NIST.radlen(fractions, water["density_g_cm3"]) / water["radlen_cm"], 1., delta=1e-5)
        self.assertAlmostEqual(NIST.intlen(fractions, water["density_g_cm3"]) / water["intlen_cm"], 1., delta=1e-5)


class Tables(unittest.TestCase):
    def test_demo_table(self):
        defs = fresh()
        material_tables.read_definitions(os.path.join(EXAMPLE, "materials.csv"), defs)
        defs.require_valid()
        m46j = defs.resolve("CARBONFIBERM46J")
        self.assertEqual(m46j.density, 1.48)
        self.assertEqual(m46j.origin, "materials.csv:2")
        self.assertIsNone(m46j.nist)
        self.assertAlmostEqual(sum(e.fraction for e in m46j.elements), 1., delta=1e-12)
        water = defs.resolve("WATER")
        self.assertEqual(water.origin, "materials.csv:5")
        self.assertAlmostEqual(next(e.fraction for e in water.elements if e.symbol == "H"), 0.1118983, delta=2e-7)

    def test_alias_finds_the_defined_material(self):
        defs = fresh()
        material_tables.read_definitions(os.path.join(EXAMPLE, "materials.csv"), defs)
        steel = defs.resolve("St. Steel EN 1.4306 (304L)")
        self.assertEqual(steel.name, "Steel304L")
        self.assertEqual(steel.origin, "materials.csv:7")

    def test_composition_forms(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "\n".join([
                "name,density_g_cm3,composition,also_known_as,state",
                "# a comment line keeps the numbering",
                "Cloth,1.7,Si:0.26 O:0.44 C:0.27 H:0.03,,solid",
                "Board,3.0,G4_Cu:0.6 Cloth:0.4,,",
                "Resin,1.3,C7 H6 O1,,",
                "Water3,1.0,H2O,,",
                "Water2,,G4_WATER,,",
                "Glassy,2.2,G4_Pyrex_Glass,,",
                "Liquid,1.0,H2 O,,liquid",
            ]) + "\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            defs.require_valid()
            self.assertEqual(defs.resolve("Cloth").origin, "t.csv:3")
            self.assertEqual(defs.resolve("Cloth").state, "solid")
            board = defs.resolve("Board")
            self.assertAlmostEqual(next(e.fraction for e in board.elements if e.symbol == "Cu"), 0.6)
            self.assertAlmostEqual(next(e.fraction for e in board.elements if e.symbol == "Si"), 0.4 * 0.26)
            resin = defs.resolve("Resin")
            carbon = NIST.element("C").a * 7
            total = carbon + NIST.element("H").a * 6 + NIST.element("O").a
            self.assertAlmostEqual(next(e.fraction for e in resin.elements if e.symbol == "C"), carbon / total)
            self.assertEqual(sorted(e.symbol for e in defs.resolve("Water3").elements), ["H", "O"])
            alias = defs.resolve("Water2")
            self.assertEqual(alias.name, "Water2")
            self.assertEqual(alias.nist, "G4_WATER")
            self.assertEqual(alias.density, NIST.record("G4_WATER")["density_g_cm3"])
            self.assertEqual(alias.radlen, NIST.record("G4_WATER")["radlen_cm"])
            glassy = defs.resolve("Glassy")
            self.assertIsNone(glassy.nist, "a density of its own makes it another material")
            self.assertEqual(glassy.density, 2.2)
            self.assertEqual(defs.resolve("Liquid").state, "liquid")

    def test_alias_row_of_a_nist_name_to_a_defined_material(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "name,density_g_cm3,composition,also_known_as\nWATER,1.0,H2 O,\nG4_WATER,,WATER,\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            defs.require_valid()
            self.assertEqual(defs.resolve("G4_WATER").name, "WATER")

    def test_a_state_on_an_alias_row_is_refused(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "name,density_g_cm3,composition,also_known_as,state\n"
                                          "Wat,,G4_WATER,,liquid\nOwn,1.0,G4_WATER,,liquid\nPlain,,G4_WATER,,\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            with self.assertRaises(MaterialsError) as caught:
                defs.require_valid()
        text = str(caught.exception)
        self.assertIn("Wat (line 2)", text)
        self.assertIn("another name for G4_WATER", text)
        self.assertNotIn("Own", text)
        self.assertNotIn("Plain", text)

    def test_bad_rows_name_file_and_line(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "\n".join([
                "name,density_g_cm3,composition,also_known_as",
                "NoComposition,1.0,,",
                "BadDensity,abc,C:1,",
                "BadToken,1.0,C=1,",
                "Sum,1.0,C:0.5 H:0.4,",
                "Zero,0,C:1,",
            ]) + "\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            with self.assertRaises(MaterialsError) as caught:
                defs.require_valid()
            text = str(caught.exception)
            for needle in ("t.csv", "NoComposition (line 2)", "BadDensity (line 3)", "BadToken (line 4)",
                           "Sum (line 5)", "0.9000", "Zero (line 6)"):
                self.assertIn(needle, text)

    def test_not_a_definitions_table(self):
        with self.assertRaises(MaterialsError) as caught:
            material_tables.read_definitions(os.path.join(EXAMPLE, "bom.csv"), fresh())
        self.assertIn("bom.csv", str(caught.exception))
        self.assertIn("name", str(caught.exception))


    def test_a_column_the_reader_does_not_know_is_reported(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "name,density_g_cm3,composition,also_known_as,mee_eV\nA,1.0,H2 O,,75\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            defs.require_valid()
        self.assertIsNone(defs.resolve("A").mee_eV)
        self.assertTrue(any("t.csv" in note and "mee_eV" in note for note in defs.notes), defs.notes)

    def test_the_starters_suggestion_column_is_expected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "t.csv", "name,density_g_cm3,composition,also_known_as,suggestion\nA,1.0,H2 O,,\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
        self.assertEqual(defs.notes, [])


class GdmlTraps(unittest.TestCase):
    """Section 12 of the tutorial, one test per row, with its negative control."""

    def load(self, name, lenient=False):
        defs = fresh(lenient)
        material_gdml.read_definitions(os.path.join(TRAPS, name + ".xml"), defs)
        return defs

    def test_control(self):
        defs = self.load("ok_control")
        defs.require_valid()
        material = defs.resolve("M")
        self.assertEqual(material.density, 1.5)
        self.assertEqual(material.origin, "ok_control.xml:2")

    def test_the_notes_of_a_reader_survive_validation(self):
        defs = self.load("composite_nist")
        defs.require_valid()
        self.assertEqual(len(defs.notes), 1, defs.notes)
        self.assertIn("G4_C", defs.notes[0])
        self.assertIn("composite_nist.xml:2", defs.notes[0])

    def test_lowercase_d_stops_and_lenient_repairs(self):
        defs = self.load("lowercase_d")
        with self.assertRaises(MaterialsError) as caught:
            defs.require_valid()
        self.assertIn("lowercase <d>", str(caught.exception))
        self.assertIn("lowercase_d.xml", str(caught.exception))
        self.assertIn("line 2", str(caught.exception))
        repaired = self.load("lowercase_d", lenient=True)
        repaired.require_valid()
        self.assertEqual(repaired.resolve("M").density, 1.5)
        self.assertEqual(len(repaired.warnings), 1)
        self.assertIn("lowercase_d.xml:2", repaired.warnings[0])

    def test_no_density_stops_even_lenient(self):
        for lenient in (False, True):
            defs = self.load("no_density", lenient)
            with self.assertRaises(MaterialsError) as caught:
                defs.require_valid()
            self.assertIn("no density", str(caught.exception))

    def test_composite_of_a_nist_element_is_the_element(self):
        defs = self.load("composite_nist")
        defs.require_valid()
        material = defs.resolve("M")
        self.assertEqual(sorted(e.symbol for e in material.elements), ["C", "H"])
        carbon = next(e for e in material.elements if e.symbol == "C")
        self.assertAlmostEqual(carbon.fraction, 12.0107 / (12.0107 + 1.00794), delta=1e-5)

    def test_fraction_of_a_nist_material(self):
        defs = self.load("fraction_nist")
        defs.require_valid()
        material = defs.resolve("M")
        self.assertAlmostEqual(next(e.fraction for e in material.elements if e.symbol == "Cu"), 0.9)

    def test_undefined_reference_stops_even_lenient(self):
        for lenient in (False, True):
            defs = self.load("undefined_ref", lenient)
            with self.assertRaises(MaterialsError) as caught:
                defs.require_valid()
            self.assertIn("Bond_Alloy", str(caught.exception))
            self.assertIn("defined nowhere", str(caught.exception))
            self.assertIn("line 2", str(caught.exception))

    def test_fractions_far_from_one_stop_even_lenient(self):
        for lenient in (False, True):
            defs = self.load("fractions_low", lenient)
            with self.assertRaises(MaterialsError) as caught:
                defs.require_valid()
            self.assertIn("0.8000", str(caught.exception))


class GdmlForms(unittest.TestCase):
    def read(self, text, lenient=False):
        with tempfile.TemporaryDirectory() as folder:
            defs = fresh(lenient)
            material_gdml.read_definitions(write(folder, "f.xml", text), defs)
            return defs

    def test_containers(self):
        body = ('<materials><material name="A"><D value="1"/><fraction n="1" ref="G4_Cu"/></material></materials>')
        for text in (body, f"<xml>{body}</xml>", f"<gdml>{body}<solids/><structure/></gdml>",
                     f'<?xml version="1.0"?>\n<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">{body}</gdml>'):
            self.read(text).require_valid()
        with self.assertRaises(MaterialsError):
            self.read("<robot><materials/></robot>")
        with self.assertRaises(MaterialsError) as caught:
            self.read("<materials><material name='A'>")
        self.assertIn("f.xml", str(caught.exception))

    def test_defines_units_and_properties(self):
        defs = self.read("""<gdml><define>
            <constant name="k" value="2"/><quantity name="rho" type="density" value="1.5" unit="g/cm3"/>
            <variable name="half" value="k/4"/></define>
          <materials>
            <element name="Hy" formula="H" Z="1"><atom value="1.00794"/></element>
            <element name="Ox" formula="O" Z="8"><atom unit="kg/mole" value="0.0159994"/></element>
            <material name="A" state="liquid"><D value="rho*k"/><T value="300" unit="K"/><P value="1" unit="bar"/>
              <MEE value="0.078" unit="keV"/>
              <fraction n="half" ref="Hy"/><fraction n="0.5" ref="Ox"/></material>
            <material name="B"><D value="1200" unit="kg/m3"/><atom value="26.98"/></material>
            <material name="C" Z="13"><D value="2.7*g/cm3"/><atom value="26.98"/></material>
          </materials></gdml>""")
        with self.assertRaises(MaterialsError) as caught:
            defs.require_valid()
        self.assertIn("B (line", str(caught.exception))
        self.assertNotIn("C (line", str(caught.exception))
        a = defs.resolve("A")
        self.assertAlmostEqual(a.density, 3.)
        self.assertEqual(a.state, "liquid")
        self.assertAlmostEqual(a.temperature_K, 300.)
        self.assertAlmostEqual(a.pressure_Pa, 1e5)
        self.assertAlmostEqual(a.mee_eV, 78.)
        self.assertAlmostEqual(next(e.a for e in a.elements if e.z == 8), 15.9994)
        self.assertEqual(next(e.symbol for e in a.elements if e.z == 8), "O")
        c = defs.resolve("C")
        self.assertEqual([(e.z, e.fraction) for e in c.elements], [(13, 1.)])

    def test_isotopes(self):
        defs = self.read("""<materials>
            <isotope name="B10" Z="5" N="10"><atom value="10.0129"/></isotope>
            <isotope name="B11" Z="5" N="11"><atom value="11.0093"/></isotope>
            <element name="Bo"><fraction n="0.2" ref="B10"/><fraction n="0.8" ref="B11"/></element>
            <material name="A"><D value="2"/><fraction n="1" ref="Bo"/></material></materials>""")
        defs.require_valid()
        element = defs.resolve("A").elements[0]
        self.assertEqual(element.z, 5)
        self.assertAlmostEqual(element.a, 0.2 * 10.0129 + 0.8 * 11.0093)

    def test_geant4_pointer_suffixes_are_stripped(self):
        defs = self.read('<materials><material name="A0x55d0"><D value="1"/><fraction n="1" ref="G4_Cu0xabc"/></material></materials>')
        defs.require_valid()
        self.assertEqual(defs.resolve("A").name, "A")

    def test_element_unknown_to_the_dump_is_a_problem(self):
        defs = self.read("""<materials><element name="Og" formula="Og" Z="118"><atom value="294"/></element>
            <material name="A"><D value="1"/><fraction n="1" ref="Og"/></material></materials>""")
        with self.assertRaises(MaterialsError) as caught:
            defs.require_valid()
        self.assertIn("Z = 118", str(caught.exception))

    def test_cycle_is_a_problem(self):
        defs = self.read("""<materials><material name="A"><D value="1"/><fraction n="1" ref="B"/></material>
            <material name="B"><D value="1"/><fraction n="1" ref="A"/></material></materials>""")
        with self.assertRaises(MaterialsError) as caught:
            defs.require_valid()
        self.assertIn("cycle", str(caught.exception))

    def test_case_only_reference(self):
        text = """<materials><material name="Abc"><D value="1"/><fraction n="1" ref="G4_Cu"/></material>
            <material name="B"><D value="1"/><fraction n="1" ref="ABC"/></material></materials>"""
        strict = self.read(text)
        with self.assertRaises(MaterialsError) as caught:
            strict.require_valid()
        self.assertIn("closest is Abc (case differs)", str(caught.exception))
        lenient = self.read(text, lenient=True)
        lenient.require_valid()
        self.assertEqual(lenient.resolve("B").elements[0].symbol, "Cu")
        self.assertEqual(len(lenient.warnings), 1)

    def test_fractions_within_one_permille_pass_and_within_two_percent_need_lenient(self):
        close = '<materials><material name="A"><D value="1"/><fraction n="0.9995" ref="G4_Cu"/></material></materials>'
        self.read(close).require_valid()
        off = '<materials><material name="A"><D value="1"/><fraction n="0.985" ref="G4_Cu"/></material></materials>'
        with self.assertRaises(MaterialsError):
            self.read(off).require_valid()
        defs = self.read(off, lenient=True)
        defs.require_valid()
        self.assertAlmostEqual(defs.resolve("A").elements[0].fraction, 1.)


class SampleCard(unittest.TestCase):
    """The invented card: a materials file with every trap, and a full GDML of the same model."""

    def test_first_run_lists_every_problem(self):
        defs = fresh()
        material_gdml.read_definitions(os.path.join(CARD, "card_materials.xml"), defs)
        with self.assertRaises(MaterialsError) as caught:
            defs.require_valid()
        text = str(caught.exception)
        for needle in ("card_materials.xml has problems", "15 materials use lowercase <d>", "first: Thin_Film, line 28",
                       "Socket_Body (line 79): fractions sum to 0.9900",
                       "Coil_Covered (line 103): fractions sum to 0.9960",
                       "Optic_Module (line 95): references Lens_mount; closest is Lens_Mount (case differs)",
                       "Logic_Block (line 65): references Bond_Alloy, which is defined nowhere",
                       "--gdml-lenient", "Bond_Alloy must be defined"):
            self.assertIn(needle, text)

    def test_lenient_plus_the_alloy_resolves_all(self):
        defs = fresh(lenient=True)
        material_gdml.read_definitions(os.path.join(CARD, "card_materials.xml"), defs)
        material_tables.read_definitions(os.path.join(CARD, "card_extra.csv"), defs)
        defs.require_valid()
        names = defs.names()
        self.assertEqual(len(names), 21)
        for name in names:
            resolved = defs.resolve(name)
            self.assertGreater(resolved.density, 0., name)
            self.assertAlmostEqual(sum(e.fraction for e in resolved.elements), 1., delta=1e-9)
            self.assertLess(resolved.radlen, 1e6)

    def test_nested_mixtures_flatten_to_elements(self):
        defs = fresh(lenient=True)
        material_gdml.read_definitions(os.path.join(CARD, "card_materials.xml"), defs)
        material_tables.read_definitions(os.path.join(CARD, "card_extra.csv"), defs)
        defs.require_valid()
        fractions = {e.symbol: e.fraction for e in defs.resolve("Under_Fill").elements}
        self.assertAlmostEqual(fractions["Mg"], 0.64 * 0.79 * 0.17)
        self.assertAlmostEqual(fractions["Ni"], 0.64 * 0.13 + 0.36 * 0.11)
        body = {e.symbol: e.fraction for e in defs.resolve("Socket_Body").elements}
        self.assertAlmostEqual(body["Zn"], 0.37 / 0.99 * 0.08, msg="normalised at the level that is off")

    def test_undefined_alloy_stops_even_lenient(self):
        defs = fresh(lenient=True)
        material_gdml.read_definitions(os.path.join(CARD, "card_materials.xml"), defs)
        with self.assertRaises(MaterialsError) as caught:
            defs.require_valid()
        self.assertIn("Bond_Alloy", str(caught.exception))
        self.assertNotIn("lowercase", str(caught.exception))

    def test_the_gdml_differs_from_the_materials_file_only_in_density(self):
        defs = fresh(lenient=True)
        material_gdml.read_definitions(os.path.join(CARD, "card_materials.xml"), defs)
        material_gdml.read_definitions(os.path.join(CARD, "card.gdml"), defs)
        material_tables.read_definitions(os.path.join(CARD, "card_extra.csv"), defs)
        defs.require_valid()
        self.assertEqual(defs.resolve("Thin_Film").density, 3.61)

    def test_structure_of_the_gdml(self):
        volumes = material_gdml.read_structure(os.path.join(CARD, "card.gdml"))
        self.assertEqual(len(volumes), 13)
        self.assertEqual(volumes["Base_Layer"].material, "Laminate_Core")
        self.assertEqual(volumes["optic_00"].material, "Optic_Module")


class AtomCounts(unittest.TestCase):
    TABLE = "name,density_g_cm3,composition,also_known_as\nWat,,G4_WATER,\nCu2,,G4_Cu,\nMix,1.0,C:0.5 H:0.5,\nMix2,,Mix,\n"

    def read(self, ref):
        with tempfile.TemporaryDirectory() as folder:
            defs = fresh()
            material_tables.read_definitions(write(folder, "t.csv", self.TABLE), defs)
            material_gdml.read_definitions(write(folder, "m.xml", f'''<materials><material name="A"><D value="1"/>
                <composite n="2" ref="{ref}"/><composite n="1" ref="G4_O"/></material></materials>'''), defs)
            return defs

    def test_a_composite_on_a_multi_element_alias_is_refused(self):
        for ref in ("Wat", "Mix2"):
            with self.assertRaises(MaterialsError) as caught:
                self.read(ref).require_valid()
            self.assertIn(f"atom count of {ref}", str(caught.exception))

    def test_a_composite_on_a_single_element_alias_is_kept(self):
        defs = self.read("Cu2")
        defs.require_valid()
        self.assertEqual(sorted(e.symbol for e in defs.resolve("A").elements), ["Cu", "O"])


class AtomAndFractions(unittest.TestCase):
    def test_a_material_with_both_is_refused(self):
        with tempfile.TemporaryDirectory() as folder:
            defs = fresh()
            material_gdml.read_definitions(write(folder, "m.xml", '''<materials><material name="M" Z="13"><D value="1"/>
                <atom value="26.98"/><fraction n="1" ref="G4_Cu"/></material></materials>'''), defs)
        with self.assertRaises(MaterialsError) as caught:
            defs.require_valid()
        self.assertIn("M (line 1)", str(caught.exception))
        self.assertIn("<atom>", str(caught.exception))


class Duplicates(unittest.TestCase):
    def table(self, folder, name, row):
        return write(folder, name, "name,density_g_cm3,composition,also_known_as\n" + row + "\n")

    def test_numeric_comparison_of_duplicates(self):
        with tempfile.TemporaryDirectory() as folder:
            defs = fresh()
            material_tables.read_definitions(self.table(folder, "a.csv", "X,1.5,C:0.3 H:0.7,"), defs)
            material_tables.read_definitions(self.table(folder, "b.csv", "X,1.50,C:0.30 H:0.70,"), defs)
            defs.require_valid()
            self.assertEqual(defs.resolve("X").origin, "a.csv:2")

    def test_different_numbers_are_an_error(self):
        with tempfile.TemporaryDirectory() as folder:
            for row in ("X,1.6,C:0.3 H:0.7,", "X,1.5,C:0.4 H:0.6,"):
                defs = fresh()
                material_tables.read_definitions(self.table(folder, "a.csv", "X,1.5,C:0.3 H:0.7,"), defs)
                material_tables.read_definitions(self.table(folder, "b.csv", row), defs)
                with self.assertRaises(MaterialsError) as caught:
                    defs.require_valid()
                self.assertIn("a.csv:2", str(caught.exception))
                self.assertIn("b.csv:2", str(caught.exception))

    def test_a_definition_without_density_takes_it_from_the_other(self):
        with tempfile.TemporaryDirectory() as folder:
            for first, second, origin in (("X,,C:0.3 H:0.7,", "X,1.5,C:0.3 H:0.7,", "b.csv:2"),
                                          ("X,1.5,C:0.3 H:0.7,", "X,,C:0.3 H:0.7,", "a.csv:2")):
                defs = fresh()
                material_tables.read_definitions(self.table(folder, "a.csv", first), defs)
                material_tables.read_definitions(self.table(folder, "b.csv", second), defs)
                defs.require_valid()
                self.assertEqual(defs.resolve("X").density, 1.5)
                self.assertEqual(defs.resolve("X").origin, origin)

    def test_every_definition_of_a_duplicated_name_is_checked_once(self):
        with tempfile.TemporaryDirectory() as folder:
            first = write(folder, "a.xml", '<materials><material name="X"><fraction n="1" ref="G4_Cu"/><fraction n="0.5" ref="Nope"/></material></materials>')
            second = write(folder, "b.xml", '<materials><material name="X"><d value="1"/><fraction n="1" ref="G4_Cu"/></material></materials>')
            defs = fresh(lenient=True)
            material_gdml.read_definitions(first, defs)
            material_gdml.read_definitions(second, defs)
            problems = defs.validate()
            self.assertEqual(sum("Nope" in p.message for p in problems), 1, "the first file's reference")
            self.assertEqual(len(defs.warnings), 1, "the second file's lowercase <d>, once")

    def test_the_same_alias_on_two_materials_is_an_error(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "a.csv", "name,density_g_cm3,composition,also_known_as\nA,1,C:1,Z\nB,2,C:1,Z\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            with self.assertRaises(MaterialsError) as caught:
                defs.require_valid()
            self.assertIn("Z", str(caught.exception))


class Resolution(unittest.TestCase):
    def test_nist_name_keeps_its_identity_and_numbers(self):
        defs = fresh()
        water = defs.resolve("G4_WATER")
        self.assertEqual(water.nist, "G4_WATER")
        self.assertEqual(water.origin, "nist:G4_WATER")
        self.assertEqual(water.radlen, NIST.record("G4_WATER")["radlen_cm"])
        self.assertEqual(water.intlen, NIST.record("G4_WATER")["intlen_cm"])
        self.assertIsNone(defs.resolve("NoSuch"))

    def test_a_definition_beats_the_nist_name(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "a.csv", "name,density_g_cm3,composition,also_known_as\nG4_WATER,0.9,H2 O,\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            self.assertEqual(defs.resolve("G4_WATER").density, 0.9)
            self.assertIsNone(defs.resolve("G4_WATER").nist)

    def test_vacuum_is_no_built_in_name(self):
        self.assertIsNone(fresh().resolve("Vacuum"))
        self.assertEqual(fresh().resolve("G4_Galactic").nist, "G4_Galactic")

    def test_defined_x0_is_the_mass_weighted_sum(self):
        defs = fresh()
        defs.add(Definition(name="Si2", density=2.33, file="x", line=1,
                            components=[materials.Component("fraction", "G4_Si", 1.0, 1)]))
        resolved = defs.resolve("Si2")
        self.assertAlmostEqual(resolved.radlen / NIST.record("G4_Si")["radlen_cm"], 1., delta=1e-9)
        self.assertAlmostEqual(resolved.intlen / NIST.record("G4_Si")["intlen_cm"], 1., delta=1e-9)

    def test_identical_compositions_are_reported(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "a.csv", "name,density_g_cm3,composition,also_known_as\nK,1.42,C:0.6 H:0.4,\nAcr,1.2,C:0.6 H:0.4,\nOther,1.2,C:0.5 H:0.5,\n")
            defs = fresh()
            material_tables.read_definitions(path, defs)
            self.assertEqual(defs.same_composition(), [["Acr", "K"]])


class NistPassThrough(unittest.TestCase):
    """A G4_* name carries the dump's composition, density, X0 and lambda, and nothing nobody stated."""

    def test_nothing_is_filled_in(self):
        for resolved in (fresh().resolve("G4_WATER"), fresh().resolve("G4_AIR")):
            self.assertIsNone(resolved.state)
            self.assertIsNone(resolved.temperature_K)
            self.assertIsNone(resolved.pressure_Pa)
            self.assertIsNone(resolved.mee_eV)

    def test_the_composition_and_identity_stay(self):
        water = fresh().resolve("G4_WATER")
        record = NIST.record("G4_WATER")
        self.assertEqual(water.nist, "G4_WATER")
        self.assertEqual(water.name, "G4_WATER")
        self.assertEqual(water.density, record["density_g_cm3"])
        self.assertEqual({e.symbol: e.fraction for e in water.elements},
                         {e["symbol"]: e["mass_fraction"] for e in record["elements"]})

    def test_there_is_no_extras_file_or_attribute(self):
        self.assertFalse(os.path.exists(os.path.join(os.path.dirname(NIST_JSON), "G4_NIST_EXTRA.json")))
        self.assertFalse(hasattr(NIST, "extras"))


class ClosestNist(unittest.TestCase):
    def test_closest_names(self):
        for name, closest in (("Air", "G4_AIR"), ("Kapton", "G4_KAPTON"),
                              ("St. Steel EN 1.4306 (304L)", "G4_STAINLESS-STEEL"),
                              ("CARBONFIBERM46J", None), ("TECAPEEKCF30", None)):
            self.assertEqual(NIST.closest(name), closest, name)


class TargetAgreement(unittest.TestCase):
    """The table reproduces the hand-made target GDML within 2e-7, as the prototype did."""

    def test_table_against_target(self):
        table = fresh()
        material_tables.read_definitions(os.path.join(EXAMPLE, "materials.csv"), table)
        target = fresh()
        material_gdml.read_definitions(os.path.join(FIXTURES, "target_materials.gdml"), target)
        target.require_valid()
        for name in ("CARBONFIBERM46J", "TECAPEEKCF30", "Kapton", "WATER", "Air", "Steel304L"):
            a, b = table.resolve(name), target.resolve(name)
            self.assertEqual(a.density, b.density, name)
            fractions = {e.z: e.fraction for e in b.elements}
            for element in a.elements:
                self.assertAlmostEqual(element.fraction, fractions[element.z], delta=2e-7, msg=name)


if __name__ == "__main__":
    unittest.main()
