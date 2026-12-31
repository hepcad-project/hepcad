# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The STEP reader's healing precision and the trim-gap check of quadric and free-form faces; needs pythonOCC."""

import json
import multiprocessing
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

from OCC.Core.BRep import BRep_Builder, BRep_Tool  # noqa: E402
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface  # noqa: E402
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeCylinder  # noqa: E402
from OCC.Core.Geom2d import Geom2d_BSplineCurve, Geom2d_Curve  # noqa: E402
from OCC.Core.GeomAbs import GeomAbs_BSplineSurface, GeomAbs_Cylinder  # noqa: E402
from OCC.Core.IFSelect import IFSelect_RetDone  # noqa: E402
from OCC.Core.Interface import Interface_Static  # noqa: E402
from OCC.Core.STEPControl import STEPControl_AsIs, STEPControl_Writer  # noqa: E402
from OCC.Core.TColgp import TColgp_Array1OfPnt2d  # noqa: E402
from OCC.Core.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal  # noqa: E402
from OCC.Core.TDF import TDF_LabelSequence  # noqa: E402
from OCC.Core.gp import gp_Pnt2d, gp_Vec2d  # noqa: E402
from OCC.Extend.TopologyUtils import TopologyExplorer  # noqa: E402

from hepcad import convert as conv  # noqa: E402
from test_quadric_trims import tilted_box_cut  # noqa: E402

S = 0.1  # mm -> cm
CONVERTER = os.path.join(os.path.dirname(__file__), "..", "hepcad", "convert.py")
DELTA_MM = 0.02  # the pcurve offset: 2e-3 cm, twice the trim-gap cap
DECLARED_MM = 0.05  # the uncertainty the fixture declares, larger than the offset


def oblique_cylinder(nurbs=False):
    shape = tilted_box_cut(BRepPrimAPI_MakeCylinder(5., 20.).Shape(), 12., 30.)
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape() if nurbs else shape


def side_face(shape):
    """The wall of the cylinder: the cylindrical face, or the converted face with the most edges."""
    faces = list(TopologyExplorer(shape).faces())
    walls = [f for f in faces if BRepAdaptor_Surface(f).GetType() == GeomAbs_Cylinder]
    if walls:
        return walls[0]
    faces = [f for f in faces if BRepAdaptor_Surface(f).GetType() == GeomAbs_BSplineSurface]
    return max(faces, key=lambda f: len(list(TopologyExplorer(f).edges())))


def pcurve_spread(edge, face):
    curve2d, first, last = BRep_Tool.CurveOnSurface(edge, face)
    points = [curve2d.Value(first + k / 8.0 * (last - first)) for k in range(9)]
    return (max(p.X() for p in points) - min(p.X() for p in points),
            max(p.Y() for p in points) - min(p.Y() for p in points))


def offset_tilted_pcurve(shape, delta):
    """Move the pcurve of the wall's oblique edge by \a delta mm along the axis, raising the tolerances to cover it."""
    face = side_face(shape)
    builder = BRep_Builder()
    for edge in TopologyExplorer(face).edges():
        du, dv = pcurve_spread(edge, face)
        if du > 1e-3 and dv > 1e-3:
            curve2d, _first, _last = BRep_Tool.CurveOnSurface(edge, face)
            moved = Geom2d_Curve.DownCast(curve2d.Translated(gp_Vec2d(0., delta)))
            tol = max(BRep_Tool.Tolerance(edge), 1.5 * delta)
            builder.UpdateEdge(edge, moved, face, tol)
            for vertex in TopologyExplorer(edge).vertices():
                builder.UpdateVertex(vertex, max(BRep_Tool.Tolerance(vertex), tol))
            return shape
    raise AssertionError("no oblique edge on the wall")


def write_step_declaring(path, shape, uncertainty_mm, unit="MM"):
    """Write \a shape with a declared uncertainty of \a uncertainty_mm, in the length unit \a unit."""
    STEPControl_Writer()  # registers the STEP statics
    saved = (Interface_Static.CVal("write.step.unit"), Interface_Static.IVal("write.precision.mode"),
             Interface_Static.RVal("write.precision.val"))
    Interface_Static.SetCVal("write.step.unit", unit)
    Interface_Static.SetIVal("write.precision.mode", 2)
    Interface_Static.SetRVal("write.precision.val", uncertainty_mm)
    try:
        writer = STEPControl_Writer()
        writer.Transfer(shape, STEPControl_AsIs)
        assert writer.Write(str(path)) == IFSelect_RetDone
    finally:
        Interface_Static.SetCVal("write.step.unit", saved[0])
        Interface_Static.SetIVal("write.precision.mode", saved[1])
        Interface_Static.SetRVal("write.precision.val", saved[2])


def read_shape(path, precision="auto"):
    _doc, tool = conv.load_step_with_xcaf(str(path), read_precision=precision)
    roots = TDF_LabelSequence()
    tool.GetFreeShapes(roots)
    return tool.GetShape(roots.Value(1))


def extract(face):
    if BRepAdaptor_Surface(face).GetType() == GeomAbs_Cylinder:
        return conv.extract_cylindrical_face(face, S)
    return conv.extract_bspline_face(face, S)


class _ResetsReadStatics(unittest.TestCase):
    @classmethod
    def tearDownClass(cls):
        conv.restore_occt_read_precision()


class TrimGap(unittest.TestCase):
    def test_a_cylinder_whose_trim_is_off_its_edges_is_refused(self):
        shape = offset_tilted_pcurve(oblique_cylinder(), DELTA_MM)
        record, reason = conv.extract_cylindrical_face(side_face(shape), S)
        self.assertIsNone(record)
        self.assertIn("cm from its edges", reason)
        self.assertEqual(conv.blocking_category(reason, "cylinder", True), "gap")

    def test_a_cylinder_whose_box_trim_is_off_its_edges_is_refused(self):
        # the iso top circle moved along the axis: the face's UV box no longer meets its 3D edges
        shape = BRepPrimAPI_MakeCylinder(5., 20.).Shape()
        face = side_face(shape)
        builder = BRep_Builder()
        for edge in TopologyExplorer(face).edges():
            curve2d, first, _last = BRep_Tool.CurveOnSurface(edge, face)
            if pcurve_spread(edge, face)[1] < 1e-9 and curve2d.Value(first).Y() > 10.:
                builder.UpdateEdge(edge, Geom2d_Curve.DownCast(curve2d.Translated(gp_Vec2d(0., DELTA_MM))), face,
                                   1.5 * DELTA_MM)
        record, reason = conv.extract_cylindrical_face(face, S)
        self.assertIsNone(record)
        self.assertIn("cm from its edges", reason)

    def test_a_trim_on_its_edges_is_kept(self):
        record, reason = conv.extract_cylindrical_face(side_face(oblique_cylinder()), S)
        self.assertIsNotNone(record, reason)

    def test_the_free_form_gap_is_a_distance_not_a_parameter_mismatch(self):
        # the bottom circle's pcurve re-parametrised: the same segment, travelled at an uneven speed
        shape = oblique_cylinder(nurbs=True)
        face = side_face(shape)
        record, reason = conv.extract_bspline_face(face, S)
        self.assertIsNotNone(record, reason)
        for edge in TopologyExplorer(face).edges():
            du, dv = pcurve_spread(edge, face)
            if dv < 1e-9 < du:
                curve2d, first, last = BRep_Tool.CurveOnSurface(edge, face)
                a, b = curve2d.Value(first), curve2d.Value(last)
                poles = TColgp_Array1OfPnt2d(1, 4)
                for i, f in enumerate((0.0, 0.05, 0.1, 1.0), start=1):
                    poles.SetValue(i, gp_Pnt2d(a.X() + f * (b.X() - a.X()), a.Y() + f * (b.Y() - a.Y())))
                knots, mults = TColStd_Array1OfReal(1, 2), TColStd_Array1OfInteger(1, 2)
                knots.SetValue(1, first)
                knots.SetValue(2, last)
                mults.SetValue(1, 4)
                mults.SetValue(2, 4)
                BRep_Builder().UpdateEdge(edge, Geom2d_BSplineCurve(poles, knots, mults, 3), face,
                                          BRep_Tool.Tolerance(edge))
                break
        else:
            self.fail("no iso edge on the wall")
        record, reason = conv.extract_bspline_face(face, S)
        self.assertIsNotNone(record, reason)
        self.assertLess(record["params"][6], 1e-6)  # the record's tolerance is the trim's distance from its edges

    def test_a_free_form_trim_off_its_edges_is_refused(self):
        shape = offset_tilted_pcurve(oblique_cylinder(nurbs=True), DELTA_MM)
        record, reason = conv.extract_bspline_face(side_face(shape), S)
        self.assertIsNone(record)
        self.assertIn("cm from its edges", reason)


class ReadPrecision(_ResetsReadStatics):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.files = {}
        for name, nurbs, unit in (("cyl-mm", False, "MM"), ("nurbs-mm", True, "MM"), ("cyl-inch", False, "INCH")):
            path = os.path.join(cls.tmp.name, name + ".stp")
            write_step_declaring(path, offset_tilted_pcurve(oblique_cylinder(nurbs), DELTA_MM), DECLARED_MM, unit)
            cls.files[name] = path

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()
        super().tearDownClass()

    def assert_refused(self, name, precision):
        record, reason = extract(side_face(read_shape(self.files[name], precision)))
        self.assertIsNone(record, f"{name} read at {precision}")
        self.assertIn("cm from its edges", reason)

    def assert_exact(self, name, precision):
        record, reason = extract(side_face(read_shape(self.files[name], precision)))
        self.assertIsNotNone(record, f"{name} read at {precision}: {reason}")

    def test_the_file_precision_keeps_the_off_trim(self):
        for name in self.files:
            self.assert_refused(name, "file")

    def test_the_default_read_moves_the_trim_onto_its_edges(self):
        for name in self.files:
            self.assert_exact(name, "auto")
        self.assert_exact("cyl-mm", None)

    def test_the_default_caps_the_declared_uncertainty(self):
        read_shape(self.files["cyl-inch"])
        info = conv.last_step_read()
        self.assertEqual(info["mode"], "auto")
        self.assertEqual(info["cap_mm"], conv.STEP_READ_PRECISION_CAP_MM)
        self.assertEqual(len(info["declared_mm"]), 1)
        self.assertAlmostEqual(info["declared_mm"][0], DECLARED_MM, delta=1e-12)
        self.assertEqual(info["capped_contexts"], 1)
        self.assertEqual(info["precision_mm"], [conv.STEP_READ_PRECISION_CAP_MM])

    def test_a_tighter_declared_uncertainty_is_kept(self):
        path = os.path.join(self.tmp.name, "tight.stp")
        write_step_declaring(path, oblique_cylinder(), 2e-5)
        read_shape(path)
        info = conv.last_step_read()
        self.assertEqual(info["capped_contexts"], 0)
        self.assertAlmostEqual(info["precision_mm"][0], 2e-5, delta=1e-15)

    def test_the_override_is_in_mm_also_for_an_inch_file(self):
        # 0.01 mm is below the offset and moves the trim; 0.01 inch would not
        self.assert_exact("cyl-inch", 0.01)
        self.assert_refused("cyl-inch", 0.05)
        info = conv.last_step_read()
        self.assertEqual((info["mode"], info["precision_mm"]), ("user", [0.05]))

    def test_a_forked_worker_inherits_the_read_precision(self):
        read_shape(self.files["cyl-mm"], 5e-4)
        with multiprocessing.get_context("fork").Pool(1) as pool:
            mode, value = pool.apply(_read_statics)
        self.assertEqual((mode, value), (1, 5e-4))

    def test_a_bad_override_is_refused(self):
        for bad in ("0", "-1", "x", "nan"):
            with self.assertRaises(ValueError):
                conv.parse_step_read_precision(bad)
        self.assertEqual(conv.parse_step_read_precision("1e-4"), 1e-4)
        self.assertEqual(conv.parse_step_read_precision("file"), "file")
        self.assertEqual(conv.parse_step_read_precision("auto"), "auto")


def _read_statics():
    return Interface_Static.IVal("read.precision.mode"), Interface_Static.RVal("read.precision.val")


class Converter(_ResetsReadStatics):
    def test_exact_only_passes_at_the_default_read_and_fails_at_the_file_precision(self):
        with tempfile.TemporaryDirectory() as root:
            step = os.path.join(root, "off.stp")
            write_step_declaring(step, offset_tilted_pcurve(oblique_cylinder(), DELTA_MM), DECLARED_MM)
            runs = {}
            for tag, extra in (("default", []), ("file", ["--step-read-precision", "file"])):
                out = os.path.join(root, tag)
                res = subprocess.run([sys.executable, CONVERTER, step, "--output-folder", out, "--jobs", "1",
                                      "--exact-surfaces", "auto", "--exact-only", *extra],
                                     capture_output=True, text=True)
                runs[tag] = (res.returncode, res.stdout + res.stderr, out)
            code, log, out = runs["default"]
            self.assertEqual(code, 0, log)
            self.assertIn("STEP read precision: auto", log)
            with open(os.path.join(out, "conversion.json")) as handle:
                read = json.load(handle)["step_read"]
            self.assertEqual(read["mode"], "auto")
            self.assertEqual(read["precision_mm"], [conv.STEP_READ_PRECISION_CAP_MM])
            code, log, _out = runs["file"]
            self.assertEqual(code, 3, log)
            self.assertIn("cm from its edges", log)


class LengthUnits(unittest.TestCase):
    """One cylinder, radius 12.7 mm and height 50.8 mm, in mm, cm, m, inch and foot, the last two also on a metre base
    as some CAD systems write them, through the full converter: always 1.27 cm by 2.54 cm half-length (review 2, X1)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        shape = BRepPrimAPI_MakeCylinder(12.7, 50.8).Shape()
        cls.files = {}
        for unit, name in (("MM", "mm"), ("CM", "cm"), ("M", "m"), ("INCH", "in"), ("FT", "ft")):
            path = os.path.join(cls.tmp.name, f"cyl_{name}.step")
            write_step_declaring(path, shape, 1e-4, unit)
            cls.files[name] = path
            if name in ("in", "ft"):
                with open(path, encoding="latin-1") as f:
                    text = f.read()
                factor = {"in": ("25.4", "0.0254"), "ft": ("304.8", "0.3048")}[name]
                based = text.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)").replace(
                    f"LENGTH_MEASURE_WITH_UNIT({factor[0]},", f"LENGTH_MEASURE_WITH_UNIT({factor[1]},")
                assert based.count(f"LENGTH_MEASURE_WITH_UNIT({factor[1]},") == 1 and ".MILLI." not in based
                cls.files[name + "-metre"] = path.replace(".step", "_metre.step")
                with open(cls.files[name + "-metre"], "w", encoding="latin-1") as f:
                    f.write(based)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def convert(self, key, *options):
        """The tube the converter emits for one file, and its conversion.json."""
        out = os.path.join(self.tmp.name, "out_" + key + "".join(options))
        res = subprocess.run([sys.executable, CONVERTER, self.files[key], "--output-folder", out, "--jobs", "1",
                              "--csg", "auto", *options], capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertNotIn("WARNING: OCCT reads the length unit", res.stdout)
        csg = [f for f in os.listdir(out) if f.startswith("csg_") and f != "csg_report.json"]
        with open(os.path.join(out, csg[0])) as f:
            params = json.load(f)["candidate"]["leaves"][0]["params"]
        with open(os.path.join(out, "conversion.json")) as f:
            return params, json.load(f)

    def test_every_unit_gives_the_same_tube(self):
        for key in ("mm", "cm", "m", "in", "ft", "in-metre", "ft-metre"):
            with self.subTest(unit=key):
                params, conversion = self.convert(key)
                self.assertAlmostEqual(params["rmax"], 1.27, places=9)
                self.assertAlmostEqual(params["dz"], 2.54, places=9)
                self.assertEqual(conversion["scale_to_cm"], 0.1)
                self.assertEqual(conversion["step_length_unit"], key.split("-")[0])
                self.assertEqual(conversion["step_read"]["file_length_units"], [key.split("-")[0]])

    def test_the_override_reads_the_numbers_in_its_unit(self):
        params, conversion = self.convert("mm", "--step-unit", "in")
        self.assertAlmostEqual(params["rmax"], 12.7 * 2.54, places=9)
        self.assertEqual(conversion["step_unit_override"], "in")
        # the cm file holds 1.27 for the radius
        params, _ = self.convert("cm", "--step-unit", "in")
        self.assertAlmostEqual(params["rmax"], 1.27 * 2.54, places=9)


if __name__ == "__main__":
    unittest.main()
