# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""B-spline faces as exact sidecar records (surface type 6); needs pythonOCC."""

import math
import os
import struct
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from OCC.Core.BRep import BRep_Tool  # noqa: E402
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface  # noqa: E402
from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier  # noqa: E402
from OCC.Core.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,  # noqa: E402
                                     BRepBuilderAPI_MakeWire, BRepBuilderAPI_NurbsConvert)
from OCC.Core.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,  # noqa: E402
                                  BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus)
from OCC.Core.Geom import Geom_BSplineSurface  # noqa: E402
from OCC.Core.GeomAPI import GeomAPI_PointsToBSpline, GeomAPI_ProjectPointOnSurf  # noqa: E402
from OCC.Core.TColgp import TColgp_Array1OfPnt, TColgp_Array2OfPnt  # noqa: E402
from OCC.Core.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal  # noqa: E402
from OCC.Core.TopAbs import TopAbs_OUT  # noqa: E402
from OCC.Core.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Vec  # noqa: E402
from OCC.Extend.TopologyUtils import TopologyExplorer  # noqa: E402

from hepcad import convert as conv  # noqa: E402

S = 0.1  # mm -> cm


def nurbs(shape):
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


def basis(knots, degree, count, t):
    """Cox-de Boor basis values at t (the last span is closed)."""
    span = degree
    while span < count - 1 and t >= knots[span + 1]:
        span += 1
    n = [0.0] * count
    left = [0.0] * (degree + 1)
    right = [0.0] * (degree + 1)
    local = [1.0] + [0.0] * degree
    for j in range(1, degree + 1):
        left[j] = t - knots[span + 1 - j]
        right[j] = knots[span + j] - t
        saved = 0.0
        for r in range(j):
            temp = local[r] / (right[r + 1] + left[j - r])
            local[r] = saved + right[r + 1] * temp
            saved = left[j - r] * temp
        local[j] = saved
    for j in range(degree + 1):
        n[span - degree + j] = local[j]
    return n


def unpack(params):
    du, dv, nu, nv = (int(x) for x in params[:4])
    reversed_flag, capacity, tolerance = params[4:7]
    k = 7
    ku = params[k:k + nu + du + 1]
    k += nu + du + 1
    kv = params[k:k + nv + dv + 1]
    k += nv + dv + 1
    poles = [params[k + 3 * i:k + 3 * i + 3] for i in range(nu * nv)]
    k += 3 * nu * nv
    weights = params[k:k + nu * nv]
    assert k + nu * nv == len(params)
    return dict(du=du, dv=dv, nu=nu, nv=nv, reversed=reversed_flag != 0., capacity=capacity, tolerance=tolerance,
                ku=ku, kv=kv, poles=poles, weights=weights)


def evaluate(rec, u, v):
    bu = basis(rec["ku"], rec["du"], rec["nu"], u)
    bv = basis(rec["kv"], rec["dv"], rec["nv"], v)
    acc = [0.0] * 4
    for i in range(rec["nu"]):
        for j in range(rec["nv"]):
            k = i * rec["nv"] + j
            w = rec["weights"][k] * bu[i] * bv[j]
            for c in range(3):
                acc[c] += w * rec["poles"][k][c]
            acc[3] += w
    return [acc[c] / acc[3] for c in range(3)]


def normal(rec, u, v, h=1e-6):
    """The outward normal of the record at (u, v) by central differences."""
    lo_u, hi_u = rec["ku"][0], rec["ku"][-1]
    lo_v, hi_v = rec["kv"][0], rec["kv"][-1]
    a, b = evaluate(rec, min(u + h, hi_u), v), evaluate(rec, max(u - h, lo_u), v)
    c, d = evaluate(rec, u, min(v + h, hi_v)), evaluate(rec, u, max(v - h, lo_v))
    su = [a[i] - b[i] for i in range(3)]
    sv = [c[i] - d[i] for i in range(3)]
    n = [su[1] * sv[2] - su[2] * sv[1], su[2] * sv[0] - su[0] * sv[2], su[0] * sv[1] - su[1] * sv[0]]
    sign = -1.0 if rec["reversed"] else 1.0
    return [sign * x for x in n]


def wire_start(edge):
    """The (u, v) start of a sidecar trim edge."""
    p = edge["params"]
    if edge["curve"] == "line":
        return p[0], p[1]
    if edge["curve"] == "arc":
        return p[0] + p[2] * math.cos(p[3]), p[1] + p[2] * math.sin(p[3])
    degree, n_poles = int(p[0]), int(p[1])
    poles = [(p[2 + 2 * i], p[3 + 2 * i]) for i in range(n_poles)]
    weights = p[2 + 2 * n_poles:2 + 3 * n_poles]
    knots = p[2 + 3 * n_poles:]
    b = basis(knots, degree, n_poles, knots[0])
    w = sum(b[i] * weights[i] for i in range(n_poles))
    return (sum(b[i] * weights[i] * poles[i][0] for i in range(n_poles)) / w,
            sum(b[i] * weights[i] * poles[i][1] for i in range(n_poles)) / w)


def revolved_profile(degree=None):
    """A solid of revolution whose side is a B-spline profile, so its faces are surfaces of revolution; `degree`
    fixes the profile's degree."""
    if degree is None:
        xz = [(10., 0.), (14., 5.), (12., 12.), (10., 20.)]
    else:
        xz = [(10. + 3. * math.sin(1.3 * k), 20. * k / degree) for k in range(degree + 1)]
    points = TColgp_Array1OfPnt(1, len(xz))
    for i, (x, z) in enumerate(xz, start=1):
        points.SetValue(i, gp_Pnt(x, 0., z))
    if degree is None:
        curve = GeomAPI_PointsToBSpline(points).Curve()
    else:
        curve = GeomAPI_PointsToBSpline(points, degree, degree).Curve()
    xz_end = xz[-1]
    profile = BRepBuilderAPI_MakeWire()
    profile.Add(BRepBuilderAPI_MakeEdge(curve).Edge())
    profile.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(xz_end[0], 0., xz_end[1]), gp_Pnt(4., 0., 20.)).Edge())
    profile.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(4., 0., 20.), gp_Pnt(4., 0., 0.)).Edge())
    profile.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(4., 0., 0.), gp_Pnt(10., 0., 0.)).Edge())
    face = BRepBuilderAPI_MakeFace(profile.Wire(), True).Face()
    return BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0., 0., 0.), gp_Dir(0., 0., 1.)), 1.5 * math.pi).Shape()


def extruded_profile():
    """A prism over a face with a B-spline edge, so one side is a surface of extrusion."""
    points = TColgp_Array1OfPnt(1, 4)
    for i, (x, y) in enumerate([(0., 0.), (5., 3.), (10., -2.), (15., 0.)], start=1):
        points.SetValue(i, gp_Pnt(x, y, 0.))
    curve = GeomAPI_PointsToBSpline(points).Curve()
    profile = BRepBuilderAPI_MakeWire()
    profile.Add(BRepBuilderAPI_MakeEdge(curve).Edge())
    profile.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(15., 0., 0.), gp_Pnt(15., 8., 0.)).Edge())
    profile.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(15., 8., 0.), gp_Pnt(0., 8., 0.)).Edge())
    profile.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0., 8., 0.), gp_Pnt(0., 0., 0.)).Edge())
    face = BRepBuilderAPI_MakeFace(profile.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(1., 2., 12.)).Shape()


def periodic_surface(rational):
    """A B-spline surface periodic in u, closed around the z axis and linear in v: an exact circle of radius 10
    (rational, degree 2) or a wavy ring (degree 3, uniform knots)."""
    if rational:
        r, h = 10., 1. / math.sqrt(2.)
        ring = [(r, 0.), (r, r), (0., r), (-r, r), (-r, 0.), (-r, -r), (0., -r), (r, -r)]
        ring_weights = [1., h, 1., h, 1., h, 1., h]
        degree, knots, mults = 2, [0., 1., 2., 3., 4.], [2, 2, 2, 2, 2]
    else:
        ring = [(10. + 2. * math.sin(3. * k), 0.) for k in range(8)]
        ring = [(x * math.cos(k * math.pi / 4.), x * math.sin(k * math.pi / 4.)) for k, (x, _) in enumerate(ring)]
        ring_weights = [1.] * 8
        degree, knots, mults = 3, [float(k) for k in range(9)], [1] * 9
    poles = TColgp_Array2OfPnt(1, len(ring), 1, 2)
    weights = TColStd_Array2OfReal(1, len(ring), 1, 2)
    for i, ((x, y), w) in enumerate(zip(ring, ring_weights), start=1):
        for j, z in enumerate((0., 15.), start=1):
            poles.SetValue(i, j, gp_Pnt(x, y, z))
            weights.SetValue(i, j, w)
    uknots, umults = TColStd_Array1OfReal(1, len(knots)), TColStd_Array1OfInteger(1, len(knots))
    for k, (t, m) in enumerate(zip(knots, mults), start=1):
        uknots.SetValue(k, t)
        umults.SetValue(k, m)
    vknots, vmults = TColStd_Array1OfReal(1, 2), TColStd_Array1OfInteger(1, 2)
    for k in (1, 2):
        vknots.SetValue(k, float(k - 1))
        vmults.SetValue(k, 2)
    return Geom_BSplineSurface(poles, weights, uknots, vknots, umults, vmults, degree, 1, True, False)


def floating_surface():
    """A non-periodic cubic B-spline surface with floating (unclamped) knots in u, as a STEP surface may give it."""
    poles = TColgp_Array2OfPnt(1, 6, 1, 2)
    for i in range(1, 7):
        for j in (1, 2):
            poles.SetValue(i, j, gp_Pnt(3. * i, math.sin(i), 10. * (j - 1)))
    uknots, umults = TColStd_Array1OfReal(1, 10), TColStd_Array1OfInteger(1, 10)
    for k in range(1, 11):
        uknots.SetValue(k, float(k - 1))
        umults.SetValue(k, 1)
    vknots, vmults = TColStd_Array1OfReal(1, 2), TColStd_Array1OfInteger(1, 2)
    for k in (1, 2):
        vknots.SetValue(k, float(k - 1))
        vmults.SetValue(k, 2)
    return Geom_BSplineSurface(poles, uknots, vknots, umults, vmults, 3, 1, False, False)


def library_accepts_knots(knots, degree, count):
    """The library's check of a knot vector (detail::clampedKnots): sorted, of the right length, clamped at both
    ends."""
    return (len(knots) == count + degree + 1 and all(b >= a for a, b in zip(knots, knots[1:])) and
            all(knots[k] == knots[0] and knots[-1 - k] == knots[-1] for k in range(1, degree + 1)) and
            knots[-1] > knots[0])


class FreeFormFaces(unittest.TestCase):
    def extract(self, shape, **kw):
        kw.setdefault("recognize_surfaces", False)
        surfaces, reasons, _ = conv.extract_surfaces_for_shape(shape, S, freeform=True, **kw)
        self.assertIsNotNone(surfaces, reasons)
        return surfaces

    def check_records(self, shape, surfaces):
        """Every B-spline record lies on its OCCT face, its trims start at face vertices, and it points outward."""
        faces = list(TopologyExplorer(shape).faces())
        self.assertEqual(len(faces), len(surfaces))
        for face, record in zip(faces, surfaces):
            if record["type"] != "bspline":
                continue
            rec = unpack(record["params"])
            self.assertTrue(library_accepts_knots(rec["ku"], rec["du"], rec["nu"]), rec["ku"])
            self.assertTrue(library_accepts_knots(rec["kv"], rec["dv"], rec["nv"]), rec["kv"])
            source = BRep_Tool.Surface(face)
            # the record's surface over its own domain lies on the source surface
            for a in (0.1, 0.5, 0.9):
                for b in (0.2, 0.5, 0.8):
                    u = rec["ku"][0] + a * (rec["ku"][-1] - rec["ku"][0])
                    v = rec["kv"][0] + b * (rec["kv"][-1] - rec["kv"][0])
                    q = evaluate(rec, u, v)
                    projector = GeomAPI_ProjectPointOnSurf(gp_Pnt(q[0] / S, q[1] / S, q[2] / S), source)
                    self.assertGreater(projector.NbPoints(), 0)
                    self.assertLess(projector.LowerDistance() * S, 1e-9 + 2 * rec["tolerance"], (u, v))
            adaptor = BRepAdaptor_Surface(face)
            umin, umax, vmin, vmax = conv.breptools.UVBounds(face)
            shift = record["uv_shift"]
            vertices = [BRep_Tool.Pnt(v) for v in TopologyExplorer(face).vertices()]
            for wire in record["wires"]:
                for edge in wire["edges"]:
                    q = evaluate(rec, *wire_start(edge))
                    gap = min(math.dist([v.X() * S, v.Y() * S, v.Z() * S], q) for v in vertices)
                    self.assertLess(gap, 1e-6, edge["curve"])
            # outward: the normal at a trim vertex, pushed a little inside the record's domain, points out
            if record["stored_type"] != "bspline":
                continue
            u, v = 0.5 * (umin + umax), 0.5 * (vmin + vmax)
            p = adaptor.Value(u, v)
            n = normal(rec, u + shift[0], v + shift[1])
            length = math.sqrt(sum(x * x for x in n))
            if length < 1e-9:
                continue
            probe = [p.X() + 0.01 * n[0] / length / S, p.Y() + 0.01 * n[1] / length / S,
                     p.Z() + 0.01 * n[2] / length / S]
            classifier = BRepClass3d_SolidClassifier(shape, gp_Pnt(*probe), 1e-9)
            self.assertEqual(classifier.State(), TopAbs_OUT)

    def check_capacity(self, surfaces, expected_mm3):
        """The faces' divergence terms add up to the volume, in cm3."""
        self.assertTrue(all(r["type"] == "bspline" for r in surfaces))
        total = sum(unpack(r["params"])["capacity"] for r in surfaces)
        self.assertAlmostEqual(total / (expected_mm3 * S ** 3), 1.0, places=7)  # the integrator reaches ~1e-8

    def test_without_the_option_a_bspline_face_still_declines(self):
        shape = nurbs(BRepPrimAPI_MakeSphere(10.).Shape())
        surfaces, reasons, _ = conv.extract_surfaces_for_shape(shape, S, recognize_surfaces=False)
        self.assertIsNone(surfaces)
        self.assertTrue(any("bspline" in r for r in reasons), reasons)

    def test_a_nurbs_sphere_becomes_bspline_records(self):
        shape = nurbs(BRepPrimAPI_MakeSphere(10.).Shape())
        surfaces = self.extract(shape)
        self.assertTrue(all(r["type"] == "bspline" for r in surfaces))
        for r in surfaces:
            self.assertLess(unpack(r["params"])["tolerance"], 1e-9)  # read as stored, no conversion
            self.assertTrue(r["wires"])
        self.check_records(shape, surfaces)
        self.check_capacity(surfaces, 4. / 3. * math.pi * 1000.)

    def test_a_nurbs_box_and_cylinder_close(self):
        for shape, expected in ((nurbs(BRepPrimAPI_MakeBox(10., 20., 30.).Shape()), 6000.),
                                (nurbs(BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(1., 2., 3.), gp_Dir(0., 1., 1.)), 7.,
                                                                9.).Shape()), math.pi * 49. * 9.)):
            surfaces = self.extract(shape)
            self.check_records(shape, surfaces)
            self.check_capacity(surfaces, expected)

    def test_recognised_quadrics_stay_analytic(self):
        shape = nurbs(BRepPrimAPI_MakeCylinder(5., 10.).Shape())
        surfaces = self.extract(shape, recognize_surfaces=True)
        self.assertNotIn("bspline", {r["type"] for r in surfaces})

    def test_revolution_and_extrusion_faces_convert(self):
        for shape in (revolved_profile(), extruded_profile()):
            types = {conv.SURFACE_TYPE_NAME.get(BRepAdaptor_Surface(f).GetType())
                     for f in TopologyExplorer(shape).faces()}
            self.assertTrue(types & {"revolution", "extrusion"}, types)
            surfaces = self.extract(shape)
            self.assertIn("bspline", {r["type"] for r in surfaces})
            self.check_records(shape, surfaces)
            for r in surfaces:
                if r["type"] == "bspline":
                    self.assertLess(unpack(r["params"])["tolerance"], 1e-7)
            # the analytic faces carry no capacity term in the record; the B-spline ones match OCCT's own
            for face, r in zip(TopologyExplorer(shape).faces(), surfaces):
                if r["type"] == "bspline":
                    self.assertAlmostEqual(unpack(r["params"])["capacity"],
                                           conv._face_capacity_cm3(face, S), places=12)

    def test_revolution_faces_of_degree_six_and_seven_convert(self):
        # profiles of degree 6 and 7 make revolution faces of degree 2 x 6 and 2 x 7
        for degree in (6, 7):
            shape = revolved_profile(degree)
            surfaces = self.extract(shape)
            degrees = {tuple(int(x) for x in r["params"][:2]) for r in surfaces if r["type"] == "bspline"}
            self.assertTrue(any(max(d) == degree for d in degrees), degrees)
            self.assertTrue(all(max(d) <= 7 for d in degrees), degrees)
            self.check_records(shape, surfaces)

    def test_a_revolution_face_of_degree_eight_declines_with_its_degree(self):
        census = []
        surfaces, reasons, _ = conv.extract_surfaces_for_shape(revolved_profile(8), S, freeform=True,
                                                               recognize_surfaces=False, census=census)
        self.assertIsNone(surfaces)
        self.assertTrue(any("degree" in r and "8" in r for r in reasons), reasons)
        self.assertEqual({c["category"] for c in census}, {"degree"})
        self.assertEqual({c["stored_type"] for c in census}, {"revolution"})

    def test_analytic_solids_are_unchanged_by_the_option(self):
        shape = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(1., 2., 3.), gp_Dir(0., 1., 1.)), 7., 9.).Shape()
        with_option = conv.extract_surfaces_for_shape(shape, S, freeform=True)
        without = conv.extract_surfaces_for_shape(shape, S)
        self.assertEqual(with_option, without)

    def test_trims_may_reach_slightly_past_the_domain(self):
        self.assertEqual(conv._periodic_shift(-1e-5, 1.0 + 1e-5, 0.0, 1.0, None), 0.0)  # as STEP pcurves do
        self.assertIsNone(conv._periodic_shift(-0.01, 1.0, 0.0, 1.0, None))
        self.assertAlmostEqual(conv._periodic_shift(6.5, 7.0, 0.0, 2 * math.pi, 2 * math.pi), -2 * math.pi)
        self.assertIsNone(conv._periodic_shift(5.0, 7.0, 0.0, 2 * math.pi, 2 * math.pi))  # across the seam

    def test_periodic_and_floating_bspline_faces_become_clamped_records_on_the_same_surface(self):
        for rational in (False, True, None):
            surface = floating_surface() if rational is None else periodic_surface(rational)
            if rational is not None:
                self.assertTrue(surface.IsUPeriodic())
                self.assertEqual(surface.IsURational() or surface.IsVRational(), rational)
            u_lo, u_hi = {False: (1.5, 6.5), True: (0.5, 3.0), None: (3.0, 6.0)}[rational]
            face = BRepBuilderAPI_MakeFace(surface, u_lo, u_hi, 0., 1., 1e-7).Face()
            record, reason = conv.extract_bspline_face(face, S)
            self.assertIsNotNone(record, reason)
            rec = unpack(record["params"])
            self.assertTrue(library_accepts_knots(rec["ku"], rec["du"], rec["nu"]), rec["ku"])
            self.assertTrue(library_accepts_knots(rec["kv"], rec["dv"], rec["nv"]), rec["kv"])
            # the record is the source surface on a 21 x 21 grid of the face
            shift_u, shift_v = record["uv_shift"]
            worst = 0.
            for a in range(21):
                for b in range(21):
                    u, v = u_lo + a * (u_hi - u_lo) / 20., b / 20.
                    p = surface.Value(u, v)
                    q = evaluate(rec, u + shift_u, v + shift_v)
                    worst = max(worst, math.dist([p.X() * S, p.Y() * S, p.Z() * S], q))
            self.assertLess(worst, 1e-12, rational)
            self.assertLess(rec["tolerance"], 1e-9)

    def test_a_nurbs_torus_periodic_in_u_and_v_converts(self):
        shape = nurbs(BRepPrimAPI_MakeTorus(20., 5.).Shape())
        surfaces = self.extract(shape)
        self.check_records(shape, surfaces)
        self.check_capacity(surfaces, 2. * math.pi ** 2 * 20. * 25.)

    def test_the_writer_emits_type_6(self):
        shape = nurbs(BRepPrimAPI_MakeBox(10., 20., 30.).Shape())
        surfaces = self.extract(shape)
        with tempfile.TemporaryDirectory() as tmp:
            path = conv._Path(tmp) / "surfaces_box.bin"
            conv.write_surfaces_bin(path, surfaces, 1e-7, 0)
            data = path.read_bytes()
        self.assertEqual(data[:4], b"O2SS")
        self.assertEqual(struct.unpack_from("<III", data, 4)[0], 3)
        stype, _flags, n_params = struct.unpack_from("<III", data, 4 + 12 + 8 + 4)
        self.assertEqual(stype, 6)
        self.assertEqual(n_params, len(surfaces[0]["params"]))


if __name__ == "__main__":
    unittest.main()
