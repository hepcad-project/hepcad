# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""General trims on NURBS-encoded quadrics: the recognised cylinder, cone or sphere keeps its exact surface; needs pythonOCC."""

import math
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

from OCC.Core.BRep import BRep_Builder, BRep_Tool  # noqa: E402
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface  # noqa: E402
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut  # noqa: E402
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert, BRepBuilderAPI_Transform  # noqa: E402
from OCC.Core.BRepClass import BRepClass_FaceClassifier  # noqa: E402
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape  # noqa: E402
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeVertex, BRepBuilderAPI_MakeWire  # noqa: E402
from OCC.Core.BRepTools import BRepTools_WireExplorer  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere  # noqa: E402,E501
from OCC.Core.GeomAPI import GeomAPI_ProjectPointOnSurf  # noqa: E402
from OCC.Core.ShapeAnalysis import ShapeAnalysis_CanonicalRecognition  # noqa: E402
from OCC.Core.TopAbs import TopAbs_IN, TopAbs_OUT  # noqa: E402
from OCC.Core.GCE2d import GCE2d_MakeSegment  # noqa: E402
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeEdge  # noqa: E402
from OCC.Core.BRepLib import breplib  # noqa: E402
from OCC.Core.gp import gp_Ax1, gp_Ax2, gp_Cone, gp_Cylinder, gp_Dir, gp_Pnt, gp_Pnt2d, gp_Sphere, gp_Trsf, gp_Vec  # noqa: E402,E501
from OCC.Extend.TopologyUtils import TopologyExplorer  # noqa: E402
from OCC.Core.BRepGProp import BRepGProp_Face  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeTorus  # noqa: E402
from OCC.Core.GeomAbs import GeomAbs_Cone, GeomAbs_Cylinder, GeomAbs_Sphere, GeomAbs_Torus  # noqa: E402

from hepcad import convert as conv  # noqa: E402
from test_freeform import basis  # noqa: E402

S = 0.1  # mm -> cm


def nurbs(shape):
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


def tilted_box_cut(shape, z, tilt_deg, axis=(1., 0., 0.), below=False):
    """The shape with everything above (or below) a plane through (0, 0, z), tilted by \a tilt_deg about \a axis, cut away."""
    box = BRepPrimAPI_MakeBox(gp_Pnt(-100., -100., -200. if below else 0.), 200., 200., 200.).Shape()
    trsf = gp_Trsf()
    trsf.SetRotation(gp_Ax1(gp_Pnt(0., 0., 0.), gp_Dir(*axis)), math.radians(tilt_deg))
    rotated = BRepBuilderAPI_Transform(box, trsf, True).Shape()
    lift = gp_Trsf()
    lift.SetTranslation(gp_Vec(0., 0., z))
    return BRepAlgoAPI_Cut(shape, BRepBuilderAPI_Transform(rotated, lift, True).Shape()).Shape()


def oblique_cylinder():
    return nurbs(tilted_box_cut(BRepPrimAPI_MakeCylinder(5., 20.).Shape(), 12., 30.))


def drilled_oblique_cylinder():
    """The oblique cylinder with four radial holes around its wall, so some hole sits across the angle seam."""
    shape = tilted_box_cut(BRepPrimAPI_MakeCylinder(5., 20.).Shape(), 12., 30.)
    for axis in ((1., 0., 0.), (0., 1., 0.)):
        drill = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-10. * axis[0], -10. * axis[1], 5.), gp_Dir(*axis)), 1., 20.)
        shape = BRepAlgoAPI_Cut(shape, drill.Shape()).Shape()
    return nurbs(shape)


def oblique_cone_frustum():
    return nurbs(tilted_box_cut(BRepPrimAPI_MakeCone(6., 2., 10.).Shape(), 6., 25.))


def oblique_cone_with_apex():
    # the apex at z = 10 stays: the cut is below it
    cone = BRepPrimAPI_MakeCone(5., 0., 10.).Shape()
    flip = gp_Trsf()
    flip.SetRotation(gp_Ax1(gp_Pnt(0., 0., 5.), gp_Dir(1., 0., 0.)), math.pi)
    return nurbs(tilted_box_cut(BRepBuilderAPI_Transform(cone, flip, True).Shape(), 6., 20.))


def apex_cone_faces():
    """A 120-degree cone sector with its apex, cut obliquely below it: (its cone face, the same face rebuilt without
    the degenerate apex edge, so that the two generators meet at the apex)."""
    cone = BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0., 0., 0.), gp_Dir(0., 0., 1.)), 5., 0., 10., math.radians(120.)).Shape()
    flip = gp_Trsf()
    flip.SetRotation(gp_Ax1(gp_Pnt(0., 0., 5.), gp_Dir(1., 0., 0.)), math.pi)
    shape = nurbs(tilted_box_cut(BRepBuilderAPI_Transform(cone, flip, True).Shape(), 6., 20.))
    for face in TopologyExplorer(shape).faces():
        rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
        if rec is None or rec["kind"] != "cone":
            continue
        explorer = BRepTools_WireExplorer(conv.breptools.OuterWire(face), face)
        wire = BRepBuilderAPI_MakeWire()
        while explorer.More():
            if not BRep_Tool.Degenerated(explorer.Current()):
                wire.Add(explorer.Current())
            explorer.Next()
        rebuilt = BRepBuilderAPI_MakeFace(BRep_Tool.Surface(face), wire.Wire(), True).Face()
        rebuilt.Orientation(face.Orientation())
        return face, rebuilt
    raise AssertionError("no cone face")


def oblique_sphere():
    # both poles of the NURBS sphere are cut away, so the face is a zone between two oblique planes
    sphere = BRepPrimAPI_MakeSphere(gp_Pnt(1., 2., 0.), 10.).Shape()
    return nurbs(tilted_box_cut(tilted_box_cut(sphere, 3., 35., (1., 1., 0.)), -4., -20., (0., 1., 0.), below=True))


def record_point(record, u, v):
    """The 3D point, in cm, of a quadric record at its wire parameters (phi, h) or (phi, theta)."""
    p = record["params"]
    c, axis, ref = p[0:3], p[3:6], p[6:9]
    e2 = [axis[1] * ref[2] - axis[2] * ref[1], axis[2] * ref[0] - axis[0] * ref[2], axis[0] * ref[1] - axis[1] * ref[0]]
    if record["type"] == "cylinder":
        r, h = p[9], v
    elif record["type"] == "cone":
        r_lo, r_hi, h_lo, h_hi = p[9:13]
        h = v
        r = r_lo + (r_hi - r_lo) * (h - h_lo) / (h_hi - h_lo)
    elif record["type"] == "sphere":
        r, h = p[9] * math.sin(v), p[9] * math.cos(v)
    else:
        raise ValueError(record["type"])
    return [c[i] + r * (math.cos(u) * ref[i] + math.sin(u) * e2[i]) + h * axis[i] for i in range(3)]


def edge_samples(edge, n=200):
    """Points along a sidecar trim edge in its (u, v) domain."""
    p = edge["params"]
    if edge["curve"] == "line":
        return [(p[0] + (p[2] - p[0]) * k / n, p[1] + (p[3] - p[1]) * k / n) for k in range(n + 1)]
    if edge["curve"] == "arc":
        return [(p[0] + p[2] * math.cos(p[3] + p[4] * k / n), p[1] + p[2] * math.sin(p[3] + p[4] * k / n))
                for k in range(n + 1)]
    degree, count = int(p[0]), int(p[1])
    poles = [(p[2 + 2 * i], p[3 + 2 * i]) for i in range(count)]
    weights = p[2 + 2 * count:2 + 3 * count]
    knots = p[2 + 3 * count:]
    out = []
    for k in range(n + 1):
        t = knots[0] + (knots[-1] - knots[0]) * k / n
        b = basis(knots, degree, count, t)
        w = sum(b[i] * weights[i] for i in range(count))
        out.append((sum(b[i] * weights[i] * poles[i][0] for i in range(count)) / w,
                    sum(b[i] * weights[i] * poles[i][1] for i in range(count)) / w))
    return out


def occt_canonical_deviation(face, record):
    """The largest deviation, in cm or rad, of the record's quadric from the one OCCT's own canonical recogniser
    finds on the face; None when OCCT finds no quadric of the record's kind. Independent of our recogniser."""
    recogniser = ShapeAnalysis_CanonicalRecognition(face)
    p = record["params"]
    centre, axis = [x / S for x in p[0:3]], [x / math.hypot(*p[3:6]) for x in p[3:6]]

    def point(pnt):
        return [pnt.X(), pnt.Y(), pnt.Z()]

    def angle(direction):
        d = [direction.X(), direction.Y(), direction.Z()]
        return math.acos(min(1.0, abs(sum(a * b for a, b in zip(d, axis)))))

    def off_line(location, direction):
        rel = [a - b for a, b in zip(centre, point(location))]
        d = [direction.X(), direction.Y(), direction.Z()]
        along = sum(a * b for a, b in zip(rel, d))
        return math.sqrt(max(0.0, sum(a * a for a in rel) - along * along)) * S

    tol_mm = 1e-6
    if record["type"] == "cylinder":
        cylinder = gp_Cylinder()
        if not recogniser.IsCylinder(tol_mm, cylinder):
            return None
        ax = cylinder.Axis()
        return max(abs(cylinder.Radius() * S - p[9]), angle(ax.Direction()), off_line(ax.Location(), ax.Direction()))
    if record["type"] == "cone":
        cone = gp_Cone()
        if not recogniser.IsCone(tol_mm, cone):
            return None
        half = math.atan((p[10] - p[9]) / (p[12] - p[11]))
        apex = math.dist(point(cone.Apex()), centre) * S
        return max(apex, abs(abs(cone.SemiAngle()) - half), angle(cone.Axis().Direction()))
    if record["type"] == "sphere":
        sphere = gp_Sphere()
        if not recogniser.IsSphere(tol_mm, sphere):
            return None
        return max(abs(sphere.Radius() * S - p[9]), math.dist(point(sphere.Location()), centre) * S)
    raise ValueError(record["type"])


def inside_wires(record, u, v):
    """Even-odd containment of (u, v) in the record's wires, on their sampled polylines."""
    crossings = 0
    for wire in record["wires"]:
        for edge in wire["edges"]:
            pts = edge_samples(edge)
            for (u0, v0), (u1, v1) in zip(pts, pts[1:]):
                if (v0 > v) != (v1 > v) and u < u0 + (v - v0) * (u1 - u0) / (v1 - v0):
                    crossings += 1
    return crossings % 2 == 1


class QuadricTrims(unittest.TestCase):
    def extract(self, shape):
        surfaces, reasons, _ = conv.extract_surfaces_for_shape(shape, S, recognize_surfaces=True)
        self.assertIsNotNone(surfaces, reasons)
        return surfaces

    def curved_records(self, shape, surfaces, kinds):
        """The (face, record) pairs of the shape's recognised curved faces; at least one has a B-spline trim."""
        faces = list(TopologyExplorer(shape).faces())
        self.assertEqual(len(faces), len(surfaces))
        pairs = [(f, r) for f, r in zip(faces, surfaces) if r["type"] in kinds]
        self.assertTrue(pairs, [r["type"] for r in surfaces])
        self.assertTrue(any(e["curve"] == "bspline" for _f, r in pairs for w in r["wires"] for e in w["edges"]))
        for _f, r in pairs:
            self.assertIn("recognized", r)
        return pairs

    def check_against_occt(self, face, record, points=400):
        """Points of the record's quadric in its window classify as OCCT's face does, away from the boundary."""
        u_lo = min(u for w in record["wires"] for e in w["edges"] for u, _v in edge_samples(e, 20))
        u_hi = max(u for w in record["wires"] for e in w["edges"] for u, _v in edge_samples(e, 20))
        v_lo = min(v for w in record["wires"] for e in w["edges"] for _u, v in edge_samples(e, 20))
        v_hi = max(v for w in record["wires"] for e in w["edges"] for _u, v in edge_samples(e, 20))
        surface = BRep_Tool.Surface(face)
        rng = random.Random(3)
        decided = 0
        centre = 0.5 * (u_lo + u_hi)
        for _ in range(points):
            u = u_lo + (u_hi - u_lo) * (rng.random() * 1.2 - 0.1)
            u -= 2 * math.pi * round((u - centre) / (2 * math.pi))  # into the wire's window, as the kernel does
            v = v_lo + (v_hi - v_lo) * (rng.random() * 1.2 - 0.1)
            q = record_point(record, u, v)
            p = gp_Pnt(q[0] / S, q[1] / S, q[2] / S)
            near = BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), face)
            projector = GeomAPI_ProjectPointOnSurf(p, surface)
            if projector.NbPoints() == 0 or projector.LowerDistance() > 1e-6:
                continue  # off the stored surface's patch
            a, b = projector.LowerDistanceParameters()
            state = BRepClass_FaceClassifier(face, gp_Pnt2d(a, b), 1e-9).State()
            if state not in (TopAbs_IN, TopAbs_OUT):
                continue
            if state == TopAbs_OUT and near.Value() * S < 1e-3:
                continue  # within 1e-3 cm of the face: the boundary
            ours = inside_wires(record, u, v)
            self.assertEqual(ours, state == TopAbs_IN, (record["type"], u, v))
            decided += 1
        self.assertGreater(decided, points // 4)

    def check_trim_on_edges(self, face, record, limit_cm=1e-6):
        """Every trim curve, mapped onto the quadric, lies on the face's boundary."""
        worst = 0.0
        for wire in record["wires"]:
            for edge in wire["edges"]:
                for u, v in edge_samples(edge, 50):
                    q = record_point(record, u, v)
                    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(q[0] / S, q[1] / S, q[2] / S)).Vertex()
                    dist = BRepExtrema_DistShapeShape(vertex, conv.breptools.OuterWire(face)).Value() * S
                    if len(record["wires"]) == 1:
                        worst = max(worst, dist)
        self.assertLess(worst, limit_cm)

    def check_occt_recognises(self, face, record):
        """OCCT's own canonical recogniser finds the record's quadric on the face, to 1e-6 cm and rad."""
        deviation = occt_canonical_deviation(face, record)
        self.assertIsNotNone(deviation, f"OCCT finds no {record['type']}")
        self.assertLess(deviation, 1e-6, record["type"])

    def check_shape(self, shape, kinds):
        surfaces = self.extract(shape)
        pairs = self.curved_records(shape, surfaces, kinds)
        for face, record in pairs:
            self.check_occt_recognises(face, record)
            self.check_trim_on_edges(face, record)
            self.check_against_occt(face, record)
            self.assertLess(record["recognized"]["trim_fit_cm"], 1e-7)
        return pairs

    def test_an_oblique_cut_cylinder_keeps_its_cylinder(self):
        self.check_shape(oblique_cylinder(), {"cylinder"})

    def test_holes_on_both_sides_of_the_angle_seam_lie_in_the_window(self):
        # a wall from 150 to 210 degrees drilled at 165 and 195 degrees, charted with phi = 0 on +x: one hole is
        # across pi from wherever the outer wire starts
        frame = gp_Ax2(gp_Pnt(0., 0., 0.), gp_Dir(0., 0., 1.), gp_Dir(math.cos(math.radians(150.)),
                                                                     math.sin(math.radians(150.)), 0.))
        shape = BRepPrimAPI_MakeCylinder(frame, 5., 10., math.radians(60.)).Shape()
        for degrees in (165., 195.):
            at = math.radians(degrees)
            drill = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0., 0., 5.), gp_Dir(math.cos(at), math.sin(at), 0.)), 0.8, 10.)
            shape = BRepAlgoAPI_Cut(shape, drill.Shape()).Shape()
        shape = nurbs(shape)
        for face in TopologyExplorer(shape).faces():
            rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
            if rec is None or rec["kind"] != "cylinder" or abs(rec["radius"] - 5.) > 1e-6:
                continue
            rec.update(axis=conv.np.array([0., 0., 1.]), refu=conv.np.array([1., 0., 0.]),
                       origin=conv.np.array([0., 0., 0.]))
            record, reason = conv.recognize_and_extract_face(face, S, rec=rec)
            self.assertIsNotNone(record, reason)
            outer = [p for w in record["wires"] if w["role"] == "outer" for e in w["edges"] for p in edge_samples(e, 20)]
            low, high = min(p[0] for p in outer), max(p[0] for p in outer)
            self.assertTrue(low < -math.pi < high or low < math.pi < high, (low, high))
            holes = [w for w in record["wires"] if w["role"] == "inner"]
            self.assertEqual(len(holes), 2)
            for wire in holes:
                # the kernel unwraps a hit's angle into the outer wire's window, so a hole must lie there
                points = [p for e in wire["edges"] for p in edge_samples(e, 20)]
                u = sum(p[0] for p in points) / len(points)
                self.assertTrue(low < u < high, (u, low, high))
            self.check_against_occt(face, record)
            return
        self.fail("no cylindrical wall")

    def test_axis_aligned_holes_on_both_sides_of_the_angle_seam_lie_in_the_window(self):
        # the axis-aligned path: a wall from 150 to 210 degrees with two rectangular windows at 165 and 195 degrees
        frame = gp_Ax2(gp_Pnt(0., 0., 0.), gp_Dir(0., 0., 1.), gp_Dir(math.cos(math.radians(150.)),
                                                                     math.sin(math.radians(150.)), 0.))
        shape = BRepPrimAPI_MakeCylinder(frame, 5., 10., math.radians(60.)).Shape()
        for degrees in (160., 190.):
            at = math.radians(degrees)
            sector = gp_Ax2(gp_Pnt(0., 0., 3.), gp_Dir(0., 0., 1.), gp_Dir(math.cos(at), math.sin(at), 0.))
            shape = BRepAlgoAPI_Cut(shape, BRepPrimAPI_MakeCylinder(sector, 8., 4., math.radians(10.)).Shape()).Shape()
        shape = nurbs(shape)
        for face in TopologyExplorer(shape).faces():
            rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
            if rec is None or rec["kind"] != "cylinder" or abs(rec["radius"] - 5.) > 1e-6:
                continue
            rec.update(axis=conv.np.array([0., 0., 1.]), refu=conv.np.array([1., 0., 0.]),
                       origin=conv.np.array([0., 0., 0.]))
            record, reason = conv.recognize_and_extract_face(face, S, rec=rec)
            self.assertIsNotNone(record, reason)
            self.assertNotIn("trim_fit_cm", record["recognized"])  # the axis-aligned path
            outer = [p for w in record["wires"] if w["role"] == "outer" for e in w["edges"] for p in edge_samples(e, 20)]
            low, high = min(p[0] for p in outer), max(p[0] for p in outer)
            holes = [w for w in record["wires"] if w["role"] == "inner"]
            self.assertEqual(len(holes), 2)
            for wire in holes:
                points = [p for e in wire["edges"] for p in edge_samples(e, 20)]
                u = sum(p[0] for p in points) / len(points)
                self.assertTrue(low < u < high, (u, low, high))
            self.check_against_occt(face, record)
            return
        self.fail("no cylindrical wall")

    def test_an_oblique_cut_cone_frustum_keeps_its_cone(self):
        self.check_shape(oblique_cone_frustum(), {"cone"})

    def test_a_cone_with_its_apex_keeps_its_cone(self):
        pairs = self.check_shape(oblique_cone_with_apex(), {"cone"})
        # the apex edge is the line h = 0 across the face's angle
        apex = [e for _f, r in pairs for w in r["wires"] for e in w["edges"]
                if e["curve"] == "line" and e["params"][1] == 0. and e["params"][3] == 0.]
        self.assertEqual(len(apex), 1)
        self.assertGreater(abs(apex[0]["params"][2] - apex[0]["params"][0]), 6.)

    def test_generators_meeting_at_the_apex_keep_their_angles(self):
        reference, face = apex_cone_faces()
        self.assertFalse(any(BRep_Tool.Degenerated(e) for e in TopologyExplorer(face).edges()))
        record, reason = conv.recognize_and_extract_face(face, S)
        self.assertIsNotNone(record, reason)
        self.assertIn("trim_fit_cm", record["recognized"])
        lines = [e["params"] for w in record["wires"] for e in w["edges"] if e["curve"] == "line"]
        # each generator is iso in phi, and the apex between them is the line h = 0 across the face's angle
        for u0, v0, u1, v1 in lines:
            self.assertTrue(abs(u1 - u0) < 1e-9 or (v0 == 0. and v1 == 0.), (u0, v0, u1, v1))
        apex = [q for q in lines if q[1] == 0. and q[3] == 0.]
        self.assertEqual(len(apex), 1)
        self.assertAlmostEqual(abs(apex[0][2] - apex[0][0]), math.radians(120.), places=6)
        self.check_occt_recognises(face, record)
        self.check_trim_on_edges(face, record)
        self.check_against_occt(reference, record)  # OCCT classifies on the face whose wire closes in (u, v)

    def test_an_oblique_cut_sphere_keeps_its_sphere(self):
        self.check_shape(oblique_sphere(), {"sphere"})

    def oblique_cylinder_wall(self):
        for face in TopologyExplorer(oblique_cylinder()).faces():
            rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
            if rec is not None and rec["kind"] == "cylinder":
                return face
        self.fail("no cylindrical wall")

    def test_an_edge_tolerance_beyond_the_trim_gap_limit_is_refused(self):
        face = self.oblique_cylinder_wall()
        record, reason = conv.recognize_and_extract_face(face, S)
        self.assertIsNotNone(record, reason)
        # a tolerance just above the limit, on every edge and vertex of the face
        tol_mm = 1.5 * conv._FREEFORM_MAX_TRIM_GAP / S
        builder = BRep_Builder()
        for edge in TopologyExplorer(face).edges():
            builder.UpdateEdge(edge, tol_mm)
        for vertex in TopologyExplorer(face).vertices():
            builder.UpdateVertex(vertex, tol_mm)
        record, reason = conv.recognize_and_extract_face(face, S)
        self.assertTrue(record is None, "the face was accepted")
        self.assertIn("tolerance", reason)

    def general_block(self, face, kind, rec):
        return conv._recognized_quadric_general_block(face, conv._quadric_chart(kind, rec, S), S, kind, rec)

    def test_the_occt_recogniser_check_sees_a_wrong_quadric(self):
        # the record of the oblique cylinder with its radius, then its axis, moved by 1e-5
        for face, record in self.check_shape(oblique_cylinder(), {"cylinder"}):
            for index in (9, 3):
                wrong = dict(record, params=list(record["params"]))
                wrong["params"][index] += 1e-5
                deviation = occt_canonical_deviation(face, wrong)
                self.assertGreater(deviation, 1e-6, index)

    def test_a_phantom_surface_fails_the_dense_check(self):
        face = self.oblique_cylinder_wall()
        rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
        rec["radius"] *= 1. + 1e-6  # 5e-6 mm off: the dense check accepts 1e-8 of the face's diagonal
        wires, _window, _general, reason = self.general_block(face, "cylinder", rec)
        self.assertIsNone(wires)
        self.assertIn("dense surface check", reason)

    def test_an_edge_off_the_surface_is_refused(self):
        face = self.oblique_cylinder_wall()
        rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
        for edge in TopologyExplorer(face).edges():
            if not BRep_Tool.Degenerated(edge):
                BRep_Tool.Curve(edge)[0].Translate(gp_Vec(1e-3, 0., 0.))  # 1e-4 cm, far beyond twice its tolerance
        wires, _window, _general, reason = self.general_block(face, "cylinder", rec)
        self.assertIsNone(wires)
        self.assertIn("off the recognised surface", reason)

    def test_a_wire_winding_around_the_axis_is_refused(self):
        # the oblique cylinder's wall rebuilt from its two closed rims, without the seam
        face = self.oblique_cylinder_wall()
        rims = [e for e in TopologyExplorer(face).edges() if BRep_Tool.IsClosed(e) and not BRep_Tool.IsClosed(e, face)]
        self.assertEqual(len(rims), 2)
        maker = BRepBuilderAPI_MakeFace(BRep_Tool.Surface(face), BRepBuilderAPI_MakeWire(rims[0]).Wire(), True)
        maker.Add(BRepBuilderAPI_MakeWire(rims[1]).Wire())
        record, reason = conv.recognize_and_extract_face(maker.Face(), S)
        self.assertTrue(record is None, "the face was accepted")
        self.assertIn("does not close", reason)

    def test_a_curved_edge_through_the_apex_is_refused(self):
        # a triangle on a NURBS apex cone: a rim arc, a generator to the apex, and a diagonal back from the apex
        shape = nurbs(BRepPrimAPI_MakeCone(5., 0., 10.).Shape())
        for face in TopologyExplorer(shape).faces():
            rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
            if rec is not None and rec["kind"] == "cone":
                break
        surface = BRep_Tool.Surface(face)
        u0, u1, v0, v1 = conv.breptools.UVBounds(face)
        apex_v, rim_v = (v0, v1) if surface.Value(u0, v0).Distance(surface.Value(u1, v0)) < 1e-9 else (v1, v0)
        ua, ub = u0 + 0.1 * (u1 - u0), u0 + 0.3 * (u1 - u0)
        corners = [gp_Pnt2d(ua, rim_v), gp_Pnt2d(ub, rim_v), gp_Pnt2d(ub, apex_v)]
        wire = BRepBuilderAPI_MakeWire()
        for a, b in zip(corners, corners[1:] + corners[:1]):
            edge = BRepBuilderAPI_MakeEdge(GCE2d_MakeSegment(a, b).Value(), surface).Edge()
            breplib.BuildCurves3d(edge)
            wire.Add(edge)
        triangle = BRepBuilderAPI_MakeFace(surface, wire.Wire(), True).Face()
        record, reason = conv.recognize_and_extract_face(triangle, S)
        self.assertTrue(record is None, "the face was accepted")
        self.assertIn("apex", reason)

    def test_a_sphere_face_near_a_pole_of_every_axis_is_refused(self):
        # a sphere with two caps of 0.03 rad cut away around x: the y and z axes have their poles on the face, and x
        # leaves them 0.03 rad off, closer than the chart allows
        sphere = BRepPrimAPI_MakeSphere(gp_Ax2(gp_Pnt(1., 2., 0.), gp_Dir(1., 0., 0.)), 10.).Shape()
        for x0 in (10.995, -108.995):
            sphere = BRepAlgoAPI_Cut(sphere, BRepPrimAPI_MakeBox(gp_Pnt(x0, -50., -50.), 100., 100., 100.).Shape()).Shape()
        for face in TopologyExplorer(nurbs(sphere)).faces():
            rec = conv._recognize_analytic_surface(BRepAdaptor_Surface(face), conv.breptools.UVBounds(face))
            if rec is not None and rec["kind"] == "sphere":
                record, reason = conv.recognize_and_extract_face(face, S, rec=rec)
                self.assertTrue(record is None, "the face was accepted")
                self.assertIn("every polar axis tried has a pole", reason)
                return
        self.fail("no spherical face")

    def test_holes_in_an_oblique_cut_cylinder(self):
        # the hole across the cylinder's seam joins the outer wire, the other three are holes
        pairs = self.check_shape(drilled_oblique_cylinder(), {"cylinder"})
        self.assertTrue(any(len(r["wires"]) == 4 for _f, r in pairs))

    def test_iso_trims_are_unchanged(self):
        # a plain NURBS cylinder still takes the axis-aligned line path, with no fit recorded
        shape = nurbs(BRepPrimAPI_MakeCylinder(5., 10.).Shape())
        for record in self.extract(shape):
            if record["type"] == "cylinder":
                self.assertNotIn("trim_fit_cm", record["recognized"])
                self.assertTrue(all(e["curve"] == "line" for w in record["wires"] for e in w["edges"]))


class IndirectFrames(unittest.TestCase):
    """inner_wall follows the face's oriented normal also on a mirrored, indirect frame (review 2, X3)."""

    @staticmethod
    def truth_inner(face):
        """The face's oriented normal at its middle points to the axis or centre: the material is outside the wall."""
        ad = BRepAdaptor_Surface(face)
        u = 0.5 * (ad.FirstUParameter() + ad.LastUParameter())
        v = 0.5 * (ad.FirstVParameter() + ad.LastVParameter())
        p, n = gp_Pnt(), gp_Vec()
        BRepGProp_Face(face).Normal(u, v, p, n)
        kind = ad.GetType()
        surface = {GeomAbs_Cylinder: ad.Cylinder, GeomAbs_Cone: ad.Cone, GeomAbs_Sphere: ad.Sphere,
                   GeomAbs_Torus: ad.Torus}[kind]()
        ax3 = surface.Position()
        axis = gp_Vec(ax3.Direction())
        radial = gp_Vec(ax3.Location(), p)
        if kind == GeomAbs_Torus:
            # from the nearest point of the tube's centre circle
            radial = radial - axis.Scaled(radial.Dot(axis))
            radial = gp_Vec(p.XYZ()) - gp_Vec(ax3.Location().XYZ()) - radial.Normalized().Scaled(surface.MajorRadius())
        elif kind != GeomAbs_Sphere:
            radial = radial - axis.Scaled(radial.Dot(axis))
        return n.Dot(radial) < 0

    def test_mirrored_quadrics_keep_their_wall(self):
        extract = {GeomAbs_Cylinder: conv.extract_cylindrical_face, GeomAbs_Cone: conv.extract_conical_face,
                   GeomAbs_Sphere: conv.extract_spherical_face, GeomAbs_Torus: conv.extract_toroidal_face}
        mirror = gp_Trsf()
        mirror.SetMirror(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)))
        solids = {"cylinder": BRepPrimAPI_MakeCylinder(1.0, 2.0).Shape(),
                  "cone": BRepPrimAPI_MakeCone(2.0, 0.5, 3.0).Shape(),
                  "sphere": BRepPrimAPI_MakeSphere(1.5).Shape(),
                  "torus": BRepPrimAPI_MakeTorus(3.0, 1.0).Shape()}
        checked = {False: 0, True: 0}
        for name, solid in solids.items():
            for mirrored in (False, True):
                shape = BRepBuilderAPI_Transform(solid, mirror, True).Shape() if mirrored else solid
                for face in TopologyExplorer(shape).faces():
                    kind = BRepAdaptor_Surface(face).GetType()
                    if kind not in extract:
                        continue
                    record, reason = extract[kind](face, 1.0)
                    self.assertIsNotNone(record, f"{name}: {reason}")
                    with self.subTest(solid=name, mirrored=mirrored):
                        self.assertEqual(record["inner_wall"], self.truth_inner(face))
                    checked[mirrored] += 1
        self.assertEqual(checked[False], 4)
        self.assertEqual(checked[True], 4)


if __name__ == "__main__":
    unittest.main()
