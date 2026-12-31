# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Part meshes whose triangles cross each other: the crossing pairs, the wall where they cross, and a finer re-mesh;
needs pythonOCC."""

import math
import os
import struct
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut  # noqa: E402
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_Copy  # noqa: E402
from OCC.Core.BRep import BRep_Builder  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder  # noqa: E402
from OCC.Core.TopoDS import TopoDS_Compound  # noqa: E402
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt  # noqa: E402

from hepcad import convert as conv  # noqa: E402
from hepcad import meshcross  # noqa: E402

SCALE = 0.1  # mm to cm
# A face of model-03, which stays on its host: the tests that read it run only where the private test models have it.
MODELS = os.environ.get("HEPCAD_TEST_MODELS", "")
CONE_TIP_FACE = os.path.join(MODELS, "model-03", "cone_tip_face.brep")
NEEDS_CONE_TIP = unittest.skipUnless(MODELS and os.path.exists(CONE_TIP_FACE),
                                     "needs $HEPCAD_TEST_MODELS/model-03/cone_tip_face.brep, a host-only file")


def tube_soup(sides=12, rmin=0.98, rmax=1.0, hz=1.0, apex=None):
    """The thin-walled tube of core/test/CrossedWall.h as a triangle soup (N x 9); with `apex` its first inner-wall
    facet pair is a fan around that radius."""
    def corner(r, i, z):
        phi = 2 * math.pi * (i % sides) / sides
        return [r * math.cos(phi), r * math.sin(phi), z]
    tris = []
    for i in range(sides):
        j = i + 1
        oLo0, oLo1, oHi0, oHi1 = corner(rmax, i, -hz), corner(rmax, j, -hz), corner(rmax, i, hz), corner(rmax, j, hz)
        iLo0, iLo1, iHi0, iHi1 = corner(rmin, i, -hz), corner(rmin, j, -hz), corner(rmin, i, hz), corner(rmin, j, hz)
        tris += [oLo0 + oLo1 + oHi1, oLo0 + oHi1 + oHi0]
        if i == 0 and apex is not None:
            a = [apex * math.cos(math.pi / sides), apex * math.sin(math.pi / sides), 0.0]
            ring = [iLo0, iHi0, iHi1, iLo1]
            tris += [ring[k] + ring[(k + 1) % 4] + a for k in range(4)]
        else:
            tris += [iLo0 + iHi1 + iLo1, iLo0 + iHi0 + iHi1]
        tris += [oHi0 + oHi1 + iHi1, oHi0 + iHi1 + iHi0, oLo0 + iLo1 + oLo1, oLo0 + iLo0 + iLo1]
    return np.array(tris)


def thin_tube(rmin=30.0, wall=0.02, height=20.0, turn=0.1):
    """A tube with a wall of `wall` mm whose inner seam is turned by `turn` rad, so that the nodes of its two curved
    faces do not line up."""
    outer = BRepPrimAPI_MakeCylinder(rmin + wall, height).Shape()
    axis = gp_Ax2(gp_Pnt(0, 0, -1), gp_Dir(0, 0, 1), gp_Dir(math.cos(turn), math.sin(turn), 0))
    return BRepAlgoAPI_Cut(outer, BRepPrimAPI_MakeCylinder(axis, rmin, height + 2).Shape()).Shape()


def overlapping_boxes():
    """Two boxes that overlap, as one part: its mesh crosses at any deflection."""
    compound = TopoDS_Compound()
    builder = BRep_Builder()
    builder.MakeCompound(compound)
    builder.Add(compound, BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape())
    builder.Add(compound, BRepPrimAPI_MakeBox(gp_Pnt(5, 5, 5), 10.0, 10.0, 10.0).Shape())
    return compound


def mesh(shape, prec):
    copy = BRepBuilderAPI_Copy(shape, True, False).Shape()
    return conv.triangulate_CAD_solid(copy, {"do_meshing": True, "lin_defl": prec, "ang_defl": prec}, SCALE,
                                      in_parallel=False)


class CrossingPairs(unittest.TestCase):
    def test_a_bulged_inner_facet_crosses_the_outer_wall(self):
        pairs = meshcross.crossing_pairs(tube_soup(apex=1.03))
        self.assertGreater(len(pairs), 0)
        self.assertTrue(np.all(pairs[:, 0] < pairs[:, 1]))

    def test_a_soup_touching_only_at_shared_corners_does_not_cross(self):
        self.assertEqual(len(meshcross.crossing_pairs(tube_soup())), 0)

    def test_the_tree_finds_what_all_pairs_find(self):
        tris = tube_soup(apex=1.03)
        t = meshcross.as_written(tris).reshape(-1, 3, 3)
        first, second = np.triu_indices(len(t), 1)
        ids = meshcross._weld(t)
        shared = np.zeros(len(first), dtype=bool)
        for i in range(3):
            for j in range(3):
                shared |= ids[first, i] == ids[second, j]
        brute = meshcross._intersect(t[first], t[second]) & ~shared
        expected = {(int(a), int(b)) for a, b in zip(first[brute], second[brute])}
        self.assertEqual({tuple(map(int, p)) for p in meshcross.crossing_pairs(tris)}, expected)

    def test_the_tree_finds_every_overlapping_box_pair_of_mixed_sizes(self):
        rng = np.random.default_rng(7)
        centre = rng.uniform(0, 10, (600, 3))
        half = rng.uniform(0, 0.2, (600, 3))
        half[:12] *= 50  # a few large boxes over many small ones
        half[100:300, 2] = 0  # flat ones
        half[300:400, 0] *= 100  # slivers
        lo, hi = centre - half, centre + half
        lo[1], hi[1] = lo[0], hi[0]  # an equal pair
        first, second = np.triu_indices(len(lo), 1)
        keep = np.all((lo[first] <= hi[second]) & (lo[second] <= hi[first]), axis=1)
        expected = np.stack([first[keep], second[keep]], axis=1)
        np.testing.assert_array_equal(meshcross._candidates(lo, hi), expected)
        for n in (0, 1, 2, meshcross._LEAF, meshcross._LEAF + 1):
            self.assertEqual(len(meshcross._candidates(lo[:n], hi[:n])), keep[(first < n) & (second < n)].sum())

    def test_the_tree_answers_the_same_in_small_chunks_and_with_a_nan(self):
        rng = np.random.default_rng(11)
        centre = rng.uniform(0, 10, (400, 3))
        half = rng.uniform(0, 0.4, (400, 3))
        half[:5] *= 20
        lo, hi = centre - half, centre + half
        lo[17, 1] = np.nan  # one bad triangle loses its own pairs only
        first, second = np.triu_indices(len(lo), 1)
        keep = np.all((lo[first] <= hi[second]) & (lo[second] <= hi[first]), axis=1)
        expected = np.stack([first[keep], second[keep]], axis=1)
        self.assertGreater(len(expected), 100)
        saved = meshcross._PAIRS_PER_CHUNK
        try:
            for chunk in (saved, 37):
                meshcross._PAIRS_PER_CHUNK = chunk
                np.testing.assert_array_equal(meshcross._candidates(lo, hi), expected)
        finally:
            meshcross._PAIRS_PER_CHUNK = saved

    def test_rows_that_do_not_straddle_skip_only_what_they_cannot_hit(self):
        rng = np.random.default_rng(5)
        a = rng.uniform(0, 1, (3000, 3, 3))
        b = rng.uniform(0, 1, (3000, 3, 3))
        b[:1000, :, 2] = a[:1000, :, 2].mean(axis=1, keepdims=True) + rng.uniform(-0.05, 0.05, (1000, 3))
        # every row through the segment tests, as the converter did before it skipped rows
        s = np.stack([meshcross._orient(a[:, 0], a[:, 1], a[:, 2], b[:, k]) for k in range(3)], axis=1)
        above, below = (s > 0).sum(axis=1), (s < 0).sum(axis=1)
        coplanar = (above == 0) & (below == 0)
        rest = ~((above == 3) | (below == 3)) & ~coplanar
        expected = np.zeros(len(a), dtype=bool)
        for k in range(3):
            expected |= rest & meshcross._segment_triangle(a[:, k], a[:, (k + 1) % 3], b[:, 0], b[:, 1], b[:, 2])
            expected |= rest & meshcross._segment_triangle(b[:, k], b[:, (k + 1) % 3], a[:, 0], a[:, 1], a[:, 2])
        self.assertFalse(coplanar.any())
        self.assertTrue(expected.any() and not expected.all())
        np.testing.assert_array_equal(meshcross._intersect(a, b), expected)

    def test_coplanar_rows_answer_as_one_pair_at_a_time(self):
        rng = np.random.default_rng(3)
        a = np.zeros((400, 3, 3))
        b = np.zeros((400, 3, 3))
        a[:, :, :2] = rng.uniform(0, 1, (400, 3, 2))
        b[:, :, :2] = rng.uniform(0, 1, (400, 3, 2))
        b[:50] = a[:50][:, [1, 2, 0]]  # shared edges and corners
        b[50:100, 0] = a[50:100, 1]
        tilt = rng.normal(size=(400, 3, 3))
        q, _ = np.linalg.qr(tilt[0])
        a, b = a @ q, b @ q
        expected = [_coplanar_overlap_one(a[k], b[k]) for k in range(len(a))]
        self.assertEqual(list(meshcross._coplanar_overlap(a, b)), expected)
        self.assertTrue(any(expected) and not all(expected))


def _coplanar_overlap_one(a, b):
    """coplanarOverlap of MeshCrossings.h for one pair, as the converter computed it before it worked on rows."""
    def orient2(a, b, c):
        area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        return int(area > 0) - int(area < 0)

    n = np.cross(a[1] - a[0], a[2] - a[0])
    drop = int(np.argmax(np.abs(n)))
    u, v = (drop + 1) % 3, (drop + 2) % 3
    p = [(a[k][u], a[k][v]) for k in range(3)]
    r = [(b[k][u], b[k][v]) for k in range(3)]

    def on_segment(s, t, x):
        return min(s[0], t[0]) <= x[0] <= max(s[0], t[0]) and min(s[1], t[1]) <= x[1] <= max(s[1], t[1])

    def segments(s, t, x, y):
        k1, k2, k3, k4 = orient2(s, t, x), orient2(s, t, y), orient2(x, y, s), orient2(x, y, t)
        if k1 * k2 < 0 and k3 * k4 < 0:
            return True
        return ((k1 == 0 and on_segment(s, t, x)) or (k2 == 0 and on_segment(s, t, y)) or
                (k3 == 0 and on_segment(x, y, s)) or (k4 == 0 and on_segment(x, y, t)))

    def inside(x, s, t, w):
        s1, s2, s3 = orient2(s, t, x), orient2(t, w, x), orient2(w, s, x)
        return (s1 >= 0 and s2 >= 0 and s3 >= 0) or (s1 <= 0 and s2 <= 0 and s3 <= 0)

    if any(segments(p[i], p[(i + 1) % 3], r[j], r[(j + 1) % 3]) for i in range(3) for j in range(3)):
        return True
    return inside(p[0], *r) or inside(r[0], *p)


class ThinWall(unittest.TestCase):
    def setUp(self):
        self.shape = thin_tube()

    def test_a_coarse_mesh_of_a_thin_wall_crosses_and_the_wall_is_measured(self):
        record = meshcross.check_part("tube", mesh(self.shape, 0.5), 0.05, self.shape, SCALE)
        self.assertGreater(record["crossingPairs"], 0)
        self.assertAlmostEqual(record["minWallThickness_cm"], 0.002, delta=0.0002)

    def test_a_fine_mesh_keeps_the_faces_apart(self):
        self.assertEqual(len(meshcross.crossing_pairs(mesh(self.shape, 0.005))), 0)


class OpenEdges(unittest.TestCase):
    def test_a_closed_tube_has_none(self):
        self.assertEqual(meshcross.open_edges(tube_soup()), 0)

    def test_a_missing_triangle_opens_its_three_edges(self):
        self.assertEqual(meshcross.open_edges(tube_soup()[1:]), 3)

    def test_two_closed_tubes_touching_along_an_edge_stay_closed(self):
        # the second tube is the first turned by one facet, so their outer walls share one edge of four triangles
        tube = tube_soup(sides=4).reshape(-1, 3, 3)
        turned = tube.copy()
        turned[:, :, 0], turned[:, :, 1] = 2 - tube[:, :, 0], -tube[:, :, 1]
        pair = np.concatenate([tube, turned[:, [0, 2, 1]]]).reshape(-1, 9)
        self.assertEqual(meshcross.open_edges(pair), 0)
        self.assertGreater(meshcross.unpaired_edges(pair), 0)


def cone_tip():
    """A drill-tip cone face that OCCT leaves without triangles as read, closed by a disc on its rim: a solid whose
    plain mesh is open. The face is one of model-03, in mm."""
    from OCC.Core.BRep import BRep_Tool
    from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
    from OCC.Core.BRepTools import breptools
    from OCC.Core.TopoDS import TopoDS_Shape, TopoDS_Shell, TopoDS_Solid, topods
    face = TopoDS_Shape()
    if not breptools.Read(face, CONE_TIP_FACE, BRep_Builder()):
        raise AssertionError(f"{CONE_TIP_FACE} cannot be read")
    face = topods.Face(face)
    rim = next(e for e in conv.TopologyExplorer(face).edges()
               if not BRep_Tool.Degenerated(e) and not BRep_Tool.IsClosed(e, face))
    disc = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(rim).Wire(), True).Face().Reversed()
    builder = BRep_Builder()
    shell, solid = TopoDS_Shell(), TopoDS_Solid()
    builder.MakeShell(shell)
    builder.Add(shell, face)
    builder.Add(shell, disc)
    builder.MakeSolid(solid)
    builder.Add(solid, shell)
    return solid


def without_face(shape, face_index, prec):
    """The per-face mesh of `shape` without the triangles of one face: a mesh with a hole, as OCCT leaves it when it
    cannot mesh a face."""
    copy = BRepBuilderAPI_Copy(shape, True, False).Shape()
    tris, face, deflection = conv.triangulate_CAD_solid_by_face(copy, {"lin_defl": prec, "ang_defl": prec}, SCALE)
    keep = face != face_index
    return tris[keep], face[keep], deflection


class Conversion(unittest.TestCase):
    """check_mesh_crossings over the converter's part tables, which each test fills and restores."""

    def setUp(self):
        self.saved = (dict(conv.logical_volumes), dict(conv.def_shapes), dict(conv.def_names))
        for target in (conv.logical_volumes, conv.def_shapes, conv.def_names):
            target.clear()

    def tearDown(self):
        for target, values in zip((conv.logical_volumes, conv.def_shapes, conv.def_names), self.saved):
            target.clear()
            target.update(values)

    def add(self, lid, name, shape, prec):
        conv.logical_volumes[lid] = mesh(shape, prec)
        conv.def_shapes[lid] = shape
        conv.def_names[lid] = name

    def test_a_thin_wall_that_crosses_is_repaired_by_a_finer_deflection(self):
        # the 0.02 mm wall crosses at 0.5 mm and is clean at 0.2 mm, the first finer step of the ladder
        self.add("0:1", "tube", thin_tube(), 0.5)
        self.add("0:2", "box", BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape(), 0.5)
        before = np.array(conv.logical_volumes["0:1"])
        box = conv.logical_volumes["0:2"]
        self.assertGreater(len(meshcross.crossing_pairs(before)), 0)
        param = {"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}
        report = conv.check_mesh_crossings(param, SCALE)
        tube = report["status"]["0:1"]
        self.assertEqual(tube["status"], "repaired")
        self.assertEqual(tube["crossingPairs"], 0)
        self.assertAlmostEqual(tube["deflection_cm"], 0.02, places=12)
        self.assertIsNone(tube["split_deg"])
        self.assertGreater(tube["triangles"], len(before))
        self.assertGreater(tube["initialCrossingPairs"], 0)
        self.assertEqual([s["deflection_cm"] for s in tube["steps"]][-1], tube["deflection_cm"])
        self.assertEqual(len(meshcross.crossing_pairs(conv.logical_volumes["0:1"])), 0)
        # the clean part keeps its mesh, the very same object
        self.assertIs(conv.logical_volumes["0:2"], box)
        self.assertEqual(report["status"]["0:2"], {"status": "clean", "deflection_cm": 0.05, "crossingPairs": 0})

    def test_a_part_still_crossing_at_the_floor_keeps_its_mesh_and_its_count(self):
        self.add("0:1", "boxes", overlapping_boxes(), 0.5)
        before = conv.logical_volumes["0:1"]
        pairs = len(meshcross.crossing_pairs(before))
        self.assertGreater(pairs, 0)
        param = {"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}
        report = conv.check_mesh_crossings(param, SCALE, floor=0.1)
        boxes = report["status"]["0:1"]
        self.assertEqual(boxes["status"], "crossing")
        self.assertEqual(boxes["crossingPairs"], pairs)
        self.assertEqual(boxes["deflection_cm"], 0.05)
        # the ladder 0.2 and 0.1 mm, then the split at 0.5, 0.2 and 0.1 mm; 0.05 mm is below the floor
        self.assertEqual([round(s["deflection_cm"] * 10, 9) for s in boxes["steps"]], [0.2, 0.1, 0.5, 0.2, 0.1])
        self.assertTrue(all(s["crossingPairs"] > 0 for s in boxes["steps"]))
        self.assertIs(conv.logical_volumes["0:1"], before)

    def test_a_step_over_the_growth_cap_ends_the_ladder_uncounted(self):
        self.add("0:1", "tube", thin_tube(), 0.5)
        before = conv.logical_volumes["0:1"]
        saved = conv.MESH_REPAIR_MAX_GROWTH, conv.MESH_REPAIR_SPLIT_DEG
        try:
            conv.MESH_REPAIR_MAX_GROWTH, conv.MESH_REPAIR_SPLIT_DEG = 1.0, None
            report = conv.check_mesh_crossings({"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}, SCALE)
        finally:
            conv.MESH_REPAIR_MAX_GROWTH, conv.MESH_REPAIR_SPLIT_DEG = saved
        tube = report["status"]["0:1"]
        self.assertEqual(tube["status"], "crossing")
        # the coarse tube is also open, so the ladder starts with the rebuilt copy at its own deflection
        self.assertEqual([round(s["deflection_cm"] * 10, 9) for s in tube["steps"]], [0.5, 0.2])
        self.assertIsNotNone(tube["steps"][0]["crossingPairs"])
        self.assertIsNone(tube["steps"][-1]["crossingPairs"])
        self.assertIs(conv.logical_volumes["0:1"], before)

    def test_a_split_that_does_not_map_back_ends_the_ladder_and_keeps_the_mesh(self):
        self.add("0:1", "boxes", overlapping_boxes(), 0.5)
        before = conv.logical_volumes["0:1"]
        saved = conv._split_face_origins

        def unmapped(*_):
            raise RuntimeError("a face of the split mesh has no face it came from")
        try:
            conv._split_face_origins = unmapped
            report = conv.check_mesh_crossings({"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}, SCALE, floor=0.1)
        finally:
            conv._split_face_origins = saved
        boxes = report["status"]["0:1"]
        self.assertEqual(boxes["status"], "crossing")
        self.assertEqual([s["split_deg"] for s in boxes["steps"]], [None, None, 30.0])
        self.assertIn("no face it came from", boxes["steps"][-1]["error"])
        self.assertIs(conv.logical_volumes["0:1"], before)

    @NEEDS_CONE_TIP
    def test_occt_leaves_the_cone_tip_open_and_meshes_its_rebuilt_copy(self):
        param = {"lin_defl": 0.1, "ang_defl": 0.5}
        plain, face, _ = conv._remesh_copy(cone_tip(), param, SCALE)
        self.assertGreater(meshcross.open_edges(plain), 0)
        self.assertEqual(set(face.tolist()), {1})
        rebuilt, face, _ = conv._remesh_copy(cone_tip(), param, SCALE, rebuild=True)
        self.assertEqual(meshcross.edge_counts(rebuilt), (0, 0))
        self.assertEqual(set(face.tolist()), {0, 1})

    @NEEDS_CONE_TIP
    def test_an_open_mesh_is_closed_by_meshing_a_rebuilt_copy(self):
        shape = cone_tip()
        param = {"do_meshing": True, "lin_defl": 0.1, "ang_defl": 0.5}
        conv.def_shapes["0:1"], conv.def_names["0:1"] = shape, "cone tip"
        conv.logical_volumes["0:1"] = conv._remesh_copy(shape, param, SCALE)[0]
        report = conv.check_mesh_crossings(param, SCALE)
        status = report["status"]["0:1"]
        self.assertEqual(status["status"], "repaired")
        self.assertGreater(status["initialOpenEdges"], 0)
        self.assertEqual(status["openEdges"], 0)
        self.assertTrue(status["rebuilt"])
        # the first step keeps the deflection
        self.assertEqual(len(status["steps"]), 1)
        self.assertAlmostEqual(status["deflection_cm"], 0.01, places=12)
        self.assertEqual(report["parts"]["0:1"]["openEdges"], status["initialOpenEdges"])
        tris, _, _ = conv._remesh_copy(shape, param, SCALE, rebuild=True)
        np.testing.assert_array_equal(conv.logical_volumes["0:1"], tris)
        self.assertEqual(meshcross.open_edges(tris), 0)

    def test_the_rebuilt_copy_has_the_same_geometry(self):
        shape = thin_tube()
        param = {"lin_defl": 0.5, "ang_defl": 0.5}
        plain, _, _ = conv._remesh_copy(shape, param, SCALE)
        rebuilt, _, _ = conv._remesh_copy(shape, param, SCALE, rebuild=True)
        self.assertEqual(plain.shape, rebuilt.shape)
        np.testing.assert_allclose(plain, rebuilt, atol=1e-12)

    def test_a_mesh_that_stays_open_is_kept_and_marked(self):
        box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape()
        conv.def_shapes["0:1"], conv.def_names["0:1"] = box, "box"
        before = without_face(box, 2, 0.5)[0]
        conv.logical_volumes["0:1"] = before
        saved = conv._remesh_copy
        try:
            conv._remesh_copy = lambda shape, param, scale, split=None, rebuild=False: without_face(
                shape, 2, param["lin_defl"])
            report = conv.check_mesh_crossings({"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}, SCALE)
        finally:
            conv._remesh_copy = saved
        status = report["status"]["0:1"]
        self.assertEqual(status["status"], "open")
        self.assertEqual(status["crossingPairs"], 0)
        self.assertGreater(status["openEdges"], 0)
        # the ladder from the deflection itself, all rebuilt, then the split
        self.assertEqual([round(s["deflection_cm"] * 10, 9) for s in status["steps"]], [0.5, 0.2, 0.1, 0.05, 0.5,
                                                                                         0.2, 0.1, 0.05])
        self.assertTrue(all(s["rebuilt"] and s["openEdges"] > 0 for s in status["steps"]))
        self.assertIs(conv.logical_volumes["0:1"], before)
        self.assertEqual(report["counts"]["open"], 1)

    def test_a_shape_that_is_open_itself_is_not_meshed_again(self):
        box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape()
        from OCC.Core.TopoDS import TopoDS_Shell
        builder = BRep_Builder()
        shell = TopoDS_Shell()
        builder.MakeShell(shell)
        for face in list(conv.TopologyExplorer(box).faces())[1:]:
            builder.Add(shell, face)
        conv.def_shapes["0:1"], conv.def_names["0:1"] = shell, "lidless box"
        before = mesh(shell, 0.5)
        conv.logical_volumes["0:1"] = before
        report = conv.check_mesh_crossings({"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}, SCALE)
        status = report["status"]["0:1"]
        self.assertEqual(status["status"], "open")
        self.assertTrue(status["shapeOpen"])
        self.assertNotIn("steps", status)
        self.assertIs(conv.logical_volumes["0:1"], before)

    def test_without_repair_a_crossing_part_is_reported_and_kept(self):
        self.add("0:1", "tube", thin_tube(), 0.5)
        before = conv.logical_volumes["0:1"]
        report = conv.check_mesh_crossings({"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}, SCALE, repair=False)
        self.assertEqual(report["status"]["0:1"]["status"], "crossing")
        self.assertGreater(report["parts"]["0:1"]["crossingPairs"], 0)
        self.assertIs(conv.logical_volumes["0:1"], before)

    def test_only_a_mesh_that_stayed_open_is_marked(self):
        status = {"0:1": {"status": "clean"}, "0:2": {"status": "repaired", "openEdges": 0},
                  "0:3": {"status": "open", "openEdges": 4}, "0:4": {"status": "crossing", "openEdges": 2},
                  "0:5": {"status": "crossing", "openEdges": 0}}
        self.assertEqual(conv.open_mesh_ids(status), {"0:3", "0:4"})
        self.assertEqual(conv.open_mesh_ids(None), set())

    def test_representations_carry_the_mesh_status(self):
        conv.logical_volumes["0:1"] = mesh(thin_tube(), 0.5)
        status = {"0:1": {"status": "crossing", "deflection_cm": 0.05, "crossingPairs": 3}}
        reps = conv.part_representations(conv.logical_volumes, {"0:1": "tube"}, {}, {}, {}, {}, {}, False,
                                         mesh_status=status)
        self.assertEqual(reps["0:1"]["mesh"], status["0:1"])


class OnePass(unittest.TestCase):
    """mesh_pending_volumes with the check: a part's volume mesh and its per-face mesh are the same triangles, also
    after a repair, serially and in worker processes."""

    TABLES = ("logical_volumes", "def_shapes", "def_names", "face_meshes", "mesh_checks")

    def setUp(self):
        self.saved = [dict(getattr(conv, name)) for name in self.TABLES]
        self.saved_pending = list(conv.pending_mesh)
        for name in self.TABLES:
            getattr(conv, name).clear()
        conv.pending_mesh.clear()

    def tearDown(self):
        for name, values in zip(self.TABLES, self.saved):
            getattr(conv, name).clear()
            getattr(conv, name).update(values)
        conv.pending_mesh[:] = self.saved_pending

    def run_pass(self, jobs):
        for target in (conv.logical_volumes, conv.face_meshes, conv.mesh_checks):
            target.clear()
        for lid, name, shape in (("0:1", "tube", thin_tube()), ("0:2", "box", BRepPrimAPI_MakeBox(10, 20, 30).Shape())):
            conv.def_shapes[lid] = BRepBuilderAPI_Copy(shape, True, False).Shape()
            conv.def_names[lid] = name
            conv.queue_mesh(lid)
        param = {"do_meshing": True, "lin_defl": 0.5, "ang_defl": 0.5}
        conv.mesh_pending_volumes(param, SCALE, jobs=jobs, check=(True, None))
        # the parts' own shapes stay without a triangulation, whatever the jobs
        for lid in ("0:1", "0:2"):
            self.assertTrue(all(conv.BRep_Tool.Triangulation(f, conv.TopLoc_Location()) is None
                                for f in conv.TopologyExplorer(conv.def_shapes[lid]).faces()))
        return param, {lid: (np.array(conv.logical_volumes[lid]), *conv.face_meshes[lid]) for lid in ("0:1", "0:2")}

    def test_a_repaired_part_has_one_mesh_in_both_files(self):
        _, parallel = self.run_pass(2)
        param, serial = self.run_pass(1)
        tube_tris, tube_face, tube_deflection = serial["0:1"]
        self.assertEqual(conv.mesh_checks["0:1"][1]["status"], "repaired")
        self.assertEqual(len(tube_face), len(tube_tris))
        # the repaired triangles and faces are the per-face mesh of the finer deflection, of the rebuilt copy since the
        # coarse tube is open
        self.assertTrue(conv.mesh_checks["0:1"][1]["rebuilt"])
        tris, face, deflection = conv._remesh_copy(conv.def_shapes["0:1"], dict(param, lin_defl=0.2), SCALE,
                                                   rebuild=True)
        np.testing.assert_array_equal(tube_tris, tris)
        np.testing.assert_array_equal(tube_face, face)
        np.testing.assert_array_equal(tube_deflection, deflection)
        # the report takes the pass's verdicts without checking again
        report = conv.check_mesh_crossings(param, SCALE)
        self.assertEqual(report["status"]["0:1"]["status"], "repaired")
        self.assertEqual(report["status"]["0:2"]["status"], "clean")
        np.testing.assert_array_equal(conv.logical_volumes["0:1"], tube_tris)
        for lid in serial:
            for a, b in zip(serial[lid], parallel[lid]):
                np.testing.assert_array_equal(a, b)

    def test_split_strips_keep_the_face_they_came_from(self):
        cylinder = BRepPrimAPI_MakeCylinder(10.0, 20.0).Shape()
        faces = list(conv.TopologyExplorer(cylinder).faces())
        tris, face, deflection = conv._remesh_copy(cylinder, {"lin_defl": 0.5, "ang_defl": 0.5}, SCALE, split_deg=30)
        self.assertEqual(len(deflection), len(faces))
        self.assertEqual(sorted(set(face.tolist())), list(range(len(faces))))
        corners = tris.reshape(-1, 3, 3)
        side = next(i for i, f in enumerate(faces) if conv.BRepAdaptor_Surface(f).GetType() == conv.GeomAbs_Cylinder)
        radius = np.hypot(corners[face == side][:, :, 0], corners[face == side][:, :, 1])
        np.testing.assert_allclose(radius, 1.0, atol=1e-9)
        flat = corners[face != side][:, :, 2]
        self.assertTrue(np.all(np.isclose(flat, 0.0) | np.isclose(flat, 2.0)))
        self.assertTrue(np.all(deflection >= 0))


class OpenMeshInTheScene(unittest.TestCase):
    """A conversion whose meshes all miss one face, as OCCT can leave them, marks the part open in its files."""

    def test_the_facets_record_and_the_manifest_say_open(self):
        import json
        import subprocess
        from test_exact_only import write_step
        with tempfile.TemporaryDirectory() as folder:
            step, out = os.path.join(folder, "box.stp"), os.path.join(folder, "out")
            write_step(step, BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape())
            run = ("import sys; sys.path.insert(0, sys.argv[1]); from hepcad import convert as conv; "
                   "whole = conv.triangulate_CAD_solid_by_face; "
                   "conv.triangulate_CAD_solid_by_face = lambda *a, **k: (lambda t, f, d: (t[f != 2], f[f != 2], d))"
                   "(*whole(*a, **k)); "
                   "sys.argv = ['hepcad-convert'] + sys.argv[2:]; sys.exit(conv.main())")
            res = subprocess.run([sys.executable, "-c", run, os.path.join(os.path.dirname(__file__), ".."), step,
                                  "--output-folder", out, "--jobs", "1", "--mesh", "--exact-surfaces", "auto",
                                  "-o", "geom.C"], capture_output=True, text=True, timeout=600)
            self.assertEqual(res.returncode, 0, res.stdout[-3000:] + res.stderr[-3000:])
            with open(os.path.join(out, "scene.json")) as handle:
                solid = next(s for s in json.load(handle)["solids"] if "mesh" in s)
            self.assertIs(solid.get("mesh_open"), True)
            _, record = conv.read_facets_bin(os.path.join(out, solid["mesh"]))
            self.assertEqual(record["status"], "open")
            self.assertIn("Open meshes: 1 of 1", res.stdout)


class FacetsRecord(unittest.TestCase):
    """The mesh record after the triangles of facets_*.bin."""

    def setUp(self):
        self.tris = tube_soup()
        self.dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.dir.cleanup()

    def path(self, name):
        return conv._Path(self.dir.name) / name

    def test_without_a_status_the_file_is_the_old_format(self):
        conv.write_facets_bin(self.path("old.bin"), self.tris)
        raw = self.path("old.bin").read_bytes()
        self.assertEqual(raw, struct.pack("<I", len(self.tris)) + self.tris.astype("<f4").tobytes())
        tris, status = conv.read_facets_bin(self.path("old.bin"))
        self.assertIsNone(status)
        np.testing.assert_array_equal(tris, self.tris.astype("<f4"))

    def test_the_status_follows_the_unchanged_triangles(self):
        conv.write_facets_bin(self.path("old.bin"), self.tris)
        for status in ({"status": "clean", "deflection_cm": 0.025, "crossingPairs": 0},
                       {"status": "repaired", "deflection_cm": 0.005, "crossingPairs": 0},
                       {"status": "crossing", "deflection_cm": 0.025, "crossingPairs": 116},
                       {"status": "open", "deflection_cm": 0.025, "crossingPairs": 0}):
            conv.write_facets_bin(self.path("new.bin"), self.tris, status)
            old, new = self.path("old.bin").read_bytes(), self.path("new.bin").read_bytes()
            self.assertEqual(new[:len(old)], old)
            code = {"clean": 0, "repaired": 1, "crossing": 2, "open": 3}[status["status"]]
            self.assertEqual(new[len(old):], b"HCADFMST" + struct.pack("<IIdq", 1, code, status["deflection_cm"],
                                                                         status["crossingPairs"]))
            tris, back = conv.read_facets_bin(self.path("new.bin"))
            self.assertEqual(back, status)
            np.testing.assert_array_equal(tris, self.tris.astype("<f4"))


if __name__ == "__main__":
    unittest.main()
