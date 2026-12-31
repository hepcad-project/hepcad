# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The per-face mesh of a leaf solid for the hybrid solid: face ids that are surface record ids; needs pythonOCC."""

import hashlib
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from OCC.Core.BRep import BRep_Tool  # noqa: E402
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut  # noqa: E402
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_Copy  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeTorus  # noqa: E402
from OCC.Core.GeomAPI import GeomAPI_ProjectPointOnSurf  # noqa: E402
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt  # noqa: E402
from OCC.Extend.TopologyUtils import TopologyExplorer  # noqa: E402

from hepcad import convert as conv  # noqa: E402

SCALE = 0.1  # mm to cm
MESH = {"do_meshing": True, "lin_defl": 0.1, "ang_defl": 0.1}


def box_with_bore():
    """A plate with a cylindrical bore: its two big faces are trimmed by a non-convex (ring) wire."""
    plate = BRepPrimAPI_MakeBox(gp_Pnt(-20, -20, 0), 40, 40, 10).Shape()
    bore = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -1), gp_Dir(0, 0, 1)), 8, 12).Shape()
    return BRepAlgoAPI_Cut(plate, bore).Shape()


def shapes():
    return {"box": BRepPrimAPI_MakeBox(10, 20, 30).Shape(),
            "cylinder": BRepPrimAPI_MakeCylinder(5, 10).Shape(),
            "torus": BRepPrimAPI_MakeTorus(20, 5).Shape(),
            "bored plate": box_with_bore()}


class HybridMesh(unittest.TestCase):
    def test_every_face_is_its_surface_record(self):
        for name, shape in shapes().items():
            with self.subTest(shape=name):
                surfaces, reasons, _ = conv.extract_surfaces_for_shape(shape, SCALE)
                self.assertIsNotNone(surfaces, reasons)
                tris, face, deflection = conv.triangulate_CAD_solid_by_face(shape, MESH, SCALE)
                faces = list(TopologyExplorer(shape).faces())
                self.assertEqual(len(deflection), len(surfaces))
                self.assertEqual(len(faces), len(surfaces))
                self.assertEqual(len(face), len(tris))
                self.assertEqual(set(face.tolist()), set(range(len(surfaces))))
                for index, occ_face in enumerate(faces):
                    corners = tris[face == index].reshape(-1, 3) / SCALE
                    # on the OCCT face, within the deflection the face reports
                    surface = BRep_Tool.Surface(occ_face)
                    worst = max(GeomAPI_ProjectPointOnSurf(gp_Pnt(*c), surface).LowerDistance() for c in corners)
                    self.assertLessEqual(worst * SCALE, deflection[index] + 1.e-6)
                    # and on the plane of the surface record it became
                    record = surfaces[index]
                    if record["type"] == "plane":
                        origin = np.array(record["params"][0:3])
                        normal = np.cross(record["params"][3:6], record["params"][6:9])
                        distance = np.abs((corners * SCALE - origin) @ normal).max()
                        self.assertLess(distance, 1.e-6)

    def test_deflection_is_in_cm_and_bounded_by_the_request(self):
        tris, face, deflection = conv.triangulate_CAD_solid_by_face(shapes()["torus"], MESH, SCALE)
        self.assertTrue(np.all(deflection >= 0.))
        self.assertTrue(np.all(deflection <= MESH["lin_defl"] * SCALE * (1. + 1.e-9)))
        self.assertGreater(deflection.max(), 0.)

    def test_same_triangles_as_the_soup(self):
        for name, shape in shapes().items():
            with self.subTest(shape=name):
                soup = conv.triangulate_CAD_solid(BRepBuilderAPI_Copy(shape).Shape(), MESH, SCALE)
                tris, _, _ = conv.triangulate_CAD_solid_by_face(BRepBuilderAPI_Copy(shape).Shape(), MESH, SCALE)
                self.assertTrue(np.array_equal(soup, tris))

    def test_sidecar_round_trip(self):
        tris, face, deflection = conv.triangulate_CAD_solid_by_face(box_with_bore(), MESH, SCALE)
        digest = hashlib.sha256(b"surfaces").digest()
        with tempfile.TemporaryDirectory() as folder:
            path = conv._Path(folder) / "hybridmesh_part.bin"
            conv.write_hybrid_mesh_bin(path, tris, face, deflection, digest)
            back = conv.read_hybrid_mesh_bin(path)
        self.assertEqual(back["surfaces_sha256"], digest)
        self.assertTrue(np.array_equal(back["face"], face))
        self.assertTrue(np.array_equal(back["deflection"], deflection))
        self.assertTrue(np.array_equal(back["triangles"], tris.astype("<f4")))


class Precision(unittest.TestCase):
    """The per-part rule of the hybrid's mesh precision."""

    PARAM = {"do_meshing": True, "lin_defl": 0.1, "ang_defl": 0.5}

    def test_very_many_triangles_per_face_make_the_linear_deflection_coarser(self):
        param, rule = conv.hybrid_mesh_rule(self.PARAM, 25000 * 22, 22, 16)
        self.assertEqual(rule, "coarser")
        self.assertEqual(param, dict(self.PARAM, lin_defl=0.4))
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 2000 * 22, 22, 16, 0), (None, None))
        # a part below the floor keeps its own mesh however many triangles per face it has (Outer Disc ribbons)
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 50000 * 4, 4, 2), (None, None))
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 50000 * 4, 4, 2, 0)[1], "coarser")
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 500000, 4, 2)[1], "coarser")
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 499999, 4, 2), (None, None))

    def test_a_coarser_mesh_that_its_repair_made_finer_is_not_used(self):
        self.assertTrue(conv.rule_mesh_used("coarser", 135320, 632102))
        self.assertFalse(conv.rule_mesh_used("coarser", 205598, 173408))
        self.assertTrue(conv.rule_mesh_used("finer", 857006, 162896))

    def test_a_part_with_many_free_form_faces_and_few_triangles_per_face_gets_a_finer_angle(self):
        param, rule = conv.hybrid_mesh_rule(self.PARAM, 99 * 200, 200, 100)
        self.assertEqual(rule, "finer")
        self.assertEqual(param, dict(self.PARAM, ang_defl=0.25))
        # fewer free-form faces, or as many triangles per face as the limit, keep the part's own mesh
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 99 * 200, 200, 99), (None, None))
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 100 * 200, 200, 100), (None, None))
        self.assertEqual(conv.hybrid_mesh_rule(self.PARAM, 5, 10, 0), (None, None))

    def test_the_rule_meshes_only_the_hybrid_of_a_part_it_changes(self):
        from test_exact_only import convert, write_step
        with tempfile.TemporaryDirectory() as folder:
            step = os.path.join(folder, "model.stp")
            # the torus is one face of many triangles at this deflection, the box six faces of two each
            write_step(step, BRepPrimAPI_MakeTorus(20, 5).Shape(), BRepPrimAPI_MakeBox(10, 20, 30).Shape())
            counts = {}
            for precision in ("rule", "off"):
                out = os.path.join(folder, precision)
                code, log = convert(step, out, "--mesh", "--hybrid-mesh", "--mesh-prec",
                                    "0.002", "--hybrid-precision", precision, "--hybrid-coarser-min", "0")
                self.assertEqual(code, 0, log[-3000:])
                with open(os.path.join(out, "conversion.json")) as handle:
                    record = conv.json.load(handle)["hybrid_precision"]
                for name in sorted(os.listdir(out)):
                    if name.startswith("hybridmesh_"):
                        facets, _ = conv.read_facets_bin(os.path.join(out, "facets_" + name[len("hybridmesh_"):]))
                        hybrid = conv.read_hybrid_mesh_bin(os.path.join(out, name))["triangles"]
                        counts[precision, len(facets) > 100] = (len(facets), len(hybrid), record)
            torus, box = counts["rule", True], counts["rule", False]
            self.assertGreater(torus[0], 2000)
            self.assertLess(torus[1], torus[0])
            self.assertEqual(box[0], box[1])
            parts = torus[2]["parts"]
            self.assertEqual([(p["rule"], p["status"]) for p in parts.values()], [("coarser", "clean")])
            self.assertEqual(next(iter(parts.values()))["triangles"], torus[1])
            self.assertAlmostEqual(next(iter(parts.values()))["deflection_cm"], 0.0008)
            self.assertEqual(torus[2]["thresholds"]["coarser_above"], conv.HYBRID_COARSER_ABOVE)
            self.assertEqual(torus[2]["thresholds"]["coarser_min"], 0)
            # off: every hybrid takes its part's mesh, which the rule leaves as it is
            self.assertEqual(counts["off", True][0], torus[0])
            self.assertEqual(counts["off", True][1], torus[0])
            self.assertEqual(counts["off", True][2], {"rule": "off", "parts": {}, "thresholds": counts["rule", True][2]["thresholds"]})


class PrecisionMesh(unittest.TestCase):
    """hybrid_part_mesh: the rule's mesh is checked and repaired as a part mesh, and given up when it stays bad."""

    def setUp(self):
        self.saved = dict(conv.def_shapes), dict(conv.def_names)

    def tearDown(self):
        for target, values in zip((conv.def_shapes, conv.def_names), self.saved):
            target.clear()
            target.update(values)

    def test_a_crossing_rule_mesh_is_repaired(self):
        from test_meshcross import thin_tube
        from hepcad import meshcross
        conv.def_shapes["0:1"], conv.def_names["0:1"] = thin_tube(), "tube"
        mesh, status = conv.hybrid_part_mesh("0:1", {"lin_defl": 0.5, "ang_defl": 0.5}, SCALE, True, None)
        self.assertEqual(status["status"], "repaired")
        self.assertEqual(len(meshcross.crossing_pairs(mesh[0])), 0)
        self.assertEqual(meshcross.open_edges(mesh[0]), 0)

    def test_a_rule_mesh_that_stays_crossing_is_given_up(self):
        from test_meshcross import thin_tube
        conv.def_shapes["0:1"], conv.def_names["0:1"] = thin_tube(), "tube"
        mesh, status = conv.hybrid_part_mesh("0:1", {"lin_defl": 0.5, "ang_defl": 0.5}, SCALE, False, None)
        self.assertIsNone(mesh)
        self.assertEqual(status["status"], "crossing")


if __name__ == "__main__":
    unittest.main()
