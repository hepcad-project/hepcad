# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The scene manifest is plain data; these tests need neither OCC nor ROOT."""

import json
import os
import sys
import tempfile
import unittest
from types import SimpleNamespace

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import scene  # noqa: E402

IDENTITY = [1, 0, 0, 0, 1, 0, 0, 0, 1]


def build(folder="/out", **overrides):
    arguments = dict(
        source={"step": "model.step"},
        out_folder=folder,
        leaf_triangle_counts={"0:1": 12, "0:2": 40, "0:3": 8, "0:4": 0, "0:5": 20},
        names={"0:1": "plate", "0:2": "bolt", "0:3": "", "0:4": "ghost", "0:5": "cell", "0:9": "asm"},
        assemblies={"0:9"},
        placements=[("0:9", "0:1", IDENTITY, [0, 0, 0]), ("0:9", "0:2", IDENTITY, [1.5, 0, -2])],
        tops={"0:9"},
        flat_files={"0:5": folder + "/flatcsg_cell_0_5.bin"},
        csg_files={"0:1": folder + "/shape_plate_0_1.root"},
        surface_files={"0:1": folder + "/surfaces_plate_0_1.bin", "0:2": folder + "/surfaces_bolt_0_2.bin",
                       "0:5": folder + "/surfaces_cell_0_5.bin"},
        facet_files={lid: f"{folder}/facets_{lid[2:]}.bin" for lid in ("0:1", "0:2", "0:3", "0:4", "0:5")},
        leaf_materials={"0:1": "ALUMINIUM", "0:2": "STEEL"},
        materials={"ALUMINIUM": SimpleNamespace(
            nist_name="G4_Al", rho_used_g_cm3=2.699, radlen_cm=8.9, intlen_cm=38.9, note="exact",
            elements=[{"symbol": "Al", "Z": 13, "A_g_mol": 26.98, "mass_fraction": 1.0}]),
            "STEEL": SimpleNamespace(nist_name=None, rho_used_g_cm3=7.8, radlen_cm=None, intlen_cm=None,
                                     note="ambiguous", elements=None)},
    )
    arguments.update(overrides)
    return scene.build_scene(**arguments)


class SceneManifest(unittest.TestCase):
    def solid(self, manifest, lid):
        return next(s for s in manifest["solids"] if s["id"] == lid)

    def test_header(self):
        manifest = build()
        self.assertEqual(manifest["format"], "hepcad-scene")
        self.assertEqual(manifest["version"], 2)
        self.assertNotIn("converter", manifest)
        self.assertEqual(manifest["length_unit"], "cm")
        self.assertTrue(manifest["complete"])

    def test_the_converter_record_names_inputs_without_their_folder(self):
        with tempfile.TemporaryDirectory() as folder:
            step = os.path.join(folder, "model.step")
            bom = os.path.join(folder, "bom.csv")
            for path, text in ((step, "ISO-10303-21;"), (bom, "part,material")):
                with open(path, "w") as handle:
                    handle.write(text)
            args = SimpleNamespace(step=step, out="geom.C", output_folder=folder, jobs=4, verbose=True,
                                   mesh_prec=0.25, mesh_angular=0.5, csg="auto", materials_csv=bom,
                                   assign_from_gdml=[], clip_box=None, include_name=["^A"])
            record = scene.converter_record(args, step, 0.1, {"do_meshing": True, "lin_defl": 0.25,
                                                              "ang_defl": 0.5})
            manifest = build(converter=record)
        self.assertIs(manifest["converter"], record)
        self.assertTrue(record["version"])
        self.assertEqual(record["input"]["name"], "model.step")
        self.assertEqual(record["input"]["bytes"], len("ISO-10303-21;"))
        self.assertEqual(record["mesh"], {"meshed": True, "linear_deflection_cm": 0.025,
                                          "angular_deflection_rad": 0.5})
        options = record["options"]
        self.assertEqual(sorted(options), ["assign_from_gdml", "clip_box", "csg", "include_name",
                                           "materials_csv", "mesh_angular", "mesh_prec"])
        self.assertEqual(options["materials_csv"]["name"], "bom.csv")
        self.assertEqual(len(options["materials_csv"]["sha256"]), 64)
        self.assertNotIn(folder, json.dumps(record))

    def test_a_file_function_argument_keeps_its_function(self):
        with tempfile.TemporaryDirectory() as folder:
            header = os.path.join(folder, "Materials.h")
            with open(header, "w") as handle:
                handle.write("void define() {}")
            record = scene.input_record(header + ":define")
            namespaced = scene.input_record(header + ":ns::define")
        self.assertEqual(record["name"], "Materials.h:define")
        self.assertEqual(record["bytes"], len("void define() {}"))
        self.assertEqual(namespaced["name"], "Materials.h:ns::define")
        self.assertEqual(namespaced["sha256"], record["sha256"])

    def test_the_record_is_plain_json(self):
        with tempfile.TemporaryDirectory() as folder:
            step = os.path.join(folder, "model.step")
            with open(step, "w") as handle:
                handle.write("ISO-10303-21;")
            args = SimpleNamespace(decompose_timeout=float("inf"), clip_box=(0.0, float("nan"), 1.0),
                                   materials_from_step=False)
            record = scene.converter_record(args, step, 1.0, {})
            args.materials_from_step = True
            stated = scene.converter_record(args, step, 1.0, {})
        text = json.dumps(record, allow_nan=False)
        self.assertEqual(record["options"], {"decompose_timeout": "inf", "clip_box": [0.0, "nan", 1.0]})
        self.assertIs(stated["options"]["materials_from_step"], True)
        self.assertEqual(len(record["version"]["sources_sha256"]), 64)
        self.assertNotIn("git", text)

    def test_the_digest_tool_names_a_folder_without_a_manifest(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(FileNotFoundError):
                scene.simulation_inputs(folder)
            self.assertEqual(scene.main([folder]), 1)

    def test_cascade_order_decides_the_kind(self):
        manifest = build()
        self.assertEqual(self.solid(manifest, "0:5")["kind"], "flatcsg")
        self.assertEqual(self.solid(manifest, "0:1")["kind"], "shape")  # CSG wins over surfaces
        self.assertEqual(self.solid(manifest, "0:2")["kind"], "surface")
        self.assertEqual(self.solid(manifest, "0:3")["kind"], "mesh")
        self.assertEqual(self.solid(manifest, "0:4")["kind"], "placeholder")
        self.assertEqual(self.solid(manifest, "0:9")["kind"], "assembly")

    def test_a_flat_csg_solid_names_its_surfaces_as_the_alternative(self):
        manifest = build()
        self.assertEqual(self.solid(manifest, "0:5")["surfaces"], "surfaces_cell_0_5.bin")
        # the others need none: a shape and a surface solid have a form everywhere
        self.assertNotIn("surfaces", self.solid(manifest, "0:1"))
        self.assertNotIn("surfaces", self.solid(manifest, "0:2"))
        self.assertNotIn("surfaces", build(surface_files={})["solids"][4])

    def test_the_surfaces_of_a_flat_csg_solid_and_its_hybrid_are_simulation_inputs(self):
        with tempfile.TemporaryDirectory() as folder:
            names = ["flatcsg_cell_0_5.bin", "surfaces_cell_0_5.bin", "hybrid_cell_0_5.bin", "facets_5.bin"]
            for name in names:
                with open(os.path.join(folder, name), "wb") as handle:
                    handle.write(name.encode())
            manifest = build(folder=folder, leaf_triangle_counts={"0:5": 20}, csg_files={},
                             surface_files={"0:5": folder + "/surfaces_cell_0_5.bin"}, placements=[], tops=set(),
                             assemblies=set())
            self.assertIn("surfaces_cell_0_5.bin", self.solid(manifest, "0:5")["files"])
            scene.write_scene(os.path.join(folder, "scene.json"), manifest)
            self.assertEqual(sorted(scene.simulation_inputs(folder)), sorted(names + ["scene.json"]))

    def test_files_are_relative_and_the_mesh_is_always_named(self):
        manifest = build()
        plate = self.solid(manifest, "0:1")
        self.assertEqual(plate["file"], "shape_plate_0_1.root")
        self.assertEqual(plate["mesh"], "facets_1.bin")
        self.assertEqual(plate["triangles"], 12)
        self.assertNotIn("file", self.solid(manifest, "0:4"))
        self.assertNotIn("mesh", self.solid(manifest, "0:4"))
        for solid in manifest["solids"]:
            for key in ("file", "mesh"):
                self.assertFalse(os.path.isabs(solid.get(key, "x")))

    def test_only_a_solid_whose_mesh_stayed_open_is_marked(self):
        manifest = build(open_meshes={"0:2", "0:4"})
        self.assertIs(self.solid(manifest, "0:2")["mesh_open"], True)
        self.assertNotIn("mesh_open", self.solid(manifest, "0:1"))
        # a part without triangles has no mesh to mark
        self.assertNotIn("mesh_open", self.solid(manifest, "0:4"))

    def test_an_unnamed_solid_is_called_by_its_id(self):
        self.assertEqual(self.solid(build(), "0:3")["name"], "0:3")

    def test_materials(self):
        manifest = build()
        by_name = {m["name"]: m for m in manifest["materials"]}
        self.assertEqual(sorted(by_name), ["ALUMINIUM", "Default", "STEEL"])
        self.assertTrue(by_name["ALUMINIUM"]["resolved"])
        self.assertEqual(by_name["ALUMINIUM"]["elements"][0]["symbol"], "Al")
        self.assertFalse(by_name["STEEL"]["resolved"])
        self.assertFalse(by_name["Default"]["resolved"])
        self.assertEqual(self.solid(manifest, "0:3")["material"], "Default")
        self.assertNotIn("material", self.solid(manifest, "0:9"))

    def test_placements_keep_order_and_number_from_one(self):
        placements = build()["placements"]
        self.assertEqual([p["copy"] for p in placements], [1, 2])
        self.assertEqual(placements[1]["child"], "0:2")
        self.assertEqual(placements[1]["translation"], [1.5, 0.0, -2.0])
        self.assertEqual(len(placements[0]["rotation"]), 9)

    def test_existing_files_get_size_and_checksum(self):
        with tempfile.TemporaryDirectory() as folder:
            with open(os.path.join(folder, "facets_3.bin"), "wb") as handle:
                handle.write(b"\x01\x00\x00\x00" + bytes(36))
            manifest = build(folder=folder)
            self.assertEqual(manifest["byte_order"], "little")
            mesh = self.solid(manifest, "0:3")
            self.assertEqual(mesh["files"]["facets_3.bin"]["bytes"], 40)
            self.assertEqual(len(mesh["files"]["facets_3.bin"]["sha256"]), 64)
            # a file that is not there is named but has no record
            self.assertNotIn("files", self.solid(manifest, "0:2"))

    def test_round_trip_through_a_file(self):
        with tempfile.TemporaryDirectory() as folder:
            manifest = build(folder=folder, complete=False, notes=["nesting not described"])
            path = os.path.join(folder, "scene.json")
            scene.write_scene(path, manifest)
            with open(path) as handle:
                self.assertEqual(json.load(handle), manifest)
            self.assertFalse(manifest["complete"])


if __name__ == "__main__":
    unittest.main()
