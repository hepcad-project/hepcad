# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The scene manifest: the converted geometry as data instead of as a ROOT macro.

`scene.json` is written next to the sidecars. It names every solid, the file that holds it, its
material, and every placement, so that a reader needs no ROOT macro and no C++ interpreter. All
lengths are in cm and all file names are relative to the manifest.

Solid kinds, in the order the conversion cascade tries them:

  flatcsg      flatcsg_*.bin, a union of half-space cells
  shape        shape_*.root, one TGeoShape under the key "shape" and optionally a TGeoHMatrix
               under "placement" (the shape's own frame to the part's frame); the reader composes
               partPlacement * shapePlacement for every placement of the part
  surface      surfaces_*.bin, the exact trimmed surfaces
  mesh         facets_*.bin, triangles
  placeholder  a part with no geometry at all, kept so that the tree stays complete
  assembly     no solid, only daughters

Every solid with triangles also names its facets file under "mesh", whatever its kind, so a
reader may choose the mesh instead and may use it for display. A flatcsg solid whose faces were also
extracted exactly names its surfaces_*.bin under "surfaces", for readers that have no flat-CSG form.

The sidecars are raw binary in the byte order of the machine that wrote them, which "byte_order"
states. "files" gives the size and the SHA-256 of each sidecar of a solid.

Version 2 adds "converter": the converter's version, its meshing parameters and every option that
changes the outputs, with input files named by base name and SHA-256 so that no absolute path is
written. Readers accept versions 1 and 2.
"""

import hashlib
import json
import math
import os
import re
import sys

FORMAT = "hepcad-scene"
VERSION = 2
DEFAULT_MATERIAL = "Default"


def _relative(path, folder):
    return os.path.relpath(str(path), str(folder))


def file_record(path):
    """Size and SHA-256 of a sidecar, so that a reader can tell a damaged or swapped file from the right one."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return {"bytes": os.path.getsize(path), "sha256": digest.hexdigest()}


# Options that change no output: where things go, how fast, how verbose, the reports, and --exact-only, which
# either fails the conversion or leaves it as it is.
_OPTIONS_WITHOUT_EFFECT = {"step", "out", "output_folder", "jobs", "verbose", "print_tree", "self_test",
                           "csg_report", "surface_report", "materials_init", "exact_only"}
# Opt-in switches recorded only when set, so that a conversion without them records what it did before.
_OPTIONS_RECORDED_WHEN_SET = {"materials_from_step", "materials_library"}
# Options that name input files: recorded as base name and SHA-256.
_FILE_OPTIONS = {"materials_csv", "media_json", "g4_nist_json", "materials_defs", "assign_from_gdml"}


def converter_version():
    """The converter named by the SHA-256 of its own sources, the NIST database it reads by default and its materials library.

    This names it wherever it lies, also outside git. Hidden files, links and editor lock files are left out.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    top = os.path.dirname(here)

    def regular(path):
        return os.path.isfile(path) and not os.path.islink(path) and not os.path.basename(path).startswith(".")

    sources = [os.path.join(here, "data", "g4_nist_database", "G4_NIST_DB.json")]
    library = os.path.join(here, "data", "materials_library")
    sources += sorted(os.path.join(library, name) for name in os.listdir(library)) if os.path.isdir(library) else []
    sources += sorted(os.path.join(here, name) for name in os.listdir(here) if name.endswith(".py"))
    digest = hashlib.sha256()
    for path in filter(regular, sources):
        digest.update(os.path.relpath(path, top).encode() + b"\0")
        with open(path, "rb") as handle:
            digest.update(hashlib.sha256(handle.read()).digest())
    return {"sources_sha256": digest.hexdigest()}


def library_versions():
    """The versions of OCCT (through pythonOCC) and of ROOT, each when the conversion itself has loaded it.

    The conversion loads ROOT only for CSG (`--csg auto|required`), so the record names it only then.
    """
    versions = {}
    occ = sys.modules.get("OCC")
    if occ is not None and getattr(occ, "VERSION", None):
        versions["pythonocc"] = str(occ.VERSION)
    root = sys.modules.get("ROOT")
    if root is not None:
        try:
            versions["root"] = str(root.gROOT.GetVersion())
        except Exception:  # noqa: BLE001 - a version is a hint, never a reason to fail the conversion
            pass
    return versions


def input_record(path):
    """An input file by base name, size and SHA-256, so that the record does not depend on where it lies.

    A `FILE.h:FUNCTION` argument (`--materials-defs` of a C++ file) keeps its function after the base name. Only the
    named file is hashed, not what it includes.
    """
    from hepcad.material_tgeo import split_spec
    path = str(path)
    suffix = ""
    spec = None if os.path.isfile(path) else split_spec(path)
    if spec is not None and spec[1]:
        path, suffix = spec[0], ":" + spec[1]
    record = file_record(path)
    return {"name": os.path.basename(path) + suffix, **record}


def _json_value(value):
    """A command-line value as JSON: tuples as lists, and inf or nan as text, since JSON has no such numbers."""
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    if isinstance(value, (list, tuple)):
        return [_json_value(v) for v in value]
    return value


def converter_record(args, step_path, scale_to_cm, meshparam):
    """The converter record of the manifest: version, libraries, input, meshing parameters and options.

    `args` is the parsed command line, `meshparam` the meshing parameters in the STEP file's unit. The deflections
    are given in cm and rad; the options keep the units of the command line.
    """
    options = {}
    for key, value in sorted(vars(args).items()):
        if key in _OPTIONS_WITHOUT_EFFECT or (key in _OPTIONS_RECORDED_WHEN_SET and not value):
            continue
        if key in _FILE_OPTIONS and value:
            value = [input_record(v) for v in value] if isinstance(value, list) else input_record(value)
        options[key] = _json_value(value)
    return {
        "version": converter_version(),
        "libraries": library_versions(),
        "input": input_record(step_path),
        "mesh": {"meshed": bool(meshparam.get("do_meshing")),
                 "linear_deflection_cm": _json_value(round(float(meshparam.get("lin_defl", 0.0)) * scale_to_cm, 12)),
                 "angular_deflection_rad": _json_value(float(meshparam.get("ang_defl", 0.0)))},
        "options": options,
    }


def material_record(name, resolved=None):
    """One material of the manifest; `resolved` is the converter's ResolvedMaterial or None."""
    record = {"name": name, "resolved": False}
    if resolved is None:
        return record
    record["nist"] = resolved.nist_name
    record["density_g_cm3"] = resolved.rho_used_g_cm3
    record["radlen_cm"] = resolved.radlen_cm
    record["intlen_cm"] = resolved.intlen_cm
    record["note"] = resolved.note
    if getattr(resolved, "source", None) == "STEP":
        record["cad_material"] = name
        record["origin"] = "step"
    if resolved.elements:
        record["resolved"] = True
        record["elements"] = [
            {"symbol": el.get("symbol", "X"), "Z": int(el.get("Z", 0)),
             "A_g_mol": float(el.get("A_g_mol", 0.0)),
             "mass_fraction": float(el.get("mass_fraction", 0.0))}
            for el in resolved.elements]
    return record


def build_scene(*, source, out_folder, leaf_triangle_counts, names, assemblies, placements, tops,
                flat_files, csg_files, surface_files, facet_files, leaf_materials, materials,
                complete=True, notes=(), material_records=None, material_sources=None, converter=None,
                open_meshes=(), step_materials=None):
    """Assemble the manifest dictionary.

    leaf_triangle_counts  leaf id -> number of triangles of its mesh
    names                 id -> display name (may be empty)
    assemblies            ids of assemblies
    placements            (parent id, child id, rotation as 9 numbers row by row, translation in cm)
    tops                  ids of the top definitions
    *_files               leaf id -> path of the sidecar of that kind
    leaf_materials        leaf id -> material name
    materials             name -> ResolvedMaterial (or None)
    complete              False when the macro does something the manifest does not describe
    material_records      the materials as written, from the explicit materials mode; replaces `materials` and Default
    material_sources      leaf id -> what assigned its material, from the explicit materials mode
    converter             the record of `converter_record`, or None
    open_meshes           leaf ids whose mesh stayed open; their solids get "mesh_open"
    step_materials        leaf id -> the StepMaterial its STEP file states, with --materials-from-step; such solids
                          get "cad_material" and "cad_density_g_cm3" as stated
    """
    solids = []
    for lid, ntriangles in leaf_triangle_counts.items():
        if lid in flat_files:
            kind, path = "flatcsg", flat_files[lid]
        elif lid in csg_files:
            kind, path = "shape", csg_files[lid]
        elif lid in surface_files:
            kind, path = "surface", surface_files[lid]
        elif ntriangles > 0:
            kind, path = "mesh", facet_files[lid]
        else:
            kind, path = "placeholder", None
        solid = {"id": lid, "name": names.get(lid) or lid, "kind": kind,
                 "material": leaf_materials.get(lid, DEFAULT_MATERIAL)}
        if material_sources is not None and lid in material_sources:
            solid["material_source"] = material_sources[lid]
        if step_materials is not None and lid in step_materials:
            solid["cad_material"] = step_materials[lid].name
            solid["cad_density_g_cm3"] = step_materials[lid].density_g_cm3
        if path is not None:
            solid["file"] = _relative(path, out_folder)
        if ntriangles > 0 and lid in facet_files:
            solid["mesh"] = _relative(facet_files[lid], out_folder)
            solid["triangles"] = ntriangles
            if lid in open_meshes:
                solid["mesh_open"] = True
        if kind == "flatcsg" and lid in surface_files:
            solid["surfaces"] = _relative(surface_files[lid], out_folder)
        records = {name: file_record(os.path.join(str(out_folder), name))
                   for name in (solid.get("file"), solid.get("mesh"), solid.get("surfaces"))
                   if name and os.path.isfile(os.path.join(str(out_folder), name))}
        if records:
            solid["files"] = records
        solids.append(solid)
    for lid in sorted(assemblies):
        solids.append({"id": lid, "name": names.get(lid) or lid, "kind": "assembly"})

    used = {DEFAULT_MATERIAL} | {s["material"] for s in solids if "material" in s}
    if material_records is None:
        material_records = [material_record(name, materials.get(name)) for name in sorted(used)]

    manifest = {
        "format": FORMAT,
        "version": VERSION,
        "length_unit": "cm",
        "byte_order": sys.byteorder,
        "source": source,
        "complete": bool(complete),
        "notes": list(notes),
        "materials": material_records,
        "solids": solids,
        "placements": [
            {"parent": parent, "child": child, "copy": copy,
             "rotation": [float(x) for x in rotation], "translation": [float(x) for x in translation]}
            for copy, (parent, child, rotation, translation) in enumerate(placements, start=1)],
        "tops": sorted(tops),
    }
    if converter is not None:
        manifest["converter"] = converter
    return manifest


def write_scene(path, scene):
    with open(path, "w") as handle:
        json.dump(scene, handle, indent=1)
        handle.write("\n")


def _sha256(data):
    return hashlib.sha256(data).hexdigest()


def simulation_inputs(folder, macro="geom.C"):
    """SHA-256 of every file a simulation reads from a converted folder, by name.

    These are `scene.json`, every file it names, the hybrid preparation's input and output beside each
    surfaces file, and the ROOT macro with every file it loads. The macro names its own folder, which is
    replaced by `<folder>` before hashing. `scene.json` names the converter's sources, so it is the same for
    two runs of one converter, not across versions. A missing file that scene.json or the macro names is an
    error; the hybrid files are optional, since the preparation runs after the conversion.
    """
    folder = os.path.realpath(str(folder))  # the converter resolves its output folder, so the macro holds this path
    manifest_path = os.path.join(folder, "scene.json")
    if not os.path.isfile(manifest_path):
        raise FileNotFoundError(f"{folder} holds no scene.json")
    with open(manifest_path) as handle:
        manifest = json.load(handle)
    required, optional = {"scene.json"}, set()
    for solid in manifest.get("solids", []):
        for key in ("file", "mesh", "surfaces"):
            if solid.get(key):
                required.add(solid[key])
        surfaces = solid.get("file", "") if solid.get("kind") == "surface" else solid.get("surfaces", "")
        if surfaces.startswith("surfaces_"):
            for prefix in ("hybridmesh_", "hybrid_"):
                optional.add(prefix + surfaces[len("surfaces_"):])
    digests = {}
    macro_path = os.path.join(folder, macro)
    if os.path.isfile(macro_path):
        with open(macro_path, "rb") as handle:
            text = handle.read()
        prefix = (folder + os.sep).encode()
        digests[macro] = _sha256(text.replace(prefix, b"<folder>" + os.sep.encode()))
        # The macro writes each path as a C string, with a backslash written twice.
        for quoted in re.findall(rb'"' + re.escape(prefix) + rb'((?:[^"\\]|\\.)*)"', text):
            required.add(quoted.replace(b"\\\\", b"\\").decode())
    missing = sorted(name for name in required if not os.path.isfile(os.path.join(folder, name)))
    if missing:
        raise FileNotFoundError(f"{folder}: {len(missing)} file(s) named by scene.json or {macro} are missing: "
                                f"{missing[:5]}")
    for name in sorted(required | optional):
        path = os.path.join(folder, name)
        if os.path.isfile(path):
            digests[name] = file_record(path)["sha256"]
    return dict(sorted(digests.items()))


def main(argv=None):
    """`python3 -m hepcad.scene <folder>...`: print the SHA-256 of every simulation input of each folder.

    The macro's line is the digest of its text with the folder masked, so `sha256sum -c` cannot check it.
    """
    import argparse
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("folders", nargs="+")
    parser.add_argument("--macro", default="geom.C", help="the ROOT macro's name, as given to -o (default: geom.C)")
    args = parser.parse_args(argv)
    for folder in args.folders:
        try:
            digests = simulation_inputs(folder, args.macro)
        except FileNotFoundError as error:
            print(f"error: {error}", file=sys.stderr)
            return 1
        for name, digest in digests.items():
            print(f"{digest}  {os.path.join(folder, name)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
