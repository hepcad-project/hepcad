# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The command-line options of hepcad-convert, in a module without pythonOCC so that they can be tested anywhere."""

import argparse
import math
import os

from . import material_library

# The largest healing precision, in mm, of the default read: a part declaring a looser uncertainty is read at this.
STEP_READ_PRECISION_CAP_MM = 1e-3
# The default angular deflection of the mesh, in rad.
MESH_ANGULAR_DEFAULT = 0.5


def positive_float(text: str) -> float:
    """An option value that is a finite number above zero."""
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not a number")
    if not (value > 0 and math.isfinite(value)):
        raise argparse.ArgumentTypeError(f"{text!r} is not a finite number above zero")
    return value


def positive_int(text: str) -> int:
    """An option value that is a whole number above zero."""
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not a whole number")
    if value < 1:
        raise argparse.ArgumentTypeError(f"{text!r} is not above zero")
    return value


def mesh_parameters(args) -> dict:
    """The meshing parameters of the parsed options: the linear deflection from --mesh-prec (STEP unit) and the angular
    one from --mesh-angular (rad)."""
    return {"do_meshing": args.mesh, "lin_defl": args.mesh_prec, "ang_defl": args.mesh_angular}


def parse_step_read_precision(text: str):
    """The --step-read-precision value: "auto", "file", or a positive precision in mm."""
    if text in ("auto", "file"):
        return text
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"--step-read-precision takes auto, file or a precision in mm, not {text!r}") from None
    if not (value > 0.0 and math.isfinite(value)):
        raise ValueError(f"--step-read-precision must be a positive precision in mm, not {text!r}")
    return value


def build_parser() -> argparse.ArgumentParser:
    """The converter's argument parser."""
    ap = argparse.ArgumentParser(description="Convert STEP/XCAF to ROOT TGeo macro, facets in per-volume binary files.",
                                 epilog="Exit codes: 0 converted; 3 refused by --exact-only (a part would be meshed; "
                                        "the census is printed and in representations.json); 5 converted, but the "
                                        "hybrid preparation failed or could not start; other non-zero codes are "
                                        "errors.")
    ap.add_argument("step", nargs="?", help="Input STEP file (omit with --self-test)")
    ap.add_argument("-o", "--out", default="geom.C", help="Output ROOT macro file name (default: geom.C)")
    ap.add_argument("--output-folder", default="./", help="Output folder for macro + facet files")
    ap.add_argument("--mesh", action="store_true", help="Use full BRepMesh triangulation instead of bounding boxes")
    ap.add_argument("--print-tree", action="store_true", help="Just prints the geometry tree")
    ap.add_argument("--mesh-prec", type=positive_float, default=0.1,
                    help="The linear deflection of the mesh, in the STEP file's length unit (default: 0.1). "
                         "Lower is finer and slower.")
    ap.add_argument("--mesh-angular", type=positive_float, default=MESH_ANGULAR_DEFAULT, metavar="RAD",
                    help=f"The angular deflection of the mesh, in rad (default: {MESH_ANGULAR_DEFAULT:g}). Lower is "
                         "finer and slower; below about 0.2 the mesher can stall on twisted B-spline faces.")
    ap.add_argument("--mesh-check", default="on", choices=["on", "off"],
                    help="With --mesh, look for part meshes whose triangles cross each other (a thin wall meshed "
                         "too coarsely), and report each with its thinnest wall in the summary and in "
                         "mesh_crossings.json (default: on).")
    ap.add_argument("--mesh-repair", default="on", choices=["on", "off"],
                    help="With --mesh-check on, mesh again every part whose mesh crosses itself: its linear "
                         "deflection times 0.4, 0.2 and 0.1 down to --mesh-repair-floor, then its faces of revolution split "
                         "into 30 degree strips, until the mesh is clean; a part that stays crossing keeps its mesh. "
                         "The status of each part mesh goes into its facets file, representations.json and "
                         "mesh_crossings.json (default: on).")
    ap.add_argument("--mesh-repair-floor", type=float, default=None, metavar="PREC",
                    help="The finest deflection of the repair, in the unit of --mesh-prec (default: a tenth of "
                         "--mesh-prec).")
    ap.add_argument("--jobs", "-j", type=positive_int, default=None,
                    help="Processes that mesh, check and extract the parts and recognise their CSG (default: the "
                         "cores this process may use, at most one per part); 1 runs all of it in this process. The "
                         "outputs are the same for any number.")
    ap.add_argument("--in-field", nargs="?", const="2,10", default=None, metavar="IFIELD,FIELDM",
                    help="Treat this module as sitting in the magnetic field: write the eight Geant "
                         "medium parameters, with ifield and fieldm taken from the live field. "
                         "IFIELD,FIELDM applies when no field is loaded (default 2,10); step "
                         "control stays at the transport default. BOM/NIST material route only. "
                         "The macro then includes the field header Field/MagneticField.h of the "
                         "framework this mode was written for, and loads only there.")
    ap.add_argument("--step-read-precision", default="auto", type=parse_step_read_precision, metavar="auto|file|MM",
                    help=f"Healing precision of the STEP reader. 'auto' (default): each part's declared uncertainty, "
                         f"capped at {STEP_READ_PRECISION_CAP_MM:g} mm, so its pcurves lie on its edges. 'file': OCCT's "
                         "own, the declared uncertainty. A number: that precision in mm for every part, whatever the "
                         "file's unit. Recorded in conversion.json.")
    ap.add_argument("--step-unit", default="auto", choices=["auto", "mm", "cm", "m", "in", "ft"], help="Read the file's numbers in this length unit whatever it declares (default: the declared unit, which OCCT converts to mm); assumes one length unit per file; the clip box stays in the declared unit's mm; TGeo expects cm")
    ap.add_argument("--clip-box", nargs=6, type=float, metavar=("XMIN", "YMIN", "ZMIN", "XMAX", "YMAX", "ZMAX"), default=None, help="Clip CAD geometry to this axis-aligned bounding box before meshing (coordinates in mm, the unit OCCT reads every STEP file in, before conversion to cm)")
    ap.add_argument("--clip-deduplicate", default="intact", choices=["none", "intact"], help="When clipping, reuse original logical definitions for subtrees fully inside the clip box (default: intact); use 'none' for one volume per surviving occurrence")
    ap.add_argument("--include-name", action="append", default=[], help="Only convert CAD labels whose XCAF name or label entry matches this regex; may be repeated. Matching an assembly includes its subtree.")
    ap.add_argument("--exclude-name", action="append", default=[], help="Skip CAD labels/subtrees whose XCAF name or label entry matches this regex; may be repeated.")
    ap.add_argument("--name-filter-case-sensitive", action="store_true", help="Make --include-name/--exclude-name matching case-sensitive (default: case-insensitive)")
    ap.add_argument("--surface-report", default=None, metavar="PATH", help="Write a JSON report classifying each face by analytic surface type and each logical volume by exact HEPCadSurfaceSolid conversion eligibility. Does not change the generated geometry output.")
    ap.add_argument("--mesh-solid", default="hepcad", choices=["hepcad", "tgeo"], help="Shape class for the tessellated fallback. 'hepcad' (default): hepcad::HEPCadTessellated, which navigates and needs the HEPCad library. 'tgeo': ROOT's TGeoTessellated, which navigates as its bounding box; only for a macro that must load without the library.")
    ap.add_argument("--exact-surfaces", default="off", choices=["off", "auto", "required"], help="Emit exact HEPCadSurfaceSolid shapes, each with a surfaces_*.bin sidecar. 'off' (default): tessellated only. 'auto': exact where every face extracts, tessellated otherwise. 'required': fail if any leaf solid cannot be exact.")
    ap.add_argument("--hybrid-mesh", action="store_true",
                    help="With --exact-surfaces auto|required, also write hybridmesh_<VOLNAME>_<LID>.bin next to "
                         "each surfaces_*.bin: the OCCT mesh per face with the surface record of each triangle and "
                         "each face's deflection, for hepcad-hybrid-prepare.")
    ap.add_argument("--hybrid-precision", default="rule", choices=["rule", "off"],
                    help="With --hybrid-mesh, the mesh precision of each part's hybrid. 'rule' (default): a part with "
                         "at least 500000 triangles and more than 2000 per face gets a four times coarser linear "
                         "deflection, and a part "
                         "with at least 100 free-form faces and fewer than 100 triangles per face a halved "
                         "angular deflection; the others keep their own mesh. 'off': every hybrid takes its part's "
                         "mesh.")
    ap.add_argument("--hybrid-coarser-min", type=int, default=500000, metavar="N",
                    help="With --hybrid-precision rule, the triangles a part needs before its hybrid can be coarser "
                         "(default: 500000).")
    ap.add_argument("--dump-brep", action="store_true", help="With --exact-surfaces auto|required, also write brep_<VOLNAME>_<LID>.brep (the leaf solid in cm) next to each surfaces_*.bin, for the OCCT reference oracle.")
    ap.add_argument("--csg", default="off", choices=["off", "auto", "required"], help="Emit leaf solids recognised as native ROOT CSG shapes as shape_<VOLNAME>_<LID>.root, when OCCT's symmetric-difference volume against the CAD solid is inside the model tolerance. 'off' (default). 'auto': the per-part cascade CSG -> exact surfaces -> tessellated. 'required': fail if any leaf solid is not CSG. The evidence goes to csg_<VOLNAME>_<LID>.json and csg_report.json.")
    ap.add_argument("--max-cells", type=int, default=None, metavar="N",
                    help="Raise the decomposition's per-part cell budget (default 64), so deeper "
                         "boolean parts can ship as HEPCadFlatCSG.")
    ap.add_argument("--max-splits", type=int, default=None, metavar="N",
                    help="Raise the decomposition's split budget (default 256). A raised cell "
                         "budget usually needs this too, since every cell costs a split.")
    ap.add_argument("--decompose-timeout", type=float, default=None, metavar="S",
                    help="Raise the per-part decomposition timeout in seconds (default 60).")
    ap.add_argument("--csg-report", default=None, metavar="PATH", help="Where to write the per-part CSG cascade report (default: csg_report.json in the output folder).")
    ap.add_argument("--recognize-surfaces", default="exact", choices=["exact", "off"], help="Recover the exact plane/sphere/cylinder/cone behind a stored bspline/bezier/revolution/extrusion face. 'exact' (default): only a fit at machine precision. 'off': keep such faces tessellated. Applies to --surface-report and --exact-surfaces.")

    # BOM / material support
    ap.add_argument("--freeform-surfaces", default="off", choices=["off", "on"], help="With --exact-surfaces, write a free-form face (B-spline; Bezier, revolution and extrusion converted to B-spline) that recognition leaves as a B-spline record (sidecar surface type 6). 'off' (default): such a solid falls back to the mesh.")
    ap.add_argument("--exact-only", action="store_true",
                    help="Refuse the mesh fallback: with --exact-surfaces auto|required (and --csg, if given), a part "
                         "that would be tessellated fails the conversion with a census of every face that blocks "
                         "it (degree, trim, gap, unrecognised kind...), also written to representations.json, and "
                         "exit code 3.")
    ap.add_argument("--verbose", action="store_true",
                    help="Print the representation of every part (always written to representations.json).")
    ap.add_argument("--materials-csv", default=None, metavar="FILE",
                    help="Which material each part has: a BOM (rows CAD,Mechanical/Part,...), or in the explicit mode "
                         "also a table with the columns part and material")
    # The abbreviation --materials that main accepted for --materials-csv, kept as an exact hidden alias.
    ap.add_argument("--materials", dest="materials_csv", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--materials-from-step", action="store_true",
                    help="Give each part the material name and density its STEP file states, exactly as stated, "
                         "where no other source names one; no composition is guessed (docs/MATERIALS.md)")
    ap.add_argument("--media-json", default=None,
                    help="Media sidecar written by hepcad-export --media-json; rebuilds the "
                         "source media verbatim and takes precedence over --materials-csv.")
    ap.add_argument("--bom-mass-unit", default="kg", choices=["kg", "g"], help="Unit of the BOM mass column (default: kg)")
    ap.add_argument("--g4-nist-json", default=None, metavar="FILE",
                    help="Geant4 NIST dump (from nist_export_all). The BOM matcher needs it for any NIST name, G4_* "
                         "included; the explicit mode has one built in, which this replaces.")


    # The BOM matcher's scoring knobs, also used by --allow-guessed-materials: accepted, kept out of --help.
    ap.add_argument("--mat-min-score", type=float, default=0.35, help=argparse.SUPPRESS)
    ap.add_argument("--mat-ambiguity-delta", type=float, default=0.05, help=argparse.SUPPRESS)
    ap.add_argument("--mat-w-token", type=float, default=0.75, help=argparse.SUPPRESS)
    ap.add_argument("--mat-w-density", type=float, default=0.25, help=argparse.SUPPRESS)
    ap.add_argument("--mat-max-log-density-diff", type=float, default=0.0, help=argparse.SUPPRESS)
    ap.add_argument("--mat-compound-penalty", type=float, default=0.25, help=argparse.SUPPRESS)

    ap.add_argument("--close-interior", action="append", default=[], metavar="NAME_REGEX=MATERIAL",
                    help="Give every part whose name matches NAME_REGEX the space inside it as a solid of its own, "
                         "made of MATERIAL (e.g. 'BeamPipe=G4_Galactic'); may be repeated. Cavities must open through "
                         "holes in planar faces; nothing is subtracted for other parts inside the cavity.")
    explicit_mode = ap.add_argument_group(
        "materials: the explicit mode", "Any option of this group selects the explicit materials mode, where every part "
        "needs a material and every name a definition (docs/MATERIALS.md). Without them the BOM matcher runs and its "
        "output is unchanged.")
    explicit_mode.add_argument("--materials-defs", action="append", default=[], metavar="FILE",
                               help="What material names mean: a table (name,density_g_cm3,composition,also_known_as), GDML, "
                                    "or FILE.h:FUNCTION of a TGeo C++ file; may be repeated")
    explicit_mode.add_argument("--materials-library", default=None, choices=material_library.LIBRARIES, metavar="NAME",
                               help="Also define the engineering materials of a library, with the usual CAD spellings of them; "
                                    "'standard' is the one library. Your own definitions win (docs/MATERIALS.md)")
    explicit_mode.add_argument("--assign", action="append", default=[], metavar="REGEX=MATERIAL",
                               help="Give parts whose name, or a parent's name, matches REGEX this material. Beats every other "
                                    "source; may be repeated, the first rule that matches wins; a rule matching nothing is an error")
    explicit_mode.add_argument("--assign-from-gdml", action="append", default=[], metavar="FILE",
                               help="Take part materials from the volumes of a full GDML geometry of the same model")
    explicit_mode.add_argument("--materials-default", default=None, metavar="MATERIAL",
                               help="The material of a part nothing else names; without it such a part is an error")
    explicit_mode.add_argument("--medium", action="append", default=[], metavar="NAME=IFIELD,FIELDM,TMAXFD,STEMAX,DEEMAX,EPSIL,STMIN",
                               help="Tracking parameters of a material's medium, or of every medium without its own with NAME default")
    explicit_mode.add_argument("--gdml-lenient", action="store_true",
                               help="Accept lowercase <d>, case-only reference differences and fractions off by up to 2%%, "
                                    "each with a warning")
    explicit_mode.add_argument("--allow-guessed-materials", action="store_true",
                               help="Let the BOM matcher's fuzzy scoring pick a NIST material for a name without definition; "
                                    "marked in the report")
    explicit_mode.add_argument("--materials-init", default=None, metavar="DIR",
                               help="Write starter parts.csv and materials.csv with the gaps marked, and convert nothing")
    ap.add_argument("--resolve-body-overlaps", action="store_true",
                    help="Where bodies of one part overlap each other, remove the shared space from the larger body of "
                         "each pair. Without this the overlaps are reported and left.")
    ap.add_argument("--self-test", action="store_true", help="Run the converter self-tests (no STEP file needed) and exit non-zero on any failure. With a STEP "
                         "file, run only the parallel-meshing self-test on it, with --jobs, --mesh-prec and "
                         "--mesh-angular.")

    return ap
