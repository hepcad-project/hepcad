#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Write the example bracket assembly as a STEP file: a base plate with two screwed angles and a shaft between them,
and a third angle above them, turned about a skew axis.

The tree is brackets > baseplate, 3 x angle-unit (angle, 3 x screw-and-nut (screw, hex-nut)) and shaft-unit (shaft,
2 x hex-nut): 25 placed solids of 5 parts, with planar, cylindrical, conical and toroidal faces.
Four parts state a material name and density as a CAD tool writes them; the shaft's is "Generic", Inventor's
placeholder, and the hex nut has none.
The base plate is 200 mm by 140 mm by 12 mm, its corner at the origin.
Its layout follows the CAx-IF test model AS1; its parts, sizes and data are our own.

Usage: make_brackets.py <out.step>   (needs pythonOCC; lengths in mm)
"""
import math
import re
import sys

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCC.Core.GeomAbs import GeomAbs_Circle, GeomAbs_Line
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve
from OCC.Core.IFSelect import IFSelect_RetDone
from OCC.Core.Interface import Interface_Static
from OCC.Core.STEPCAFControl import STEPCAFControl_Writer
from OCC.Core.STEPControl import STEPControl_AsIs
from OCC.Core.TCollection import TCollection_HAsciiString
from OCC.Core.TDataStd import TDataStd_Name
from OCC.Core.TDocStd import TDocStd_Document
from OCC.Core.TopAbs import TopAbs_EDGE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.TopoDS import topods
from OCC.Core.XCAFDoc import XCAFDoc_DocumentTool
from OCC.Core.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

# screw M8: shank and head; nut across flats and height; clearance holes; shaft diameter
D_SCREW, L_SHANK, D_HEAD, H_HEAD = 8., 30., 13., 5.5
NUT_FLATS, H_NUT, D_HOLE, D_SHAFT = 13., 6.5, 8.5, 8.
BASEPLATE = (200., 140., 12.)
ANGLE_BASE, ANGLE_WIDTH, ANGLE_HEIGHT, ANGLE_WALL = 60., 40., 60., 8.
ANGLE_SCREWS = [(35., 10.), (35., 30.), (52., 20.)]  # in the angle's frame, through its base
SHAFT_HOLE_Z = 40.
# the angles' corners on the plate: the first at x0, the second turned by pi about z with its corner at x1
ANGLE_X0, ANGLE_X1, ANGLE_Y = 0.5 * BASEPLATE[0] - 70., 0.5 * BASEPLATE[0] + 70., 0.5 * BASEPLATE[1] - 0.5 * ANGLE_WIDTH
# the third angle: turned by 0.9 rad about the axis (1, 2, 2) / 3, its corner 220 mm above the plate's centre
SKEW_AXIS, SKEW_ANGLE, SKEW_HEIGHT = (1., 2., 2.), 0.9, 220.
# the material name and density in g/cm3 of each part that states one
MATERIALS = {"baseplate": ("Aluminum 6061", 2.7), "angle": ("Steel", 7.85), "screw": ("Stainless Steel, 440C", 7.75),
             "shaft": ("Generic", 1.)}


def box(x0, y0, z0, x1, y1, z1):
    return BRepPrimAPI_MakeBox(gp_Pnt(x0, y0, z0), gp_Pnt(x1, y1, z1)).Shape()


def cylinder(radius, length, origin, direction=(0., 0., 1.)):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*origin), gp_Dir(*direction)), radius, length).Shape()


def edges(shape, keep):
    explorer = TopExp_Explorer(shape, TopAbs_EDGE)
    while explorer.More():
        edge = topods.Edge(explorer.Current())
        if keep(BRepAdaptor_Curve(edge)):
            yield edge
        explorer.Next()


def make_baseplate():
    body = box(0., 0., 0., *BASEPLATE)
    holes = [(ANGLE_X0 + x, ANGLE_Y + y) for x, y in ANGLE_SCREWS]
    holes += [(ANGLE_X1 - x, ANGLE_Y + ANGLE_WIDTH - y) for x, y in ANGLE_SCREWS]
    width, depth = BASEPLATE[0], BASEPLATE[1]
    holes += [(10., 10.), (width - 10., 10.), (10., depth - 10.), (width - 10., depth - 10.)]
    for x, y in holes:
        body = BRepAlgoAPI_Cut(body, cylinder(0.5 * D_HOLE, BASEPLATE[2], (x, y, 0.))).Shape()
    return body


def make_angle():
    """An L of a base along +x and a wall at x = 0..8 along +z, filleted inside and outside, with three screw holes
    in the base and the shaft's hole in the wall."""
    outline = BRepBuilderAPI_MakePolygon()
    for x, z in ((0., 0.), (ANGLE_BASE, 0.), (ANGLE_BASE, ANGLE_WALL), (ANGLE_WALL, ANGLE_WALL),
                 (ANGLE_WALL, ANGLE_HEIGHT), (0., ANGLE_HEIGHT)):
        outline.Add(gp_Pnt(x, 0., z))
    outline.Close()
    body = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(outline.Wire()).Face(), gp_Vec(0., ANGLE_WIDTH, 0.)).Shape()

    def corner(x, z):
        def keep(curve):
            if curve.GetType() != GeomAbs_Line:
                return False
            p, q = curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter())
            return all(abs(a - b) < 1e-9 for a, b in ((p.X(), x), (q.X(), x), (p.Z(), z), (q.Z(), z)))
        return keep

    fillet = BRepFilletAPI_MakeFillet(body)
    for edge in edges(body, corner(ANGLE_WALL, ANGLE_WALL)):
        fillet.Add(6., edge)
    for edge in edges(body, corner(0., 0.)):
        fillet.Add(12., edge)
    body = fillet.Shape()
    for x, y in ANGLE_SCREWS:
        body = BRepAlgoAPI_Cut(body, cylinder(0.5 * D_HOLE, ANGLE_WALL, (x, y, 0.))).Shape()
    shaft_hole = cylinder(0.5 * D_HOLE, ANGLE_WALL, (0., 0.5 * ANGLE_WIDTH, SHAFT_HOLE_Z), (1., 0., 0.))
    return BRepAlgoAPI_Cut(body, shaft_hole).Shape()


def make_screw():
    """A cylindrical head on z = 0..5.5 with a chamfered top, and a shank down to z = -30 with a chamfered tip."""
    head = cylinder(0.5 * D_HEAD, H_HEAD, (0., 0., 0.))
    shank = cylinder(0.5 * D_SCREW, L_SHANK, (0., 0., -L_SHANK))
    body = BRepAlgoAPI_Fuse(head, shank).Shape()
    chamfer = BRepFilletAPI_MakeChamfer(body)

    def rim(radius, z):
        def keep(curve):
            if curve.GetType() != GeomAbs_Circle:
                return False
            return abs(curve.Circle().Radius() - radius) < 1e-9 and abs(curve.Circle().Location().Z() - z) < 1e-9
        return keep

    for edge in edges(body, rim(0.5 * D_HEAD, H_HEAD)):
        chamfer.Add(0.8, edge)
    for edge in edges(body, rim(0.5 * D_SCREW, -L_SHANK)):
        chamfer.Add(0.8, edge)
    return chamfer.Shape()


def make_hex_nut():
    """A hexagonal prism on z = 0..6.5 around a hole of the screw's diameter."""
    r = NUT_FLATS / math.sqrt(3.)
    polygon = BRepBuilderAPI_MakePolygon()
    for k in range(6):
        a = math.pi / 6. + k * math.pi / 3.
        polygon.Add(gp_Pnt(r * math.cos(a), r * math.sin(a), 0.))
    polygon.Close()
    face = BRepBuilderAPI_MakeFace(polygon.Wire()).Face()
    prism = BRepPrimAPI_MakePrism(face, gp_Vec(0., 0., H_NUT)).Shape()
    return BRepAlgoAPI_Cut(prism, cylinder(0.5 * D_SCREW, H_NUT, (0., 0., 0.))).Shape()


def make_shaft(length):
    """A shaft along x from 0 to `length`, its ends rounded (toroidal faces)."""
    body = cylinder(0.5 * D_SHAFT, length, (0., 0., 0.), (1., 0., 0.))
    fillet = BRepFilletAPI_MakeFillet(body)
    for edge in edges(body, lambda curve: curve.GetType() == GeomAbs_Circle):
        fillet.Add(1., edge)
    return fillet.Shape()


def place(x=0., y=0., z=0., axis=None, angle=0.):
    """The location of a rotation by `angle` about `axis` through the origin, then a shift by (x, y, z)."""
    trsf = gp_Trsf()
    if axis is not None:
        trsf.SetRotation(gp_Ax1(gp_Pnt(0., 0., 0.), gp_Dir(*axis)), angle)
    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(x, y, z))
    return TopLoc_Location(shift.Multiplied(trsf))


def state_density_in_g_per_cm3(path):
    """Write the density unit as g/cm3, which OCCT 7.9's writer gives as g^3 cm^2."""
    with open(path) as handle:
        text = handle.read()
    text, masses = re.subn(r"DERIVED_UNIT_ELEMENT\((#\d+),3\.\)", r"DERIVED_UNIT_ELEMENT(\1,1.)", text)
    text, lengths = re.subn(r"DERIVED_UNIT_ELEMENT\((#\d+),2\.\)", r"DERIVED_UNIT_ELEMENT(\1,-3.)", text)
    if masses != len(MATERIALS) or lengths != len(MATERIALS):
        sys.exit(f"expected {len(MATERIALS)} density units in {path}, found {masses} masses and {lengths} lengths")
    with open(path, "w") as handle:
        handle.write(text)


def main():
    document = TDocStd_Document("MDTV-XCAF")
    tool = XCAFDoc_DocumentTool.ShapeTool(document.Main())
    materials = XCAFDoc_DocumentTool.MaterialTool(document.Main())

    def part(name, shape):
        label = tool.AddShape(shape, False)
        TDataStd_Name.Set(label, name)
        if name in MATERIALS:
            material, density = MATERIALS[name]
            materials.SetMaterial(label, TCollection_HAsciiString(material), TCollection_HAsciiString(""), density,
                                  TCollection_HAsciiString("density measure"),
                                  TCollection_HAsciiString("POSITIVE_RATIO_MEASURE"))
        return label

    def assembly(name, components):
        label = tool.NewShape()
        TDataStd_Name.Set(label, name)
        for child, location in components:
            tool.AddComponent(label, child, location)
        return label

    hex_nut = part("hex-nut", make_hex_nut())
    # the screw's head sits on the angle's base; its nut is under the plate, below the angle's base and the plate
    screw = assembly("screw-and-nut", [(part("screw", make_screw()), place()),
                                       (hex_nut, place(z=-(ANGLE_WALL + BASEPLATE[2] + H_NUT)))])
    angle = assembly("angle-unit", [(part("angle", make_angle()), place())]
                     + [(screw, place(x, y, ANGLE_WALL)) for x, y in ANGLE_SCREWS])
    # the shaft runs along x through both walls, from 10 mm outside the first, with a nut outside each
    shaft_length = ANGLE_X1 - ANGLE_X0 + 20.
    shaft = assembly("shaft-unit", [(part("shaft", make_shaft(shaft_length)), place()),
                                    (hex_nut, place(3.5, axis=(0., 1., 0.), angle=0.5 * math.pi)),
                                    (hex_nut, place(shaft_length - 10., axis=(0., 1., 0.), angle=0.5 * math.pi))])
    assembly("brackets", [(part("baseplate", make_baseplate()), place()),
                          (angle, place(ANGLE_X0, ANGLE_Y, BASEPLATE[2])),
                          (angle, place(ANGLE_X1, ANGLE_Y + ANGLE_WIDTH, BASEPLATE[2], (0., 0., 1.), math.pi)),
                          (angle, place(0.5 * BASEPLATE[0], 0.5 * BASEPLATE[1], BASEPLATE[2] + SKEW_HEIGHT,
                                        SKEW_AXIS, SKEW_ANGLE)),
                          (shaft, place(ANGLE_X0 - 10., ANGLE_Y + 0.5 * ANGLE_WIDTH, BASEPLATE[2] + SHAFT_HOLE_Z))])
    tool.UpdateAssemblies()

    Interface_Static.SetCVal("write.step.unit", "MM")
    writer = STEPCAFControl_Writer()
    writer.Transfer(document, STEPControl_AsIs)
    if writer.Write(sys.argv[1]) != IFSelect_RetDone:
        sys.exit("could not write " + sys.argv[1])
    state_density_in_g_per_cm3(sys.argv[1])


if __name__ == "__main__":
    main()
