#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Write a small beam pipe as a STEP file: a tube that widens through a cone, with a flange and bolt holes.

Usage: make_pipe.py <out.step>   (needs pythonOCC; lengths in mm)
"""
import math
import sys

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt
from OCC.Core.IFSelect import IFSelect_RetDone
from OCC.Core.Interface import Interface_Static
from OCC.Core.STEPCAFControl import STEPCAFControl_Writer
from OCC.Core.TDataStd import TDataStd_Name
from OCC.Core.TDocStd import TDocStd_Document
from OCC.Core.XCAFDoc import XCAFDoc_DocumentTool

# inner radius, wall thickness and lengths, in mm
R_NARROW, R_WIDE, WALL = 20., 40., 2.
L_NARROW, L_CONE, L_WIDE = 300., 100., 200.
R_FLANGE, T_FLANGE, R_BOLT, R_BOLT_CIRCLE = 70., 10., 3., 58.


def cylinder(radius, length, z0, x=0., y=0.):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, z0), gp_Dir(0, 0, 1)), radius, length).Shape()


def cone(r0, r1, length, z0):
    return BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0, 0, z0), gp_Dir(0, 0, 1)), r0, r1, length).Shape()


def profile(extra):
    """The pipe's outline along z with \\a extra added to every radius: the bore for 0, the outside for the wall."""
    z0 = -0.5 * (L_NARROW + L_CONE + L_WIDE)
    body = cylinder(R_NARROW + extra, L_NARROW, z0)
    body = BRepAlgoAPI_Fuse(body, cone(R_NARROW + extra, R_WIDE + extra, L_CONE, z0 + L_NARROW)).Shape()
    return BRepAlgoAPI_Fuse(body, cylinder(R_WIDE + extra, L_WIDE, z0 + L_NARROW + L_CONE)).Shape()


def pipe():
    z_end = 0.5 * (L_NARROW + L_CONE + L_WIDE)
    wall = BRepAlgoAPI_Fuse(profile(WALL), cylinder(R_FLANGE, T_FLANGE, z_end - T_FLANGE)).Shape()
    for index in range(8):
        angle = index * math.pi / 4
        hole = cylinder(R_BOLT, T_FLANGE, z_end - T_FLANGE, R_BOLT_CIRCLE * math.cos(angle), R_BOLT_CIRCLE * math.sin(angle))
        wall = BRepAlgoAPI_Cut(wall, hole).Shape()
    return BRepAlgoAPI_Cut(wall, profile(0.)).Shape()


def main():
    document = TDocStd_Document("pipe")
    shapes = XCAFDoc_DocumentTool.ShapeTool(document.Main())
    label = shapes.AddShape(pipe(), False)
    TDataStd_Name.Set(label, "BeamPipe")
    Interface_Static.SetCVal("write.step.unit", "MM")
    writer = STEPCAFControl_Writer()
    writer.Transfer(document)
    if writer.Write(sys.argv[1]) != IFSelect_RetDone:
        sys.exit("could not write " + sys.argv[1])


if __name__ == "__main__":
    main()
