# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Writes the tutorial's demo stave as a STEP assembly with named parts; needs pythonOCC."""
import sys

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCC.Core.IFSelect import IFSelect_RetDone
from OCC.Core.Interface import Interface_Static
from OCC.Core.STEPCAFControl import STEPCAFControl_Writer
from OCC.Core.STEPControl import STEPControl_AsIs
from OCC.Core.TDataStd import TDataStd_Name
from OCC.Core.TDocStd import TDocStd_Document
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.XCAFDoc import XCAFDoc_DocumentTool
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec


def box(x0, x1, y0, y1, z0, z1):
    return BRepPrimAPI_MakeBox(gp_Pnt(x0, y0, z0), gp_Pnt(x1, y1, z1)).Shape()


def cylinder_z(radius, z0, z1):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, z0), gp_Dir(0, 0, 1)), radius, z1 - z0).Shape()


def tube_x(rout, rin, x0, x1, z):
    axis = gp_Ax2(gp_Pnt(x0, 0, z), gp_Dir(1, 0, 0))
    outer = BRepPrimAPI_MakeCylinder(axis, rout, x1 - x0).Shape()
    return BRepAlgoAPI_Cut(outer, BRepPrimAPI_MakeCylinder(axis, rin, x1 - x0).Shape()).Shape()


def location(x=0., y=0., z=0.):
    trsf = gp_Trsf()
    trsf.SetTranslation(gp_Vec(x, y, z))
    return TopLoc_Location(trsf)


doc = TDocStd_Document("MDTV-XCAF")
tool = XCAFDoc_DocumentTool.ShapeTool(doc.Main())
top = tool.NewShape()
TDataStd_Name.Set(top, "DemoStave")


def part(name, shape, *locations):
    label = tool.AddShape(shape, False)
    TDataStd_Name.Set(label, name)
    for loc in locations or (location(),):
        tool.AddComponent(top, label, loc)


part("Frame", box(-100, 100, -10, 10, 0, 2))
part("AirGap", box(-50, 50, -8, 8, 2, 4))
part("Sensor", box(-50, 50, -8, 8, 4, 4.1))
part("Shim", box(60, 70, -8, 8, 2, 2.5))
part("Pipe", tube_x(2, 1.5, -80, 80, -3))
part("Clip", box(0, 20, -10, 10, -6, 0), location(x=-100), location(x=80))
part("Screw_M2", cylinder_z(1, 2, 5), location(x=-90), location(x=90))
tool.UpdateAssemblies()

Interface_Static.SetCVal("write.step.unit", "MM")
writer = STEPCAFControl_Writer()
writer.Transfer(doc, STEPControl_AsIs)
if writer.Write(sys.argv[1]) != IFSelect_RetDone:
    raise SystemExit("STEP write failed")
