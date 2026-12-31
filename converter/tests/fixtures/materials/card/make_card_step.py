# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Writes the invented card of card.gdml as a STEP with the part names on parents, not on the leaf; needs pythonOCC."""
import sys
import xml.etree.ElementTree as ET

from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCC.Core.IFSelect import IFSelect_RetDone
from OCC.Core.Interface import Interface_Static
from OCC.Core.STEPCAFControl import STEPCAFControl_Writer
from OCC.Core.STEPControl import STEPControl_AsIs
from OCC.Core.TDataStd import TDataStd_Name
from OCC.Core.TDocStd import TDocStd_Document
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.XCAFDoc import XCAFDoc_DocumentTool
from OCC.Core.gp import gp_Pnt, gp_Trsf, gp_Vec


def location(x=0., y=0., z=0.):
    trsf = gp_Trsf()
    trsf.SetTranslation(gp_Vec(x, y, z))
    return TopLoc_Location(trsf)


gdml_path, step_path = sys.argv[1], sys.argv[2]
root = ET.parse(gdml_path).getroot()
boxes = {b.get("name"): [float(b.get(k)) for k in "xyz"] for b in root.find("solids").findall("box")}
shapes = {v.get("name"): v.find("solidref").get("ref") for v in root.find("structure").findall("volume")}

doc = TDocStd_Document("MDTV-XCAF")
tool = XCAFDoc_DocumentTool.ShapeTool(doc.Main())
top = tool.NewShape()
TDataStd_Name.Set(top, "sampleCard")
for index, physvol in enumerate(root.find("structure").find("assembly").findall("physvol")):
    volume = physvol.find("volumeref").get("ref")
    dx, dy, dz = boxes[shapes[volume]]
    position = physvol.find("position")
    px, py, pz = [float(position.get(k)) for k in "xyz"]
    leaf = tool.AddShape(BRepPrimAPI_MakeBox(gp_Pnt(-dx / 2, -dy / 2, -dz / 2), gp_Pnt(dx / 2, dy / 2, dz / 2)).Shape(), False)
    TDataStd_Name.Set(leaf, f"Plain_Block{index:03d}" if index else "Plain_Block")
    holder = tool.NewShape()
    TDataStd_Name.Set(holder, volume)
    tool.AddComponent(holder, leaf, location())
    tool.AddComponent(top, holder, location(px, py, pz))
tool.UpdateAssemblies()

Interface_Static.SetCVal("write.step.unit", "MM")
writer = STEPCAFControl_Writer()
writer.Transfer(doc, STEPControl_AsIs)
if writer.Write(step_path) != IFSelect_RetDone:
    raise SystemExit("STEP write failed")
