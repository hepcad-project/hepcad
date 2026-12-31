# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Writes the flat-CSG sidecars of tgeo.FlatCSGParity: make_flat_fixtures.py <output folder>.

The part is the converter self-test's L-shaped plate with a cone cut out, as two flat cells. flatcsg_lcone.bin is the
converter's sidecar of it; flatcsg_lcone_out_of_box.bin has the declared box of the longer cell cut off at x = 5, so
that the cell reaches past its box. Needs pythonOCC, and the converter package on PYTHONPATH.
"""

import copy
import sys
from pathlib import Path

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt

from hepcad import flat, primitives, recognise

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
# the self-test's part (selftest_emit.py, l_cone_solid)
solid = BRepAlgoAPI_Cut(
    BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 4.0, 4.0).Shape(),
                     BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 4), 4.0, 4.0, 6.0).Shape()).Shape(),
    BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(7, 2, 0), gp_Dir(0, 0, 1)), 1.5, 0.0, 8.0).Shape()).Shape()
record, why = recognise.recognise_flat_cells(solid)
if record is None:
    sys.exit(f"the part is not flat cells: {why}")
out_of_box = copy.deepcopy(record)
wide = max(range(len(out_of_box["cells"])), key=lambda i: out_of_box["cells"][i]["hi"][0])
out_of_box["cells"][wide]["hi"][0] = 5.0
for name, candidate in (("flatcsg_lcone.bin", record), ("flatcsg_lcone_out_of_box.bin", out_of_box)):
    blocks, cells = primitives.flat_sidecar_records(candidate)
    flat.write_sidecar(out / name, blocks, cells)
    print(f"{name}: {len(cells)} cells, {len(blocks)} halfspaces")
