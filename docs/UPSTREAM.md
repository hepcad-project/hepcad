# Where the copied sources come from

The files under `tgeo/` were copied unchanged from AliceO2 `dev` at commit b7969e63ef
(https://github.com/AliceO2Group/AliceO2), from `Detectors/CADSupport` and, for `O2Tessellated` and
the two `bvh2_*.h` headers, from `Detectors/Base`. `CADGeometryUtils` was left behind because it
depends on O2. The dictionary link definition was renamed and gained the `HEPCadTessellated` line.

They carry the library's Apache-2.0 header, copyright CERN, in place of their original GPLv3 header.
`HEPCadTessellated` derives from ROOT's `TGeoTessellated` and holds none of ROOT's code. It was once a modified
copy of that class, under ROOT's licence, LGPL-2.1-or-later.
`core/include/hepcad/core/Bvh2Extra.h` holds three kernels that its author, Sandro Wenzel (CERN), also contributed
to ROOT's `TGeoParallelWorld.cxx`; CERN holds them, so it and `tgeo/src/bvh2_third_party.h` carry the Apache-2.0
header.

The files have changed in this repository since the copy; `git log --follow <file>` shows how.
