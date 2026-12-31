# HEPCad

HEPCad brings CAD geometry from STEP files into detector simulation as exact solids, without a CAD kernel at run
time. With `--csg auto --exact-surfaces auto --mesh`, the converter makes each part a CSG solid of ROOT's shapes when
one matches it within the model's tolerance, else an exact solid over its CAD surfaces, else a triangle mesh. ROOT's
TGeo, Geant4 and DD4hep navigate all three.

It is licensed under the Apache License 2.0 (`LICENSE`), copyright CERN. The code and data of other projects that it
includes are listed in `NOTICE`. It is in beta: `CHANGELOG.md` says what the first release, 0.1.0-beta.1, holds.

## What it provides

- **hepcad-core**: header-only, ROOT-free kernels for the solids and the data they run on (`HEPCad::Core`).
- **The runtime**: the solids as TGeo shapes and the reader of a converted folder (`HEPCad::TGeo`); native Geant4
  solids (`HEPCad::G4`); the DD4hep detector element `HEPCAD_Import` with its DDG4 converter and the `ddsim` hook
  `hepcad_ddsim` (`HEPCad::DD4hep`); the same for k4SimGeant4, as Gaudi plugins; and `hepcad-hybrid-prepare`.
- **hepcad-convert**: the Python converter from STEP to a converted folder, and `hepcad-export` from a ROOT geometry
  back to STEP. It needs pythonOCC and ROOT.

A converted folder holds `scene.json`, which DD4hep and Gaudi read, `geom.C`, a ROOT macro that builds the geometry in
TGeo, `materials.gdml`, a materials report, and the solids' files.

## Install

HEPCad builds with CMake against ROOT, Geant4 and DD4hep; `-DHEPCAD_BUILD_GEANT4=OFF` builds it against ROOT alone,
and `-DHEPCAD_BUILD_GAUDI=ON` adds the Gaudi plugins.

```bash
cmake -S hepcad -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=<prefix>
cmake --build build -j 8 && cmake --install build
```

The installation then needs `<prefix>/lib64` on `LD_LIBRARY_PATH`, `<prefix>/include` on `ROOT_INCLUDE_PATH`,
`<prefix>/python` on `PYTHONPATH`, and `HEPCAD_ROOT=<prefix>`.

The converter also installs with pip, and alidist recipes for ALICE's stack are on their way. `docs/INSTALL.md` has
the options, the run-time variables and these other routes.

## Documentation

- `docs/QUICKSTART.md`: convert the example bracket assembly and load it in ROOT, Geant4 and DD4hep.
- `docs/INSTALL.md`: build options, run-time environment, aliBuild, pip.
- `docs/COMPACT.md`: every attribute and child of `HEPCAD_Import` in a DD4hep compact file.
- `docs/MATERIALS.md` and the tutorials in `docs/tutorials/materials/`: how parts get their materials.
- `docs/KNOWN_ISSUES.md`: the known limits of this release.
- `docs/UPSTREAM_ISSUES.md` and `docs/UPSTREAM.md`: the issues of other projects HEPCad works around, and the code it
  took from elsewhere.

## Source tree

| folder | content |
|---|---|
| `core/` | the header-only kernels and the vendored bvh v2 |
| `tgeo/` | the TGeo shapes, the scene reader `hepcad::loadScene`, and a ray scan with path lengths per volume and material |
| `geant4/` | `G4CADTessellated` and `G4CADSurfaceSolid`, and `G4CADShapeAdapter`, a Geant4 solid over any other TGeo shape |
| `dd4hep/` | `HEPCAD_Import`, its DDG4 converter, and `hepcad_ddsim` |
| `gaudi/` | the same for k4SimGeant4 (option `HEPCAD_BUILD_GAUDI`) |
| `converter/` | the converter and exporter (Python) |
| `examples/` | the bracket assembly and a beam pipe written as STEP by scripts, run scripts, and `hepcad-g4mt` with its multithreaded gate (`examples/mt`) |
| `scripts/` | build, environment and installation-test scripts |

For development, `scripts/build.sh` builds the checkout, whatever its name, into `build/` beside it, against Key4hep
from CVMFS, and runs the tests, and `scripts/env.sh` sets up that layout. Some tests need models that are not public,
and skip without them.
