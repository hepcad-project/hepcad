# Changelog

## 0.1.0-beta.1 (unreleased)

The first public release of HEPCad, formerly HEPCADSupport.

- hepcad-core: header-only, ROOT-free kernels for exact surface solids over CAD surfaces, flat CSG and triangle meshes.
- The runtime: the solids as TGeo shapes and native Geant4 solids; the scene reader `hepcad::loadScene`; the DD4hep
  element `HEPCAD_Import` with its DDG4 converter and the `ddsim` hook `hepcad_ddsim`; the k4SimGeant4 component;
  `hepcad-hybrid-prepare`, which makes the experimental hybrid solids from the converter's per-face meshes.
- hepcad-convert: STEP to a converted folder (`scene.json` version 2, `geom.C`, `materials.gdml`, the solids'
  files), choosing per part a CSG solid, an exact solid or a mesh; materials from the STEP file, tables, GDML, TGeo
  headers or the standard library, with a report. `hepcad-export` writes a ROOT geometry as STEP.
- Builds with CMake against Key4hep's stack, and against ALICE's stack with a DD4hep of one's own; the converter also
  installs with pip.
- ROOT files written under the former class names read as the renamed classes, until 1.0.
- Licensed under the Apache License 2.0.

Known issues: `docs/KNOWN_ISSUES.md`.
