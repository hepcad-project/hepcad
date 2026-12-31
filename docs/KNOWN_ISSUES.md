# Known issues

These are the known limits of HEPCad 0.1.0-beta.1. `docs/UPSTREAM_ISSUES.md` lists the issues found in other
projects, and what HEPCad does about each.

## A ray that grazes a solid can leave a track stuck

At a point on a solid's surface, a ray whose chord through the solid is shorter than the tolerance gets both
`DistanceToIn` 0 and `DistanceToOut` 0. The navigator then enters and leaves the solid without moving, and Geant4 ends
the track as stuck. It happens on the exact surface solids and on HEPCad's mesh. In stress runs of four large
detector models it ended up to 0.007 tracks per million on the exact solids, and up to 0.011 per million on the mesh.

## Overlaps reported with a depth of 0

Geant4's overlap check can report a pair of HEPCad's exact solids with the depth printed as 0, because the exact
solid's safety distance is conservative there. Such a report can be a real overlap or two solids that only touch. A
check of the same pair on the mesh variant (`mesh_only="true"`) gives the depth.

## Multithreading

The stress validation ran Geant4 single-threaded. Multithreaded use is covered by the unit tests only.

## Prototypes

The hybrid surface solid, which `hepcad-hybrid-prepare` makes and `solid="auto"` uses where its file is valid, and the
Embree backend (`-DHEPCAD_WITH_EMBREE=ON`) are experimental. `solid="exact"` keeps the exact solids.

## `geom.C` names its files by absolute path

`geom.C` stops working when its folder is moved; `docs/QUICKSTART.md` shows how to rewrite it. `scene.json`, which
DD4hep reads, names its files relative to its folder.

## `--in-field` writes C++ for one framework's field only

The C++ that `--in-field` writes into `geom.C` reads the field through one simulation framework's field class, so that
`geom.C` loads only where that framework is set up. Elsewhere, leave out `--in-field` and give fixed tracking
parameters with `--medium`, which selects the explicit material mode (`docs/MATERIALS.md`, sections 1 and 10).

## The converter and the simulation may need two stacks

Key4hep's stack has no pythonOCC, so the converter runs in another one, such as ALICE's stack, against a HEPCad build of
that stack. The converted folder loads in either.

## Issues of other projects that users see

These items of `docs/UPSTREAM_ISSUES.md` show in use, though HEPCad works around them:

- `ddsim` keeps HEPCad's solids only when its steering file runs `hepcad_ddsim.install()`; without it, DDG4's stock
  converter refuses the first HEPCad solid (item 3).
- A compact file that `HEPCAD_Import` refuses ends the process with `std::terminate` rather than an error that a
  caller can catch (item 5).
- With `mesh="tgeo"`, a mesh is a `TGeoTessellated`, which TGeo's own navigation treats as its bounding box; Geant4
  navigates it correctly (item 9).
- k4SimGeant4 keeps HEPCad's solids only with HEPCad's detector tool in place of `det::GeoConstruction` (item 11).
- A density that a STEP file states in another mass unit than the gram is not taken from the file (item 14).
