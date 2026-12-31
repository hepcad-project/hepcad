# The `HEPCAD_Import` compact element

`HEPCAD_Import` is the DD4hep detector element that places a converted folder in a compact description. It lives in
`libHEPCadDD4hep`, which DD4hep finds through the `.components` file on `LD_LIBRARY_PATH`. A detector of this type
reads the folder's `scene.json`, builds its solids, and places the model in the mother volume of the detector.

```xml
<detector id="1" name="Tracker" type="HEPCAD_Import" readout="TrackerHits" vis="CADVis">
  <scene file="tracker/scene.json" materials="compact" unmapped="manifest"/>
  <position x="0" y="0" z="10*cm"/>
  <rotation x="90*deg" y="0" z="0"/>
  <material cad="Default" name="Vacuum"/>
  <sensitive type="tracker"/>
  <sensitive_volume name="sensor"/>
</detector>
```

Lengths and angles take DD4hep's units and expressions. The tables below list every attribute and child that the
element reads; `dd4hep/test/check_compact_doc.py` compares them with the plugin's source. An attribute that is not
listed is ignored.

## `<detector>`

| attribute | values | default | meaning |
|---|---|---|---|
| `name` | a name | required | the name of the detector element, which the messages name |
| `type` | `HEPCAD_Import` | required | selects this element |
| `id` | an integer | `0` | the detector's identifier, which the placement carries as the volume identifier `system` |
| `readout` | a readout name | none | the readout of the sensitive volumes; needed with `<sensitive_volume>` |
| `vis` | a vis attribute name | none | the vis attributes of every volume of the model |

| child | count | meaning |
|---|---|---|
| `scene` | one, required | the converted folder and how its solids are built |
| `position` | at most one | the model's translation in the mother volume |
| `rotation` | at most one | the model's rotation in the mother volume |
| `material` | any | maps one CAD material to a material of the compact description |
| `sensitive` | at most one | the type of the sensitive detector; needed with `<sensitive_volume>` |
| `sensitive_volume` | any | names one solid of the model whose volumes record hits |

## `<scene>`

| attribute | values | default | meaning |
|---|---|---|---|
| `file` | a path | required | `scene.json`, or the folder that holds it; relative to the XML file unless absolute |
| `materials` | `compact` | none | `compact` takes each CAD material from the compact description, under the name that `materials.gdml` gives it, and checks its density and mass fractions against `scene.json` |
| `unmapped` | `error`, `manifest` | `error` | what a CAD material that no `<material>` line and no compact material covers becomes: an error, or a material built from the composition in `scene.json` |
| `mesh` | `own`, `tgeo` | `own` | the mesh solids: HEPCad's own, or `TGeoTessellated`, which DDG4 turns into `G4TessellatedSolid`; an open mesh keeps HEPCad's, with a warning, or with `check` is an error |
| `solid` | `auto`, `exact`, `hybrid` | `auto` | what an exact surface solid becomes: `auto` the hybrid where a valid `hybrid_<part>.bin` lies beside its surfaces and does not prefer the exact solid, else the exact solid; `exact` always the exact solid; `hybrid` the hybrid wherever its file is valid, with every solid left exact reported |
| `accel` | `embree`, `bvh2` | `HEPCAD_MESH_ACCEL`, else `bvh2` | the acceleration of the mesh solids |
| `surface_accel` | `embree`, `bvh2` | `HEPCAD_SURFACE_ACCEL`, else `bvh2` | the acceleration of the exact surface solids |
| `hybrid_accel` | `embree`, `bvh2` | `HEPCAD_HYBRID_ACCEL`, else `bvh2` | the acceleration of the hybrid's walks |
| `mesh_only` | `true`, `false` | `false` | `true` builds every solid from its triangles, the all-mesh reference geometry; a solid whose mesh is open keeps its own form |
| `exact_only` | `true`, `false` | `false` | `true` refuses a scene in which any solid is a mesh, including a stored mesh shape and a flat-CSG solid that has no exact surfaces to fall back to; hybrids count as exact; it excludes `mesh_only` |
| `check` | `true`, `false` | `false` | `true` runs the solids' own closure checks while loading, and refuses an exact surface solid that is not navigable, also where a flat-CSG solid falls back to its surfaces |
| `verify` | `true`, `false` | `false` | `true` compares the SHA-256 of every file that `scene.json` lists with one; the sizes are always compared |

`embree` takes effect in a build with `-DHEPCAD_WITH_EMBREE=ON`; elsewhere it warns once and uses `bvh2`. A flag is
on only when its value is `true`.

## `<material>`

| attribute | values | default | meaning |
|---|---|---|---|
| `cad` | a CAD material name | required | the name in `scene.json`, as the materials report lists it |
| `name` | a material name | required | a material of the compact description |

A part's material is chosen in this order: its `<material>` line; with `materials="compact"`, the compact material
of its name in `materials.gdml` (`CAD_<name>`, unless the converter wrote another name), which then takes the X0 and
interaction length of `scene.json`; with `unmapped="manifest"`, a material built from `scene.json`. With
`materials="compact"`, a CAD material whose composition `scene.json` does not state is an error, whatever `unmapped`
says, since it cannot be checked. A mapped name that
the compact description does not define is an error. With `materials="compact"`, the compact description must
include the converter's `materials.gdml` after DD4hep's `elements.xml`, and a compact material of that name that
differs in density or mass fractions is an error. `docs/MATERIALS.md` explains the materials in full.

## `<position>` and `<rotation>`

| element | attribute | values | default | meaning |
|---|---|---|---|---|
| `position` | `x`, `y`, `z` | lengths | `0` | the translation |
| `rotation` | `x`, `y`, `z` | angles | `0` | the rotation about each axis, applied as `RotationZYX(z, y, x)`: first about x, then y, then z |

## `<sensitive>` and `<sensitive_volume>`

| element | attribute | values | default | meaning |
|---|---|---|---|---|
| `sensitive` | `type` | a sensitive detector type | required | such as `tracker` or `calorimeter` |
| `sensitive_volume` | `name` | a solid name | required | a solid of the model, as `scene.json` names it; every volume of that solid records hits |

Every level of the model's tree below the detector takes one identifier field of the readout, in the order the
fields are declared after `system`; a volume's level is the longest path from the top down to it. At each level, the
daughters that lead to a sensitive volume are numbered 0 to n-1 in their order in the tree, not by copy number. A
readout with too few fields, or a field too narrow for the daughters at its level, is an error that names the field.

## In a steering file

`ddsim` keeps HEPCad's solids in Geant4 when the steering file installs the converter:

```python
import hepcad_ddsim
hepcad_ddsim.install()
```

It makes ddsim use HEPCad's geometry construction action in place of DDG4's stock one, which does not know HEPCad's
solids. `ddsim` imports `hepcad_ddsim` from `<prefix>/python` on `PYTHONPATH`. `docs/INSTALL.md` gives the run-time
variables, including `HEPCAD_G4_MESH` and `HEPCAD_G4_EXACT`, and the Gaudi plugins for k4SimGeant4. A detector
builder of your own can place a converted folder in its own volumes with `hepcad::importScene`
(`hepcad/dd4hep/Import.h`).
