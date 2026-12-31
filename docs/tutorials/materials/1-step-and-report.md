# 1. What the converter reads from STEP, and how to read the report

This page converts the bracket assembly with Geant4's NIST materials, the `G4_*` names, and shows how to read the
report that says which part got which material. It needs only the converter (see [the README](README.md)).

## The model

`make_brackets.py` writes a base plate with three angles, screwed on with screws and nuts, and a shaft between two of
the angles. It has five distinct parts, placed 25 times: `baseplate`, `angle`, `screw`, `hex-nut` and `shaft`.

```bash
python3 $HEPCAD/examples/models/make_brackets.py brackets.step
```

## Two modes

The converter has two ways of giving parts their materials. The **BOM matcher** is the old one: it matches a bill of
materials to the parts by name, and every part it cannot match gets the medium `Default`. The **explicit mode** says
for every part which material it gets and what that material is made of, and it stops if a part has none. An option
selects the mode, and the first line of the output names it. Without any material option you get the BOM matcher and
no materials at all:

```bash
hepcad-convert brackets.step --output-folder plain --mesh
```

```text
Materials: BOM matcher; give --materials-defs or --materials-default for the explicit mode (docs/MATERIALS.md)
...
No --materials-csv provided: emitting Default medium for all logical volumes
```

`--mesh` triangulates the parts. Without it each part is its bounding box, which is enough for a quick look at the
tree but not for a geometry you want to use.

## G4 names in the explicit mode

`--materials-default` names the material of every part that nothing else names, and `--assign` gives the parts whose
name matches a regular expression another one. Either option selects the explicit mode:

```bash
hepcad-convert brackets.step --output-folder nist --mesh --materials-default G4_Fe --assign '^baseplate$=G4_Al'
```

```text
Materials: explicit mode (selected by --assign)
...
Materials: 5 parts, 4 from default, 0 guessed
part       material  assigned by           defined by  g/cm3  BOM g/cm3
baseplate  G4_Al     --assign ^baseplate$  nist:G4_Al  2.70   -
angle      G4_Fe     --materials-default   nist:G4_Fe  7.87   -  from default
screw      G4_Fe     --materials-default   nist:G4_Fe  7.87   -  from default
hex-nut    G4_Fe     --materials-default   nist:G4_Fe  7.87   -  from default
shaft      G4_Fe     --materials-default   nist:G4_Fe  7.87   -  from default
```

This table is the report. Each row is one part. `assigned by` says which option gave the part its material name, and
`defined by` says where the meaning of that name came from: here `nist:`, Geant4's NIST database, which the converter
carries. `from default` marks the parts that only the default reached; four of five is a sign that the model is not
described yet. The same table, with the composition of every material, is in `nist/materials_report.json`.

## A parts table

For more than a few parts, a table is easier than many `--assign` options. A table of `part,material` rows goes to
`--materials-csv`:

```bash
cat > parts.csv <<'EOF'
part,material
baseplate,G4_Al
angle,G4_Fe
screw,G4_STAINLESS-STEEL
hex-nut,G4_STAINLESS-STEEL
EOF
hepcad-convert brackets.step --output-folder table --mesh --materials-csv parts.csv --materials-default G4_Fe
```

```text
Read 4 rows of a parts table from parts.csv
...
part       material            assigned by          defined by               g/cm3  BOM g/cm3
baseplate  G4_Al               parts:row 2          nist:G4_Al               2.70   -
angle      G4_Fe               parts:row 3          nist:G4_Fe               7.87   -
screw      G4_STAINLESS-STEEL  parts:row 4          nist:G4_STAINLESS-STEEL  8.00   -
hex-nut    G4_STAINLESS-STEEL  parts:row 5          nist:G4_STAINLESS-STEEL  8.00   -
shaft      G4_Fe               --materials-default  nist:G4_Fe               7.87   no row  from default
```

`parts:row 2` is the line of the table. `no row` says that the table has no line for the shaft. A parts table always
needs the explicit mode: given alone, it stops with
`parts.csv is a part,material table, which needs the explicit mode: add --materials-defs or --materials-default`.

## What the STEP file states

A CAD tool can write a material name and a density into the STEP file. `--materials-from-step` reads them and prints
what it found:

```bash
hepcad-convert brackets.step --output-folder step --mesh --materials-from-step
```

```text
STEP materials: 4 of 5 parts (5 solids) state one of 4 names; "Generic" on 1, nothing on 1
material               g/cm3  parts  part names
Aluminum 6061          2.70   1      baseplate
Generic                1.00   1      shaft  <- Generic: Inventor's placeholder at 1 g/cm3, not a material
Stainless Steel, 440C  7.75   1      screw
Steel                  7.85   1      angle
(none)                 -      1      hex-nut  <- no material
```

A STEP file gives a name and a density, never a composition. `Generic` is what Inventor writes when nobody chose a
material, and the nut states nothing. The same list is in `step/step_materials.json`. Here, in the BOM matcher, each
name becomes a material with that density and no composition, which is enough to see the names but not to simulate.

In the explicit mode every name must also have a meaning, and these four have none yet:

```bash exit=4
hepcad-convert brackets.step --output-folder step-explicit --mesh --materials-from-step --materials-default G4_Fe
```

```text
ERROR: 4 material names have no definition:
Aluminum 6061 no such NIST material; closest is G4_ALUMINUM_OXIDE (not used unless named); the STEP file states it...
...
```

The closest NIST name is only a hint, and aluminium oxide shows why it is never taken by itself. [Page 2](2-gdml.md)
gives the names your own compositions, and [page 3](3-library.md) takes them from the standard library.

## A catch in the BOM matcher

The BOM matcher understands a `G4_*` name in a bill of materials only when it has Geant4's NIST database, which it
reads from `--g4-nist-json`. Without it, the material is an empty placeholder:

```bash
cat > bom.csv <<'EOF'
type,kind,number,revision,name,mass,material
CAD,Mechanical/Part,,,baseplate,,G4_Al
EOF
hepcad-convert brackets.step --output-folder bom --mesh --materials-csv bom.csv
```

```text
Materials: BOM matcher; give --materials-defs or --materials-default for the explicit mode (docs/MATERIALS.md)
...
WARNING: Unresolved/ambiguous material 'G4_Al'. See FIXME in generated geom.C.
```

With the database the same BOM works:

```bash
hepcad-convert brackets.step --output-folder bom-nist --mesh --materials-csv bom.csv \
    --g4-nist-json $HEPCAD/converter/hepcad/data/g4_nist_database/G4_NIST_DB.json
grep 'new TGeoMaterial("G4_Al"' bom-nist/geom.C
```

```text
Loaded Geant4 NIST DB with 309 materials from: ...
...
TGeoMaterial *mat_G4_Al = new TGeoMaterial("G4_Al", 26.9815, 13, 2.699);
```

The explicit mode always has the database, so it needs no such option.
