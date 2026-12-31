# Common mistakes

This page lists the mistakes that are easy to make with materials, each with what you see when you make it. Every
example runs on the bracket assembly of the other pages.

```bash
python3 $HEPCAD/examples/models/make_brackets.py brackets.step
```

## A parts table without the explicit mode

A table of `part,material` rows needs the explicit mode, and nothing else selects it:

```bash exit=2
cat > parts.csv <<'EOF'
part,material
baseplate,G4_Al
EOF
hepcad-convert brackets.step --output-folder table --mesh --materials-csv parts.csv
```

```text
convert.py: error: parts.csv is a part,material table, which needs the explicit mode: add --materials-defs or --materials-default
```

## A G4 name in a BOM without the NIST database

In the BOM matcher a `G4_*` name needs `--g4-nist-json`, else it is an empty material with a `FIXME` in `geom.C`.
[Page 1](1-step-and-report.md#a-catch-in-the-bom-matcher) shows it.

## A STEP name that nothing defines

The explicit mode stops at every name it cannot give a meaning, and says that the STEP file stated it. `Generic`, the
placeholder of Inventor, is never given one:

```bash exit=4
hepcad-convert brackets.step --output-folder generic --mesh --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^hex-nut$=AISI304'
```

```text
ERROR: 1 material name has no definition:
Generic no such NIST material; the STEP file states it: define it with --materials-defs, or name another with --assign or --assign-from-gdml
```

## A family name without an alloy

A name such as `Steel`, `Copper` or `Stainless Steel` says which family a part is made of, but not which alloy. No
option maps it for you, because the density and the composition differ within a family. The error lists the library
entries and `G4_*` names of the family; pick one with `--assign`, a row of a parts table, or a `<material cad=...>`
line of the compact route of [page 4](4-compact.md). The angle of the bracket assembly states `Steel`:

```bash exit=4
hepcad-convert brackets.step --output-folder family --mesh --materials-from-step --materials-library standard \
    --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304'
```

```text
Steel the STEP file states it, and it names a material family, not one material; candidates: S235JR, AISI304, AISI304L, AISI316L, AISI440C, G4_Fe, G4_STAINLESS-STEEL. Pick one with --assign, a row of a parts table, or <material cad=...> in the compact file
```

## A misspelt library name

A name that is neither defined nor a NIST name stops in the same way. Library entries are matched exactly:

```bash exit=4
hepcad-convert brackets.step --output-folder typo --mesh --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^shaft$=AISI361L' --assign '^hex-nut$=AISI304'
```

```text
AISI361L no such NIST material; define it with --materials-defs
```

## An --assign that matches more than you meant

`--assign` matches a regular expression against the part's name and, failing that, against the names of the
assemblies above it. Without `^` and `$`, `--assign 'nut=AISI304'` also matches the assembly `screw-and-nut`, so the
screw gets the nut's material too. The report says so:

```bash
hepcad-convert brackets.step --output-folder loose --mesh --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign 'nut=AISI304'
```

```text
screw      AISI304   --assign nut (via screw-and-nut)  library standard  8.00   -  <- STEP 7.75, 3.1 % apart  (overrides step = Stainless Steel, 440C)
```

## A GDML that Geant4 and ROOT would read wrong

GDML needs `<D>` for the density. Geant4 and ROOT read a lowercase `<d>` as no density at all, without an error, so
the converter stops at it:

```bash exit=4
cat > lower.gdml <<'EOF'
<materials>
  <material name="Steel_S355">
    <d value="7.85" unit="g/cm3"/>
    <fraction n="0.981" ref="G4_Fe"/>
    <fraction n="0.016" ref="G4_Mn"/>
    <fraction n="0.002" ref="G4_C"/>
    <fraction n="0.001" ref="G4_Si"/>
  </material>
</materials>
EOF
hepcad-convert brackets.step --output-folder lower --mesh --materials-defs lower.gdml --materials-default Steel_S355
```

```text
ERROR: lower.gdml has problems:
1 material uses lowercase <d> where GDML needs <D> (first: Steel_S355, line 3).
Geant4 and ROOT both read these as vacuum.
```

Mass fractions that do not sum to 1 within 1e-3 stop it as well, with `Steel_S355 (line 2): fractions sum to 0.9900`.
`--gdml-lenient` accepts both, with a warning each, when you cannot change the file; it accepts fractions only up to
2 % off.

## A GDML given only to --assign-from-gdml

`--assign-from-gdml` reads which volume has which material, not what the materials are:

```bash exit=4
cat > placed.gdml <<'EOF'
<gdml>
  <materials>
    <material name="Steel_C45">
      <D value="7.85" unit="g/cm3"/>
      <fraction n="0.982" ref="G4_Fe"/>
      <fraction n="0.0045" ref="G4_C"/>
      <fraction n="0.0135" ref="G4_Mn"/>
    </material>
  </materials>
  <structure>
    <volume name="shaft"><materialref ref="Steel_C45"/><solidref ref="shaft_solid"/></volume>
  </structure>
</gdml>
EOF
hepcad-convert brackets.step --output-folder placed --mesh --assign-from-gdml placed.gdml --materials-default G4_Fe
```

```text
Steel_C45 no such NIST material; closest is G4_STAINLESS-STEEL (not used unless named); --assign-from-gdml placed.gdml names it but is not read for definitions: pass it as --materials-defs too if its <materials> are meant
```

## A CAD name without a line in the compact file

With the CAD names of the STEP file, each one needs a `<material cad=... name=...>` line. A missing one stops the
import, and DD4hep then ends the program with a stack trace; the line to read is the first `ERROR`. In the run-time
environment, with the compact file of [page 4](4-compact.md) without its line for `Generic`:

```bash
hepcad-convert brackets.step --output-folder names --mesh --materials-from-step
cat > missing.xml <<'EOF'
<lccdd>
  <info name="brackets" title="The bracket assembly"/>
  <includes>
    <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/elements.xml"/>
    <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/materials.xml"/>
  </includes>
  <define>
    <constant name="world_x" value="1*m"/>
    <constant name="world_y" value="1*m"/>
    <constant name="world_z" value="1*m"/>
  </define>
  <detectors>
    <detector id="1" name="Brackets" type="HEPCAD_Import">
      <scene file="names/scene.json"/>
      <material cad="Aluminum 6061" name="Aluminum"/>
      <material cad="Steel" name="Steel235"/>
      <material cad="Stainless Steel, 440C" name="Steel235"/>
      <material cad="Default" name="Iron"/>
    </detector>
  </detectors>
</lccdd>
EOF
```

```bash runtime exit=fail
python3 $HEPCAD/docs/tutorials/materials/list_materials.py missing.xml
```

```text
HEPCAD_Import ERROR Brackets: CAD material 'Generic' has no <material cad="Generic" name="..."/> line
```

With `materials="compact"` but without the converter's `materials.gdml` among the includes, the first `ERROR` reads
`CAD material 'AA6061': the compact description has no material 'CAD_AA6061'; include the converter's materials.gdml,
after DD4hep's elements.xml`.

## A scan that finds no material

A part whose material has no composition, as in the BOM matcher's `Default` or a STEP name without a definition,
has nothing to build a material from, and `scan.C` of [page 5](5-checking.md) puts vacuum there. The lengths are
right, but x/X0 is 0. In the run-time environment, on the folder `names` above:

```bash runtime
root -l -b -q "$HEPCAD/docs/tutorials/materials/scan.C(\"names\", 6., 6.)"
```

```text
hex-nut_4                      Vacuum       0.650
baseplate_1                    Vacuum       1.200
...
total x/X0 0.0000, x/lambda 0.0000
```

## A conversion without --mesh

Without `--mesh`, a part that is not carried as CSG or exact surfaces becomes its bounding box. The materials are
right, but the base plate has no holes and the angles are solid blocks, so a scan through such a folder says
nothing about the model. Convert with `--mesh` at least, and with `--csg auto --exact-surfaces auto --mesh` for a
scan.
