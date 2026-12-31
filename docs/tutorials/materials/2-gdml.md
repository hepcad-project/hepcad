# 2. Your own compositions through a GDML file

This page defines the bracket's materials in a GDML file of your own and gives them to the parts. Use it when you know
what your parts are made of and Geant4's NIST names do not say it. It needs only the converter.

```bash
python3 $HEPCAD/examples/models/make_brackets.py brackets.step
```

## A materials file

A GDML `<materials>` block defines each material by its density and its mass fractions. A `<fraction>` may refer to
a `G4_*` element, which the converter takes from Geant4's NIST database, so you need not spell out the elements:

```bash
cat > bracket_materials.gdml <<'EOF'
<materials>
  <material name="AlMgSi_6061">
    <D value="2.70" unit="g/cm3"/>
    <fraction n="0.9792" ref="G4_Al"/>
    <fraction n="0.0100" ref="G4_Mg"/>
    <fraction n="0.0060" ref="G4_Si"/>
    <fraction n="0.0028" ref="G4_Cu"/>
    <fraction n="0.0020" ref="G4_Cr"/>
  </material>
  <material name="Steel_S355">
    <D value="7.85" unit="g/cm3"/>
    <fraction n="0.981" ref="G4_Fe"/>
    <fraction n="0.016" ref="G4_Mn"/>
    <fraction n="0.002" ref="G4_C"/>
    <fraction n="0.001" ref="G4_Si"/>
  </material>
  <material name="Stainless_A4">
    <D value="8.00" unit="g/cm3"/>
    <fraction n="0.655" ref="G4_Fe"/>
    <fraction n="0.170" ref="G4_Cr"/>
    <fraction n="0.120" ref="G4_Ni"/>
    <fraction n="0.025" ref="G4_Mo"/>
    <fraction n="0.020" ref="G4_Mn"/>
    <fraction n="0.010" ref="G4_Si"/>
  </material>
</materials>
EOF
```

`--materials-defs` reads it, and `--assign` gives each part one of its names:

```bash
hepcad-convert brackets.step --output-folder own --mesh --materials-defs bracket_materials.gdml \
    --assign '^baseplate$=AlMgSi_6061' --assign '^(angle|shaft)$=Steel_S355' --assign '^(screw|hex-nut)$=Stainless_A4'
```

```text
Materials: explicit mode (selected by --materials-defs)
...
part       material      assigned by                 defined by                 g/cm3  BOM g/cm3
baseplate  AlMgSi_6061   --assign ^baseplate$        bracket_materials.gdml:2   2.70   -
angle      Steel_S355    --assign ^(angle|shaft)$    bracket_materials.gdml:10  7.85   -
screw      Stainless_A4  --assign ^(screw|hex-nut)$  bracket_materials.gdml:17  8.00   -
hex-nut    Stainless_A4  --assign ^(screw|hex-nut)$  bracket_materials.gdml:17  8.00   -
shaft      Steel_S355    --assign ^(angle|shaft)$    bracket_materials.gdml:10  7.85   -
```

`defined by` now gives the file and line of each definition. The reader checks the file before it uses it: a
lowercase `<d>`, fractions that do not sum to 1 or a reference to a material that is defined nowhere stop the
conversion with the line, where Geant4 and ROOT often load such a material wrong without a word. The
[common mistakes](mistakes.md) show two of these.

## What comes out

`geom.C` builds each material from its elements, with the radiation and interaction lengths the converter computed,
and `materials.gdml` holds the same materials for Geant4 and DD4hep, each name with the prefix `CAD_`:

```bash
grep -A2 '// Stainless_A4' own/geom.C
grep '<material name=' own/materials.gdml
```

```text
// Stainless_A4 [bracket_materials.gdml:17]
TGeoMixture *mat_Stainless_A4 = new TGeoMixture("Stainless_A4", 6, 8);
mat_Stainless_A4->DefineElement(0, 55.845110798, 26., 0.655);
<material name="CAD_AlMgSi_6061">
<material name="CAD_Stainless_A4">
<material name="CAD_Steel_S355">
```

## A GDML that also places the parts

Sometimes a colleague sends a GDML of the same model, whose volumes already carry their materials.
`--assign-from-gdml` takes each part's material from the volume of the same name. It does not read that file's
`<materials>`, so give the file to `--materials-defs` too if its definitions are meant:

```bash
cat > bracket.gdml <<'EOF'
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
hepcad-convert brackets.step --output-folder placed --mesh \
    --materials-defs bracket_materials.gdml --materials-defs bracket.gdml --assign-from-gdml bracket.gdml \
    --assign '^baseplate$=AlMgSi_6061' --assign '^angle$=Steel_S355' --assign '^(screw|hex-nut)$=Stainless_A4'
```

```text
shaft      Steel_C45     gdml:shaft                  bracket.gdml:3             7.85   -
```

## Together with the STEP names

The names the STEP file states rank below every option, so a name you give replaces the STEP file's, and the report
says which it replaced. It also compares the density the STEP file states with the density of the material the part
gets, and warns beyond 2 %, because a different density usually means a different alloy:

```bash
hepcad-convert brackets.step --output-folder with-step --mesh --materials-from-step \
    --materials-defs bracket_materials.gdml --materials-defs bracket.gdml --assign-from-gdml bracket.gdml \
    --assign '^baseplate$=AlMgSi_6061' --assign '^angle$=Steel_S355' --assign '^(screw|hex-nut)$=Stainless_A4'
```

```text
baseplate  AlMgSi_6061   --assign ^baseplate$        bracket_materials.gdml:2   2.70   -  (overrides step = Aluminum 6061)
angle      Steel_S355    --assign ^angle$            bracket_materials.gdml:10  7.85   -  (overrides step = Steel)
screw      Stainless_A4  --assign ^(screw|hex-nut)$  bracket_materials.gdml:17  8.00   -  <- STEP 7.75, 3.1 % apart  (overrides step = Stainless Steel, 440C)
hex-nut    Stainless_A4  --assign ^(screw|hex-nut)$  bracket_materials.gdml:17  8.00   -
shaft      Steel_C45     gdml:shaft                  bracket.gdml:3             7.85   -  (overrides step = Generic)
WARNING: screw: the STEP file states 7.75 g/cm3 for Stainless Steel, 440C, 3.1 % from Stainless_A4 at 8 g/cm3
```

The screw's designer chose 440C, a martensitic steel at 7.75 g/cm3, and the A4 stainless given here is 8.00. Either
the CAD model or the `--assign` is wrong, and only someone who knows the part can say which.
