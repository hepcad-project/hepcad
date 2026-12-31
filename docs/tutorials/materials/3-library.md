# 3. The standard library, and overriding single parts

This page gives the bracket's parts their materials from the library of standard engineering materials that comes
with the converter, and then changes single parts. It needs only the converter.

```bash
python3 $HEPCAD/examples/models/make_brackets.py brackets.step
```

## What is in the library

`--materials-library standard` adds 29 materials: aluminium alloys, steels, copper, tungsten, titanium, beryllium,
polymers, composites, air and water. Each has a stated source, and `standard_reference.csv` gives the density, X0 and
lambda_I it is checked against ([page 5](5-checking.md) compares them). Their names are:

```bash
grep -o '<material name="[^"]*"' $HEPCAD/converter/hepcad/data/materials_library/standard.gdml | cut -d'"' -f2 | tr '\n' ' '
```

```text
AA6061 AA6082 AA7075 AA5083 AlBeMet162 AISI304 AISI304L AISI316L AISI440C S235JR Cu_OFE CuCrZr Brass_CW614N Ti6Al4V Ti_Grade2 W_pure WHA_95W Be_S200F Inconel718 Invar36 Kapton PEEK PTFE Epoxy_DGEBA G10 FR4 CFRP Air Water
```

`standard_aliases.csv`, in the same folder, maps the spellings that CAD tools write to these names, ignoring case,
spaces, hyphens and underscores, and without guessing: `Aluminum 6061`, `Al6061-T6` and `AA6061` all mean `AA6061`. A vague name such as `Steel` maps to
nothing, and neither does `Generic`, because the library cannot know which steel was meant.

## The library and the STEP names

With `--materials-from-step`, the library gives a meaning to every STEP name it knows:

```bash exit=4
hepcad-convert brackets.step --output-folder first --mesh --materials-from-step --materials-library standard
```

```text
ERROR: 1 part has no material:
hex-nut nothing names it, and the STEP file states none. Add: --assign '^hex\-nut$=<MATERIAL>'
```

The nut states no material, so it stops first. The angle (`Steel`) and the shaft (`Generic`) would stop next. Name
the three:

```bash
hepcad-convert brackets.step --output-folder library --mesh --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304'
```

```text
part       material  assigned by         defined by        g/cm3  BOM g/cm3
baseplate  AA6061    step                library standard  2.70   -
angle      S235JR    --assign ^angle$    library standard  7.85   -  (overrides step = Steel)
screw      AISI440C  step                library standard  7.75   -
hex-nut    AISI304   --assign ^hex-nut$  library standard  8.00   -
shaft      AISI316L  --assign ^shaft$    library standard  8.00   -  (overrides step = Generic)
NOTE: Aluminum 6061 is AA6061 of the standard library
NOTE: Stainless Steel, 440C is AISI440C of the standard library
```

`assigned by step` means the part kept the STEP file's name, and `library standard` that the library gave its
meaning. The notes say which CAD spelling became which entry, so that you can check it.

## Overriding a single part

An `--assign` ranks above the STEP name, so one option changes one part. Say the screws are in fact A2 stainless:

```bash
hepcad-convert brackets.step --output-folder screw --mesh --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304' --assign '^screw$=AISI304'
```

```text
screw      AISI304   --assign ^screw$    library standard  8.00   -  <- STEP 7.75, 3.1 % apart  (overrides step = Stainless Steel, 440C)
...
WARNING: screw: the STEP file states 7.75 g/cm3 for Stainless Steel, 440C, 3.1 % from AISI304 at 8 g/cm3
```

The warning is the density check of [page 2](2-gdml.md): the CAD model and the option disagree, and the report says
so without stopping.

## Your own version of an entry

A definition of your own wins over the library's entry of the same name. Here the base plate's supplier certifies a
density of 2.71:

```bash
cat > mine.csv <<'EOF'
name,density_g_cm3,composition,also_known_as
AA6061,2.71,Al:0.975 Mg:0.012 Si:0.007 Cu:0.003 Cr:0.003,
EOF
hepcad-convert brackets.step --output-folder mine --mesh --materials-from-step --materials-library standard \
    --materials-defs mine.csv --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304'
```

```text
baseplate  AA6061    step                mine.csv:2        2.71   -
...
NOTE: AA6061: your definition overrides the entry of the standard library
NOTE: Aluminum 6061 is AA6061 of the standard library; your definition of AA6061 is used
```

The table format of `mine.csv` is the converter's own: a composition is element symbols or material names with mass
fractions, and `also_known_as` lists other names of the same material.

## Starting from nothing

`--materials-init` converts nothing. It writes a `parts.csv` and a `materials.csv` with the gaps to fill in, and
suggests the STEP density and the library entry of each name:

```bash
hepcad-convert brackets.step --materials-init starter --materials-from-step
cat starter/materials.csv
```

```text
name,density_g_cm3,composition,also_known_as,suggestion
Aluminum 6061,,,,density 2.7 from the STEP file?; AA6061 of --materials-library standard?; G4_ALUMINUM_OXIDE?
Steel,,,,density 7.85 from the STEP file?; G4_STAINLESS-STEEL?
"Stainless Steel, 440C",,,,density 7.75 from the STEP file?; AISI440C of --materials-library standard?; G4_STAINLESS-STEEL?
Generic,,,,
```

The `G4_*` suggestions are only NIST names that look similar, which is why aluminium oxide comes up for an aluminium
alloy. Suggestions are never applied by themselves. The filled-in files go to `--materials-csv` and `--materials-defs`.
