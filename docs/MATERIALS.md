# Giving CAD parts their materials

A converted STEP model needs two answers per part: which material *name* it has, and what that name *means*. This guide
shows the options for both, on the seven-part demo stave in `examples/materials/` and an invented card in
`converter/tests/fixtures/materials/card/`. Nobody has to write XML: the common case is one or two short tables and a familiar flag. GDML and C++ files are
accepted when someone already has them.
Step-by-step tutorials on the bracket assembly, each run as a test, are in `docs/tutorials/materials/`.

## 1. Which mode runs

There are two modes, and the conversion prints which one ran on its first material line.

The **BOM matcher** is what you get with `--materials-csv`, `--media-json`, `--close-interior`, `--in-field`,
`--g4-nist-json` and `--materials-from-step` alone. It is the converter's original mode, and its output is
byte-identical to the converter's before the explicit mode (section 12). It matches each BOM name to a Geant4 NIST material by a fuzzy score and
gives a part that nothing names the `Default` medium. It needs `--g4-nist-json` for any NIST name, `G4_*` names included:
without it even `G4_Si` becomes a material without composition, marked `FIXME` in `geom.C`.

The **explicit mode** starts with any one of `--materials-defs`, `--assign`, `--assign-from-gdml`, `--materials-default`,
`--medium`, `--gdml-lenient`, `--allow-guessed-materials` and `--materials-init`. Every part must then get a material and
every name a definition, or the conversion stops and lists what is missing. Nothing reads an input file to decide the mode.

```text
Materials: explicit mode (selected by --materials-defs)
Materials: BOM matcher; give --materials-defs or --materials-default for the explicit mode (docs/MATERIALS.md)
```

`--materials-csv` takes a BOM or a `part,material` table (section 4). A file with any BOM row, a row that starts
`CAD,Mechanical/Part`, is a BOM whatever its header says, so a BOM whose header calls a column `Part` is still a BOM. A file
without BOM rows whose first row has the cells `part` and `material` is a parts table. The BOM matcher cannot use one, and
stops on it before any geometry work, with exit code 2 as for any wrong option:

```text
hepcad-convert: error: parts.csv is a part,material table, which needs the explicit mode: add --materials-defs or --materials-default
```

The fuzzy matcher's six knobs `--mat-min-score`, `--mat-ambiguity-delta`, `--mat-w-token`, `--mat-w-density`,
`--mat-max-log-density-diff` and `--mat-compound-penalty` are accepted but not shown by `--help`. They tune the BOM matcher
and `--allow-guessed-materials`, and `converter/hepcad/convert.py` documents them in `MatMatchConfig`.

## 2. The one idea

```text
  Which material NAME does this part have?          What does that NAME mean?
  ----------------------------------------          -------------------------
  1. --assign REGEX=MATERIAL                        1. a --materials-defs file (table, GDML or header),
  2. --close-interior, for generated volumes           and the media of --media-json
  3. --media-json (round trip)                      2. --materials-library standard (section 15)
  4. --assign-from-gdml                             3. a G4_* name from the NIST dump
                                                    4. a fuzzy guess, only with --allow-guessed-materials
  5. a BOM row or a parts table
  6. the STEP file's name, with
     --materials-from-step (section 14)
  7. --materials-default
  8. nothing: error, listing every such part        nothing: error, naming the closest match
```

A higher rank wins without an error, and the report shows what it overrode. Name matching looks at the part and then
up its parents, nearest first, because on a real STEP the useful name often sits on a parent (section 5). The report says
which name matched. `--close-interior` and the STEP name are the exceptions: they look at the part itself, because a
cavity belongs to one part's geometry and the STEP file states a material per part.
Generated `<part>_interior` solids get their material from `--close-interior` only, so `--assign Pipe=Kapton` does not capture the water inside the pipe.

In the explicit mode the NIST dump is always used, from `converter/hepcad/data/g4_nist_database/`, unless `--g4-nist-json` names another.

## 3. Route A: the BOM plus a table of definitions

The BOM keeps saying which part is which material, and one small table says what the materials are. `examples/materials/materials.csv`:

```csv
name,density_g_cm3,composition,also_known_as
CARBONFIBERM46J,1.48,C:0.89335 H:0.03042 O:0.07623,
TECAPEEKCF30,1.38,C:0.85409 H:0.02937 O:0.11654,
Kapton,1.42,C:0.6911278 H:0.0263634 N:0.0732713 O:0.2092375,
WATER,1.0,H2 O,
Air,0.00114063,C:0.000124 N:0.755268 O:0.231781 Ar:0.012827,
Steel304L,7.9,Fe:0.695 Cr:0.19 Ni:0.10 Mn:0.015,St. Steel EN 1.4306 (304L)
```

| You write | It means |
|---|---|
| `C:0.89 H:0.03 O:0.08` | Mass fractions of elements |
| `H2 O` or `H2O` | Atom counts |
| `G4_Cu:0.6 My_Resin:0.4` | Mass fractions of NIST or other defined materials |
| `G4_Si`, with an empty density | Exactly that NIST material under another name, keeping its numbers and identity |
| `WATER`, with an empty density | Another name for a defined material (`G4_WATER,,WATER,` makes `G4_WATER` mean your `WATER`) |
| `G4_Si`, with a density of its own | A new material of that composition at that density, with no NIST identity |

A token that is an element symbol is the element, even if a material of that name is defined. `also_known_as` catches other
spellings, separated by `;`. An optional column is `state` (`solid`, `liquid`, `gas`); a row that is only another name, with an empty density, takes its target's state and stops if it states one of its own. The report names any other column as not read. Lines starting
with `#` are comments and keep the line numbering.

```bash
hepcad-convert examples/materials/demo_stave.step --output-folder out --csg auto \
    --materials-csv examples/materials/bom.csv --materials-defs examples/materials/materials.csv \
    --assign Shim=TECAPEEKCF30 --close-interior Pipe=WATER \
    --medium default=2,10,-20,-0.01,-0.3,0.1,-0.8 --medium Air=1,15,10,-1,-0.1,0.1,-10
```

The report accounts for every part, on the screen and in `materials_report.json`:

```text
Materials: 8 parts, 0 from default, 0 guessed

part           material         assigned by            defined by       g/cm3    BOM g/cm3
Frame          CARBONFIBERM46J  bom:row 2              materials.csv:2  1.48     1.48
AirGap         Air              bom:row 3              materials.csv:6  0.00114  -
Sensor         G4_Si            bom:row 4              nist:G4_Si       2.33     2.33
Shim           TECAPEEKCF30     --assign Shim          materials.csv:3  1.38     no row
Pipe           Kapton           bom:row 5              materials.csv:4  1.42     1.42
Pipe_interior  WATER            --close-interior Pipe  materials.csv:5  1.00     -
Clip           TECAPEEKCF30     bom:row 6              materials.csv:3  1.38     1.38
Screw_M2       Steel304L        bom:row 7              materials.csv:7  7.90     12.63  <- 60 % apart
```

`BOM g/cm3` is the BOM's mass over the CAD volume. It is a check and never picks a material; a difference above 10 % is flagged.
A mass of 0 or an implied density outside 0.01 to 50 g/cm3 prints `-`. Below the table the report notes
materials with identical fractions, and defined materials next to a NIST material of the same makeup, which stay apart.

Without the `--assign`, the conversion stops before any geometry work and prints the line to add (exit code 4):

```text
ERROR: 1 part has no material:
  Shim  no BOM row. Add:  --assign '^Shim$=<MATERIAL>'
        or, if unnamed parts should be empty:  --materials-default G4_Galactic
```

The printed line is an escaped, anchored regex that can be pasted as it is, and parts sharing a name print it once. An `--assign` or a `--close-interior` that
matches no part is an error, so a typo cannot pass. An `--assign` aimed only at a generated solid also matches nothing.

BOM rows are matched by exact part number, then exact name, on the part and up its parents. Only then a part number found
inside the part's own name counts, the longest first, and the report says `(part number in name)`. Rows for one part that
disagree stop the conversion. A row with an empty material counts as no material.

## 4. Route B: no BOM

A table with the columns `part` and `material` takes the BOM's place, given to the same `--materials-csv`. Extra columns are ignored. A row names a part or a parent exactly; the BOM's
substring rule does not apply here. One `--materials-csv` holds a BOM or a parts table, not both; parts a BOM misses take
an `--assign`, and `--materials-init` writes a parts table from a BOM to fill in.

```csv
part,material
Frame,CARBONFIBERM46J
AirGap,Air
Sensor,G4_Si
Pipe,Kapton
Screw_M2,Steel304L
Clip,TECAPEEKCF30
Shim,TECAPEEKCF30
```

```bash
hepcad-convert model.step --materials-csv parts.csv --materials-defs materials.csv --close-interior Pipe=WATER
```

For a large model a few rules can be shorter. The first rule that matches the nearest name wins:

```bash
--assign '^Stave_.*Pipe=Kapton' --assign '^Clip[0-9]=TECAPEEKCF30'
```

## 5. Route C: someone arrives with a GDML

Definitions are recognised from the content: a full `<gdml>` document, a bare `<materials>` and the `<xml><materials>` wrapper.
A full GDML of the same model also says which volume has which material:

```bash
hepcad-convert card.step --materials-defs card_materials.xml --assign-from-gdml card.gdml
```

`--assign-from-gdml` does not read the file's `<materials>`; pass it as `--materials-defs` too if you want them. A name
that such a file assigns and nothing defines stops with that advice, because a geometry GDML often carries materials
that need repairs, and a bad definition stops even when no part uses it. This is the invented
card in `converter/tests/fixtures/materials/card/`, with its STEP written by `make_card_step.py`. Its first run stops with every problem:

```text
ERROR: card_materials.xml has problems:
  15 materials use lowercase <d> where GDML needs <D> (first: Thin_Film, line 28).
     Geant4 and ROOT both read these as vacuum.
  Socket_Body (line 79): fractions sum to 0.9900
  Coil_Covered (line 103): fractions sum to 0.9960
  Optic_Module (line 95): references Lens_mount; closest is Lens_Mount (case differs)
  Logic_Block (line 65): references Bond_Alloy, which is defined nowhere

Add --gdml-lenient to accept lowercase <d>, case-only differences in a reference and fractions off by up to 2%, with one warning each.
Bond_Alloy must be defined, for example in a table given with --materials-defs.
```

```bash
hepcad-convert card.step --gdml-lenient --materials-defs card_materials.xml --materials-defs card_extra.csv \
    --assign-from-gdml card.gdml
```

No leaf of that STEP matches its GDML volume, because the name sits on a parent:

```text
sampleCard / Base_Layer / Plain_Block

part            material       assigned by          defined by
Plain_Block     Laminate_Core  gdml:Base_Layer      card_materials.xml:11
Plain_Block001  Under_Fill     gdml:filter_bank_00  card_materials.xml:39
```

Two parents at the same distance that lead to different materials stop the conversion with their names, since a part
definition has one material.

The reader handles `<define>` (constants, quantities and variables in arithmetic expressions, evaluated without Python's `eval`),
isotopes (flattened to an element's mean A, with a note), `<D>`, `<T>`, `<P>`, `<MEE>` with units, `state`, and Geant4's address
suffix on names. A `<material>` with both `<atom>` and `<fraction>` stops, and so does a `<composite>` on a material or a multi-element name or alias.

| Mistake | Geant4 11.4 | ROOT 6.38 | Our reader |
|---|---|---|---|
| Lowercase `<d>` | Warning, density 1e-25 | Silent, density 0 | Error; under `--gdml-lenient` read as `<D>` with a warning |
| No density at all | Warning, density 1e-25 | Silent, density 0 | Error, unless another definition of that name has one |
| `<composite ref="G4_C">` | Fatal | Silent: C dropped | Read as element C, with a note |
| `<fraction ref="G4_Cu">` | Works | Silent: Cu dropped, X0 = 1e30 | Taken from the NIST dump |
| Undefined reference | Fatal | Silent: dropped | Error with the closest name; a case-only difference passes under `--gdml-lenient` |
| Fractions summing to 0.8 | Warning, loads | Silent: kept | Error beyond 1e-3; normalised with a warning under `--gdml-lenient`, up to 2 % |

The sum rule applies to tables and headers as well. Fractions are normalised at each level of a nested material.

## 6. Route D: an existing TGeo C++ file

```bash
hepcad-convert model.step --materials-csv parts.csv \
    --materials-defs MyMaterials.h:defineMyMaterials --medium default=2,10,-20,-0.01,-0.3,0.1,-0.8
```

The file is arbitrary C++ and it is executed: compile and run only a header you trust. The function runs in a separate process with its own `TGeoManager`, and its materials and media are read back. A missing file,
a missing function, a compile error and a crash each stop with a message. The report records the file's SHA-256. The header's A values are
kept as written, the material name is the key, and the medium name also works as a name. The medium in `geom.C` takes
the material's name. A NIST material that the header does not define needs `--medium default=...` to get parameters.
TGeo keeps no flag for what was set, so a temperature or pressure is carried only where it differs from TGeo's default (`STP_temperature` and `STP_pressure`, 273.15 K and about 1 atm). Nothing is filled in for a material that sets neither. The cost is that a header which states exactly the default value loses it: such a material carries no temperature or pressure, and Geant4 then uses its own default. To keep such a value, define that material in a GDML, which states `<T>` and `<P>` explicitly.
A part whose material the header does not parametrise gets a medium without parameters, as commanded, and the report says `medium_source: none`.

## 7. Route E and guesses

If every name is a `G4_*` name, no definitions are needed:

```bash
hepcad-convert model.step --materials-csv bom.csv --materials-default G4_Galactic
```

A name without a definition stops, with its closest NIST name. The closest name is only ever a message:

```text
ERROR: 5 material names have no definition:
  Air                         no such NIST material; closest is G4_AIR (not used unless named)
  CARBONFIBERM46J             no such NIST material; define it with --materials-defs
  Kapton                      no such NIST material; closest is G4_KAPTON (not used unless named)
  St. Steel EN 1.4306 (304L)  no such NIST material; closest is G4_STAINLESS-STEEL (not used unless named)
  TECAPEEKCF30                no such NIST material; define it with --materials-defs
```

`--allow-guessed-materials` brings the old matcher back, without the BOM density, and the report marks each result. The old matcher's
placeholder with equal fractions is not accepted as a guess, so a name it cannot place still stops. A family name
(section 15) is never guessed: it stops with its candidates.

## 8. Route F: the media sidecar

`--media-json` alone stays in the BOM matcher, as it was. In the explicit mode it is rank 3: its parts assign, its media define, and its
parameters come along.

## 9. Starting from nothing

```bash
hepcad-convert model.step --materials-init starter/ --materials-csv bom.csv
```

This reads the STEP and the inputs, converts nothing, and writes `starter/parts.csv` and `starter/materials.csv` with the gaps marked.
`--assign`, `--assign-from-gdml`, `--media-json`, the tables and `--materials-default` all count, and a name with a definition needs no line. `--close-interior` does not count, since no cavity is looked for.
The `suggestion` column of `materials.csv` names, where it can, the density the STEP file states for that name, the
entry of `--materials-library standard` that the name is, and the closest NIST name. The density is suggested only when
every part of that name states the same one, and the library entry only when `--materials-library` is not given.
Suggestions are never applied by themselves. The filled-in files go straight into `--materials-csv` and `--materials-defs`.

```text
name,density_g_cm3,composition,also_known_as,suggestion
Aluminum 6061,,,,density 2.7 from the STEP file?; AA6061 of --materials-library standard?; G4_ALUMINUM_OXIDE?
Generic,,,,
```

## 10. Medium parameters

`--medium NAME=ifield,fieldm,tmaxfd,stemax,deemax,epsil,stmin` (or eight values with `isvol` first) sets one material's
medium, and `--medium default=...` every other. The order is: `--medium NAME`, the source's own (header or sidecar), `--medium default`,
`--in-field`, else zeros as today. A `--medium` for an unknown name is an error. `materials_report.json` states the source per material.

## 11. What comes out

**`geom.C`** defines the materials by composition and has no `Default` medium.

```cpp
// CARBONFIBERM46J  [materials.csv:2]
TGeoMixture *mat_CARBONFIBERM46J = new TGeoMixture("CARBONFIBERM46J", 3, 1.48);
mat_CARBONFIBERM46J->DefineElement(0, 12.01073638, 6., 0.89335);
...
mat_CARBONFIBERM46J->SetRadLen(-28.59157..., -52.46366...);
TGeoMedium *med_CARBONFIBERM46J = new TGeoMedium("CARBONFIBERM46J", 2, mat_CARBONFIBERM46J, mediumParams2);
```

The negative `SetRadLen` is what makes a TGeo scan agree with Geant4: ROOT takes a negative value as given, and otherwise applies a
single-element formula to the mixture's average A and Z, up to 1.2 % off. X0 and lambda are mass-weighted sums over the single-element
entries of the NIST dump, `1/(X0 rho) = sum w_i / (X0_i rho_i)`. On the demo stave they agree with Geant4 within 3e-6, lambda
as well. A NIST material keeps its own numbers. The BOM matcher keeps writing its positive `SetRadLen`.

**`materials.gdml`** is written next to `scene.json`: every element spelled out, no `G4_*` reference, every name prefixed `CAD_`. Geant4's and
ROOT's readers load it inside a full GDML. `<atom>` always has `unit`, and it carries `<T>`, `<P>` and `state` where an input states them. It holds
one A per element; if materials disagree on it by more than 1e-3 the report warns, and `geom.C` and `scene.json` keep each material's own.

**`scene.json`** gained these fields in version 1; version 2 adds the converter record. Each material gains `compact_name`, `origin`, and where an input states them `state`, `temperature_K`, `pressure_Pa`, and `medium` and
`medium_source`; each solid gains `material_source`. Old manifests still load.

**State, temperature, pressure.** These travel only where an input states them: into `geom.C`, `materials.gdml`, `scene.json` and `makeMedium`. Nothing fills them in. From a TGeo C++ file a value equal to TGeo's default cannot be told from no value and is not carried (section 6).

**`<MEE>`.** The library has no mean excitation energy of its own: a composition and a density define a material, and Geant4 computes the value. A `<MEE>` stated in an input GDML is copied to
`materials.gdml`. `geom.C` and `scene.json` do not carry it, and the report names each such material in one line.

**`G4_*` names** pass through by composition, as on `main`. `geom.C`, `materials.gdml` and `scene.json` write the dump's composition, density, X0 and lambda, under the name `G4_WATER` or `CAD_G4_WATER`, and
`scene.json` keeps `nist` with the name. A `G4_*` name is never remapped; only a table row that says so changes its meaning. By-name construction through `G4NistManager` belongs to the planned direct Geant4 builder.

**DD4hep.** Include DD4hep's `elements.xml` first, or `TGeoMixture::AddElement` stops with `Cannot add element having Z=18`:

```xml
<includes>
  <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/elements.xml"/>
  <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/materials.xml"/>
  <gdmlFile ref="out/materials.gdml"/>
</includes>
<detector id="1" name="Demo" type="HEPCAD_Import">
  <scene file="out/scene.json" materials="compact"/>
</detector>
```

`materials="compact"` finds each material under its `CAD_` name, compares density and mass fractions with the manifest and refuses a
difference. A `<material cad=...>` line still wins. The material then takes X0 and lambda from the manifest, and nothing else. DD4hep's compact reader ignores `<MEE>` and `state`,
so these do not reach a compact material. Without the compact material the import stops, unless
`unmapped="manifest"` asks for it to be built from the manifest. The `CAD_` prefix is there because DD4hep silently keeps the
first definition of a name: our `Air` and `Kapton` would otherwise become DD4hep's.

**Medium parameters in DD4hep.** A compact material gets no TGeo tracking parameters. Geant4 does not use them either.

## 12. Compatibility

Without an option of the explicit mode `read_bom_csv`, `build_volume_to_material_map`, `resolve_bom_material`, `emit_materials_cpp` and `material_record` run as before. The gate is that the SHA-256 of
`geom.C` and of `scene.json` of two detector models is the same as before the explicit mode, converted into the same output folder, plus an offline golden of `emit_materials_cpp` in
`converter/tests/test_materials_legacy.py`. The converter record in `scene.json` is left out of that comparison, because it
names the converter's own sources and every option: it lost `materials_parts` when that option was merged into
`--materials-csv`.

Option abbreviations stay on. `--materials`, which `main` accepted as an abbreviation of `--materials-csv`, is kept as a hidden
alias. Nine shorter prefixes that `main` accepted now match an option of the explicit mode as well and stop as ambiguous: `--mate` up to
`--material` and `--materials-` (for `--materials-csv`), `--med` and `--medi` (for `--media-json`) and `--g` (for `--g4-nist-json`).
Spell these options out.

## 13. Decisions recorded here

- Only an option of the explicit mode selects it, and no input file is read to decide it.
- A `--close-interior` matches the part's own name in both modes. One that matches nothing is an error in the explicit mode; the BOM matcher is unchanged.
- The BOM's substring rule looks at the part's own name only, because a parent's name would capture whole assemblies, and it applies to BOM rows only.
- A definition with no composition, or a bad line in any `--materials-defs` file, stops even when no part uses it.
- `--gdml-lenient` also applies to the fraction sums of tables and headers.
- A sidecar medium with density 0 is skipped with a note, and a part naming one stops as a name without definition.
- A `--materials-csv` with no BOM rows is read as a parts table, and stops if it is not one. In the BOM matcher a parts table stops.
- Element names in `materials.gdml` carry the `CAD_` prefix too. This keeps our A in DD4hep; `elements.xml` is still needed first.

## 14. The names the STEP file states

```bash
hepcad-convert brackets.step --output-folder out --materials-from-step
```

A STEP file can state a material name and a density for each part, as `material property` definitions that OCCT reads
into XCAF. Inventor and OCCT's own writer both write them so. `--materials-from-step` gives each part that name, exactly as
written, as a first guess. A part takes the material on its own label, else the one on the label of one of its solids,
where OCCT's reader puts the part's material when the part has several bodies; every body of the part takes it. When
the part's label states none and its solids state different materials, a body takes the one on its own solid's label,
and a body without one takes none and is named in a warning. Nothing reads a composition from the name.

The density is carried in g/cm3 where the file states it in grams per cubic metre, centimetre or millimetre. OCCT
ignores a prefix on the gram, so a file in kilograms per cubic metre would come out a thousand times too light; for
such a file no density is carried, with a warning.

In the BOM matcher a BOM row ranks above the STEP name. A STEP name becomes a material without composition, as an
unresolved BOM name does: `geom.C` writes `TGeoMaterial("Aluminum 6061", 0., 0., 2.7)` with a `FIXME`, and
`scene.json` writes

```json
{"name": "Aluminum 6061", "resolved": false, "nist": null, "density_g_cm3": 2.7, "radlen_cm": null,
 "intlen_cm": null, "note": "Name and density as the STEP file states them; no composition.",
 "cad_material": "Aluminum 6061", "origin": "step"}
```

Where parts of one name state different densities, the material's density is `null`, with a warning. A STEP name
that is also a BOM material takes the BOM's meaning, with a warning. Each solid whose file states a
material gets `cad_material` and `cad_density_g_cm3` as stated, also when another source gave it its material, and a
solid that took the STEP name gets `material_source: "step"`. A part that states nothing keeps `Default`.
`--materials-from-step` with `--media-json` needs the explicit mode.

**The report.** The conversion prints every STEP name with its density and parts, and writes the same in
`step_materials.json`. It flags `Generic`, Inventor's placeholder at 1 g/cm3, which says nothing about the material,
and every part that states none, before any other source gives them a material:

```text
STEP materials: 4 of 5 parts (5 solids) state one of 4 names; "Generic" on 1, nothing on 1

material               g/cm3  parts  part names
Aluminum 6061          2.70   1      baseplate
Generic                1.00   1      shaft  <- Generic: Inventor's placeholder at 1 g/cm3, not a material
Stainless Steel, 440C  7.75   1      screw
Steel                  7.85   1      angle
(none)                 -      1      hex-nut  <- no material
```

A name whose parts state different densities shows them all. A part is counted once however many bodies it has, and a
part of which one body states a material and another none is counted under both; the generated `_interior` solids are
left out.

In the explicit mode the STEP name is rank 6 of section 2, on the part itself. Every source above it overrides it, so a
GDML map refines the first guess: `--materials-defs map.gdml --assign-from-gdml map.gdml` gives the volumes it names
their materials, and the report shows what each overrode:

```text
part       material               assigned by  defined by          g/cm3  BOM g/cm3
baseplate  Aluminum 6061          step         step_defs.csv:2     2.70   -
shaft      Shaft_Steel            gdml:shaft   step_map.gdml:4     7.90   -  (overrides step = Generic)
```

A STEP name still needs a definition, from a table, a GDML or a header, as any name does; one without stops and says that
it is the STEP file's name. A part that states nothing is reported as `nothing names it, and the STEP file states
none`. `--materials-init` takes the STEP names into the starter `parts.csv`, and their densities into the suggestions
of `materials.csv` (section 9).

**The STEP density against the definition's.** In the explicit mode the report compares the density the STEP file states
for a part with the density of the material the part gets, whichever source gave it. A difference of more than 2 % is a
warning, never an error, and the row says `<- STEP 7.75, 3.1 % apart`; `materials_report.json` gives
`step_density_g_cm3` per part, and `step_density_apart_percent` where it is beyond 2 % (else null). The same warning
for several bodies of one part is given once. `Generic` is not compared, since its 1 g/cm3 is a
placeholder. 2 % is below the difference between neighbouring alloys, such as 6061 and 7075 (4 %) or 304 and 440C, so a
part given the wrong alloy shows, while the spread of datasheet values for one alloy mostly stays below it:

```text
WARNING: screw: the STEP file states 7.75 g/cm3 for Stainless Steel, 440C, 3.1 % from AISI304 at 8 g/cm3
```

**The compact.** A `<material cad="Stainless Steel, 440C" name="Steel235"/>` line maps a STEP name as it maps any CAD
name, and a compact name that DD4hep does not know stops the import. In the BOM matcher, without such a line a STEP material,
having no composition, stops the import with `unmapped="manifest"` as well, since the manifest cannot build it.

## 15. The standard library

```bash
hepcad-convert brackets.step --output-folder out --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304'
```

`--materials-library standard` defines 29 engineering materials, from `converter/hepcad/data/materials_library/standard.gdml`:
aluminium alloys 6061, 6082, 7075, 5083 and AlBeMet 162; stainless steels 304, 304L, 316L and 440C, structural steel S235JR;
OFE copper, CuCrZr and the brass CW614N; Ti-6Al-4V and titanium grade 2; tungsten and a tungsten heavy alloy; beryllium;
Inconel 718 and Invar 36; Kapton, PEEK, PTFE, an epoxy resin, G10, FR4 and a carbon fibre composite; air and water. Each
entry is the nominal composition of the standard it names, in a comment above it with its source: the midpoint of each
range the standard gives, with elements that have only a maximum left out and the base element taking the balance. This
is a documented physics choice, and a given part may differ from it; the report says which part got which entry.

`standard_aliases.csv` next to it maps the usual CAD spellings to the entries, for example `Aluminum 6061`, `AL6061-T6` and
`EN AW-6061` to `AA6061`, or `Stainless Steel, 304` to `AISI304`. The match, and that of the entries' own names, ignores
case, spaces, hyphens and underscores, so `aluminum_6061` is `Aluminum 6061` and `aa-6061` is `AA6061`. A name
spelled exactly as one of yours or one of the library's means that. Any other spelling matches your names first, and a
note says where the library has one of your names in another spelling. References inside your own tables are not
folded, so spell them as the names they refer to. There is no other fuzzy matching, and a
spelling that is not in the list stops as any name without definition. `Generic`, `G4_*` names and names that do not say
which alloy is meant, such as `Steel` or `Aluminum`, are never mapped. Such a family name still stops, and the error lists
the entries and `G4_*` names of its family from `standard_families.csv`, with or without `--materials-library`; the
choice stays yours. Family names match as the aliases do, so `Stainless_Steel` and `stainless-steel` are the family
`Stainless Steel`.

The library ranks below every definition of your own. A `--materials-defs` entry of the same name overrides the library's,
and so does an `also_known_as` of the same spelling; the report notes both. Which part gets which name is not changed by
the library: `--assign` and the other sources of section 2 decide that, and an `--assign` to an entry name such as
`S235JR` is the way to give a part an entry. The report shows the entry under `material`, `library standard` under
`defined by`, and a note for each CAD spelling it mapped. A composition of your own may name an entry, as in
`MyMix,1.5,Epoxy_DGEBA:0.5 G4_Si:0.5,`, and the report notes that too:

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

**Validation.** `make_standard.py`, next to the library, holds the recipe of each entry and writes both `standard.gdml`
and `standard_reference.csv`; edit the recipes and rerun it, never the GDML by hand. The reference values are computed from
the recipes, not from the GDML. Nine entries that are a Geant4 NIST material in composition (air, water, Kapton, PTFE, OFE
copper, tungsten, beryllium, titanium grade 2, S235JR as iron) take that material's X0 and lambda_I per g/cm2, within 0.1 %.
For the others X0 is the PDG mixture rule `1/X0 = sum w_i/X0_i` over the PDG element values in `pdg_elements.csv`, within
0.2 %, since Geant4's element X0 agree with PDG's within 0.05 %. Their lambda_I is the same rule over Geant4's own element
values, within 0.1 %. Geant4's interaction-length model differs from PDG's tables by element, from -33 % for hydrogen to
+3.8 % for lead, so a PDG lambda_I would test the model rather than the entry. Every build must give the density of the
entry's source within 1e-6.

The tests then catch an entry that is built otherwise than its recipe says: `test_materials_library` for the converter's
own values and for ROOT reading the `geom.C` block, and the ctest `geant4.MaterialsLibrary` for Geant4 reading
`standard.gdml`. They do not check that a recipe matches its standard; that is the review of the comments in the GDML.
In ROOT the check passes the values through, because ROOT keeps a negative `SetRadLen` as given. ROOT's own GDML reader,
`TGeoManager::Import("standard.gdml")`, computes X0 by its own formula instead, up to 2.3 % lower (beryllium) and about 1 %
lower for water and the light composites; use the converter's `geom.C` or `materials.gdml` through Geant4 for these values.
