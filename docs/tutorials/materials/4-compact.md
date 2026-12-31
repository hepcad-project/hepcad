# 4. The compact route: mapping CAD names to DD4hep materials

This page places the converted bracket in a DD4hep compact file and gives its parts materials that DD4hep already
has. A detector's own model can work this way: the CAD names stay as the designers wrote them, and the compact file says
which of the experiment's own materials each name stands for. The conversion needs the converter, and loading the
compact file needs the run-time environment with DD4hep (see [the README](README.md)).

## The names

Convert with the names the STEP file states. They need no meaning here, because the compact file gives it:

```bash
python3 $HEPCAD/examples/models/make_brackets.py brackets.step
hepcad-convert brackets.step --output-folder names --mesh --materials-from-step
```

```text
Materials: BOM matcher; give --materials-defs or --materials-default for the explicit mode (docs/MATERIALS.md)
...
Aluminum 6061          2.70   1      baseplate
Generic                1.00   1      shaft  <- Generic: Inventor's placeholder at 1 g/cm3, not a material
Stainless Steel, 440C  7.75   1      screw
Steel                  7.85   1      angle
(none)                 -      1      hex-nut  <- no material
```

The nut has no name, so it carries the BOM matcher's `Default`.

## The compact file

The detector type `HEPCAD_Import` reads the converted folder. Each `<material cad="..." name="..."/>` line maps one
CAD name to a material of the compact, here those of DD4hep's own `materials.xml` and `elements.xml`:

```bash
cat > brackets.xml <<'EOF'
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
      <material cad="Generic" name="Iron"/>
      <material cad="Default" name="Iron"/>
    </detector>
  </detectors>
</lccdd>
EOF
```

`list_materials.py` in this folder loads a compact file with DD4hep and prints the material of each volume. In the
run-time environment:

```bash runtime
python3 $HEPCAD/docs/tutorials/materials/list_materials.py brackets.xml
```

```text
volume       material        g/cm3   X0 cm
angle        Steel235        7.850   1.765
baseplate    Aluminum        2.699   8.896
hex-nut      Iron            7.874   1.757
screw        Steel235        7.850   1.765
shaft        Iron            7.874   1.757
```

Which compact material a CAD name stands for is a physics choice, and it belongs to whoever owns the model. Aluminium
6061 is 98 % aluminium, so pure `Aluminum` is close; the shaft and the nut are a guess here. A CAD name without a line
stops the import, and the [common mistakes](mistakes.md) show what that looks like.

## Bringing your own compositions

When the converter knows the compositions, as in pages 2 and 3, it writes them to `materials.gdml` with the prefix
`CAD_`. The compact file includes that file, and `materials="compact"` takes each part's material from it:

```bash
hepcad-convert brackets.step --output-folder library --mesh --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304'
cat > library.xml <<'EOF'
<lccdd>
  <info name="brackets" title="The bracket assembly"/>
  <includes>
    <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/elements.xml"/>
    <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/materials.xml"/>
    <gdmlFile ref="library/materials.gdml"/>
  </includes>
  <define>
    <constant name="world_x" value="1*m"/>
    <constant name="world_y" value="1*m"/>
    <constant name="world_z" value="1*m"/>
  </define>
  <detectors>
    <detector id="1" name="Brackets" type="HEPCAD_Import">
      <scene file="library/scene.json" materials="compact"/>
    </detector>
  </detectors>
</lccdd>
EOF
```

```bash runtime
python3 $HEPCAD/docs/tutorials/materials/list_materials.py library.xml
```

```text
volume       material        g/cm3   X0 cm
angle        CAD_S235JR      7.850   1.763
baseplate    CAD_AA6061      2.700   8.860
hex-nut      CAD_AISI304     8.000   1.739
screw        CAD_AISI440C    7.750   1.822
shaft        CAD_AISI316L    8.000   1.715
```

`elements.xml` must come first, because the materials are built from its elements. The prefix keeps our `Air` or
`Kapton` apart from DD4hep's materials of the same name, since DD4hep silently keeps the first definition of a name.
The import compares each material's density and mass fractions with the converted folder and refuses a difference,
so an edited `materials.gdml` cannot go unnoticed. A `<material cad=...>` line still wins over `materials="compact"`
for its name.
