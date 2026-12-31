# 5. Checking the result: a material-budget scan and the density and X0 comparison

This page checks that the converted bracket holds the materials you meant. It walks one straight line through the
geometry with `hepcad::scanRay`, which gives the length in each part and material and the sum of x/X0, and it
compares the density and radiation length X0 of each material with the library's reference values. The conversion
needs the converter, and the scan the run-time environment with ROOT and the library (see [the README](README.md)).

## The conversion

The scan wants the geometry as exact as the converter can make it: `--csg auto` writes a part as ROOT's own shapes
where they describe it within the model's tolerance, `--exact-surfaces auto` the others with their exact surfaces,
and `--mesh` triangulates what is left. The materials are those of [page 3](3-library.md):

```bash
python3 $HEPCAD/examples/models/make_brackets.py brackets.step
hepcad-convert brackets.step --output-folder brackets --csg auto --exact-surfaces auto --mesh \
    --materials-from-step --materials-library standard \
    --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304'
```

```text
tiers: CSG 3, exact surfaces 2, tessellated 0 (of 5 leaf solids)
```

## The scan

`scan.C` in this folder loads the converted folder with `hepcad::loadScene`, which builds each material from the
composition, density, X0 and lambda in `scene.json`. It walks a ray from 2 cm below the base plate up the z axis for
10 cm, and prints each stretch and the sums. The ray at x = 6 cm, y = 6 cm, in cm as ROOT counts, passes next to the
shank of the first screw: through its nut, the plate, the angle and the screw head. In the run-time environment:

```bash runtime
root -l -b -q "$HEPCAD/docs/tutorials/materials/scan.C(\"brackets\", 6., 6.)"
```

```text
placement                      material        cm
world_1                        Vacuum       1.350
hex-nut_4                      AISI304      0.650
baseplate_1                    AA6061       1.200
angle_2                        S235JR       0.800
screw_3                        AISI440C     0.550
world_1                        Vacuum       5.450
...
total x/X0 1.2650, x/lambda 0.1490
```

Each length is a thickness you can check against the model: the nut is 6.5 mm high, the plate 12 mm thick, the
angle's base 8 mm and the screw head 5.5 mm. The total is the sum of each length over the X0 of its material,
0.650/1.739 + 1.200/8.860 + 0.800/1.763 + 0.550/1.822. A part with the wrong material shows here as a wrong share of
x/X0, and a part without a composition adds nothing (see the [common mistakes](mistakes.md)).

## The density and X0 comparison

Given `standard_reference.csv`, the same macro compares each library material in the geometry with the reference
density and X0. The X0 in the geometry is the converter's, which `loadScene` carries through, not one that ROOT
computes. X0 is compared in g/cm2, which does not depend on the density:

```bash runtime
root -l -b -q "$HEPCAD/docs/tutorials/materials/scan.C(\"brackets\", 6., 6., \"$HEPCAD/converter/hepcad/data/materials_library/standard_reference.csv\")"
```

```text
material     g/cm3     ref  X0 g/cm2       ref    X0 %
AA6061       2.700   2.700    23.921    23.920   +0.01
S235JR       7.850   7.850    13.839    13.838   +0.00
AISI440C     7.750   7.750    14.119    14.119   -0.00
AISI304      8.000   8.000    13.911    13.912   -0.00
AISI316L     8.000   8.000    13.719    13.720   -0.00
```

The references come from Geant4's NIST values or from the mixture rule over the PDG's element values, with a
tolerance per entry of 0.1 % or 0.2 %. The library's own tests compare every entry with them, in the converter and
in Geant4. This comparison checks the last step, that the geometry you load holds what the converter wrote. For
materials of your own, compare in the same way with a datasheet or the PDG's tables
(https://pdg.lbl.gov/2024/AtomicNuclearProperties/).
