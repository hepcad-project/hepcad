# Material tutorials

These pages show, step by step, how the parts of a CAD model get their materials when `hepcad-convert` turns it into
a geometry. They all use the bracket assembly that `examples/models/make_brackets.py` writes, so you need no model of
your own. `docs/MATERIALS.md` is the reference behind them.

1. [What the converter reads from STEP, and how to read the report](1-step-and-report.md)
2. [Your own compositions through a GDML file](2-gdml.md)
3. [The standard library, and overriding single parts](3-library.md)
4. [The compact route: mapping CAD names to DD4hep materials](4-compact.md)
5. [Checking the result: a material-budget scan and the density and X0 comparison](5-checking.md)

[Common mistakes](mistakes.md) lists what you see when something goes wrong.

## What you need

Set `HEPCAD` to your clone of the library, and run each page in an empty folder of your own:

```bash
export HEPCAD=/path/to/your/clone
mkdir brackets-tutorial && cd brackets-tutorial
```

Pages 1 to 3 need only the converter, `hepcad-convert`, which needs ROOT, pythonOCC and the library's TGeo part
(see the README at the top of the clone). In ALICE's stack on CVMFS these are all in one environment. In Key4hep's
stack pythonOCC is missing, so the converter runs in its own environment, `scripts/env-converter.sh`. To run it from
the clone, put its folder on your path:

```bash
export PATH=$HEPCAD/converter:$PATH
```

Pages 4 and 5 also need ROOT with the library loaded, and page 4 and the compact example of the mistakes page need
DD4hep with `DD4hepINSTALL` set. These pages say "in the run-time environment" where a command needs it. In Key4hep's
stack, with the library built in `build/` next to the clone, that is
`source $HEPCAD/scripts/env.sh`. ALICE's stack on CVMFS has no DD4hep: build one, source its `thisdd4hep.sh`, and
build the library against it. With the library installed at `PREFIX`, put `PREFIX/lib64` (or `PREFIX/lib`) on
`LD_LIBRARY_PATH`, `PREFIX/include` on `ROOT_INCLUDE_PATH` and `PREFIX/python` on `PYTHONPATH`, in either stack.

## How the pages are tested

`run_tutorials.py` in this folder runs every `bash` block of every page in a new folder and checks that the output
shown after it still comes out. The converter's test suite runs the converter steps (`tests/test_tutorials.py`); the
steps that need the run-time environment run with two environment files:

```bash
docs/tutorials/materials/run_tutorials.py --work /tmp/tutorials-1 \
    --convert-env my-converter-env.sh --runtime-env my-runtime-env.sh
```
