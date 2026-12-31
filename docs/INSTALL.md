# Installing HEPCad

HEPCad is built with CMake 3.20 or newer (3.22 with Key4hep's Geant4, which loads Qt's package) and a C++20
compiler; `CMAKE_CXX_STANDARD` (20) must match the ROOT build. It needs ROOT and nlohmann_json; Boost.Test for the
tests; Geant4 for the Geant4 solids; DD4hep for the `HEPCAD_Import` plugin and `hepcad_ddsim`; Gaudi and k4FWCore for
the Gaudi plugins. The converter needs, at run time, Python
3.10 or newer with numpy, pythonOCC (with its OCCT) and ROOT's Python bindings. `docs/QUICKSTART.md` builds it
step by step in Key4hep's and in ALICE's stack.

## With CMake

```bash
cmake -S hepcad -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=<prefix>
cmake --build build -j 8 && cmake --install build
```

| option | default | what it does |
|---|---|---|
| `HEPCAD_BUILD_GEANT4` | `ON` | the Geant4 solids, `HEPCad::G4` |
| `HEPCAD_BUILD_DD4HEP` | `ON` | the `HEPCAD_Import` plugin, its DDG4 converter and `hepcad_ddsim`, `HEPCad::DD4hep`; only with Geant4 |
| `HEPCAD_BUILD_GAUDI` | `OFF` | the same for k4SimGeant4, as Gaudi plugins; only with DD4hep |
| `HEPCAD_BUILD_HYBRID` | `OFF` | the prototype of the hybrid surface solid in `examples/hybrid`, with its tests and benchmarks |
| `HEPCAD_INSTALL_CONVERTER` | `OFF` | installs `hepcad-convert` and `hepcad-export` into `<prefix>/bin` and `<prefix>/python` |
| `HEPCAD_WITH_EMBREE` | `OFF` | the experimental Embree backend of the mesh, found with `find_package(embree 4)`; `-DHEPCAD_EMBREE_SOURCE=bundled` downloads and builds it instead, for development |
| `HEPCAD_FP_CONTRACT_OFF` | `ON` | builds HEPCad's libraries, tools and tests with `-ffp-contract=off` |
| `BUILD_TESTING` | `ON` | the tests, which need Boost.Test and are left out without it |

`-DHEPCAD_BUILD_GEANT4=OFF -DHEPCAD_BUILD_DD4HEP=OFF -DHEPCAD_INSTALL_CONVERTER=ON` installs the converter with the
TGeo library it needs and nothing of Geant4 or DD4hep. `ctest` in the build folder runs the tests; some need models
that are not public, and skip without them.

A CMake project uses an installation with `find_package(HEPCad COMPONENTS TGeo DD4hep)` and links `HEPCad::TGeo`,
`HEPCad::G4` or `HEPCad::DD4hep`; the components are `Core`, `TGeo`, `G4`, `DD4hep` and `Gaudi`, and `Gaudi` only
checks that the Gaudi plugins are installed, since Gaudi finds them at run time. The vendored bvh is
installed as `include/hepcad/third_party/bvh/v2/` and included by that path, so ROOT's copy can be on the include
path too. The version of the library, its headers and the converter is in `converter/hepcad/VERSION`; the top-level
`VERSION` is a link to it.

## The run-time environment

An installation needs four variables, also when its build folder is gone because it was moved, relocated or built
elsewhere:

- `LD_LIBRARY_PATH` starts with `<prefix>/lib64` (or `<prefix>/lib`), where ROOT finds the rootmap and DD4hep the
  `.components` file.
- `ROOT_INCLUDE_PATH` starts with `<prefix>/include`, since the dictionary names the headers; without it, reading a
  file that holds HEPCad's shapes prints cling errors.
- `PYTHONPATH` holds `<prefix>/python`, from which `ddsim` imports `hepcad_ddsim`.
- `HEPCAD_ROOT=<prefix>`.

`HEPCAD_ROOT` gives `geom.C` the headers, and a converter installed apart from the library, by pip or alone, the TGeo
library. The installed libraries carry an RPATH to the libraries they link, such as Geant4's, so no other folder is
needed. A stack that relocates its installs and puts every library on `LD_LIBRARY_PATH`, such as aliBuild's, passes
`-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=OFF`, which leaves that RPATH out. A package recipe sets these variables, for
example `prepend-path ROOT_INCLUDE_PATH $PKG_ROOT/include` and `prepend-path PYTHONPATH $PKG_ROOT/python` in alidist's
modulefile, and `env.prepend_path("ROOT_INCLUDE_PATH", self.prefix.include)` in Spack's `setup_run_environment`.

In DDG4, as `ddsim` and k4SimGeant4 run it, `HEPCAD_G4_MESH=adapter` and `HEPCAD_G4_EXACT=adapter` route meshes or exact
solids through `G4CADShapeAdapter`, a Geant4 solid over the TGeo shape, instead of the native solids, for comparison.

`scripts/install-test.sh <prefix> <new work folder> <converted pipe> [folder to mask ...]` tests a moved copy of an
installation: the project `test/install` builds against it and runs, plain ROOT reads a file with HEPCad's shapes, and
`ddsim` simulates one event through the installed plugin. `examples/pipe/convert.sh <folder>` makes the converted pipe,
of which the test takes `<folder>/closed`. It masks the source tree, the installation and the folders given, so that a
missing variable shows; give the build folder too when it lies outside the source tree. Masking needs root or
unprivileged user namespaces, and `HEPCAD_INSTALL_TEST_NO_MASK=1` runs it without.

The converter writes, with `--hybrid-mesh`, the per-face meshes of the hybrid solids, `hybridmesh_*.bin`; the
runtime's `hepcad-hybrid-prepare <folder>` makes the hybrid solids from them, which `HEPCAD_Import` then uses.

## With aliBuild

Recipes `hepcad` and `hepcad-convert` for alidist, ALICE's recipe collection, are on their way. They build the
runtime (without DD4hep and Embree) and the converter on top of ALICE's ROOT, Geant4 and pythonOCC, and their
modulefiles set `HEPCAD_ROOT`, `ROOT_INCLUDE_PATH` and `PYTHONPATH`. Once they are in alidist:

```bash
aliBuild build hepcad-convert --defaults o2
alienv enter hepcad-convert/latest
```

and once ALICE's CVMFS has the packages, `alienv enter hepcad-convert/<version>` from `/cvmfs/alice.cern.ch` needs no
build. `scripts/env-converter.sh` loads the same packages in a script; `ALIBUILD_WORK_DIR` names the aliBuild work
folder and `HEPCAD_CONVERTER_PACKAGES` the packages.

## The converter with pip

The converter is the Python package `hepcad-convert` in `converter/`, with the commands `hepcad-convert` and
`hepcad-export`. pip installs it, but not pythonOCC or ROOT, which come from the environment. In an environment of
your own, such as a venv or a conda environment, `pip install ./hepcad/converter` is enough. In a stack on CVMFS,
which is read-only, install it under a prefix of yours:

```bash
pip install --prefix $PWD/convert ./hepcad/converter
export PATH=$PWD/convert/bin:$PATH PYTHONPATH=$PWD/convert/lib/python3.10/site-packages:$PYTHONPATH
export HEPCAD_ROOT=<a HEPCad installation built against the same ROOT>
```

with the Python version of the stack in place of `3.10`, which is that of ALICE's stack (Key4hep 2026-04-08 has 3.13).

It loads the TGeo library of a HEPCad installation: the prefix it is installed in, if that holds the library, else
`$HEPCAD_ROOT`, else one whose package config is on `$CMAKE_PREFIX_PATH`. That installation must be built against the
same ROOT. `converter/` alone builds an sdist or a wheel, since the version file is inside it, and `cmake -S converter`
installs the converter alone, as the `hepcad-convert` recipe does.

## Floating point

The libraries and tools that CMake builds for HEPCad use `-ffp-contract=off`, so that their answers do not depend on
the host's fused multiply-add. They are linked with `-Bsymbolic-functions`, so they call only their own copies of the
header code, and a user's flags do not change their answers. The flag is not passed on to users: a project that calls
the header-only kernels of `HEPCad::Core` itself, and wants their answers bit for bit as HEPCad's, compiles those
calls with `-ffp-contract=off` too.
