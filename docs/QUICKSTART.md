# Quickstart

This page converts the example bracket assembly from STEP and loads it in ROOT, in DD4hep, and in Geant4 through
`ddsim`. It runs on EL9 (x86_64) with the software stacks on CVMFS: Key4hep's stack or ALICE's stack. Each stack needs one build of
HEPCad. Every command below runs in one empty folder of your own, in every shell. Clone once; each new shell runs
`export HEPCAD=$PWD/hepcad` again, and sets up its stack.

```bash
git clone https://github.com/hepcad-project/hepcad.git
export HEPCAD=$PWD/hepcad
```

## 1. Build HEPCad

### In Key4hep's stack

Key4hep has ROOT, Geant4 and DD4hep, but no pythonOCC, so the converter runs in ALICE's stack (next section), in a
second shell. The run time, in a first shell:

```bash
source /cvmfs/sw.hsf.org/key4hep/setup.sh -r 2026-04-08
cmake -S $HEPCAD -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$PWD/install
cmake --build build -j 8 && cmake --install build
```

The converter, in a second shell in the same folder: run `export HEPCAD=$PWD/hepcad`, set up ALICE's stack as
below, then build the converter and the TGeo part only.

```bash
cmake -S $HEPCAD -B build-convert -DCMAKE_BUILD_TYPE=Release -DHEPCAD_BUILD_GEANT4=OFF -DHEPCAD_BUILD_DD4HEP=OFF \
  -DHEPCAD_INSTALL_CONVERTER=ON -DCMAKE_INSTALL_PREFIX=$PWD/install-convert
cmake --build build-convert -j 8 && cmake --install build-convert
```

### In ALICE's stack

ALICE's stack has ROOT, Geant4 and pythonOCC, so one shell does everything. Set it up:

```bash
eval "$(/cvmfs/alice.cern.ch/bin/alienv printenv ROOT/v6-36-10-alice4-9,GEANT4/v11.3.0-1,pythonOCC/v7.9.3-4,CMake/v4.2.3-3)"
# Geant4's CMake config looks for zlib and Xerces-C, whose ALICE modules set no CMake hint
P=/cvmfs/alice.cern.ch/el9-x86_64/Packages
export CMAKE_PREFIX_PATH=$P/zlib/v1.3.1-1:$P/xercesc/Xerces-C_3_2_5-14${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}
```

It has no DD4hep, so build one (about 15 minutes):

```bash
git clone --branch v01-36 --depth 1 https://github.com/AIDASoft/DD4hep.git
cmake -S DD4hep -B build-dd4hep -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=20 -DDD4HEP_USE_GEANT4=ON \
  -DDD4HEP_USE_XERCESC=OFF -DDD4HEP_USE_LCIO=OFF -DDD4HEP_USE_EDM4HEP=OFF -DDD4HEP_USE_HEPMC3=OFF -DDD4HEP_USE_TBB=OFF \
  -DBUILD_TESTING=OFF -DDD4HEP_BUILD_PACKAGES="DDRec DDDetectors DDCond DDAlign DDG4" -DCMAKE_INSTALL_PREFIX=$PWD/dd4hep
cmake --build build-dd4hep -j 8 && cmake --install build-dd4hep
source dd4hep/bin/thisdd4hep.sh
```

Then HEPCad, with the converter:

```bash
cmake -S $HEPCAD -B build -DCMAKE_BUILD_TYPE=Release -DHEPCAD_INSTALL_CONVERTER=ON -DCMAKE_INSTALL_PREFIX=$PWD/install
cmake --build build -j 8 && cmake --install build
```

## 2. Set the paths

An installation needs these paths at run time: ROOT finds HEPCad's library and dictionary on `LD_LIBRARY_PATH` and
its headers on `ROOT_INCLUDE_PATH`, `geom.C` takes the headers from `HEPCAD_ROOT`, and `ddsim` imports
`hepcad_ddsim` from `PYTHONPATH`. In each shell, set `PREFIX` to the installation of that shell:

```bash
PREFIX=$PWD/install            # in Key4hep's converter shell: PREFIX=$PWD/install-convert
export HEPCAD_ROOT=$PREFIX PATH=$PREFIX/bin:$PATH
export LD_LIBRARY_PATH=$PREFIX/lib64:$LD_LIBRARY_PATH ROOT_INCLUDE_PATH=$PREFIX/include:$ROOT_INCLUDE_PATH
export PYTHONPATH=$PREFIX/python:$PYTHONPATH
```

Some systems install into `lib` instead of `lib64`; use the folder your installation has.

## 3. Convert

In the shell with the converter, write the bracket assembly as STEP and convert it. Each part becomes ROOT's own
shapes where they describe it, an exact solid over its CAD surfaces where they do not, and a mesh where neither
works. The materials come from the names in the STEP file and the converter's standard library. Three parts need
`--assign`: the hex nut states no material, the angle states `Steel`, which is a family rather than one material,
and the shaft states `Generic`.

```bash
python3 $HEPCAD/examples/models/make_brackets.py brackets.step
hepcad-convert brackets.step --output-folder brackets --mesh --csg auto --exact-surfaces auto \
  --materials-from-step --materials-library standard \
  --assign '^angle$=S235JR' --assign '^shaft$=AISI316L' --assign '^hex-nut$=AISI304'
ls brackets
```

Its log reports `tiers: CSG 3, exact surfaces 2, tessellated 0  (of 5 leaf solids)`: three parts as ROOT's shapes,
two as exact solids.

The folder holds `scene.json`, which DD4hep reads, `geom.C`, a ROOT macro, `materials.gdml`, `materials_report.json`
and the solids' files.

## 4. Load it in ROOT

In the run-time shell, build the geometry with `geom.C`, write it to a ROOT file, and read that file back:

```bash
root -l -b -q -e 'gROOT->ProcessLine(".L brackets/geom.C"); gROOT->ProcessLine("build_and_export(\"brackets.root\")");'
root -l -b -q -e 'TGeoManager::Import("brackets.root"); printf("%d nodes\n", gGeoManager->CountNodes()); 0;'
```

The second command prints `39 nodes`.

`build_and_export(out_root = "geom.root", check = true, checkOverlaps = false)` builds the geometry and writes it.
`checkOverlaps` costs far more than the build on a large model, so leave it off unless you look for overlaps.

`scene.json` names its files relative to the folder, but `geom.C` names them by absolute path. To move the folder, or
hand it on, convert again, or rewrite the prefix in a copy named `payloads`, and load `payloads/geom.C` from the
folder that holds the copy. The converter writes the resolved path, hence `pwd -P`:

```bash
cp -r brackets payloads && sed -i "s|$(pwd -P)/brackets/|payloads/|g" payloads/geom.C
```

## 5. Load it in DD4hep and Geant4

In the run-time shell (`install`), write a compact file whose detector is the converted folder. It includes the
converter's `materials.gdml` after DD4hep's elements, and `materials="compact"` takes each part's material from it.

```bash
cat > brackets.xml <<'EOF'
<lccdd>
  <info name="brackets" title="The bracket assembly"/>
  <includes>
    <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/elements.xml"/>
    <gdmlFile ref="${DD4hepINSTALL}/DDDetectors/compact/materials.xml"/>
    <gdmlFile ref="brackets/materials.gdml"/>
  </includes>
  <define>
    <constant name="world_x" value="1*m"/>
    <constant name="world_y" value="1*m"/>
    <constant name="world_z" value="1*m"/>
  </define>
  <detectors>
    <detector id="1" name="Brackets" type="HEPCAD_Import">
      <scene file="brackets/scene.json" materials="compact"/>
    </detector>
  </detectors>
</lccdd>
EOF
```

`ddsim` builds the Geant4 geometry from it. Two lines in the steering file make it keep HEPCad's solids:

```bash
printf 'import hepcad_ddsim\nhepcad_ddsim.install()\n' > steer.py
ddsim --steeringFile steer.py --compactFile brackets.xml --runType batch -N 10 --enableGun --gun.particle geantino \
  --gun.energy '1*GeV' --gun.distribution uniform --part.userParticleHandler= --outputFile brackets_sim.root
```

The log says `Converted subdetector:Brackets of type HEPCAD_Import` and `Finished run 0 after 10 events`. Its line
`40 nodes/ 11 volume UID's in Detector Geometry` counts the 39 nodes of step 4 and DD4hep's world. The warnings
`Only 0 subdetectors present` and `G4HCofThisEvent is NULL` are expected, since the brackets record no hits.

## Next

- `docs/COMPACT.md`: every attribute and child of `HEPCAD_Import`.
- `docs/MATERIALS.md` and the tutorials in `docs/tutorials/materials/`: how the parts get their materials.
- `docs/KNOWN_ISSUES.md`: the known limits of this release.
- `docs/INSTALL.md`: the build options, the alidist recipes, the converter by pip, and moved installations.
