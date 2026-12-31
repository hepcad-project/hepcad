# HEPCad

**CAD-based geometry for particle transport simulation.**

HEPCad provides a direct path from engineering CAD models to particle transport simulation. It combines three complementary components: a converter for reading and interpreting STEP models, dedicated solid implementations for ROOT and Geant4 that allow navigation directly on CAD-derived geometry, and navigation extensions to efficiently handle the complex assembly structures typically found in engineering models.

Together, these components make it possible to use engineering geometry in simulation while preserving the geometric information of the original CAD model wherever possible, without sacrificing navigation performance.

## Key features

- **Automatic geometry recognition.** Standard shapes such as boxes, tubes, cones, spheres, tori, polycones, extrusions and trapezoids, including their Boolean combinations, are identified and converted into native CSG solids. Recognition is validated against the original CAD geometry. In tests on the ALICE Run 3 detector geometry, exported to STEP and converted back, close to 100% of the parts received an exact representation, most of them as native CSG solids.

- **Navigation on exact CAD surfaces.** Unlike conventional CAD-to-simulation conversion approaches that rely primarily on tessellated representations, HEPCad introduces dedicated solid implementations that navigate directly on the original CAD surfaces. This includes planes, cylinders, cones, spheres, tori and free-form B-spline surfaces, without introducing faceting errors. Thin structures, coatings and other geometrical details can therefore retain their original dimensions and shape.

- **Efficient navigation.** Solids share a common bounding-volume hierarchy (BVH) infrastructure. Tessellated parts navigate 1.3–26× faster per ray than the tessellated solid of Geant4 11.4, and a full detector model simulates 3.4× faster per event. The BVH is served by an internally shipped implementation or, optionally, by Intel Embree, which adds SIMD-accelerated ray queries for meshes.

- **Hybrid representations.** Combine coarse tessellated geometry for fast spatial rejection with exact surface calculations for the final intersection. This provides a way to retain geometric precision without paying the full navigation cost everywhere.

- **Extended geometry navigation.** An optional, experimental BVH-based navigation backend accelerates Geant4 navigation in mother volumes containing large numbers of daughter volumes, addressing the complex assembly structures commonly encountered in CAD models.

- **Material assignment from engineering data.** Material names and densities can be extracted from STEP files and resolved using GDML definitions, user-provided mappings or a validated library of standard engineering materials. Material assignments are reported per part, making unresolved or ambiguous cases explicit rather than silently guessing.

- **Standalone geometry conversion.** CAD models are converted once into compact binary geometry files accompanied by a JSON manifest. Simulation jobs load these files directly, without requiring a CAD kernel at runtime.

- **Reproducible geometry and simulation.** The conversion process produces deterministic geometry files, and simulation results are independent of the number of worker threads.

## How it works

```mermaid
flowchart LR
    A[STEP model] --> B[hepcad-convert]
    M[Materials: STEP, GDML, library] --> B
    B --> C[Converted geometry]
    C --> D[DD4hep / ddsim]
    C --> E[Geant4]
    C --> F[ROOT TGeo]
```

The workflow consists of three steps:

1. **Conversion.** `hepcad-convert` reads the STEP model using OpenCASCADE, analyses its components and selects an appropriate representation for each part: CSG, exact CAD surfaces or tessellation. Materials are assigned and the converted geometry is written to disk. This is the only stage requiring a CAD kernel.

2. **Import into simulation.** The converted geometry can be loaded by Geant4, DD4hep or ROOT. For DD4hep, a single `HEPCAD_Import` element in the compact geometry description is sufficient to import the model. The resulting geometry can be used directly with `ddsim`.

3. **Validation.** HEPCad provides tools for geometry comparison, overlap checking and material-budget studies. Examples and validation workflows are available in [hepcad-examples](https://github.com/hepcad-project/hepcad-examples).

## Software components

| Component | Description | Dependencies |
|---|---|---|
| `hepcad-core` | Geometry solids and navigation infrastructure (header-only) | C++20 compiler |
| `hepcad` | Runtime integration with Geant4, DD4hep and ROOT, including Gaudi plugins | ROOT, Geant4, DD4hep |
| `hepcad-convert` | STEP geometry conversion and material assignment | OpenCASCADE (pythonOCC), ROOT |

The separation between conversion and runtime is intentional. The CAD-dependent conversion can be performed independently, while simulation applications only need the HEPCad runtime and its associated geometry files.

## Getting started

Build and install the runtime library:

```bash
cmake -S hepcad -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=<prefix>

cmake --build build -j 8
cmake --install build
```

For a first example, see [`docs/QUICKSTART.md`](docs/QUICKSTART.md), which takes you from a STEP model to a simulation with ddsim.

## Documentation

- [`docs/QUICKSTART.md`](docs/QUICKSTART.md) – From a STEP file to a simulation.
- [`docs/INSTALL.md`](docs/INSTALL.md) – Build options and runtime environments, including Key4hep, aliBuild and pip.
- [`docs/COMPACT.md`](docs/COMPACT.md) – The `HEPCAD_Import` element for DD4hep.
- [`docs/MATERIALS.md`](docs/MATERIALS.md) and [`docs/tutorials/materials/`](docs/tutorials/materials/) – Material extraction and assignment.
- [`docs/KNOWN_ISSUES.md`](docs/KNOWN_ISSUES.md) – Current limitations and known issues.
- [`CHANGELOG.md`](CHANGELOG.md), [`NOTICE`](NOTICE) and [`docs/UPSTREAM.md`](docs/UPSTREAM.md) – Release history, licensing and code provenance.

## Background

HEPCad originated within the ALICE experiment at CERN, where it was developed as part of the AliceO2 simulation software. It has since been extracted and extended as a standalone library, with the aim of making CAD-based geometry navigation available to other particle physics experiments and simulation frameworks.

HEPCad is released under the Apache License 2.0. Copyright CERN.
