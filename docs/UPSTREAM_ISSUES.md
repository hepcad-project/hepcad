# Issues in other projects, to report or fix upstream

This is the list of things found in the software we build on. Nothing here has been reported yet.
Each entry says what happens, how we noticed, and what we do meanwhile. Versions: DD4hep 1.36,
Geant4 11.4.0, ROOT 6.38.04, Key4hep 2026-04-08.

## DD4hep

| # | what | evidence | our workaround |
|---|---|---|---|
| 1 | `Geant4Converter::handleSolid` reads only the right-hand matrix of a `TGeoCompositeShape`; a matrix on the first operand is dropped | `DDG4/src/Geant4Converter.cpp`, the `TGeoCompositeShape` branch; test `dd4hep.Conversion.*`, solid "bracket" (39 600 of 200 000 rays differ without the fix) | `Geant4Converter::handleBooleanWithLeftMatrix` |
| 2 | `convertShape<TGeoBBox>` makes a centred `G4Box` and ignores the box's origin | test `dd4hep.Conversion.*`, solid "offset" | `Geant4Converter::handleOffsetBox` |
| 3 | `handleSolid` stops at any TGeo shape class it does not know; there is no factory lookup | `Geant4Converter.cpp`, final `except` | converter subclass plus our own construction action, which is a copy of DD4hep's |
| 4 | `convertShape<TGeoTessellated>` closes the Geant4 solid only if `IsClosedBody()`; otherwise the solid has no extent and Geant4 aborts in voxelisation with "entirely outside mother" | a `ddsim` run of a detector model with meshes | the loader always runs TGeo's closure check and warns |
| 5 | A detector plugin that throws ends the process with `std::terminate` instead of an error from `fromXML` | backtrace in `Converter<DetElement>::operator()` | refusals are tested one process each |
| 6 | `xml::DocumentHandler::system_path` prefixes the document folder to an absolute path and returns a `file://` URI | first `ddsim` run of the example | absolute paths are taken as they are |

Items 1 and 2 give wrong Geant4 geometry without any message for item 2 and with only a
bounding-box warning for item 1. Item 3 is the hook that eic/G4OCCT needs as well.

## Geant4

| # | what | evidence |
|---|---|---|
| 7 | `G4TessellatedSolid` rejects a triangle without area with a warning and the mesh is then unusable | `GeomSolids1001` in the first stock-tessellated run; we leave such triangles out |

## ROOT

| # | what | evidence |
|---|---|---|
| 8 | `TGeoTessellated` closes itself, with the closure check, when the declared facet count is reached by a quadrilateral `AddFacet` by position, and not otherwise; `CloseShape(check=false)` leaves `IsClosedBody()` false | test `TrianglesWithoutAreaAreLeftOutOfATGeoMesh` |
| 9 | `TGeoTessellated` has no navigation of its own, so `TGeoNavigator` treats it as its bounding box | scan of the stock-tessellated geometry: x/X0 0.54 in TGeo against 0.058 in Geant4 |

## OCCT 7.9.3

| # | what | evidence | our workaround |
|---|---|---|---|
| 13 | `STEPCAFControl_Writer` writes a density's unit as gram^3 cm^2 instead of gram cm^-3 | `examples/models/make_brackets.py` before its fix of the unit | the script rewrites the two exponents |
| 14 | `STEPCAFControl_Reader` converts the length of a density's unit but ignores the exponents and a prefix on the gram, so 7750 kg/m3 reads as 0.00775 g/cm3 | `converter/tests/test_step_materials.py`, `DensityUnit` | `--materials-from-step` carries no density from a file that states another mass unit |

## Key4hep and k4SimGeant4

| # | what | evidence |
|---|---|---|
| 10 | `setup.sh` returns 1 when sourced a second time, which silently ends a script under `set -e` | `scripts/env.sh` guards on `KEY4HEP_STACK` |
| 11 | `det::GeoConstruction` creates the stock converter itself and its header is not installed, so another converter means copying `ConstructSDandField` | `gaudi/src/SimG4HEPCADDetector.cpp` |
| 12 | `det::GeoConstruction::ConstructSDandField` calls `AddNewDetector` once per sensitive volume | read in the source, not run |
