// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// DD4hep detector element that brings in a converted CAD model from its scene manifest, through hepcad::importScene,
// which a detector builder of its own calls to place the model in its own volumes (hepcad/dd4hep/Import.h).
//
//   <detector id="1" name="Tracker" type="HEPCAD_Import" readout="TrackerHits" vis="CADVis">
//     <scene file="tracker/scene.json" mesh="own" unmapped="manifest"/>
//     <position x="0" y="0" z="0"/>
//     <rotation x="90*deg" y="0" z="0"/>
//     <material cad="Default" name="Vacuum"/>
//     <sensitive type="tracker"/>
//     <sensitive_volume name="sensor"/>
//   </detector>
//
// scene       file: the manifest or its folder, relative to this XML file unless absolute.
//             mesh: "own" (our BVH mesh, default) or "tgeo" (TGeoTessellated, which DDG4 turns into G4TessellatedSolid;
//             an open mesh takes ours and is named).
//             accel: "embree" or "bvh2" for our meshes; unset: HEPCAD_MESH_ACCEL, else bvh2.
//             surface_accel: "embree" or "bvh2" for the exact surface solids; unset: HEPCAD_SURFACE_ACCEL, else bvh2.
//             solid: what an exact surface solid becomes: "auto" (default; the hybrid where a valid hybrid_<part>.bin
//                    lies beside its surfaces and does not prefer the exact solid, else the exact solid), "exact", or
//                    "hybrid" (the hybrid wherever its sidecar is valid, and every solid left exact is reported). The
//                    hybrid answers as the exact solid.
//             hybrid_accel: "embree" or "bvh2" for the hybrid's walks; unset: HEPCAD_HYBRID_ACCEL, else bvh2.
//             mesh_only: "true" builds every solid from its triangles, the all-mesh reference.
//             exact_only: "true" refuses a scene in which the converter gave any solid the mesh, or a stored shape
//                         that is a mesh; hybrids are exact.
//             verify: "true" compares every sidecar's checksum with the manifest; sizes are always compared.
//             unmapped: what a CAD material without a <material> line becomes: "error" (default) or
//                       "manifest" (built from the composition the converter wrote).
// material    maps a CAD material name to a material of the compact description.
// sensitive_volume  names a solid of the model whose volumes record hits; needs readout= and <sensitive type=.../>.
//             Every level of the model's tree below the detector takes one identifier field of the
//             readout, in the order they are declared after "system".

#include "hepcad/dd4hep/Import.h"
#include "hepcad/dd4hep/VolumeIDs.h"

#include <DD4hep/DetFactoryHelper.h>
#include <DD4hep/Printout.h>
#include <XML/Utilities.h>

#include <TGeoVolume.h>

#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace dd4hep;

namespace
{

constexpr const char* kTag = "HEPCAD_Import";

std::string attribute(xml_h element, const char* name, const std::string& fallback)
{
  const xml::Strng_t key(name);
  return element.hasAttr(key) ? element.attr<std::string>(key) : fallback;
}

/// DD4hep resolves a file name next to the XML document into a file:// URI; the sidecars are read as plain paths.
std::string localPath(const std::string& uri)
{
  const std::string scheme = "file://";
  return uri.rfind(scheme, 0) == 0 ? uri.substr(scheme.size()) : uri;
}

hepcad::DD4hepImportOptions importOptions(xml_h x_scene, const std::map<std::string, std::string>& mapped,
                                          const std::string& detector, const std::string& vis)
{
  hepcad::DD4hepImportOptions imports;
  imports.name = detector;
  imports.tag = kTag;
  imports.vis = vis;
  imports.materials = mapped;
  hepcad::SceneBuildOptions& options = imports.build;
  const std::string mesh = attribute(x_scene, "mesh", "own");
  if (mesh == "own") {
    options.mesh = hepcad::MeshBackend::Own;
  } else if (mesh == "tgeo") {
    options.mesh = hepcad::MeshBackend::TGeo;
  } else {
    except(kTag, "%s: mesh=\"%s\" is not one of own, tgeo", detector.c_str(), mesh.c_str());
  }
  options.meshAccel = attribute(x_scene, "accel", "");
  if (!options.meshAccel.empty() && options.meshAccel != "embree" && options.meshAccel != "bvh2") {
    except(kTag, "%s: accel=\"%s\" is not one of embree, bvh2", detector.c_str(), options.meshAccel.c_str());
  }
  options.surfaceAccel = attribute(x_scene, "surface_accel", "");
  if (!options.surfaceAccel.empty() && options.surfaceAccel != "embree" && options.surfaceAccel != "bvh2") {
    except(kTag, "%s: surface_accel=\"%s\" is not one of embree, bvh2", detector.c_str(), options.surfaceAccel.c_str());
  }
  const std::string solid = attribute(x_scene, "solid", "auto");
  if (solid == "auto") {
    options.surfaceForm = hepcad::SurfaceForm::Auto;
  } else if (solid == "exact") {
    options.surfaceForm = hepcad::SurfaceForm::Exact;
  } else if (solid == "hybrid") {
    options.surfaceForm = hepcad::SurfaceForm::Hybrid;
  } else {
    except(kTag, "%s: solid=\"%s\" is not one of auto, exact, hybrid", detector.c_str(), solid.c_str());
  }
  options.hybridAccel = attribute(x_scene, "hybrid_accel", "");
  if (!options.hybridAccel.empty() && options.hybridAccel != "embree" && options.hybridAccel != "bvh2") {
    except(kTag, "%s: hybrid_accel=\"%s\" is not one of embree, bvh2", detector.c_str(), options.hybridAccel.c_str());
  }
  options.meshOnly = attribute(x_scene, "mesh_only", "false") == "true";
  options.exactOnly = attribute(x_scene, "exact_only", "false") == "true";
  options.check = attribute(x_scene, "check", "false") == "true";
  options.verifyChecksums = attribute(x_scene, "verify", "false") == "true";

  const std::string unmapped = attribute(x_scene, "unmapped", "error");
  if (unmapped == "error") {
    imports.unmapped = hepcad::UnmappedMaterial::Error;
  } else if (unmapped == "manifest") {
    imports.unmapped = hepcad::UnmappedMaterial::Manifest;
  } else {
    except(kTag, "%s: unmapped=\"%s\" is not one of error, manifest", detector.c_str(), unmapped.c_str());
  }
  options.built = [detector](const hepcad::SceneSolid& solid, double seconds) {
    if (seconds > 1.) {
      printout(INFO, kTag, "%s: solid '%s' (%s, %ld triangles) took %.1f s to build", detector.c_str(), solid.name.c_str(),
               hepcad::toString(solid.kind), solid.triangles, seconds);
    }
  };
  const std::string materials = attribute(x_scene, "materials", "");
  if (!materials.empty() && materials != "compact") {
    except(kTag, "%s: materials=\"%s\" is not one of compact", detector.c_str(), materials.c_str());
  }
  imports.compactMaterials = materials == "compact";
  return imports;
}

/// The identifier fields of a readout that number the levels of the model: all but "system", in declared order.
std::vector<hepcad::IDField> levelFields(const Readout& readout)
{
  std::vector<hepcad::IDField> fields;
  for (const auto& [name, field] : readout.idSpec().fields()) {
    if (name != "system") {
      fields.push_back({name, 1L << field->width()});
    }
  }
  return fields;
}

Ref_t create_detector(Detector& description, xml_h e, SensitiveDetector sens)
{
  xml_det_t x_det = e;
  const std::string name = x_det.nameStr();
  const int id = x_det.hasAttr(_U(id)) ? x_det.id() : 0;
  xml_comp_t x_scene = x_det.child(_Unicode(scene));

  std::map<std::string, std::string> mapped;
  for (xml_coll_t entry(x_det, _U(material)); entry; ++entry) {
    mapped[entry.attr<std::string>(_Unicode(cad))] = entry.attr<std::string>(_U(name));
  }
  std::set<std::string> sensitiveNames;
  for (xml_coll_t entry(x_det, _Unicode(sensitive_volume)); entry; ++entry) {
    sensitiveNames.insert(entry.attr<std::string>(_U(name)));
  }

  const std::string file = x_scene.attr<std::string>(_Unicode(file));
  const std::string manifest = file.rfind('/', 0) == 0 ? file : localPath(xml::DocumentHandler::system_path(e, file));
  const hepcad::DD4hepImportOptions options = importOptions(x_scene, mapped, name, x_det.visStr());
  hepcad::DD4hepImport imported;
  try {
    imported = hepcad::importScene(description, manifest, options);
  } catch (const std::runtime_error& error) {
    except(kTag, "%s: %s", name.c_str(), error.what());
  }
  const hepcad::Scene& scene = imported.scene;
  const hepcad::BuiltScene& built = imported.built;
  Volume top = imported.volume;

  if (!sensitiveNames.empty()) {
    if (!x_det.hasChild(_U(sensitive))) {
      except(kTag, "%s: <sensitive_volume> needs a <sensitive type=\"...\"/> line", name.c_str());
    }
    if (!sens.isValid()) {
      except(kTag, "%s: sensitive volumes need a readout= attribute on the detector", name.c_str());
    }
    sens.setType(xml_comp_t(x_det.child(_U(sensitive))).typeStr());
    std::set<std::string> found;
    for (const hepcad::SceneSolid& solid : scene.solids) {
      if (sensitiveNames.count(solid.name) != 0 && solid.kind != hepcad::SolidKind::Assembly) {
        Volume(built.volumes.at(solid.id)).setSensitiveDetector(sens);
        found.insert(solid.name);
      }
    }
    for (const std::string& wanted : sensitiveNames) {
      if (found.count(wanted) == 0) {
        except(kTag, "%s: sensitive_volume '%s' is not a solid of %s", name.c_str(), wanted.c_str(), manifest.c_str());
      }
    }
    const Readout readout = sens.readout();
    try {
      const hepcad::VolumeIDReport report = hepcad::assignVolumeIDs(built.top, levelFields(readout));
      printout(INFO, kTag, "%s: %ld sensitive placement(s) over %d level(s)", name.c_str(), report.sensitivePlacements,
               report.levels);
    } catch (const std::runtime_error& error) {
      except(kTag, "%s: readout '%s': %s", name.c_str(), readout.name(), error.what());
    }
  }

  DetElement sdet(name, id);
  const xml_dim_t x_pos(x_det.child(_U(position), false));
  const xml_dim_t x_rot(x_det.child(_U(rotation), false));
  const Position position = x_pos ? Position(x_pos.x(0.), x_pos.y(0.), x_pos.z(0.)) : Position();
  const RotationZYX rotation = x_rot ? RotationZYX(x_rot.z(0.), x_rot.y(0.), x_rot.x(0.)) : RotationZYX();
  PlacedVolume placed = description.pickMotherVolume(sdet).placeVolume(top, Transform3D(Rotation3D(rotation), position));
  placed.addPhysVolID("system", id);
  sdet.setPlacement(placed);

  printout(INFO, kTag, "%s: %zu solids and %zu placements from %s, solids built in %.1f s", name.c_str(), scene.solids.size(),
           scene.placements.size(), manifest.c_str(), imported.seconds);
  return sdet;
}

} // namespace

DECLARE_DETELEMENT(HEPCAD_Import, create_detector)
