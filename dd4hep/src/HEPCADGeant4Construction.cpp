// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// DDG4 geometry construction that keeps our solids as our solids.
//
// This action runs Geant4Converter. It takes the place of Geant4DetectorGeometryConstruction and
// accepts the same properties; ddsim selects it through hepcad_ddsim.install().
// NavMothers (default: $HEPCAD_NAV_MOTHERS) opts in to the BVH navigation of chosen mothers: "world",
// "daughters:N" or "names:a,b"; NavAccel ("bvh2" or "embree", default $HEPCAD_NAV_ACCEL) tunes it. A value taken from
// the environment is announced.

#include "hepcad/g4/G4CADExternalNavigation.hh"
#include "hepcad/dd4hep/Geant4Converter.h"

#include <DD4hep/DetElement.h>
#include <DD4hep/Printout.h>
#include <DDG4/Factories.h>
#include <DDG4/Geant4DetectorConstruction.h>
#include <DDG4/Geant4HierarchyDump.h>
#include <DDG4/Geant4Kernel.h>
#include <DDG4/Geant4Mapping.h>

#include <G4LogicalVolume.hh>
#include <G4VPhysicalVolume.hh>

#include <cstdlib>
#include <string>

namespace dd4hep::sim
{

/// Geometry construction with Geant4Converter; otherwise as Geant4DetectorGeometryConstruction of DD4hep 1.36.
class HEPCADDetectorGeometryConstruction final : public Geant4DetectorConstruction
{
  unsigned long m_dumpHierarchy{0};
  long m_debugVolManager{0};
  bool m_haveVolManager{true};
  bool m_debugMaterials{false};
  bool m_debugElements{false};
  bool m_debugShapes{false};
  bool m_debugVolumes{false};
  bool m_debugPlacements{false};
  bool m_debugReflections{false};
  bool m_debugRegions{false};
  bool m_debugLimits{false};
  bool m_debugSurfaces{false};
  bool m_printPlacements{false};
  bool m_printSensitives{false};
  int m_geoInfoPrintLevel{DEBUG};
  std::string m_dumpGDML;
  std::string m_navMothers;
  std::string m_navAccel;
  std::string m_navMothersFromEnvironment;

  static std::string environment(const char* name)
  {
    const char* value = std::getenv(name);
    return value != nullptr ? value : "";
  }

 public:
  HEPCADDetectorGeometryConstruction(Geant4Context* ctxt, const std::string& name) : Geant4DetectorConstruction(ctxt, name)
  {
    declareProperty("DebugMaterials", m_debugMaterials);
    declareProperty("DebugElements", m_debugElements);
    declareProperty("DebugShapes", m_debugShapes);
    declareProperty("DebugVolumes", m_debugVolumes);
    declareProperty("DebugPlacements", m_debugPlacements);
    declareProperty("DebugReflections", m_debugReflections);
    declareProperty("DebugRegions", m_debugRegions);
    declareProperty("DebugLimits", m_debugLimits);
    declareProperty("DebugSurfaces", m_debugSurfaces);
    declareProperty("DebugVolManager", m_debugVolManager);
    declareProperty("HaveVolManager", m_haveVolManager);
    declareProperty("PrintPlacements", m_printPlacements);
    declareProperty("PrintSensitives", m_printSensitives);
    declareProperty("GeoInfoPrintLevel", m_geoInfoPrintLevel);
    declareProperty("DumpHierarchy", m_dumpHierarchy);
    declareProperty("DumpGDML", m_dumpGDML);
    m_navMothers = environment("HEPCAD_NAV_MOTHERS");
    m_navAccel = environment("HEPCAD_NAV_ACCEL");
    m_navMothersFromEnvironment = m_navMothers;
    declareProperty("NavMothers", m_navMothers);
    declareProperty("NavAccel", m_navAccel);
  }

  /// The opt-in BVH navigation of the chosen mothers, on the master's tracking navigator; workers clone it.
  void installNavigation(G4VPhysicalVolume* world)
  {
    if (m_navMothers.empty()) {
      return;
    }
    if (m_navMothers == m_navMothersFromEnvironment) {
      printout(ALWAYS, "HEPCADDetectorGeometryConstruction",
               "BVH navigation enabled by the environment: HEPCAD_NAV_MOTHERS='%s'%s", m_navMothers.c_str(),
               std::getenv("HEPCAD_NAV_ACCEL") != nullptr ? ", HEPCAD_NAV_ACCEL is set" : "");
    }
    const auto mothers = hepcad::SelectMothers(world, m_navMothers);
    if (mothers.empty()) {
      printout(WARNING, "HEPCADDetectorGeometryConstruction", "NavMothers '%s' selects no volume", m_navMothers.c_str());
      return;
    }
    hepcad::ExternalNavigationOptions options;
    options.bvh.accel = hepcad::accelFromName(m_navAccel.c_str());
    hepcad::InstallExternalNavigation(mothers, options, nullptr, world);
    for (const G4LogicalVolume* mother : mothers) {
      printout(INFO, "HEPCADDetectorGeometryConstruction", "BVH navigation (%s) in %s with %zu daughters",
               m_navAccel.empty() ? "bvh2" : m_navAccel.c_str(), mother->GetName().c_str(), mother->GetNoDaughters());
    }
  }

  void constructGeo(Geant4DetectorConstructionContext* ctxt) override
  {
    Geant4Mapping& g4map = Geant4Mapping::instance();
    DetElement world = ctxt->description.world();
    hepcad::Geant4Converter conv(ctxt->description, outputLevel());
    conv.debugMaterials = m_debugMaterials;
    conv.debugElements = m_debugElements;
    conv.debugShapes = m_debugShapes;
    conv.debugVolumes = m_debugVolumes;
    conv.debugRegions = m_debugRegions;
    conv.debugSurfaces = m_debugSurfaces;
    conv.debugPlacements = m_debugPlacements;
    conv.debugReflections = m_debugReflections;
    conv.debugLimits = m_debugLimits;
    conv.printPlacements = m_printPlacements;
    conv.printSensitives = m_printSensitives;

    ctxt->geometry = conv.create(world).detach();
    ctxt->geometry->printLevel = outputLevel();
    g4map.attach(ctxt->geometry);
    G4VPhysicalVolume* w = ctxt->geometry->world();
    context()->kernel().setWorld(w);
    g4map.debugVolManager = m_debugVolManager;
    g4map.haveVolManager = m_haveVolManager;
    if (m_haveVolManager) {
      g4map.volumeManager();
    }
    if (m_dumpHierarchy != 0) {
      Geant4HierarchyDump dmp(ctxt->description, m_dumpHierarchy);
      dmp.dump("", w);
    }
    ctxt->world = w;
    installNavigation(w);
    if (!m_dumpGDML.empty()) {
      printout(WARNING, "HEPCADDetectorGeometryConstruction",
               "DumpGDML is ignored: GDML has no element for the CAD solids of this geometry");
    }
  }
};

} // namespace dd4hep::sim

using namespace dd4hep::sim;
DECLARE_GEANT4ACTION(HEPCADDetectorGeometryConstruction)
