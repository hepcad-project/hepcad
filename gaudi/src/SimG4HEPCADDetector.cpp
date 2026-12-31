// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// k4SimGeant4 detector construction that keeps our solids as our solids.
//
// This tool takes the place of SimG4DD4hepDetector in SimG4Svc. The construction it returns does what
// det::GeoConstruction of k4SimGeant4 does, with Geant4Converter as the converter.

#include "hepcad/dd4hep/Geant4Converter.h"

#include <DD4hep/Detector.h>
#include <DD4hep/Plugins.h>
#include <DDG4/Geant4Mapping.h>

#include <G4LogicalVolume.hh>
#include <G4SDManager.hh>
#include <G4VSensitiveDetector.hh>
#include <G4VUserDetectorConstruction.hh>

#include <GaudiKernel/AlgTool.h>
#include <GaudiKernel/ServiceHandle.h>
#include <k4Interface/IGeoSvc.h>
#include <k4Interface/ISimG4DetectorConstruction.h>

#include <cctype>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace hepcad
{

/// Geometry and sensitive detectors of a DD4hep description for a plain Geant4 run manager.
class HEPCADGeoConstruction final : public G4VUserDetectorConstruction
{
  dd4hep::Detector& m_detector;
  std::map<std::string, std::string> m_sensitiveTypes;

 public:
  HEPCADGeoConstruction(dd4hep::Detector& detector, std::map<std::string, std::string> sensitiveTypes)
    : m_detector(detector), m_sensitiveTypes(std::move(sensitiveTypes))
  {
  }

  // As det::GeoConstruction::Construct() in k4SimGeant4 Detector/DetComponents/src/GeoConstruction.cpp, but for the converter.
  G4VPhysicalVolume* Construct() override
  {
    dd4hep::sim::Geant4Mapping& g4map = dd4hep::sim::Geant4Mapping::instance();
    Geant4Converter conv(m_detector, dd4hep::DEBUG);
    dd4hep::sim::Geant4GeometryInfo* info = conv.create(m_detector.world()).detach();
    g4map.attach(info);
    if (!m_detector.volumeManager().isValid()) {
      m_detector.apply("DD4hepVolumeManager", 0, nullptr);
    }
    g4map.volumeManager();
    return info->world();
  }

  // As det::GeoConstruction::ConstructSDandField() in k4SimGeant4 Detector/DetComponents/src/GeoConstruction.cpp.
  void ConstructSDandField() override
  {
    dd4hep::sim::Geant4GeometryInfo* info = dd4hep::sim::Geant4Mapping::instance().ptr();
    for (const auto& [sd, volumes] : info->sensitives) {
      const std::string name = sd.name();
      std::string type = sd.type();
      if (const auto mapped = m_sensitiveTypes.find(type); mapped != m_sensitiveTypes.end()) {
        type = mapped->second;
      }
      auto* g4sd = dd4hep::PluginService::Create<G4VSensitiveDetector*>(type, name, &m_detector);
      if (g4sd == nullptr) {
        type[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(type[0])));
        type = "Geant4" + type;
        g4sd = dd4hep::PluginService::Create<G4VSensitiveDetector*>(type, name, &m_detector);
      }
      if (g4sd == nullptr) {
        throw std::runtime_error("HEPCADGeoConstruction: no Geant4 sensitive detector of type " + type + " for " + name);
      }
      g4sd->Activate(true);
      G4SDManager::GetSDMpointer()->AddNewDetector(g4sd);
      for (const TGeoVolume* volume : volumes) {
        G4LogicalVolume* g4volume = info->g4Volumes[volume];
        if (g4volume == nullptr) {
          throw std::runtime_error("HEPCADGeoConstruction: no G4LogicalVolume for a sensitive volume of " + name);
        }
        g4volume->SetSensitiveDetector(g4sd);
      }
    }
  }
};

} // namespace hepcad

/// Detector construction tool for SimG4Svc; the geometry itself comes from GeoSvc.
class SimG4HEPCADDetector final : public AlgTool, virtual public ISimG4DetectorConstruction
{
  ServiceHandle<IGeoSvc> m_geoSvc;
  // The same property, with the same default, as GeoSvc has for its own construction.
  Gaudi::Property<std::map<std::string, std::string>> m_sensitiveTypes{
    this, "sensitiveTypes", {{"tracker", "SimpleTrackerSD"}, {"calorimeter", "SimpleCalorimeterSD"}},
    "Plugin to create for each <sensitive type=...> of the compact file"};

 public:
  SimG4HEPCADDetector(const std::string& type, const std::string& name, const IInterface* parent)
    : AlgTool(type, name, parent), m_geoSvc("GeoSvc", name)
  {
    declareInterface<ISimG4DetectorConstruction>(this);
    declareProperty("GeoSvc", m_geoSvc);
  }

  StatusCode initialize() override
  {
    if (AlgTool::initialize().isFailure()) {
      return StatusCode::FAILURE;
    }
    if (!m_geoSvc) {
      error() << "Unable to locate the geometry service; GeoSvc must come before SimG4Svc." << endmsg;
      return StatusCode::FAILURE;
    }
    return StatusCode::SUCCESS;
  }

  /// The run manager of SimG4Svc takes ownership of the construction.
  G4VUserDetectorConstruction* detectorConstruction() override
  {
    return new hepcad::HEPCADGeoConstruction(*m_geoSvc->getDetector(), m_sensitiveTypes.value());
  }
};

DECLARE_COMPONENT(SimG4HEPCADDetector)
