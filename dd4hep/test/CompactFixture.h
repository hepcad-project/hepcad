// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A compact description around the test scene, written to the scene's folder.

#ifndef HEPCAD_TGEO_TEST_COMPACTFIXTURE_H
#define HEPCAD_TGEO_TEST_COMPACTFIXTURE_H

#include "SceneFixture.h"

#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

namespace hepcad::test
{

/// What varies between the compact files of the tests.
struct CompactOptions {
  std::string sceneFile = "scene.json"; ///< relative to the compact file unless it starts with a slash
  std::string sceneAttributes = "unmapped=\"manifest\"";
  std::string readoutAttribute = "readout=\"CADHits\"";
  std::string idSpec = "system:8,l1:8,l2:8";
  std::string materials = "<material cad=\"Default\" name=\"Vacuum\"/>";
  std::string sensitive = "<sensitive type=\"tracker\"/><sensitive_volume name=\"box\"/>";
  std::string includes;  ///< more <gdmlFile> lines, after DD4hep's own elements and materials
};

/// The fixture's two materials as a materials.gdml writes them, next to the scene.
inline void writeCompactMaterials(const SceneFolder& fixture, double aluminiumDensity = 2.699, double waterHydrogen = 0.112,
                                  const std::string& aluminiumName = "CAD_ALUMINIUM")
{
  std::ofstream(fixture.folder / "materials.gdml") << "<materials>\n"
    << "<element name=\"H\" formula=\"H\" Z=\"1\"><atom unit=\"g/mole\" value=\"1.008\"/></element>\n"
    << "<element name=\"O\" formula=\"O\" Z=\"8\"><atom unit=\"g/mole\" value=\"15.999\"/></element>\n"
    << "<element name=\"Al\" formula=\"Al\" Z=\"13\"><atom unit=\"g/mole\" value=\"26.98\"/></element>\n"
    << "<material name=\"" << aluminiumName << "\"><D unit=\"g/cm3\" value=\"" << aluminiumDensity << "\"/><fraction n=\"1\" ref=\"Al\"/></material>\n"
    << "<material name=\"CAD_WATER\" state=\"liquid\"><D unit=\"g/cm3\" value=\"1\"/><fraction n=\"" << waterHydrogen
    << "\" ref=\"H\"/><fraction n=\"" << 1. - waterHydrogen << "\" ref=\"O\"/></material>\n"
    << "</materials>\n";
}

/// The box's material as the BOM matcher writes it with --materials-from-step: name and density, no composition.
inline void stateStepMaterial(SceneFolder& fixture)
{
  fixture.manifest["materials"][1] = {{"name", "Stainless Steel, 440C"}, {"resolved", false}, {"nist", nullptr},
                                      {"density_g_cm3", 7.75}, {"cad_material", "Stainless Steel, 440C"},
                                      {"origin", "step"}};
  fixture.manifest["solids"][0]["material"] = "Stainless Steel, 440C";
  fixture.manifest["solids"][0]["material_source"] = "step";
}

/// Write a compact file that places the scene of \a fixture 1 m up the z axis as detector "CAD" with id 7.
inline std::string writeCompact(const SceneFolder& fixture, const CompactOptions& options = {})
{
  const char* dd4hep = std::getenv("DD4hepINSTALL");
  if (dd4hep == nullptr) {
    throw std::runtime_error("DD4hepINSTALL is not set; source the environment first");
  }
  const std::string compact = std::string(dd4hep) + "/DDDetectors/compact";
  const std::string path = (fixture.folder / "compact.xml").string();
  fixture.write();
  std::ofstream(path) << R"(<lccdd>
  <info name="hepcad_test" title="HEPCad test" author="HEPCad" url="none" status="test" version="1">
    <comment>One imported CAD scene in an empty world.</comment>
  </info>
  <includes>
    <gdmlFile ref=")" << compact << R"(/elements.xml"/>
    <gdmlFile ref=")" << compact << R"(/materials.xml"/>
    )" << options.includes << R"(
  </includes>
  <define>
    <constant name="world_side" value="6*m"/>
    <constant name="world_x" value="world_side"/>
    <constant name="world_y" value="world_side"/>
    <constant name="world_z" value="world_side"/>
    <constant name="tracker_region_rmax" value="world_side"/>
    <constant name="tracker_region_zmax" value="world_side"/>
  </define>
  <readouts>
    <readout name="CADHits"><id>)" << options.idSpec << R"(</id></readout>
  </readouts>
  <detectors>
    <detector id="7" name="CAD" type="HEPCAD_Import" )" << options.readoutAttribute << R"(>
      <scene file=")" << options.sceneFile << R"(" )" << options.sceneAttributes << R"(/>
      <position x="0" y="0" z="1*m"/>
      )" << options.materials << R"(
      )" << options.sensitive << R"(
    </detector>
  </detectors>
</lccdd>
)";
  return path;
}

} // namespace hepcad::test

#endif
