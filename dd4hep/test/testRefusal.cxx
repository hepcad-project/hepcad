// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Loads a compact file that HEPCAD_Import must refuse. DD4hep ends the process when a detector plugin throws,
// so each case is its own run and ctest looks for the message.
// Usage: testRefusal <case>; without an argument it lists the cases as "name|expected message".

#include "CompactFixture.h"

#include <DD4hep/Detector.h>

#include <iostream>
#include <map>
#include <string>

using namespace hepcad::test;

namespace
{
struct Case {
  CompactOptions options;
  std::string expected;
  bool stepMaterial = false; ///< the box has a material from the STEP file
};

std::map<std::string, Case> cases()
{
  std::map<std::string, Case> all;
  auto add = [&](const std::string& name, const std::string& expected) -> CompactOptions& {
    all[name].expected = expected;
    return all[name].options;
  };
  add("no_mapping", "CAD material 'Default' has no <material").materials = "";
  add("unmapped_error", "CAD material 'ALUMINIUM' has no <material").sceneAttributes = "unmapped=\"error\"";
  add("bad_mapping", "NoSuchMaterial").materials = "<material cad=\"Default\" name=\"NoSuchMaterial\"/>";
  add("bad_sensitive", "sensitive_volume 'nothing' is not a solid").sensitive =
    "<sensitive type=\"tracker\"/><sensitive_volume name=\"nothing\"/>";
  add("no_type", "needs a <sensitive type=").sensitive = "<sensitive_volume name=\"box\"/>";
  add("no_readout", "need a readout= attribute").readoutAttribute = "";
  add("few_fields", "offers only 1 identifier field").idSpec = "system:8,l1:8";
  add("narrow_field", "identifier field 'l1' holds 1 values").idSpec = "system:8,l1:0,l2:8";
  add("bad_mesh", "is not one of own, tgeo").sceneAttributes = "mesh=\"fancy\"";
  add("bad_unmapped", "is not one of error, manifest").sceneAttributes = "unmapped=\"guess\"";
  add("bad_solid", "is not one of auto, exact, hybrid").sceneAttributes = "unmapped=\"manifest\" solid=\"fancy\"";
  const std::string compact = "materials=\"compact\"";
  const std::string include = "<gdmlFile ref=\"materials.gdml\"/>";
  add("compact_missing", "the compact description has no material 'CAD_ALUMINIUM'").sceneAttributes = compact;
  add("bad_materials", "is not one of compact").sceneAttributes = "materials=\"xml\"";
  auto& density = add("compact_density", "density");
  density.sceneAttributes = compact;
  density.includes = include;
  auto& fractions = add("compact_fractions", "fraction");
  fractions.sceneAttributes = compact;
  fractions.includes = include;
  auto& unresolved = add("compact_unresolved", "does not state the composition");
  unresolved.sceneAttributes = compact;
  unresolved.includes = include;
  unresolved.materials = "";
  add("exact_only", "exact only, but the converter gave 1 solid(s) the mesh").sceneAttributes = "exact_only=\"true\"";
  add("step_unmapped", "CAD material 'Stainless Steel, 440C' has no <material");
  all["step_unmapped"].stepMaterial = true;
  add("step_unknown", "Cannot find a material referenced by name:AlBeMet162").materials =
    "<material cad=\"Default\" name=\"Vacuum\"/><material cad=\"Stainless Steel, 440C\" name=\"AlBeMet162\"/>";
  all["step_unknown"].stepMaterial = true;
  return all;
}
} // namespace

int main(int argc, char** argv)
{
  const auto all = cases();
  if (argc < 2) {
    for (const auto& [name, entry] : all) {
      std::cout << name << "|" << entry.expected << "\n";
    }
    return 0;
  }
  const auto found = all.find(argv[1]);
  if (found == all.end()) {
    std::cerr << "unknown case " << argv[1] << "\n";
    return 2;
  }
  SceneFolder fixture(std::string("dd4hep_refusal_") + argv[1]);
  if (found->second.stepMaterial) {
    stateStepMaterial(fixture);
  }
  writeCompactMaterials(fixture, std::string(argv[1]) == "compact_density" ? 2.7 : 2.699,
                        std::string(argv[1]) == "compact_fractions" ? 0.2 : 0.112);
  dd4hep::Detector& description = dd4hep::Detector::getInstance("refusal");
  description.fromXML(writeCompact(fixture, found->second.options));
  std::cout << "the compact file was accepted\n";
  return 0;
}
