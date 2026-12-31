// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A detector builder of the install test's own: an air box as mother, with the converted pipe inside it.
#include "hepcad/dd4hep/Import.h"

#include <DD4hep/DetFactoryHelper.h>

using namespace dd4hep;

namespace
{
Ref_t createPipeInMother(Detector& description, xml_h e, SensitiveDetector)
{
  xml_det_t x_det = e;
  DetElement detector(x_det.nameStr(), x_det.id());
  Volume mother("PipeMother", Box(20. * cm, 20. * cm, 40. * cm), description.air());
  hepcad::DD4hepImportOptions options;
  options.name = x_det.nameStr();
  options.unmapped = hepcad::UnmappedMaterial::Manifest;
  options.materials = {{"Default", "Air"}, {"G4_Galactic", "Vacuum"}};
  const hepcad::DD4hepImport pipe = hepcad::importScene(description, x_det.attr<std::string>(_Unicode(scene)), options);
  // the pipe runs from z = -30 to 30 cm, within 7 cm of its axis; the mother is 40 by 40 by 80 cm
  mother.placeVolume(pipe.volume, Position(0., 0., 5. * cm));
  detector.setPlacement(description.pickMotherVolume(detector).placeVolume(mother));
  return detector;
}
} // namespace

DECLARE_DETELEMENT(Downstream_PipeInMother, createPipeInMother)
