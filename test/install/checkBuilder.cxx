// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Loads builder.xml, whose builder places the converted pipe in its own mother, and runs TGeo's overlap check:
// checkBuilder <builder.xml>.
#include <DD4hep/Detector.h>

#include <TGeoManager.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <TObjArray.h>

#include <cstdio>
#include <string>

int main(int argc, char** argv)
{
  if (argc != 2) {
    std::printf("usage: checkBuilder <builder.xml>\n");
    return 2;
  }
  dd4hep::Detector& description = dd4hep::Detector::getInstance("builder");
  description.fromXML(argv[1]);
  TGeoManager& geometry = description.manager();
  int failures = 0;
  const TGeoNode* axis = geometry.FindNode(0., 0., -20.);
  const bool inside = axis != nullptr && std::string(axis->GetVolume()->GetName()) == "BeamPipe_interior";
  std::printf("builder: the axis of the pipe in the mother: %s\n", inside ? "ok" : "FAILED");
  failures += inside ? 0 : 1;
  const TGeoNode* corner = geometry.FindNode(18., 18., 35.);
  const bool mother = corner != nullptr && std::string(corner->GetVolume()->GetName()) == "PipeMother";
  std::printf("builder: a corner of the mother is the mother: %s\n", mother ? "ok" : "FAILED");
  failures += mother ? 0 : 1;
  geometry.CheckOverlaps(1.e-4);
  const int overlaps = geometry.GetListOfOverlaps()->GetEntries();
  for (int i = 0; i < overlaps; ++i) {
    const TObject* overlap = geometry.GetListOfOverlaps()->At(i);
    std::printf("builder: overlap %s\n", overlap->GetTitle());
  }
  std::printf("builder: %d overlaps: %s\n", overlaps, overlaps == 0 ? "ok" : "FAILED");
  failures += overlaps == 0 ? 0 : 1;
  std::printf(failures == 0 ? "builder: all checks passed\n" : "builder: %d checks failed\n", failures);
  return failures == 0 ? 0 : 1;
}
