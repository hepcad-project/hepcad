// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Plain ROOT reads a file written before the rename: the rootmap names the old classes, so ROOT loads libHEPCadTGeo.
void readOldNames(const char* path)
{
  TFile file(path);
  for (const char* key : {"mesh", "surface", "flat", "assembly"}) {
    TObject* shape = file.Get(key);
    printf("%s: %s\n", key, shape != nullptr ? shape->ClassName() : "nothing");
  }
}
