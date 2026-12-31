// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The build options of the hybrid tests: their walks on the backend HEPCAD_HYBRID_ACCEL names, as the Embree variants ask.
#ifndef HEPCAD_HYBRID_TEST_OPTIONS_H
#define HEPCAD_HYBRID_TEST_OPTIONS_H

#include "hepcad/hybrid/HybridSolid.h"

namespace hepcad::hybrid
{
inline HybridBuildOptions testOptions()
{
  HybridBuildOptions options;
  options.accel = hybridAccelFromEnvironment();
  return options;
}
} // namespace hepcad::hybrid

#endif
