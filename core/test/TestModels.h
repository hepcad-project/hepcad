// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The files of the private test models, which tests labelled "model" read from $HEPCAD_TEST_MODELS.
#ifndef HEPCAD_CORE_TEST_TESTMODELS_H
#define HEPCAD_CORE_TEST_TESTMODELS_H

#include <cstdlib>
#include <string>

namespace hepcad::test
{
/// The path of \a relative under $HEPCAD_TEST_MODELS; without the variable a path that does not exist, so that the
/// test fails instead of passing.
inline std::string testModel(const char* relative)
{
  const char* root = std::getenv("HEPCAD_TEST_MODELS");
  return std::string(root != nullptr && *root != '\0' ? root : "/HEPCAD_TEST_MODELS-is-not-set") + "/" + relative;
}
} // namespace hepcad::test

#endif
