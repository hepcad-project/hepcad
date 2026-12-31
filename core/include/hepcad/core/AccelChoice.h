// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The choice of acceleration structure for meshes and surface solids: bvh v2 or Embree.
#ifndef HEPCAD_CORE_ACCELCHOICE_H
#define HEPCAD_CORE_ACCELCHOICE_H

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>

namespace hepcad
{

/// The acceleration structure that serves a solid's ray queries.
enum class Accel { Bvh2, Embree };

/// Whether this build has the Embree backend.
inline bool embreeAvailable()
{
#ifdef HEPCAD_HAS_EMBREE
  return true;
#else
  return false;
#endif
}

namespace accel::detail
{
/// Print a warning once per process and message.
inline void warnOnce(const char* message)
{
  static std::mutex mutex;
  static std::vector<std::string> said;
  std::lock_guard<std::mutex> lock(mutex);
  for (const auto& s : said) {
    if (s == message) {
      return;
    }
  }
  said.emplace_back(message);
  std::fprintf(stderr, "hepcad: %s\n", message);
}
} // namespace accel::detail

/// The backend named "embree" or "bvh2"; an empty name is bvh v2, an unknown one warns and is bvh v2.
inline Accel accelFromName(const char* name)
{
  if (name == nullptr || name[0] == '\0' || std::strcmp(name, "bvh2") == 0) {
    return Accel::Bvh2;
  }
  if (std::strcmp(name, "embree") == 0) {
    return Accel::Embree;
  }
  accel::detail::warnOnce("an unknown acceleration was asked for; using bvh2");
  return Accel::Bvh2;
}

/// The backend named by the environment variable \a variable, bvh v2 when it is unset.
inline Accel accelFromEnvironment(const char* variable = "HEPCAD_MESH_ACCEL")
{
  return accelFromName(std::getenv(variable));
}

} // namespace hepcad

#endif
