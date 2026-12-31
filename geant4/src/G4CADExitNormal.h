// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The exit point and normal of a thread's last DistanceToOut(p, v, calcNorm), which SurfaceNormal answers from.

#ifndef HEPCAD_TGEO_G4CADEXITNORMAL_H
#define HEPCAD_TGEO_G4CADEXITNORMAL_H

#include "hepcad/core/ThreadLocal.h"

#include "G4ThreeVector.hh"
#include "geomdefs.hh"

namespace hepcad::detail
{
/// The last exit found on this thread: the solid, the exit point and the outward unit normal there.
struct ExitNormal {
  const void* solid = nullptr;
  double point[3] = {0., 0., 0.};
  double normal[3] = {0., 0., 0.};
};
inline constinit thread_local ExitNormal gLastExit;

/// A point this close to the remembered exit, in mm, gets its normal: G4Navigator asks at p + step * v.
inline constexpr double kExitMatch = 1.e-6;

/// Remembers the exit of \a solid at p + step v with the kernel's unit \a kernelNormal, and writes it to \a n if
/// given; a zero kernel normal (none known) or no exit forgets the last one.
inline void rememberExit(const void* solid, const G4ThreeVector& p, const G4ThreeVector& v, double step,
                         const double* kernelNormal, G4ThreeVector* n)
{
  ExitNormal& last = boundThreadLocal(gLastExit);
  if (step >= kInfinity || (kernelNormal[0] == 0. && kernelNormal[1] == 0. && kernelNormal[2] == 0.)) {
    last.solid = nullptr;
    return;
  }
  const G4ThreeVector exit = p + step * v;
  last.solid = solid;
  last.point[0] = exit.x();
  last.point[1] = exit.y();
  last.point[2] = exit.z();
  last.normal[0] = kernelNormal[0];
  last.normal[1] = kernelNormal[1];
  last.normal[2] = kernelNormal[2];
  if (n != nullptr) {
    n->set(kernelNormal[0], kernelNormal[1], kernelNormal[2]);
  }
}

/// The remembered normal into \a normal if \a p is the last exit of \a solid on this thread.
inline bool rememberedExitNormal(const void* solid, const G4ThreeVector& p, G4ThreeVector& normal)
{
  const ExitNormal& last = boundThreadLocal(gLastExit);
  if (last.solid != solid) {
    return false;
  }
  const double dx = p.x() - last.point[0], dy = p.y() - last.point[1], dz = p.z() - last.point[2];
  if (dx * dx + dy * dy + dz * dz > kExitMatch * kExitMatch) {
    return false;
  }
  normal.set(last.normal[0], last.normal[1], last.normal[2]);
  return true;
}
} // namespace hepcad::detail

#endif
