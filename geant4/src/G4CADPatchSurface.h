// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Surface triangles of the exact and hybrid solids: tagged by patch, wound outward, sampled points projected onto it.

#ifndef HEPCAD_TGEO_G4CADPATCHSURFACE_H
#define HEPCAD_TGEO_G4CADPATCHSURFACE_H

#include "hepcad/g4/G4CADTriangleSurface.hh"

#include "hepcad/core/SurfaceData.h"
#include "hepcad/core/SurfaceKernels.h"

#include "G4SystemOfUnits.hh"

#include <algorithm>
#include <memory>
#include <vector>

namespace hepcad::detail
{
/// Distance from its patch, in cm, at which a projected point counts as on it (as the TGeo solid's surface points).
inline constexpr double kPatchPointTolerance = 1.e-11;
/// Step off the patch, in cm, at which the two sides are classified to tell the outward winding.
inline constexpr double kOrientationProbe = 1.e-5;
/// Triangles of one patch tried before its winding is left as it is.
inline constexpr int kOrientationTries = 8;
/// Draws before a surface point falls back to a triangle corner, which lies on its patch.
inline constexpr int kProjectionTries = 16;

inline surface::Vec3 toData(const G4ThreeVector& v) { return {v.x() / CLHEP::cm, v.y() / CLHEP::cm, v.z() / CLHEP::cm}; }

/// Triangles over \a vertices (cm), each approximating patch \a tags of \a exact, wound so that their normal leaves
/// the solid that \a classify describes.
template <typename Classify>
std::unique_ptr<G4CADTriangleSurface> makePatchSurface(const surface::SurfaceData& exact,
                                                       const std::vector<surface::Vec3>& vertices,
                                                       const std::vector<std::array<int, 3>>& triangles,
                                                       const std::vector<int>& tags, const Classify& classify)
{
  std::vector<G4ThreeVector> scaled;
  scaled.reserve(vertices.size());
  for (const auto& v : vertices) {
    scaled.emplace_back(v.xCoord * CLHEP::cm, v.yCoord * CLHEP::cm, v.zCoord * CLHEP::cm);
  }
  auto result = std::make_unique<G4CADTriangleSurface>(std::move(scaled), triangles, tags);

  // one decisive probe per patch, the winding being the same for all its triangles; tries spread over the patch
  const size_t patchCount = exact.surfaces.size();
  std::vector<std::vector<size_t>> byPatch(patchCount);
  for (size_t index = 0; index < result->TriangleCount(); ++index) {
    const int tag = result->Tag(index);
    if (tag >= 0 && static_cast<size_t>(tag) < patchCount) {
      byPatch[static_cast<size_t>(tag)].push_back(index);
    }
  }
  std::vector<char> flip(patchCount, 0);
  for (size_t tag = 0; tag < patchCount; ++tag) {
    const auto& own = byPatch[tag];
    const size_t tries = std::min<size_t>(own.size(), kOrientationTries);
    for (size_t attempt = 0; attempt < tries; ++attempt) {
      const auto& t = result->Triangle(own[attempt * own.size() / tries]);
      const surface::Vec3 a = toData(result->Vertex(t[0]));
      const surface::Vec3 b = toData(result->Vertex(t[1]));
      const surface::Vec3 c = toData(result->Vertex(t[2]));
      surface::Vec3 point = (a + b + c) * (1. / 3.);
      const surface::Vec3 normal = surface::normalized(surface::cross(b - a, c - a));
      if (!surface::projectOntoPatch(*exact.surfaces[tag], point, kPatchPointTolerance)) {
        continue;
      }
      const surface::Vec3 ahead = point + normal * kOrientationProbe;
      const surface::Vec3 behind = point - normal * kOrientationProbe;
      const double aheadPoint[3] = {ahead.xCoord, ahead.yCoord, ahead.zCoord};
      const double behindPoint[3] = {behind.xCoord, behind.yCoord, behind.zCoord};
      const PointClass aheadClass = classify(aheadPoint);
      const PointClass behindClass = classify(behindPoint);
      if (aheadClass == PointClass::Outside && behindClass == PointClass::Inside) {
        break;
      }
      if (aheadClass == PointClass::Inside && behindClass == PointClass::Outside) {
        flip[tag] = 1;
        break;
      }
    }
  }
  result->FlipTags(flip);
  return result;
}

/// The solid's area from its patches, in Geant4 units; the triangles' area when a patch cannot tell its own.
inline G4double patchSurfaceArea(const surface::SurfaceData& exact, const G4CADTriangleSurface& triangles)
{
  double area = 0.;
  for (const auto& patch : exact.surfaces) {
    const double patchArea = patch->surfaceArea();
    if (!(patchArea >= 0.)) {
      return triangles.Area();
    }
    area += patchArea;
  }
  return area * CLHEP::cm2;
}

/// A point on the solid: uniform over the triangles' area, projected onto its patch, drawn again if that fails.
inline G4ThreeVector samplePatchPoint(const G4CADTriangleSurface& triangles, const surface::SurfaceData& exact)
{
  if (triangles.TriangleCount() == 0) {
    return {};
  }
  size_t index = 0;
  for (int attempt = 0; attempt < kProjectionTries; ++attempt) {
    index = triangles.SampleTriangle();
    const int tag = triangles.Tag(index);
    surface::Vec3 point = toData(triangles.SamplePointOn(index));
    if (tag >= 0 && static_cast<size_t>(tag) < exact.surfaces.size() &&
        surface::projectOntoPatch(*exact.surfaces[tag], point, kPatchPointTolerance)) {
      return {point.xCoord * CLHEP::cm, point.yCoord * CLHEP::cm, point.zCoord * CLHEP::cm};
    }
  }
  // a corner projected onto its patch, since a hybrid's corners may lie off it by up to its epsilon
  const int tag = triangles.Tag(index);
  for (const int corner : triangles.Triangle(index)) {
    surface::Vec3 point = toData(triangles.Vertex(corner));
    if (tag >= 0 && static_cast<size_t>(tag) < exact.surfaces.size() &&
        surface::projectOntoPatch(*exact.surfaces[tag], point, kPatchPointTolerance)) {
      return {point.xCoord * CLHEP::cm, point.yCoord * CLHEP::cm, point.zCoord * CLHEP::cm};
    }
  }
  return triangles.Vertex(triangles.Triangle(index)[0]);
}
} // namespace hepcad::detail

#endif
