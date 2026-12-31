// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The data the mesh kernels run on: triangles, outward normals, a BVH over padded facet boxes, safety anchors.
#ifndef HEPCAD_CORE_MESHDATA_H
#define HEPCAD_CORE_MESHDATA_H

#include "hepcad/core/Acceleration.h"
#include "hepcad/core/AccelChoice.h"
#include "hepcad/core/MeshCrossings.h"
#include "hepcad/core/Vec3.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#ifdef HEPCAD_HAS_EMBREE
#include "hepcad/core/EmbreeBackend.h"
#endif

namespace hepcad::accel
{
class EmbreeBackend;
}

namespace hepcad::mesh
{

using hepcad::Accel;
using hepcad::accelFromEnvironment;
using hepcad::accelFromName;
using hepcad::embreeAvailable;

constexpr double kBig = 1.e30;
constexpr int kAnchors = 64;

/// Lengths in the data's unit; the defaults are for cm.
struct MeshBuildOptions {
  float boxPad = 1.e-9f;         ///< outward pad of each facet box on top of the frame's rounding pad: the surface band
  double approxThreshold = 0.03; ///< the approximate safety opens no box further away than this
  Accel accel = Accel::Bvh2;     ///< Embree serves the ray queries when asked for and available
  bool embreeContaining = true;  ///< Embree also serves the containment queries
  bool findCrossings = true;     ///< look for triangle pairs that cross, which decides how containment is tested
  long knownCrossingPairs = -1;  ///< the converter's count of crossing pairs; >= 0 replaces the search
};

struct MeshData {
  std::vector<Vec3<double>> vertices;
  std::vector<std::array<int, 3>> triangles;
  std::vector<Vec3<double>> normals; ///< outward unit normal per triangle
  accel::Bvh2Backend accel;                           ///< its boxes are relative to frame
  accel::Frame frame;                                 ///< where the BVH stores its boxes, and their rounding pad
  std::shared_ptr<const accel::EmbreeBackend> embree; ///< null unless Embree serves this mesh
  std::array<float, kAnchors> anchorX{};
  std::array<float, kAnchors> anchorY{};
  std::array<float, kAnchors> anchorZ{};
  bool useAnchors = false; ///< below 2 * kAnchors triangles the anchors cost more than they prune
  double origin[3] = {0., 0., 0.};
  double half[3] = {0., 0., 0.};
  double radius = 0.; ///< the half-diagonal of the box
  long crossingPairs = -1; ///< triangle pairs that cross each other, -1 when not looked for
  MeshBuildOptions options;
};

/// The unit normal of triangle abc, or zero for a degenerate one.
inline Vec3<double> triangleNormal(const Vec3<double>& a, const Vec3<double>& b, const Vec3<double>& c)
{
  const Vec3<double> n = cross(b - a, c - a);
  const double len2 = dot(n, n);
  if (len2 == 0.) {
    return {0., 0., 0.};
  }
  const double invLen = 1. / std::sqrt(len2);
  return {n.x * invLen, n.y * invLen, n.z * invLen};
}

inline std::shared_ptr<const MeshData> buildMesh(std::vector<Vec3<double>> vertices,
                                                 std::vector<std::array<int, 3>> triangles,
                                                 std::vector<Vec3<double>> normals = {}, MeshBuildOptions options = {})
{
  auto data = std::make_shared<MeshData>();
  data->vertices = std::move(vertices);
  data->triangles = std::move(triangles);
  data->options = options;
  const auto& v = data->vertices;

  // box over the vertices the triangles use, as TGeoBBox
  double vmin[3] = {kBig, kBig, kBig};
  double vmax[3] = {-kBig, -kBig, -kBig};
  for (const auto& t : data->triangles) {
    for (int i = 0; i < 3; ++i) {
      const double c[3] = {v[t[i]].x, v[t[i]].y, v[t[i]].z};
      for (int j = 0; j < 3; ++j) {
        vmin[j] = std::min(vmin[j], c[j]);
        vmax[j] = std::max(vmax[j], c[j]);
      }
    }
  }
  for (int i = 0; i < 3; ++i) {
    data->half[i] = 0.5 * (vmax[i] - vmin[i]);
    data->origin[i] = 0.5 * (vmax[i] + vmin[i]);
  }
  data->radius =
    std::sqrt(data->half[0] * data->half[0] + data->half[1] * data->half[1] + data->half[2] * data->half[2]);

  if (normals.empty()) {
    for (const auto& t : data->triangles) {
      normals.push_back(triangleNormal(v[t[0]], v[t[1]], v[t[2]]));
    }
  }
  data->normals = std::move(normals);

  // BVH over padded facet boxes in the frame of the vertex box
  std::vector<bvh2::BBox> boxes;
  std::vector<bvh2::Vec3f> centers;
  if (!data->triangles.empty()) {
    data->frame = accel::frameOf(vmin, vmax);
  }
  const double pad = options.boxPad;
  for (const auto& t : data->triangles) {
    const auto& a = v[t[0]];
    const auto& b = v[t[1]];
    const auto& c = v[t[2]];
    const double lower[3] = {std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})};
    const double upper[3] = {std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})};
    boxes.push_back(accel::framedBox(data->frame, lower, upper, pad));
    centers.push_back(boxes.back().get_center());
  }
  data->accel = accel::Bvh2Backend(boxes, centers);
  if (options.accel == Accel::Embree) {
#ifdef HEPCAD_HAS_EMBREE
    auto embree = std::make_shared<const accel::EmbreeBackend>(boxes);
    if (!embree->empty()) {
      data->embree = std::move(embree);
    }
#else
    hepcad::accel::detail::warnOnce("Embree was asked for but this build has none; meshes stay on bvh2");
#endif
  }

  // a mesh whose triangles cross is tested for containment by its winding number
  if (options.knownCrossingPairs >= 0) {
    data->crossingPairs = options.knownCrossingPairs;
  } else if (options.findCrossings) {
    std::vector<meshcheck::Point> points(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
      points[i] = {v[i].x, v[i].y, v[i].z};
    }
    const meshcheck::CrossingSearch search{.samePositionShares = true, .boxesOverlap = true};
    data->crossingPairs = long(meshcheck::findCrossings(points, data->triangles, search).size());
  }

  // anchors: the first vertex of triangles spread evenly over the list
  const int nd = int(data->triangles.size());
  data->useAnchors = nd >= 2 * kAnchors;
  for (int k = 0; k < kAnchors; ++k) {
    if (nd == 0) {
      data->anchorX[k] = data->anchorY[k] = data->anchorZ[k] = 1.e30f;
      continue;
    }
    const auto& a = v[data->triangles[(long(k) * nd) / kAnchors][0]];
    data->anchorX[k] = a.x;
    data->anchorY[k] = a.y;
    data->anchorZ[k] = a.z;
  }
  return data;
}

} // namespace hepcad::mesh

#endif
