// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The Embree backend: one user geometry over the primitive boxes, whose callbacks offer primitives to our visitors.
#ifndef HEPCAD_CORE_EMBREEBACKEND_H
#define HEPCAD_CORE_EMBREEBACKEND_H

#include "hepcad/core/Bvh2Extra.h"

#include <embree4/rtcore.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <type_traits>
#include <vector>

namespace hepcad::accel
{

namespace detail
{

/// Point-query callbacks Embree still made after a visitor stopped the query, per thread; read by a probe test.
inline thread_local long long gPointCallsAfterStop = 0;

/// The process-wide Embree device, created on first use; null if Embree cannot start.
inline RTCDevice embreeDevice()
{
  static RTCDevice device = [] {
    RTCDevice created = rtcNewDevice(nullptr);
    if (created == nullptr) {
      std::fprintf(stderr, "hepcad: Embree did not start (error %d); meshes stay on bvh v2\n",
                   int(rtcGetDeviceError(nullptr)));
    }
    return created;
  }();
  return device;
}

/// The context of a ray query: Embree's own first, then the visitor behind its trampoline.
struct RayContext {
  RTCRayQueryContext base;
  void* visitor;
  void (*call)(void* visitor, size_t primitive, float& tmax);
  float* tmax;  ///< the visitor's tmax, in the caller's ray parameter
  double shift; ///< how far the Embree ray starts along the caller's ray
};

/// t - shift in the shifted ray's parameter, rounded up so that pruning is never tighter than the caller's.
inline float shiftedUp(float t, double shift)
{
  if (t >= std::numeric_limits<float>::max()) {
    return t;
  }
  const double value = double(t) - shift;
  float shifted = static_cast<float>(value);
  if (double(shifted) < value) {
    shifted = std::nextafter(shifted, std::numeric_limits<float>::infinity());
  }
  return shifted;
}

/// The context of a containment query.
struct PointContext {
  void* visitor;
  bool (*call)(void* visitor, size_t primitive);
  const std::vector<bvh2::BBox>* boxes;
  bvh2::Vec3f point;
  bool done;
};

inline void embreeBounds(const RTCBoundsFunctionArguments* args)
{
  const auto& box = static_cast<const bvh2::BBox*>(args->geometryUserPtr)[args->primID];
  args->bounds_o->lower_x = box.min[0];
  args->bounds_o->lower_y = box.min[1];
  args->bounds_o->lower_z = box.min[2];
  args->bounds_o->upper_x = box.max[0];
  args->bounds_o->upper_y = box.max[1];
  args->bounds_o->upper_z = box.max[2];
}

/// Offers one primitive to the visitor, which may lower the ray's own tfar.
inline void embreeIntersect(const RTCIntersectFunctionNArguments* args)
{
  if (!args->valid[0]) {
    return;
  }
  auto* context = reinterpret_cast<RayContext*>(args->context);
  context->call(context->visitor, args->primID, *context->tmax);
  RTCRayN_tfar(RTCRayHitN_RayN(args->rayhit, args->N), args->N, 0) = shiftedUp(*context->tmax, context->shift);
}

/// Offers one primitive whose own box holds the point; a visitor's stop shrinks the radius below zero.
inline bool embreePoint(RTCPointQueryFunctionArguments* args)
{
  auto* context = static_cast<PointContext*>(args->userPtr);
  if (context->done) {
    ++gPointCallsAfterStop;
    return false;
  }
  if (!bvh::v2::extra::contains((*context->boxes)[args->primID], context->point)) {
    return false;
  }
  if (context->call(context->visitor, args->primID)) {
    context->done = true;
    args->query->radius = -std::numeric_limits<float>::infinity();
    return true;
  }
  return false;
}

} // namespace detail

/// An Embree scene of one user geometry whose primitives are the given boxes; empty without boxes or Embree.
class EmbreeBackend
{
 public:
  explicit EmbreeBackend(std::vector<bvh2::BBox> boxes) : mBoxes(std::move(boxes))
  {
    RTCDevice device = detail::embreeDevice();
    if (device == nullptr || mBoxes.empty()) {
      return;
    }
    RTCScene scene = rtcNewScene(device);
    rtcSetSceneBuildQuality(scene, RTC_BUILD_QUALITY_HIGH);
    rtcSetSceneFlags(scene, RTC_SCENE_FLAG_ROBUST);
    RTCGeometry geometry = rtcNewGeometry(device, RTC_GEOMETRY_TYPE_USER);
    rtcSetGeometryUserPrimitiveCount(geometry, static_cast<unsigned int>(mBoxes.size()));
    rtcSetGeometryUserData(geometry, mBoxes.data());
    rtcSetGeometryBoundsFunction(geometry, detail::embreeBounds, mBoxes.data());
    rtcSetGeometryIntersectFunction(geometry, detail::embreeIntersect);
    rtcCommitGeometry(geometry);
    rtcAttachGeometry(scene, geometry);
    rtcReleaseGeometry(geometry);
    rtcCommitScene(scene);
    const RTCError error = rtcGetDeviceError(device);
    if (error != RTC_ERROR_NONE) {
      std::fprintf(stderr, "hepcad: Embree scene failed (error %d); this mesh stays on bvh v2\n", int(error));
      rtcReleaseScene(scene);
      return;
    }
    mScene = scene;
    // the root box, grown so that a ray grazing any primitive box meets it in double precision
    mRoot = mBoxes.front();
    for (const auto& box : mBoxes) {
      mRoot.extend(box);
    }
    for (int k = 0; k < 3; ++k) {
      const double margin = 1.e-3 + 1.e-2 * (double(mRoot.max[k]) - double(mRoot.min[k]));
      mRoot.min[k] = static_cast<float>(mRoot.min[k] - margin);
      mRoot.max[k] = static_cast<float>(mRoot.max[k] + margin);
    }
  }
  ~EmbreeBackend()
  {
    if (mScene != nullptr) {
      rtcReleaseScene(mScene);
    }
  }
  EmbreeBackend(const EmbreeBackend&) = delete;
  EmbreeBackend& operator=(const EmbreeBackend&) = delete;

  bool empty() const { return mScene == nullptr; }
  RTCScene scene() const { return mScene; }
  const std::vector<bvh2::BBox>& boxes() const { return mBoxes; }
  /// The box around all primitives, with a margin.
  const bvh2::BBox& root() const { return mRoot; }

 private:
  std::vector<bvh2::BBox> mBoxes; ///< the user data of the geometry: never moved after construction
  RTCScene mScene = nullptr;
  bvh2::BBox mRoot;
};

/// Offer the primitives whose boxes the ray may meet in [tmin, tmax]; the visitor, called as visitor(primitive,
/// tmax) with the ray's own tfar, may lower it, which prunes the traversal.
template <typename Visitor>
void visitRay(const EmbreeBackend& backend, const double* origin, const double* direction, float tmin, float& tmax,
              Visitor&& visitor)
{
  if (backend.empty()) {
    return;
  }
  // start the Embree ray where the caller's ray enters the root box, in double precision, so that Embree's
  // non-robust float slabs round relative to the mesh's size, not to the distance of the origin
  const auto& root = backend.root();
  double entry = 0.;
  double leave = std::numeric_limits<double>::infinity();
  for (int k = 0; k < 3; ++k) {
    if (direction[k] == 0.) {
      if (origin[k] < root.min[k] || origin[k] > root.max[k]) {
        return;
      }
      continue;
    }
    double t0 = (double(root.min[k]) - origin[k]) / direction[k];
    double t1 = (double(root.max[k]) - origin[k]) / direction[k];
    if (t0 > t1) {
      std::swap(t0, t1);
    }
    entry = std::max(entry, t0);
    leave = std::min(leave, t1);
  }
  if (entry > leave) {
    return;
  }
  using V = std::remove_reference_t<Visitor>;
  detail::RayContext context;
  rtcInitRayQueryContext(&context.base);
  context.visitor = const_cast<void*>(static_cast<const void*>(&visitor));
  context.call = [](void* v, size_t primitive, float& rayTmax) { (*static_cast<V*>(v))(primitive, rayTmax); };
  context.tmax = &tmax;
  context.shift = entry;
  RTCIntersectArguments arguments;
  rtcInitIntersectArguments(&arguments);
  arguments.context = &context.base;
  RTCRayHit rayhit;
  rayhit.ray.org_x = static_cast<float>(origin[0] + entry * direction[0]);
  rayhit.ray.org_y = static_cast<float>(origin[1] + entry * direction[1]);
  rayhit.ray.org_z = static_cast<float>(origin[2] + entry * direction[2]);
  rayhit.ray.dir_x = static_cast<float>(direction[0]);
  rayhit.ray.dir_y = static_cast<float>(direction[1]);
  rayhit.ray.dir_z = static_cast<float>(direction[2]);
  const double shiftedTmin = double(tmin) - entry;
  float shiftedNear = shiftedTmin > 0. ? static_cast<float>(shiftedTmin) : 0.f;
  if (double(shiftedNear) > shiftedTmin && shiftedNear > 0.f) {
    shiftedNear = std::nextafter(shiftedNear, 0.f);
  }
  rayhit.ray.tnear = shiftedNear;
  rayhit.ray.tfar = detail::shiftedUp(tmax, entry);
  if (rayhit.ray.tfar < rayhit.ray.tnear) {
    return;
  }
  rayhit.ray.time = 0.f;
  rayhit.ray.mask = 0xFFFFFFFFu;
  rayhit.ray.id = 0;
  rayhit.ray.flags = 0;
  rayhit.hit.geomID = RTC_INVALID_GEOMETRY_ID;
  rayhit.hit.instID[0] = RTC_INVALID_GEOMETRY_ID;
  rtcIntersect1(backend.scene(), &rayhit, &arguments);
}

/// Offer the primitives whose boxes hold the point, borders included; stop and return true when the visitor does.
template <typename Visitor>
bool visitContaining(const EmbreeBackend& backend, const double* point, Visitor&& visitor)
{
  if (backend.empty()) {
    return false;
  }
  using V = std::remove_reference_t<Visitor>;
  detail::PointContext context{const_cast<void*>(static_cast<const void*>(&visitor)),
                               [](void* v, size_t primitive) { return bool((*static_cast<V*>(v))(primitive)); },
                               &backend.boxes(),
                               bvh2::Vec3f(point[0], point[1], point[2]),
                               false};
  RTCPointQuery query;
  query.x = static_cast<float>(point[0]);
  query.y = static_cast<float>(point[1]);
  query.z = static_cast<float>(point[2]);
  query.time = 0.f;
  query.radius = 0.f;
  RTCPointQueryContext queryContext;
  rtcInitPointQueryContext(&queryContext);
  rtcPointQuery(backend.scene(), &query, &queryContext, detail::embreePoint, &context);
  return context.done;
}

} // namespace hepcad::accel

#endif
