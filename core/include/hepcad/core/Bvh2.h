// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The vendored bvh v2 headers (hepcad/third_party/bvh), with its warnings silenced, and the float types we use.
#ifndef HEPCAD_CORE_BVH2_H
#define HEPCAD_CORE_BVH2_H

#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wshadow"
#pragma clang diagnostic ignored "-Wpsabi"
#elif defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wshadow"
#pragma GCC diagnostic ignored "-Wpsabi"
#pragma GCC diagnostic ignored "-Wall"
#pragma GCC diagnostic ignored "-Wshadow"
#pragma GCC diagnostic ignored "-Wunknown-pragmas"
#pragma GCC diagnostic ignored "-Wattributes"
#elif defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 5051)
#endif

#include "hepcad/third_party/bvh/v2/bvh.h"
#include "hepcad/third_party/bvh/v2/vec.h"
#include "hepcad/third_party/bvh/v2/ray.h"
#include "hepcad/third_party/bvh/v2/node.h"
#include "hepcad/third_party/bvh/v2/stack.h"
#include "hepcad/third_party/bvh/v2/default_builder.h"

#if defined(__clang__)
#pragma clang diagnostic pop
#elif defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

// The aliases name the vendored inline namespace, so that a copy of bvh without it, such as ROOT's, does not compile.
namespace hepcad::bvh2
{
using Scalar = float;
using Vec3f = bvh::v2::hepcad::Vec<Scalar, 3>;
using BBox = bvh::v2::hepcad::BBox<Scalar, 3>;
using Node = bvh::v2::hepcad::Node<Scalar, 3>;
using Bvh = bvh::v2::hepcad::Bvh<Node>;
using Ray = bvh::v2::hepcad::Ray<Scalar, 3>;
} // namespace hepcad::bvh2

#endif
