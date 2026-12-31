// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A three-vector with the dot and cross products in ROOT's evaluation order.
#ifndef HEPCAD_CORE_VEC3_H
#define HEPCAD_CORE_VEC3_H

namespace hepcad
{

template <typename T>
struct Vec3 {
  T x, y, z;
};

template <typename T>
inline Vec3<T> operator-(const Vec3<T>& a, const Vec3<T>& b)
{
  return {a.x - b.x, a.y - b.y, a.z - b.z};
}

template <typename T>
inline Vec3<T> operator+(const Vec3<T>& a, const Vec3<T>& b)
{
  return {a.x + b.x, a.y + b.y, a.z + b.z};
}

template <typename T>
inline Vec3<T> operator*(const Vec3<T>& a, T s)
{
  return {a.x * s, a.y * s, a.z * s};
}

template <typename T>
inline T dot(const Vec3<T>& a, const Vec3<T>& b)
{
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

template <typename T>
inline Vec3<T> cross(const Vec3<T>& a, const Vec3<T>& b)
{
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

template <typename T>
inline T normSq(const Vec3<T>& a)
{
  return dot(a, a);
}

} // namespace hepcad

#endif
