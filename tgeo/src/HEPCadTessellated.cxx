// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// ROOT's TGeoTessellated navigated by the core's mesh kernels.

#include "hepcad/tgeo/HEPCadTessellated.h"

#include "hepcad/core/MeshKernels.h"

#include "TBuffer.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace
{
/// The source of the cache keys: unique per CloseShape() in the process, so a reused address never matches.
std::atomic<unsigned long long> gNextSafetyKey{1};

using Vertex_t = hepcad::HEPCadTessellated::Vertex_t;

/// Calls \a visit with the vertex indices of each triangle of the fan of \a facet, a triangle or a quad.
template <typename Visit>
void forEachFanTriangle(const TGeoFacet& facet, Visit&& visit)
{
  for (int k = 2; k < facet.GetNvert(); ++k) {
    visit(facet[0], facet[k - 1], facet[k]);
  }
}

/// The Moeller-Trumbore ray-triangle intersection: the distance along \a dir, infinity for a miss.
double rayTriangle(const Vertex_t& orig, const Vertex_t& dir, const Vertex_t& v0, const Vertex_t& v1,
                   const Vertex_t& v2, double rayEPS = 1e-8)
{
  constexpr double EPS = 1e-8;
  const double INF = std::numeric_limits<double>::infinity();
  Vertex_t e1{v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]};
  Vertex_t e2{v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2]};
  auto p = Vertex_t::Cross(dir, e2);
  auto det = e1.Dot(p);
  if (std::abs(det) <= EPS) {
    return INF;
  }

  Vertex_t tvec{orig[0] - v0[0], orig[1] - v0[1], orig[2] - v0[2]};
  auto invDet = 1.0 / det;
  auto u = tvec.Dot(p) * invDet;
  if (u < 0.0 || u > 1.0) {
    return INF;
  }
  auto q = Vertex_t::Cross(tvec, e1);
  auto v = dir.Dot(q) * invDet;
  if (v < 0.0 || u + v > 1.0) {
    return INF;
  }
  auto t = e2.Dot(q) * invDet;
  return (t > rayEPS) ? t : INF;
}

template <typename T = float>
struct Vec3f {
  T x, y, z;
};

template <typename T>
inline Vec3f<T> operator-(const Vec3f<T>& a, const Vec3f<T>& b)
{
  return {a.x - b.x, a.y - b.y, a.z - b.z};
}

template <typename T>
inline Vec3f<T> cross(const Vec3f<T>& a, const Vec3f<T>& b)
{
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

template <typename T>
inline T dot(const Vec3f<T>& a, const Vec3f<T>& b)
{
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

template <typename T>
inline Vec3f<T> normalize(const Vec3f<T>& v)
{
  T len2 = dot(v, v);
  if (len2 == T(0.0f)) {
    std::cerr << "Degnerate triangle. Cannot determine normal";
    return {0, 0, 0};
  }
  T invLen = T(1.0f) / std::sqrt(len2);
  return {v.x * invLen, v.y * invLen, v.z * invLen};
}

template <typename T>
inline Vec3f<T> triangleNormal(const Vec3f<T>& a, const Vec3f<T>& b, const Vec3f<T>& c)
{
  const Vec3f<T> e1 = b - a;
  const Vec3f<T> e2 = c - a;
  return normalize(cross(e1, e2));
}

/// The vertices of \a shape, in its order.
std::vector<Vertex_t> verticesOf(const TGeoTessellated& shape)
{
  std::vector<Vertex_t> vertices;
  vertices.reserve(shape.GetNvertices());
  for (int i = 0; i < shape.GetNvertices(); ++i) {
    vertices.push_back(shape.GetVertex(i));
  }
  return vertices;
}

/// The last inside safety a thread computed, and for which closed mesh and point. A track asks again from nearby,
/// and the old value less the distance moved is still a safe answer. One per thread: the solid is shared.
struct LastSafety {
  unsigned long long key = 0; ///< HEPCadTessellated::fSafetyKey of the mesh, 0 for none
  double x = 0.;
  double y = 0.;
  double z = 0.;
  double safety = 0.;
};
thread_local LastSafety gLastSafety;
} // namespace

using namespace hepcad;
ClassImp(HEPCadTessellated);

HEPCadTessellated::HEPCadTessellated(const TGeoTessellated& other, bool check, bool verbose)
  : TGeoTessellated(other.GetName(), verticesOf(other))
{
  // the facets by index into the same vertex list, so that the copy has the original's vertices and facets
  for (int i = 0; i < other.GetNfacets(); ++i) {
    const auto& facet = other.GetFacet(i);
    if (facet.GetNvert() == 3) {
      AddFacet(facet[0], facet[1], facet[2]);
    } else {
      AddFacet(facet[0], facet[1], facet[2], facet[3]);
    }
  }
  CloseShape(check, true, verbose);
}

void HEPCadTessellated::ReportNoMeshData() const
{
  if (IsDefined() && !fReportedNoMeshData.load(std::memory_order_relaxed) &&
      !fReportedNoMeshData.exchange(true, std::memory_order_relaxed)) {
    Error("ReportNoMeshData", "%s was closed without its mesh data, so it answers as empty: close it as a HEPCadTessellated",
          GetName());
  }
}

std::vector<std::pair<int, int>> HEPCadTessellated::FlipKeys() const
{
  std::vector<std::pair<int, int>> keys(GetNfacets());
  for (int i = 0; i < GetNfacets(); ++i) {
    keys[i] = {GetFacet(i)[0], GetFacet(i)[2]};
  }
  return keys;
}

bool HEPCadTessellated::FollowFlips(const std::vector<std::pair<int, int>>& before)
{
  bool flipped = false;
  for (int i = 0; i < GetNfacets(); ++i) {
    if (std::pair<int, int>{GetFacet(i)[0], GetFacet(i)[2]} != before[i]) {
      FlipNormal(i);
      flipped = true;
    }
  }
  return flipped;
}

void HEPCadTessellated::CloseShape(bool check, bool fixFlipped, bool verbose)
{
  if (fIsClosed && fMeshData) {
    return;
  }
  if (fOutwardNormals.empty()) {
    CalculateNormals();
  } else if (fOutwardNormals.size() != static_cast<size_t>(GetNfacets())) {
    Error("CloseShape", "%s has %zu normals for %d facets, so it has no mesh data and answers as empty", GetName(),
          fOutwardNormals.size(), GetNfacets());
    fReportedNoMeshData.store(true, std::memory_order_relaxed); // said here, not again at the first query
    return;
  }
  // ROOT's check flips the facets wound against their neighbours; their normals follow
  const auto before = FlipKeys();
  TGeoTessellated::CloseShape(check, fixFlipped, verbose);
  FollowFlips(before);
  fIsClosed = true;
  if (check && fixFlipped && GetNvertices() > 0 && IsClosedBody()) {
    OrientOutward();
  }
  BuildMeshData();
}

bool HEPCadTessellated::CheckClosure(bool fixFlipped, bool verbose)
{
  const auto before = FlipKeys();
  const bool closed = TGeoTessellated::CheckClosure(fixFlipped, verbose);
  if (FollowFlips(before)) {
    RebuildMeshData();
  }
  return closed;
}

/// The core's data of this mesh, which every query answers from
void HEPCadTessellated::BuildMeshData()
{
  std::vector<hepcad::Vec3<double>> vertices;
  vertices.reserve(GetNvertices());
  for (int i = 0; i < GetNvertices(); ++i) {
    const auto& v = GetVertex(i);
    vertices.push_back({v[0], v[1], v[2]});
  }
  // a quad is fanned into two triangles, each with its own normal on the side of the quad's
  std::vector<std::array<int, 3>> triangles;
  std::vector<hepcad::Vec3<double>> normals;
  const bool withNormals = fOutwardNormals.size() == static_cast<size_t>(GetNfacets());
  for (int i = 0; i < GetNfacets(); ++i) {
    const auto& f = GetFacet(i);
    forEachFanTriangle(f, [&](int a, int b, int c) {
      triangles.push_back({a, b, c});
      if (!withNormals) {
        return;
      }
      const auto& n = fOutwardNormals[i];
      hepcad::Vec3<double> normal{n[0], n[1], n[2]};
      if (f.GetNvert() > 3) {
        normal = hepcad::mesh::triangleNormal(vertices[a], vertices[b], vertices[c]);
        if (normal.x * n[0] + normal.y * n[1] + normal.z * n[2] < 0.) {
          normal = {-normal.x, -normal.y, -normal.z};
        }
      }
      normals.push_back(normal);
    });
  }
  hepcad::mesh::MeshBuildOptions options;
  options.accel = fMeshAccel.empty() ? hepcad::mesh::accelFromEnvironment() : hepcad::mesh::accelFromName(fMeshAccel.c_str());
  options.knownCrossingPairs = fKnownCrossingPairs;
  fMeshData = hepcad::mesh::buildMesh(std::move(vertices), std::move(triangles), std::move(normals), options);
  fSafetyKey = gNextSafetyKey.fetch_add(1, std::memory_order_relaxed);
}

void HEPCadTessellated::RebuildMeshData()
{
  if (fMeshData) {
    BuildMeshData();
  }
}

void HEPCadTessellated::FlipFacets()
{
  for (int i = 0; i < GetNfacets(); ++i) {
    MutableFacet(i).Flip();
    FlipNormal(i);
  }
  RebuildMeshData();
}

void HEPCadTessellated::FlipNormal(int facet)
{
  if (fOutwardNormals.size() == static_cast<size_t>(GetNfacets())) {
    auto& n = fOutwardNormals[facet];
    n = Vertex_t{-n[0], -n[1], -n[2]};
  }
}

/// Wind every shell consistently across its shared edges, then turn each shell of negative volume outward
void HEPCadTessellated::OrientOutward()
{
  const int nfacets = GetNfacets();
  // the facets on each undirected edge
  std::map<std::pair<int, int>, std::vector<int>> edgeFacets;
  for (int i = 0; i < nfacets; ++i) {
    const auto& f = GetFacet(i);
    const int n = f.GetNvert();
    for (int k = 0; k < n; ++k) {
      const int a = f[k], b = f[(k + 1) % n];
      edgeFacets[{std::min(a, b), std::max(a, b)}].push_back(i);
    }
  }
  auto runsEdge = [&](int facet, int a, int b) {
    const auto& f = GetFacet(facet);
    const int n = f.GetNvert();
    for (int k = 0; k < n; ++k) {
      if (f[k] == a && f[(k + 1) % n] == b) {
        return true;
      }
    }
    return false;
  };
  std::vector<char> visited(nfacets, 0);
  std::vector<int> shell;
  for (int seed = 0; seed < nfacets; ++seed) {
    if (visited[seed]) {
      continue;
    }
    // a neighbour that runs a shared edge the same way is wound against this facet
    shell.assign(1, seed);
    visited[seed] = 1;
    for (size_t next = 0; next < shell.size(); ++next) {
      const int facet = shell[next];
      const int n = GetFacet(facet).GetNvert();
      for (int k = 0; k < n; ++k) {
        const int a = GetFacet(facet)[k], b = GetFacet(facet)[(k + 1) % n];
        for (int neighbour : edgeFacets[{std::min(a, b), std::max(a, b)}]) {
          if (visited[neighbour]) {
            continue;
          }
          if (runsEdge(neighbour, a, b)) {
            MutableFacet(neighbour).Flip();
            FlipNormal(neighbour);
          }
          visited[neighbour] = 1;
          shell.push_back(neighbour);
        }
      }
    }
    double volume = 0.;
    for (int facet : shell) {
      forEachFanTriangle(GetFacet(facet), [&](int ia, int ib, int ic) {
        const auto &a = GetVertex(ia), &b = GetVertex(ib), &c = GetVertex(ic);
        volume += a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
      });
    }
    if (volume < 0.) {
      for (int facet : shell) {
        MutableFacet(facet).Flip();
        FlipNormal(facet);
      }
    }
  }
  RebuildMeshData();
}

void HEPCadTessellated::ResizeCenter(double maxsize)
{
  TGeoTessellated::ResizeCenter(maxsize);
  RebuildMeshData();
}

HEPCadTessellated* HEPCadTessellated::ImportFromObjFormat(const char* objfile, bool check, bool verbose)
{
  std::unique_ptr<TGeoTessellated> plain(TGeoTessellated::ImportFromObjFormat(objfile, false, verbose));
  if (!plain) {
    return nullptr;
  }
  return new HEPCadTessellated(*plain, check, verbose);
}

/// Fill array with npoints points on the solid's boundary. See the header.
Bool_t HEPCadTessellated::GetPointsOnSegments(Int_t npoints, Double_t* array) const
{
  const int vertexCount = GetNvertices();
  if (array == nullptr || npoints <= 0 || vertexCount == 0) {
    return kFALSE;
  }
  if (npoints < vertexCount) {
    // Hand the caller back to SetPoints(), which gives it every vertex -- more points than asked
    // for, all of them exactly on the shape.
    return kFALSE;
  }
  for (int vertexIndex = 0; vertexIndex < vertexCount; ++vertexIndex) {
    GetVertex(vertexIndex).CopyTo(&array[3 * vertexIndex]);
  }

  const int extraCount = npoints - vertexCount;
  const int facetCount = GetNfacets();
  if (extraCount == 0) {
    return kTRUE;
  }
  if (facetCount == 0) {
    for (int extraIndex = 0; extraIndex < extraCount; ++extraIndex) {
      GetVertex(extraIndex % vertexCount).CopyTo(&array[3 * (vertexCount + extraIndex)]);
    }
    return kTRUE;
  }

  // The same deterministic R2 low-discrepancy pair HEPCadSurfaceSolid::GetPointsOnSegments uses:
  // what a shape hands out must depend on the shape and on nothing else.
  constexpr double kAlpha1 = 0.7548776662466927;
  constexpr double kAlpha2 = 0.5698402909980532;
  for (int extraIndex = 0; extraIndex < extraCount; ++extraIndex) {
    const int facetIndex =
      static_cast<int>((static_cast<long long>(extraIndex) * facetCount) / extraCount) % facetCount;
    const TGeoFacet& facet = GetFacet(facetIndex);
    const int facetVertices = facet.GetNvert();
    double first = std::fmod(0.5 + kAlpha1 * (extraIndex + 1), 1.);
    double second = std::fmod(0.5 + kAlpha2 * (extraIndex + 1), 1.);
    if (first + second > 1.) {
      first = 1. - first;
      second = 1. - second;
    }
    // A quad facet is two triangles sharing vertex 0; pick one by the parity of the sample index
    // so both halves are covered.
    const int cornerB = (facetVertices > 3 && (extraIndex & 1)) ? 2 : 1;
    const int cornerC = (facetVertices > 3 && (extraIndex & 1)) ? 3 : ((facetVertices > 2) ? 2 : 1);
    const Vertex_t& vertexA = GetVertex(facet[0]);
    const Vertex_t& vertexB = GetVertex(facet[cornerB]);
    const Vertex_t& vertexC = GetVertex(facet[cornerC]);
    const double weightA = 1. - first - second;
    double* slot = &array[3 * (vertexCount + extraIndex)];
    slot[0] = weightA * vertexA.x() + first * vertexB.x() + second * vertexC.x();
    slot[1] = weightA * vertexA.y() + first * vertexB.y() + second * vertexC.y();
    slot[2] = weightA * vertexA.z() + first * vertexB.z() + second * vertexC.z();
  }
  return kTRUE;
}

Double_t HEPCadTessellated::DistFromOutside(const Double_t* point, const Double_t* dir, Int_t /*iact*/, Double_t stepmax,
                                            Double_t* /*safe*/) const
{
  if (!fMeshData) {
    ReportNoMeshData();
    return -1.; // not closed yet, as before the core split
  }
  return hepcad::mesh::distanceToIn(*fMeshData, point, dir, stepmax);
}

Double_t HEPCadTessellated::DistFromInside(const Double_t* point, const Double_t* dir, Int_t /*iact*/, Double_t /*stepmax*/,
                                           Double_t* /*safe*/) const
{
  if (!fMeshData) {
    ReportNoMeshData();
    return -1.; // not closed yet, as before the core split
  }
  return hepcad::mesh::distanceToOut(*fMeshData, point, dir);
}

Double_t HEPCadTessellated::Capacity() const
{
  if (fMeshData) {
    return hepcad::mesh::capacity(*fMeshData);
  }
  // not closed yet: the same sum over the facet lists
  double vol = 0.0;
  for (int i = 0; i < GetNfacets(); ++i) {
    forEachFanTriangle(GetFacet(i), [&](int ia, int ib, int ic) {
      const auto &a = GetVertex(ia), &b = GetVertex(ib), &c = GetVertex(ic);
      vol += a[0] * (b[1] * c[2] - b[2] * c[1]) + b[0] * (c[1] * a[2] - c[2] * a[1]) + c[0] * (a[1] * b[2] - a[2] * b[1]);
    });
  }
  return vol / 6.0;
}

Bool_t HEPCadTessellated::Contains(Double_t const* point) const
{
  if (!fMeshData) {
    ReportNoMeshData();
    return false; // not closed yet, as before the core split
  }
  return hepcad::mesh::contains(*fMeshData, point);
}

/// Three-state containment: the facets within tolerance decide "surface", parity decides the rest
hepcad::PointClass HEPCadTessellated::Classify(const Double_t* point, double tolerance) const
{
  if (!fMeshData) {
    ReportNoMeshData();
    return hepcad::PointClass::Outside;
  }
  return hepcad::mesh::classify(*fMeshData, point, tolerance);
}

Double_t HEPCadTessellated::Safety(const Double_t* point, Bool_t in) const
{
  LastSafety& last = gLastSafety;
  if (in && fSafetyKey != 0 && last.key == fSafetyKey) {
    const double xd = point[0] - last.x;
    const double yd = point[1] - last.y;
    const double zd = point[2] - last.z;
    const double d2 = xd * xd + yd * yd + zd * zd;
    // we moved less than the known safety; the margin covers the kernel's float squared distance, sqrt and step down
    const double cached = last.safety * (1. - 0x1p-22) - std::sqrt(d2);
    if (cached > 0.) {
      return cached;
    }
  }

  // fall-back to precise safety kernel
  if (!fMeshData) {
    return 0.; // not closed yet: zero is always a safe answer
  }
  const auto safety = hepcad::mesh::safety<false>(*fMeshData, point, !in);
  if (in) {
    last = {fSafetyKey, point[0], point[1], point[2], safety};
  }
  return safety;
}

Double_t HEPCadTessellated::SafetyApprox(const Double_t* point) const
{
  return fMeshData ? hepcad::mesh::safety<true>(*fMeshData, point, true) : 0.;
}

Double_t HEPCadTessellated::SafetyExact(const Double_t* point) const
{
  return fMeshData ? hepcad::mesh::safety<false>(*fMeshData, point, false) : 0.;
}

void HEPCadTessellated::ComputeNormal(const Double_t* point, const Double_t* dir, Double_t* norm) const
{
  if (!fMeshData) {
    norm[0] = 1.; // not closed yet: what the kernel answers when it finds no facet
    norm[1] = 0.;
    norm[2] = 0.;
    return;
  }
  hepcad::mesh::normal(*fMeshData, point, dir, norm);
}

Double_t HEPCadTessellated::DistFromInside_Loop(const Double_t* point, const Double_t* dir) const
{
  Vertex_t p(point[0], point[1], point[2]);
  Vertex_t d(dir[0], dir[1], dir[2]);

  double dist = Big();
  for (int i = 0; i < GetNfacets(); ++i) {
    // only facets the ray leaves through count: their normal is along the direction
    if (fOutwardNormals[i].Dot(d) <= 0.0) {
      continue;
    }
    forEachFanTriangle(GetFacet(i), [&](int a, int b, int c) {
      dist = std::min(dist, rayTriangle(p, d, GetVertex(a), GetVertex(b), GetVertex(c), 0.));
    });
  }
  return dist;
}

Double_t HEPCadTessellated::DistFromOutside_Loop(const Double_t* point, const Double_t* dir) const
{
  Vertex_t p(point[0], point[1], point[2]);
  Vertex_t d(dir[0], dir[1], dir[2]);

  double dist = Big();
  for (int i = 0; i < GetNfacets(); ++i) {
    // only facets the ray enters through count: their normal is against the direction
    if (fOutwardNormals[i].Dot(d) > 0.0) {
      continue;
    }
    forEachFanTriangle(GetFacet(i), [&](int a, int b, int c) {
      dist = std::min(dist, rayTriangle(p, d, GetVertex(a), GetVertex(b), GetVertex(c), 0.));
    });
  }
  return dist;
}

bool HEPCadTessellated::Contains_Loop(const Double_t* point) const
{
  // Fixed ray direction
  const Vertex_t test_dir{1.0, 1.41421356237, 1.73205080757};
  Vertex_t p(point[0], point[1], point[2]);

  int crossings = 0;
  for (int i = 0; i < GetNfacets(); ++i) {
    forEachFanTriangle(GetFacet(i), [&](int a, int b, int c) {
      crossings += rayTriangle(p, test_dir, GetVertex(a), GetVertex(b), GetVertex(c), 0.) !=
                   std::numeric_limits<double>::infinity();
    });
  }
  return (crossings & 1);
}

/// Reading closes the shape, without the checks: the normals were written with it.
void HEPCadTessellated::Streamer(TBuffer& b)
{
  if (b.IsReading()) {
    b.ReadClassBuffer(HEPCadTessellated::Class(), this);
    CloseShape(false);
  } else {
    b.WriteClassBuffer(HEPCadTessellated::Class(), this);
  }
}

void HEPCadTessellated::CalculateNormals()
{
  fOutwardNormals.clear();
  for (int i = 0; i < GetNfacets(); ++i) {
    const auto& facet = GetFacet(i);
    const auto& v1 = GetVertex(facet[0]);
    const auto& v2 = GetVertex(facet[1]);
    const auto& v3 = GetVertex(facet[2]);
    using Vec3d = Vec3f<double>;
    auto norm = triangleNormal(Vec3d{v1[0], v1[1], v1[2]}, Vec3d{v2[0], v2[1], v2[2]}, Vec3d{v3[0], v3[1], v3[2]});
    fOutwardNormals.emplace_back(Vertex_t{norm.x, norm.y, norm.z});
  }
}
