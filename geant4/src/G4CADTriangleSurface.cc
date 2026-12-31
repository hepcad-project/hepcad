// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#include "hepcad/g4/G4CADTriangleSurface.hh"

#include "G4Polyhedron.hh"
#include "G4QuickRand.hh"
#include "G4SystemOfUnits.hh"

#include <algorithm>
#include <cmath>
#include <map>
#include <unordered_map>
#include <utility>

namespace hepcad
{

G4CADTriangleSurface::G4CADTriangleSurface(std::vector<G4ThreeVector> vertices,
                                           const std::vector<std::array<int, 3>>& triangles,
                                           const std::vector<int>& tags)
  : fVertices(std::move(vertices))
{
  fTriangles.reserve(triangles.size());
  fTags.reserve(triangles.size());
  fCumulativeArea.reserve(triangles.size());
  G4double sum = 0.;
  for (size_t index = 0; index < triangles.size(); ++index) {
    const auto& t = triangles[index];
    const G4double area = 0.5 * (fVertices[t[1]] - fVertices[t[0]]).cross(fVertices[t[2]] - fVertices[t[0]]).mag();
    if (!(area > 0.)) {
      continue;
    }
    sum += area;
    fTriangles.push_back(t);
    fTags.push_back(index < tags.size() ? tags[index] : -1);
    fCumulativeArea.push_back(sum);
  }
}

void G4CADTriangleSurface::FlipTags(const std::vector<char>& flip)
{
  for (size_t index = 0; index < fTriangles.size(); ++index) {
    const int tag = fTags[index];
    if (tag >= 0 && static_cast<size_t>(tag) < flip.size() && flip[static_cast<size_t>(tag)] != 0) {
      std::swap(fTriangles[index][1], fTriangles[index][2]);
    }
  }
}

size_t G4CADTriangleSurface::SampleTriangle() const
{
  const G4double target = G4QuickRand() * Area();
  const auto found = std::upper_bound(fCumulativeArea.begin(), fCumulativeArea.end(), target);
  return std::min(static_cast<size_t>(found - fCumulativeArea.begin()), fTriangles.size() - 1);
}

G4ThreeVector G4CADTriangleSurface::SamplePointOn(size_t index) const
{
  G4double first = G4QuickRand();
  G4double second = G4QuickRand();
  if (first + second > 1.) { // fold the far half of the parallelogram back onto the triangle
    first = 1. - first;
    second = 1. - second;
  }
  const auto& t = fTriangles[index];
  return fVertices[t[0]] + first * (fVertices[t[1]] - fVertices[t[0]]) + second * (fVertices[t[2]] - fVertices[t[0]]);
}

G4Polyhedron* G4CADTriangleSurface::CreatePolyhedron() const
{
  // weld vertices closer than kWeld, so that neighbouring patches share edges: a hash grid of kWeld cells
  constexpr G4double kWeld = 1.e-6 * CLHEP::mm;
  auto cellOf = [](const G4ThreeVector& v) {
    return std::array<long long, 3>{std::llround(std::floor(v.x() / kWeld)), std::llround(std::floor(v.y() / kWeld)),
                                    std::llround(std::floor(v.z() / kWeld))};
  };
  struct CellHash {
    size_t operator()(const std::array<long long, 3>& c) const
    {
      return std::hash<long long>()(c[0] * 73856093LL ^ c[1] * 19349663LL ^ c[2] * 83492791LL);
    }
  };
  std::unordered_map<std::array<long long, 3>, std::vector<int>, CellHash> cells;
  std::vector<int> weldedIndex(fVertices.size(), -1);
  std::vector<G4ThreeVector> unique;
  std::vector<std::array<int, 3>> facets;
  facets.reserve(fTriangles.size());
  auto indexOf = [&](int vertex) {
    int& slot = weldedIndex[static_cast<size_t>(vertex)];
    if (slot >= 0) {
      return slot;
    }
    const G4ThreeVector& v = fVertices[static_cast<size_t>(vertex)];
    const auto cell = cellOf(v);
    for (long long dx = -1; dx <= 1 && slot < 0; ++dx) {
      for (long long dy = -1; dy <= 1 && slot < 0; ++dy) {
        for (long long dz = -1; dz <= 1 && slot < 0; ++dz) {
          const auto found = cells.find({cell[0] + dx, cell[1] + dy, cell[2] + dz});
          if (found == cells.end()) {
            continue;
          }
          for (const int candidate : found->second) {
            if ((unique[static_cast<size_t>(candidate)] - v).mag2() <= kWeld * kWeld) {
              slot = candidate;
              break;
            }
          }
        }
      }
    }
    if (slot < 0) {
      slot = static_cast<int>(unique.size());
      unique.push_back(v);
      cells[cell].push_back(slot);
    }
    return slot;
  };
  std::vector<int> facetTags;
  facetTags.reserve(fTriangles.size());
  for (size_t index = 0; index < fTriangles.size(); ++index) {
    const auto& t = fTriangles[index];
    const std::array<int, 3> f{indexOf(t[0]), indexOf(t[1]), indexOf(t[2])};
    if (f[0] != f[1] && f[1] != f[2] && f[2] != f[0]) {
      facets.push_back(f);
      facetTags.push_back(fTags[index]);
    }
  }
  return new G4CADPolyhedron(unique, facets, facetTags);
}

G4CADTriangleSurface::G4CADPolyhedron::G4CADPolyhedron(const std::vector<G4ThreeVector>& vertices,
                                                       const std::vector<std::array<int, 3>>& facets,
                                                       const std::vector<int>& tags)
{
  // pair each edge with the facet across it; an edge without exactly one partner stays open (neighbour 0)
  std::unordered_map<unsigned long long, std::vector<std::pair<int, int>>> edges; // edge -> (facet, corner)
  edges.reserve(3 * facets.size());
  auto key = [](int a, int b) {
    return (static_cast<unsigned long long>(std::min(a, b)) << 32) | static_cast<unsigned int>(std::max(a, b));
  };
  for (size_t facet = 0; facet < facets.size(); ++facet) {
    for (int corner = 0; corner < 3; ++corner) {
      edges[key(facets[facet][corner], facets[facet][(corner + 1) % 3])].emplace_back(static_cast<int>(facet), corner);
    }
  }
  std::vector<std::array<int, 3>> neighbour(facets.size(), {0, 0, 0}); // 1-based facet across each edge
  std::vector<std::array<char, 3>> visible(facets.size(), {1, 1, 1});
  auto unitNormal = [&](size_t facet) {
    const auto& f = facets[facet];
    return (vertices[f[1]] - vertices[f[0]]).cross(vertices[f[2]] - vertices[f[0]]).unit();
  };
  for (const auto& [edge, users] : edges) {
    if (users.size() != 2) {
      continue;
    }
    const auto [first, firstCorner] = users[0];
    const auto [second, secondCorner] = users[1];
    // facets wound against each other along this edge stay unpaired: HepPolyhedron's walks assume opposite traversal
    if (facets[first][firstCorner] != facets[second][(secondCorner + 1) % 3]) {
      continue;
    }
    neighbour[first][firstCorner] = second + 1;
    neighbour[second][secondCorner] = first + 1;
    // a wireframe shows patch borders and creases, not the triangulation inside a face
    const bool samePatch = tags[first] >= 0 && tags[first] == tags[second];
    const bool flat = tags[first] < 0 && tags[second] < 0 && unitNormal(first).dot(unitNormal(second)) > 1. - 1.e-9;
    if (samePatch || flat) {
      visible[first][firstCorner] = 0;
      visible[second][secondCorner] = 0;
    }
  }
  AllocateMemory(static_cast<G4int>(vertices.size()), static_cast<G4int>(facets.size()));
  for (size_t index = 0; index < vertices.size(); ++index) {
    pV[index + 1] = G4Point3D(vertices[index].x(), vertices[index].y(), vertices[index].z());
  }
  for (size_t facet = 0; facet < facets.size(); ++facet) {
    const auto& f = facets[facet];
    auto v = [&](int corner) { return visible[facet][corner] ? f[corner] + 1 : -(f[corner] + 1); }; // negative: hidden
    pF[facet + 1] = G4Facet(v(0), neighbour[facet][0], v(1), neighbour[facet][1], v(2), neighbour[facet][2], 0, 0);
  }
}

} // namespace hepcad
