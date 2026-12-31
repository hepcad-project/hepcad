// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Closed meshes whose faces cross: a thin-walled tube with a bulged inner facet, and a reader of labelled probes.
#ifndef HEPCAD_CORE_TEST_CROSSEDWALL_H
#define HEPCAD_CORE_TEST_CROSSEDWALL_H

#include "hepcad/core/Vec3.h"
#include "TestModels.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace hepcad::test
{

struct WeldedMesh {
  std::vector<Vec3<double>> vertices;
  std::vector<std::array<int, 3>> triangles;
};

/// A thin-walled tube of 12 sides (radii 0.98 and 1, half-length 1) whose first inner-wall facet pair is a fan
/// around an apex at radius 1.03, beyond the outer wall: one closed, welded, consistently oriented shell that crosses
/// itself, as the faces of a thin wall tessellated too coarsely do. With \a sliver, the outer facets opposite the bulge
/// have a vertical strip of that fraction of their width in the middle.
inline WeldedMesh crossedWall(double sliver = 0.)
{
  constexpr int sides = 12;
  constexpr double rmin = 0.98, rmax = 1., hz = 1., apex = 1.03;
  WeldedMesh m;
  std::map<std::tuple<int, int, int>, int> index;
  auto vertex = [&](int outer, int i, int top) {
    const auto [it, added] = index.try_emplace({outer, i % sides, top}, int(m.vertices.size()));
    if (added) {
      const double r = outer ? rmax : rmin, phi = 2. * M_PI * (i % sides) / sides;
      m.vertices.push_back({r * std::cos(phi), r * std::sin(phi), top ? hz : -hz});
    }
    return it->second;
  };
  for (int i = 0; i < sides; ++i) {
    const int j = i + 1;
    const int oLo0 = vertex(1, i, 0), oLo1 = vertex(1, j, 0), oHi0 = vertex(1, i, 1), oHi1 = vertex(1, j, 1);
    const int iLo0 = vertex(0, i, 0), iLo1 = vertex(0, j, 0), iHi0 = vertex(0, i, 1), iHi1 = vertex(0, j, 1);
    if (i == sides / 2 && sliver > 0.) {
      // the facets opposite the bulge with the outer wall in three vertical strips, the middle one sliver wide
      std::array<std::array<int, 2>, 4> column = {{{oLo0, oHi0}, {0, 0}, {0, 0}, {oLo1, oHi1}}};
      for (int k = 1; k < 3; ++k) {
        const double f = 0.5 + (k - 1) * sliver;
        for (int top = 0; top < 2; ++top) {
          const auto& a = m.vertices[top ? oHi0 : oLo0];
          const auto& b = m.vertices[top ? oHi1 : oLo1];
          column[k][top] = int(m.vertices.size());
          m.vertices.push_back({a.x + f * (b.x - a.x), a.y + f * (b.y - a.y), a.z});
        }
      }
      for (int k = 0; k < 3; ++k) {
        m.triangles.push_back({column[k][0], column[k + 1][0], column[k + 1][1]});
        m.triangles.push_back({column[k][0], column[k + 1][1], column[k][1]});
        m.triangles.push_back({column[k][1], column[k + 1][1], iHi1});
        m.triangles.push_back({column[k][0], iLo1, column[k + 1][0]});
      }
      m.triangles.push_back({iLo0, iHi1, iLo1});
      m.triangles.push_back({iLo0, iHi0, iHi1});
      m.triangles.push_back({oHi0, iHi1, iHi0});
      m.triangles.push_back({oLo0, iLo0, iLo1});
      continue;
    }
    m.triangles.push_back({oLo0, oLo1, oHi1});
    m.triangles.push_back({oLo0, oHi1, oHi0});
    if (i == 0) {
      const int a = int(m.vertices.size());
      m.vertices.push_back({apex * std::cos(M_PI / sides), apex * std::sin(M_PI / sides), 0.});
      const int ring[4] = {iLo0, iHi0, iHi1, iLo1};
      for (int k = 0; k < 4; ++k) {
        m.triangles.push_back({ring[k], ring[(k + 1) % 4], a});
      }
    } else {
      m.triangles.push_back({iLo0, iHi1, iLo1});
      m.triangles.push_back({iLo0, iHi0, iHi1});
    }
    m.triangles.push_back({oHi0, oHi1, iHi1});
    m.triangles.push_back({oHi0, iHi1, iHi0});
    m.triangles.push_back({oLo0, iLo1, oLo1});
    m.triangles.push_back({oLo0, iLo0, iLo1});
  }
  return m;
}

/// Points with the answer a closed oriented mesh gives by its winding number.
struct LabelledPoint {
  std::array<double, 3> p;
  bool inside;
  std::string what;
};

/// Points of crossedWall(): u points to the apex, w across it.
inline std::vector<LabelledPoint> crossedWallPoints()
{
  const double c = std::cos(M_PI / 12), s = std::sin(M_PI / 12);
  auto at = [&](double along, double across, double z) {
    return std::array<double, 3>{along * c - across * s, along * s + across * c, z};
  };
  const double c45 = std::cos(M_PI / 4);
  return {{at(0.93, 0., 0.05), false, "bore behind the crossing, first hit leaves the outer wall"},
          {at(0.94, -0.02, -0.1), false, "bore behind the crossing"},
          {at(0.95, 0.05, -0.2), false, "bore behind the crossing, off centre"},
          {at(-0.956, 0., 0.3), true, "wall opposite the crossing"},
          {{0.956 * c45, 0.956 * c45, 0.4}, true, "wall beside the crossing"},
          {at(0.99, 0., 0.02), false, "beyond the outer wall, inside the bulge"},
          {{0., 0., 0.2}, false, "bore on the axis"}};
}

/// A facets_*.bin (uint32 count, nine float32 per triangle) welded on exactly equal corners; empty if unreadable.
inline WeldedMesh readFacetsWelded(const std::string& path)
{
  WeldedMesh m;
  std::FILE* file = std::fopen(path.c_str(), "rb");
  if (file == nullptr) {
    return m;
  }
  std::uint32_t count = 0;
  if (std::fread(&count, 4, 1, file) != 1) {
    std::fclose(file);
    return m;
  }
  std::vector<float> raw(9 * size_t(count));
  const bool ok = std::fread(raw.data(), 4, raw.size(), file) == raw.size();
  std::fclose(file);
  if (!ok) {
    return m;
  }
  std::map<std::tuple<float, float, float>, int> index;
  for (std::uint32_t t = 0; t < count; ++t) {
    std::array<int, 3> triangle{};
    for (int c = 0; c < 3; ++c) {
      const float* v = &raw[9 * t + 3 * c];
      const auto [it, added] = index.try_emplace({v[0], v[1], v[2]}, int(m.vertices.size()));
      if (added) {
        m.vertices.push_back({v[0], v[1], v[2]});
      }
      triangle[c] = it->second;
    }
    m.triangles.push_back(triangle);
  }
  return m;
}

/// A ray with what it probes.
struct LabelledRay {
  std::array<double, 3> start;
  std::array<double, 3> direction;
  std::string what;
};

/// The labelled points and rays of a probe file: lines "point x y z inside|outside <what>" and
/// "ray x y z dx dy dz <what>", blank lines, and comments starting with #. \a ok is false if the file cannot be read
/// or any other line is in it.
struct Probes {
  std::vector<LabelledPoint> points;
  std::vector<LabelledRay> rays;
  bool ok = false;
};
inline Probes readProbes(const std::string& path)
{
  Probes probes;
  std::ifstream in(path);
  probes.ok = in.good();
  for (std::string line; std::getline(in, line);) {
    std::istringstream fields(line);
    std::string kind, answer, what;
    if (!(fields >> kind) || kind[0] == '#') {
      continue;
    }
    if (kind == "point") {
      LabelledPoint point{};
      const bool read = bool(fields >> point.p[0] >> point.p[1] >> point.p[2] >> answer >> std::ws);
      std::getline(fields, what);
      probes.ok = probes.ok && read && (answer == "inside" || answer == "outside") && !what.empty();
      point.inside = answer == "inside";
      point.what = what;
      probes.points.push_back(point);
    } else if (kind == "ray") {
      LabelledRay ray{};
      const bool read = bool(fields >> ray.start[0] >> ray.start[1] >> ray.start[2] >> ray.direction[0] >>
                             ray.direction[1] >> ray.direction[2] >> std::ws);
      std::getline(fields, what);
      probes.ok = probes.ok && read && !what.empty();
      ray.what = what;
      probes.rays.push_back(ray);
    } else {
      probes.ok = false;
    }
  }
  return probes;
}

/// Writes \a m as a facets_*.bin (uint32 count, nine float32 per triangle).
inline bool writeFacets(const WeldedMesh& m, const std::string& path)
{
  std::FILE* out = std::fopen(path.c_str(), "wb");
  if (out == nullptr) {
    return false;
  }
  const std::uint32_t count = m.triangles.size();
  bool ok = std::fwrite(&count, 4, 1, out) == 1;
  for (const auto& triangle : m.triangles) {
    for (int c : triangle) {
      const float v[3] = {float(m.vertices[c].x), float(m.vertices[c].y), float(m.vertices[c].z)};
      ok = ok && std::fwrite(v, 4, 3, out) == 3;
    }
  }
  return std::fclose(out) == 0 && ok;
}

/// A copy of facets file \a from at \a to with the converter's mesh record appended
/// (design note, archived: hybrid-mesh-solid):
/// "HCADFMST", uint32 version, uint32 status (0 clean, 1 repaired, 2 crossing), float64 deflection cm, int64 pairs.
inline bool writeFacetsWithStatus(const std::string& from, const std::string& to, std::uint32_t status,
                                  double deflectionCm, std::int64_t crossingPairs, std::uint32_t version = 1)
{
  std::FILE* in = std::fopen(from.c_str(), "rb");
  if (in == nullptr) {
    return false;
  }
  std::vector<char> bytes;
  char buffer[65536];
  for (size_t n; (n = std::fread(buffer, 1, sizeof(buffer), in)) > 0;) {
    bytes.insert(bytes.end(), buffer, buffer + n);
  }
  std::fclose(in);
  std::FILE* out = std::fopen(to.c_str(), "wb");
  if (out == nullptr) {
    return false;
  }
  bool ok = std::fwrite(bytes.data(), 1, bytes.size(), out) == bytes.size();
  ok = ok && std::fwrite("HCADFMST", 1, 8, out) == 8;
  ok = ok && std::fwrite(&version, 4, 1, out) == 1 && std::fwrite(&status, 4, 1, out) == 1;
  ok = ok && std::fwrite(&deflectionCm, 8, 1, out) == 1 && std::fwrite(&crossingPairs, 8, 1, out) == 1;
  return std::fclose(out) == 0 && ok;
}

} // namespace hepcad::test

#endif
