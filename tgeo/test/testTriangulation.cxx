// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The ear-clipping triangulations must give exactly the triangles of the plain algorithms they speed up.

#define BOOST_TEST_MODULE Test wire triangulation
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/BoundedSurface.h"

#include <cmath>
#include <limits>
#include <random>

namespace surf = hepcad::surface;

namespace
{

/// The algorithm as it was before the speed-up: after every ear it starts over and tests every vertex in full.
std::vector<std::array<int, 3>> plainEarClipping(const surf::SurfaceWire& wire)
{
  std::vector<int> remaining;
  if (wire.signedArea() >= 0.) {
    for (size_t index = 0; index < wire.vertices.size(); ++index) {
      remaining.push_back(static_cast<int>(index));
    }
  } else {
    for (size_t index = wire.vertices.size(); index > 0; --index) {
      remaining.push_back(static_cast<int>(index - 1));
    }
  }
  std::vector<std::array<int, 3>> triangles;
  size_t guard = 0;
  while (remaining.size() > 3 && guard++ < wire.vertices.size() * wire.vertices.size()) {
    bool clipped = false;
    for (size_t position = 0; position < remaining.size(); ++position) {
      const int previous = remaining[(position + remaining.size() - 1) % remaining.size()];
      const int current = remaining[position];
      const int next = remaining[(position + 1) % remaining.size()];
      const auto& a = wire.vertices[previous];
      const auto& b = wire.vertices[current];
      const auto& c = wire.vertices[next];
      if (surf::cross2D(b - a, c - b) <= surf::kTolerance) {
        continue;
      }
      bool blocked = false;
      for (int candidate : remaining) {
        if (candidate != previous && candidate != current && candidate != next &&
            surf::pointInTriangle(wire.vertices[candidate], a, b, c)) {
          blocked = true;
          break;
        }
      }
      if (blocked) {
        continue;
      }
      triangles.push_back({previous, current, next});
      remaining.erase(remaining.begin() + position);
      clipped = true;
      break;
    }
    if (!clipped) {
      break;
    }
  }
  if (remaining.size() == 3) {
    triangles.push_back({remaining[0], remaining[1], remaining[2]});
  }
  return triangles;
}

/// A simple polygon around the origin whose radius jumps from corner to corner, so that it is far from convex.
surf::SurfaceWire starWire(int corners, unsigned seed, bool clockwise)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> radius(1., 10.);
  surf::SurfaceWire wire;
  for (int corner = 0; corner < corners; ++corner) {
    const double phi = 2. * M_PI * (clockwise ? corners - corner : corner) / corners;
    const double r = radius(engine);
    wire.vertices.push_back({r * std::cos(phi), r * std::sin(phi)});
  }
  return wire;
}

/// A band wound into a spiral: the outer turn out, the inner turn back. Nearly every corner is blocked by
/// corners of the neighbouring turns, which is the hard case for ear clipping.
surf::SurfaceWire spiralWire(int cornersPerSide, double turns)
{
  surf::SurfaceWire wire;
  auto corner = [&](int index, double offset) {
    const double phi = 2. * M_PI * turns * index / (cornersPerSide - 1);
    const double r = 1. + phi / (2. * M_PI) + offset;
    return surf::Vec2{r * std::cos(phi), r * std::sin(phi)};
  };
  for (int index = 0; index < cornersPerSide; ++index) {
    wire.vertices.push_back(corner(index, 0.4));
  }
  for (int index = cornersPerSide - 1; index >= 0; --index) {
    wire.vertices.push_back(corner(index, 0.));
  }
  return wire;
}


/// The shortest-chord clipping as first written: every ear test scans all remaining vertices.
std::vector<std::array<int, 3>> plainShortestChord(const std::vector<surf::Vec2>& uv, const std::vector<surf::Vec3>& points,
                                                   std::vector<int> remaining)
{
  const double notAnEar = std::numeric_limits<double>::infinity();
  auto earChord = [&](size_t position) {
    const size_t count = remaining.size();
    const int previous = remaining[(position + count - 1) % count];
    const int current = remaining[position];
    const int next = remaining[(position + 1) % count];
    if (surf::cross2D(uv[current] - uv[previous], uv[next] - uv[current]) <= surf::kTolerance) {
      return notAnEar;
    }
    for (int candidate : remaining) {
      if (candidate != previous && candidate != current && candidate != next &&
          surf::pointInTriangle(uv[candidate], uv[previous], uv[current], uv[next])) {
        return notAnEar;
      }
    }
    return surf::norm(points[next] - points[previous]);
  };
  std::vector<std::array<int, 3>> triangles;
  while (remaining.size() > 3) {
    size_t best = remaining.size();
    double bestChord = notAnEar;
    for (size_t position = 0; position < remaining.size(); ++position) {
      const double chord = earChord(position);
      if (chord < bestChord) {
        bestChord = chord;
        best = position;
      }
    }
    if (best == remaining.size()) {
      return {}; // the caller's fallback, not exercised here
    }
    const size_t count = remaining.size();
    triangles.push_back({remaining[(best + count - 1) % count], remaining[best], remaining[(best + 1) % count]});
    remaining.erase(remaining.begin() + static_cast<std::ptrdiff_t>(best));
  }
  triangles.push_back({remaining[0], remaining[1], remaining[2]});
  return triangles;
}

/// 3D points for a uv wire: a cylinder of radius 3 with u as the angle, so chords are not uv distances.
std::vector<surf::Vec3> onCylinder(const std::vector<surf::Vec2>& uv)
{
  std::vector<surf::Vec3> points;
  for (const auto& vertex : uv) {
    points.push_back({3. * std::cos(0.1 * vertex.uCoord), 3. * std::sin(0.1 * vertex.uCoord), vertex.vCoord});
  }
  return points;
}

} // namespace

BOOST_AUTO_TEST_CASE(SameTrianglesOnASpiral)
{
  for (const int cornersPerSide : {40, 150, 400}) {
    const surf::SurfaceWire wire = spiralWire(cornersPerSide, 3.);
    const auto expected = plainEarClipping(wire);
    BOOST_REQUIRE_EQUAL(expected.size(), static_cast<size_t>(2 * cornersPerSide - 2));
    BOOST_REQUIRE(surf::triangulateSimpleWire(wire) == expected);
  }
}

BOOST_AUTO_TEST_CASE(SameTrianglesAsThePlainAlgorithm)
{
  for (const int corners : {3, 4, 5, 12, 57, 200, 640}) {
    for (unsigned seed = 1; seed <= 6; ++seed) {
      const surf::SurfaceWire wire = starWire(corners, seed, seed % 2 == 0);
      const auto expected = plainEarClipping(wire);
      const auto triangles = surf::triangulateSimpleWire(wire);
      BOOST_REQUIRE_EQUAL(expected.size(), static_cast<size_t>(corners - 2));
      BOOST_REQUIRE(triangles == expected);
    }
  }
}

// Runs of collinear corners: the convexity test rejects them, and they sit on the edges of other ears.
BOOST_AUTO_TEST_CASE(SameTrianglesWithCollinearCorners)
{
  surf::SurfaceWire wire;
  for (int step = 0; step <= 40; ++step) {
    wire.vertices.push_back({0.25 * step, 0.});
  }
  for (int step = 0; step <= 40; ++step) {
    wire.vertices.push_back({10. - 0.25 * step, 4. + (step % 2)});
  }
  BOOST_REQUIRE(surf::triangulateSimpleWire(wire) == plainEarClipping(wire));
}

// A wire of a few thousand corners is what a sampled B-spline trim gives; the plain algorithm needs minutes for it.
BOOST_AUTO_TEST_CASE(LargeWireIsTriangulatedInFull)
{
  const surf::SurfaceWire wire = spiralWire(4000, 6.);
  BOOST_CHECK_EQUAL(surf::triangulateSimpleWire(wire).size(), 7998u);
}

// The shortest-chord clipping recomputes only the ears a clip can change; it must still pick what a full scan picks.
BOOST_AUTO_TEST_CASE(ShortestChordSameAsThePlainAlgorithm)
{
  for (const int corners : {4, 5, 12, 57, 200}) {
    for (unsigned seed = 1; seed <= 6; ++seed) {
      const surf::SurfaceWire wire = starWire(corners, seed, seed % 2 == 0);
      const auto ring = surf::orientedRing(wire.vertices, 0, corners, true);
      const auto points = onCylinder(wire.vertices);
      const auto expected = plainShortestChord(wire.vertices, points, ring);
      BOOST_REQUIRE_EQUAL(expected.size(), static_cast<size_t>(corners - 2));
      BOOST_REQUIRE(surf::triangulateRingByShortestChord(wire.vertices, points, ring) == expected);
    }
  }
  const surf::SurfaceWire spiral = spiralWire(150, 3.);
  const auto ring = surf::orientedRing(spiral.vertices, 0, static_cast<int>(spiral.vertices.size()), true);
  const auto points = onCylinder(spiral.vertices);
  BOOST_REQUIRE(surf::triangulateRingByShortestChord(spiral.vertices, points, ring) == plainShortestChord(spiral.vertices, points, ring));
}

// A bridged ring repeats the two bridge vertices; both clippers must see each copy as a vertex until it is clipped.
BOOST_AUTO_TEST_CASE(BridgedRingSameAsThePlainAlgorithm)
{
  for (unsigned seed = 1; seed <= 6; ++seed) {
    const surf::SurfaceWire outer = starWire(40, seed, false);
    std::vector<std::vector<surf::Vec2>> holes;
    for (const double centre : {-0.5, 0.5}) {
      std::vector<surf::Vec2> hole;
      for (int corner = 0; corner < 7; ++corner) {
        const double phi = 2. * M_PI * corner / 7.;
        hole.push_back({centre + 0.3 * std::cos(phi), 0.3 * std::sin(phi)});
      }
      holes.push_back(hole);
    }
    std::vector<surf::Vec2> uv;
    const auto ring = surf::bridgeHoles(outer.vertices, holes, uv);
    BOOST_REQUIRE_EQUAL(ring.size(), outer.vertices.size() + 2 * (7 + 2));
    const auto points = onCylinder(uv);
    const auto chords = surf::triangulateRingByShortestChord(uv, points, ring);
    BOOST_REQUIRE(chords == plainShortestChord(uv, points, ring));
    BOOST_CHECK(surf::coversRing(uv, ring, chords));
    BOOST_CHECK(surf::coversRing(uv, ring, surf::triangulateRing(uv, ring)));
    BOOST_CHECK_EQUAL(chords.size(), ring.size() - 2);
  }
}

// A sampled B-spline trim of a few thousand corners must stay fast with the shortest-chord rule too.
BOOST_AUTO_TEST_CASE(LargeWireIsTriangulatedInFullByShortestChord)
{
  const surf::SurfaceWire wire = spiralWire(4000, 6.);
  const auto ring = surf::orientedRing(wire.vertices, 0, static_cast<int>(wire.vertices.size()), true);
  BOOST_CHECK_EQUAL(surf::triangulateRingByShortestChord(wire.vertices, onCylinder(wire.vertices), ring).size(), 7998u);
}

// A hole that crosses the outer loop or another hole is left out of the ring, so the face is drawn filled.
BOOST_AUTO_TEST_CASE(TouchingHolesAreNotBridged)
{
  const std::vector<surf::Vec2> outer{{-2., -2.}, {2., -2.}, {2., 2.}, {-2., 2.}};
  const std::vector<surf::Vec2> crossing{{1., -0.5}, {3., -0.5}, {3., 0.5}, {1., 0.5}};
  const std::vector<surf::Vec2> left{{-1.5, -1.}, {0.5, -1.}, {0.5, 1.}, {-1.5, 1.}};
  const std::vector<surf::Vec2> right{{-0.5, -0.5}, {1.5, -0.5}, {1.5, 0.5}, {-0.5, 0.5}};
  const std::vector<surf::Vec2> apart{{-1.8, -1.8}, {-1.6, -1.8}, {-1.6, -1.6}, {-1.8, -1.6}};
  std::vector<surf::Vec2> uv;
  BOOST_CHECK_EQUAL(surf::bridgeHoles(outer, {crossing}, uv).size(), 4u);
  BOOST_CHECK_EQUAL(surf::bridgeHoles(outer, {left, right}, uv).size(), 4u);
  // the separate hole is still bridged next to the two overlapping ones
  BOOST_CHECK_EQUAL(surf::bridgeHoles(outer, {left, right, apart}, uv).size(), 4u + 4u + 2u);
}
