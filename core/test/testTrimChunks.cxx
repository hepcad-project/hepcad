// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Trim chunk boxes: the culled B-spline walk and the wire-box reject against the full walk, answer for answer.

#define BOOST_TEST_MODULE Test trim chunks
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/BoundedSurface.h"
#include "TestModels.h"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <vector>

using namespace hepcad::surface;

namespace
{
/// The answer of the full polyline walk: within the band, or the crossing parity.
struct WalkAnswer {
  bool band = false;
  int parity = 0;
  bool operator==(const WalkAnswer& other) const { return band == other.band && (band || parity == other.parity); }
};

WalkAnswer walkOf(const Curve2D& curve, const Vec2& point, double bandSq)
{
  int crossings = 0;
  const bool band = curve.bsplineBandOrCrossingsWalk(point, bandSq, crossings);
  return {band, crossings & 1};
}

WalkAnswer culledOf(const Curve2D& curve, const Vec2& point, double bandSq)
{
  int crossings = 0;
  const bool band = curve.bsplineBandOrCrossings(point, bandSq, crossings);
  return {band, crossings & 1};
}

/// CurveWire::classify with the full walk and no wire box: the reference answer.
WireClassification classifyByWalk(const CurveWire& wire, const Vec2& point, double lengthFloor)
{
  const double band = wire.boundaryBand(lengthFloor);
  const double bandSq = band * band;
  int crossings = 0;
  for (const auto& curve : wire.curves) {
    if (curve.kind == CurveKind::BSpline) {
      if (curve.bsplineBandOrCrossingsWalk(point, bandSq, crossings)) {
        return WireClassification::Boundary;
      }
    } else if (curve.distanceSq(point) <= bandSq) {
      return WireClassification::Boundary;
    } else {
      crossings += curve.rightwardCrossings(point, curve.loopStart(), curve.loopEnd());
    }
  }
  return (crossings % 2 == 1) ? WireClassification::Inside : WireClassification::Outside;
}

/// A closed star-shaped loop of \a curves pieces: B-splines of degree 1 to 3, some flat, and optionally lines and arcs.
std::vector<Curve2D> randomLoop(std::mt19937_64& engine, int curves, bool withAnalytic, double scale, Vec2 centre)
{
  std::uniform_real_distribution<double> unit(0., 1.);
  const int lobes = 3 + static_cast<int>(unit(engine) * 5.);
  auto radiusAt = [&](double angle) { return scale * (1. + 0.3 * std::sin(lobes * angle)); };
  std::vector<double> angles(curves + 1);
  for (int i = 0; i <= curves; ++i) {
    angles[i] = kTwoPi * i / curves;
  }
  auto at = [&](double angle, double radius) {
    return Vec2{centre.uCoord + radius * std::cos(angle), centre.vCoord + radius * std::sin(angle)};
  };
  std::vector<Vec2> corners(curves + 1);
  for (int i = 0; i < curves; ++i) {
    corners[i] = at(angles[i], radiusAt(angles[i]));
  }
  corners[curves] = corners[0];
  std::vector<Curve2D> loop;
  for (int i = 0; i < curves; ++i) {
    const Vec2 start = corners[i];
    const Vec2 end = corners[i + 1];
    const double pick = unit(engine);
    if (withAnalytic && pick < 0.15) {
      loop.push_back(Curve2D::makeLine(start, end));
      continue;
    }
    if (pick > 0.9) {
      // a degree-1 B-spline with a horizontal and a vertical run
      const std::vector<Vec2> poles{start, {0.5 * (start.uCoord + end.uCoord), start.vCoord},
                                    {0.5 * (start.uCoord + end.uCoord), end.vCoord}, end};
      loop.push_back(Curve2D::makeBSpline(1, poles, {}, {0., 0., 1. / 3., 2. / 3., 1., 1.}));
      continue;
    }
    const int degree = 1 + static_cast<int>(unit(engine) * 3.);
    const int poleCount = degree + 1 + static_cast<int>(unit(engine) * 6.);
    std::vector<Vec2> poles{start};
    for (int k = 1; k + 1 < poleCount; ++k) {
      const double angle = angles[i] + (angles[i + 1] - angles[i]) * k / (poleCount - 1);
      poles.push_back(at(angle, radiusAt(angle) * (1. + 0.05 * (unit(engine) - 0.5))));
    }
    poles.push_back(end);
    std::vector<double> knots(degree + 1, 0.);
    const int interior = poleCount - degree - 1;
    for (int k = 1; k <= interior; ++k) {
      knots.push_back(static_cast<double>(k) / (interior + 1));
    }
    knots.insert(knots.end(), degree + 1, 1.);
    loop.push_back(Curve2D::makeBSpline(degree, poles, {}, knots));
  }
  if (withAnalytic) {
    // replace one piece by an arc through the same corners, bulging outwards
    const Vec2 start = corners[0];
    const Vec2 end = corners[1];
    const Vec2 mid{0.5 * (start.uCoord + end.uCoord), 0.5 * (start.vCoord + end.vCoord)};
    const double halfChord = 0.5 * std::sqrt(distanceSq(start, end));
    const double radius = 2. * halfChord;
    const double offset = std::sqrt(radius * radius - halfChord * halfChord);
    const Vec2 normal{(end.vCoord - start.vCoord) / (2. * halfChord), -(end.uCoord - start.uCoord) / (2. * halfChord)};
    // the centre on the inward side, so that the counter-clockwise arc from start to end bulges out
    const Vec2 arcCentre{mid.uCoord - offset * normal.uCoord, mid.vCoord - offset * normal.vCoord};
    const double a0 = std::atan2(start.vCoord - arcCentre.vCoord, start.uCoord - arcCentre.uCoord);
    double a1 = std::atan2(end.vCoord - arcCentre.vCoord, end.uCoord - arcCentre.uCoord);
    if (a1 < a0) {
      a1 += kTwoPi;
    }
    loop[0] = Curve2D::makeArc(arcCentre, radius, a0, a1);
  }
  return loop;
}

/// Points that probe a box at band distance: on its edges and corners, at the band, and one rounding either side.
void addBoxProbes(const TrimBox& box, double band, std::mt19937_64& engine, std::vector<Vec2>& points)
{
  std::uniform_real_distribution<double> unit(0., 1.);
  const double offsets[] = {0., band, band * (1. - 1.e-12), band * (1. + 1.e-12), band * (1. + 2.e-9), 2. * band};
  for (double offset : offsets) {
    const double u = box.uMin + unit(engine) * (box.uMax - box.uMin);
    const double v = box.vMin + unit(engine) * (box.vMax - box.vMin);
    points.push_back({box.uMin - offset, v});
    points.push_back({box.uMax + offset, v});
    points.push_back({u, box.vMin - offset});
    points.push_back({u, box.vMax + offset});
    points.push_back({std::nextafter(box.uMin - offset, -1.e300), v});
    points.push_back({std::nextafter(box.uMax + offset, 1.e300), v});
    points.push_back({box.uMin - offset, box.vMin - offset});
    points.push_back({box.uMax + offset, box.vMax + offset});
    // rays at the exact v of the box edges, from left and right of the box
    points.push_back({box.uMin - offset, box.vMin});
    points.push_back({box.uMin - offset, box.vMax});
    points.push_back({box.uMax + offset, box.vMin});
    points.push_back({box.uMax + offset, box.vMax});
  }
}

/// Points near polyline vertex \a i: on it, at its exact v from left and right, and at band distance from its segment.
void addVertexProbes(const std::vector<Vec2>& polyline, size_t i, double band, std::mt19937_64& engine,
                     std::vector<Vec2>& points)
{
  std::uniform_real_distribution<double> unit(0., 1.);
  const Vec2 vertex = polyline[i];
  points.push_back(vertex);
  points.push_back({vertex.uCoord - 10. * band, vertex.vCoord});
  points.push_back({vertex.uCoord + 10. * band, vertex.vCoord});
  points.push_back({vertex.uCoord - 1.e3 * band, vertex.vCoord});
  if (i + 1 >= polyline.size()) {
    return;
  }
  const Vec2 next = polyline[i + 1];
  const double length = std::sqrt(distanceSq(vertex, next));
  if (length <= 0.) {
    return;
  }
  const Vec2 normal{-(next.vCoord - vertex.vCoord) / length, (next.uCoord - vertex.uCoord) / length};
  const double t = unit(engine);
  const Vec2 on{vertex.uCoord + t * (next.uCoord - vertex.uCoord), vertex.vCoord + t * (next.vCoord - vertex.vCoord)};
  for (double offset : {band * (1. - 1.e-9), band, band * (1. + 1.e-9), -band * (1. + 1.e-9), 3. * band}) {
    points.push_back({on.uCoord + offset * normal.uCoord, on.vCoord + offset * normal.vCoord});
  }
}

/// Probes of a curve: its box, the first, last and a few random chunks with their end vertices, and random vertices.
void addCurveProbes(const Curve2D& curve, double band, std::mt19937_64& engine, std::vector<Vec2>& points)
{
  const auto& polyline = curve.bsplineSamples();
  const auto& chunks = curve.bsplineChunkBoxes();
  std::uniform_int_distribution<size_t> pickChunk(0, chunks.size() - 1);
  std::uniform_int_distribution<size_t> pickVertex(0, polyline.size() - 2);
  addBoxProbes(curve.bsplineCurveBox(), band, engine, points);
  for (int k = 0; k < 6; ++k) {
    const size_t chunk = (k == 0) ? 0 : (k == 1) ? chunks.size() - 1 : pickChunk(engine);
    addBoxProbes(chunks[chunk], band, engine, points);
    const size_t first = chunk * kTrimChunkSegments;
    addVertexProbes(polyline, first, band, engine, points);
    addVertexProbes(polyline, std::min(first + kTrimChunkSegments, polyline.size() - 1), band, engine, points);
  }
  for (int k = 0; k < 6; ++k) {
    addVertexProbes(polyline, pickVertex(engine), band, engine, points);
  }
}

CurveWire makeWire(const std::vector<Curve2D>& curves, WireRole role)
{
  CurveWire wire;
  WireStatus status;
  BOOST_REQUIRE(wire.initialize(curves, role, status));
  return wire;
}

/// Compare the B-spline curves (all, or only \a onlyCurve) at \a points and band floor \a floor against the full walk,
/// and the whole wire at every \a wireEvery-th point.
int compareAll(const CurveWire& wire, const std::vector<Vec2>& points, double floor, const std::string& what,
               size_t wireEvery = 1, int onlyCurve = -1)
{
  const double band = wire.boundaryBand(floor);
  const double bandSq = band * band;
  int mismatches = 0;
  for (size_t p = 0; p < points.size(); ++p) {
    const Vec2 point = points[p];
    for (size_t c = 0; c < wire.curves.size(); ++c) {
      const auto& curve = wire.curves[c];
      if (curve.kind != CurveKind::BSpline || (onlyCurve >= 0 && static_cast<int>(c) != onlyCurve)) {
        continue;
      }
      if (!(walkOf(curve, point, bandSq) == culledOf(curve, point, bandSq)) && mismatches++ < 5) {
        BOOST_ERROR(what << ": curve " << c << " differs at (" << point.uCoord << ", " << point.vCoord << ") band "
                         << band);
      }
    }
    if (p % wireEvery == 0 && classifyByWalk(wire, point, floor) != wire.classify(point, floor) && mismatches++ < 5) {
      BOOST_ERROR(what << ": wire differs at (" << point.uCoord << ", " << point.vCoord << ") band " << band);
    }
  }
  return mismatches;
}
} // namespace

BOOST_AUTO_TEST_CASE(ChunkBoxesAreBuiltWithTheWireAndHoldTheirSegments)
{
  std::mt19937_64 engine(11);
  const CurveWire wire = makeWire(randomLoop(engine, 12, false, 1., {0.3, -0.2}), WireRole::Outer);
  for (const auto& curve : wire.curves) {
    // built at load time: the boxes are there before any query
    const auto& boxes = curve.bsplineChunkBoxes();
    const auto& polyline = curve.bsplineSamples();
    const size_t segments = polyline.size() - 1;
    BOOST_REQUIRE_EQUAL(boxes.size(), (segments + kTrimChunkSegments - 1) / kTrimChunkSegments);
    const TrimBox& whole = curve.bsplineCurveBox();
    for (size_t chunk = 0; chunk < boxes.size(); ++chunk) {
      const size_t first = chunk * kTrimChunkSegments;
      const size_t last = std::min(first + kTrimChunkSegments, segments);
      TrimBox tight{polyline[first].uCoord, polyline[first].uCoord, polyline[first].vCoord, polyline[first].vCoord};
      for (size_t i = first; i <= last; ++i) {
        tight.uMin = std::min(tight.uMin, polyline[i].uCoord);
        tight.uMax = std::max(tight.uMax, polyline[i].uCoord);
        tight.vMin = std::min(tight.vMin, polyline[i].vCoord);
        tight.vMax = std::max(tight.vMax, polyline[i].vCoord);
      }
      BOOST_CHECK_EQUAL(boxes[chunk].uMin, tight.uMin);
      BOOST_CHECK_EQUAL(boxes[chunk].uMax, tight.uMax);
      BOOST_CHECK_EQUAL(boxes[chunk].vMin, tight.vMin);
      BOOST_CHECK_EQUAL(boxes[chunk].vMax, tight.vMax);
      BOOST_CHECK(whole.uMin <= tight.uMin && whole.uMax >= tight.uMax && whole.vMin <= tight.vMin &&
                  whole.vMax >= tight.vMax);
    }
  }
  // the wire box holds every curve's vertices
  const TrimBox& box = wire.uvBox();
  for (const auto& curve : wire.curves) {
    for (const auto& vertex : curve.bsplineSamples()) {
      BOOST_CHECK(vertex.uCoord >= box.uMin && vertex.uCoord <= box.uMax && vertex.vCoord >= box.vMin &&
                  vertex.vCoord <= box.vMax);
    }
  }
}

BOOST_AUTO_TEST_CASE(ALongCurveWalksOnlyTheChunksNearThePoint)
{
  // a sinusoid of 400 poles as one curve: a point far from most chunks walks only the few chunks near it
  std::vector<Vec2> poles;
  for (int i = 0; i <= 400; ++i) {
    poles.push_back({0.01 * i, 0.1 * std::sin(0.05 * i)});
  }
  std::vector<double> knots{0., 0., 0.};
  for (int i = 1; i < 399; ++i) {
    knots.push_back(i / 399.);
  }
  knots.insert(knots.end(), {1., 1., 1.});
  const Curve2D curve = Curve2D::makeBSpline(2, poles, {}, knots);
  curve.bsplineSamples();
  const size_t segments = curve.bsplineSamples().size() - 1;
  BOOST_REQUIRE_GT(segments, 4 * static_cast<size_t>(kTrimChunkSegments));
  int crossings = 0;
  size_t walked = 0;
  BOOST_CHECK(!curve.bsplineBandOrCrossings({2., 0.05}, 1.e-10, crossings, &walked));
  BOOST_CHECK_LE(walked, 4u);
  walked = 0;
  BOOST_CHECK(!curve.bsplineBandOrCrossings({2., 5.}, 1.e-10, crossings, &walked));
  BOOST_CHECK_EQUAL(walked, 0u);
}

BOOST_AUTO_TEST_CASE(RandomWiresAgreeWithTheFullWalk)
{
  std::mt19937_64 engine(2026);
  std::uniform_real_distribution<double> unit(0., 1.);
  int mismatches = 0;
  int wires = 0;
  for (int trial = 0; trial < 24; ++trial) {
    const bool analytic = trial % 2 == 1;
    const double scale = (trial % 4 < 2) ? 1. : 6.5;
    const Vec2 centre{(trial % 3) * 11.3 - 5., (trial % 5) * -3.7};
    const int count = 8 + static_cast<int>(unit(engine) * 24.);
    for (WireRole role : {WireRole::Outer, WireRole::Inner}) {
      const CurveWire wire = makeWire(randomLoop(engine, count, analytic, scale, centre), role);
      ++wires;
      for (double floor : {0., 3.e-5, 1.e-3 * scale, 0.02 * scale}) {
        const double band = wire.boundaryBand(floor);
        std::vector<Vec2> points;
        const TrimBox& box = wire.uvBox();
        for (int i = 0; i < 300; ++i) {
          points.push_back({box.uMin - 0.25 * (box.uMax - box.uMin) + 1.5 * (box.uMax - box.uMin) * unit(engine),
                            box.vMin - 0.25 * (box.vMax - box.vMin) + 1.5 * (box.vMax - box.vMin) * unit(engine)});
        }
        addBoxProbes(box, band, engine, points);
        const std::string what = "trial " + std::to_string(trial);
        mismatches += compareAll(wire, points, floor, what);
        // each curve at its own probes, the whole wire at a tenth of them
        for (size_t c = 0; c < wire.curves.size(); ++c) {
          if (wire.curves[c].kind != CurveKind::BSpline) {
            continue;
          }
          std::vector<Vec2> probes;
          addCurveProbes(wire.curves[c], band, engine, probes);
          mismatches += compareAll(wire, probes, floor, what, 10, static_cast<int>(c));
        }
      }
    }
  }
  BOOST_CHECK_EQUAL(mismatches, 0);
  BOOST_TEST_MESSAGE(wires << " wires compared");
}

BOOST_AUTO_TEST_CASE(PointsOutsideTheWireBoxAreOutsideAndOnTheBandEdgeAgree)
{
  std::mt19937_64 engine(5);
  const CurveWire wire = makeWire(randomLoop(engine, 30, true, 2., {1., 1.}), WireRole::Outer);
  const TrimBox& box = wire.uvBox();
  const double band = wire.boundaryBand(0.);
  for (const Vec2 point : {Vec2{box.uMin - 1., 1.}, Vec2{box.uMax + 1., 1.}, Vec2{1., box.vMin - 1.},
                           Vec2{1., box.vMax + 1.}, Vec2{box.uMin - 2. * band, 0.5 * (box.vMin + box.vMax)}}) {
    BOOST_CHECK(wire.classify(point, 0.) == WireClassification::Outside);
    BOOST_CHECK(classifyByWalk(wire, point, 0.) == WireClassification::Outside);
  }
  std::vector<Vec2> points;
  addBoxProbes(box, band, engine, points);
  BOOST_CHECK_EQUAL(compareAll(wire, points, 0., "wire box"), 0);
}

BOOST_AUTO_TEST_CASE(NonFinitePointsAndBandsFallBackToTheWalk)
{
  std::mt19937_64 engine(9);
  const CurveWire wire = makeWire(randomLoop(engine, 10, true, 1., {0., 0.}), WireRole::Outer);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  for (const Vec2 point : {Vec2{nan, 0.}, Vec2{0., nan}, Vec2{inf, 0.}, Vec2{-inf, 0.3}}) {
    BOOST_CHECK(wire.classify(point, 0.) == classifyByWalk(wire, point, 0.));
  }
  BOOST_CHECK(wire.classify({5., 5.}, inf) == classifyByWalk(wire, {5., 5.}, inf));
}

BOOST_AUTO_TEST_CASE(ADegenerateArcKeepsTheWalksAnswerLeftOfTheBox)
{
  // a unit square whose left side starts with an arc too short to cross, so a ray from the left sees one crossing
  const Curve2D arc = Curve2D::makeArc({-1.e3, 1. - 0.5e-7}, 1.e3, 5.e-11, -5.e-11);
  const std::vector<Curve2D> curves{Curve2D::makeLine({0., 0.}, {1., 0.}), Curve2D::makeLine({1., 0.}, {1., 1.}),
                                    Curve2D::makeLine({1., 1.}, arc.startPoint()), arc,
                                    Curve2D::makeLine(arc.endPoint(), {0., 0.})};
  CurveWire wire;
  WireStatus status;
  BOOST_REQUIRE(wire.initialize(curves, WireRole::Outer, status));
  for (const Vec2 point : {Vec2{-1., 1. - 0.5e-7}, Vec2{-1., 0.5}, Vec2{2., 1. - 0.5e-7}}) {
    BOOST_CHECK(wire.classify(point, 0.) == classifyByWalk(wire, point, 0.));
  }
}

namespace
{
/// The curve wires of a dump of real trims: "PART name", then per wire "WIRE role curves segments" and its curves.
std::vector<std::pair<std::string, CurveWire>> readRealWires(const std::string& path)
{
  std::vector<std::pair<std::string, CurveWire>> wires;
  std::ifstream in(path);
  BOOST_REQUIRE_MESSAGE(in.good(), "cannot read " << path);
  std::string part;
  std::string tag;
  auto number = [&in] {
    std::string text;
    in >> text;
    return std::strtod(text.c_str(), nullptr);
  };
  while (in >> tag) {
    if (tag == "PART") {
      in >> part;
      continue;
    }
    BOOST_REQUIRE_EQUAL(tag, "WIRE");
    int role = 0;
    size_t count = 0;
    size_t segments = 0;
    in >> role >> count >> segments;
    std::vector<Curve2D> curves;
    for (size_t c = 0; c < count; ++c) {
      in >> tag;
      if (tag == "L") {
        const double u0 = number(), v0 = number(), u1 = number(), v1 = number();
        curves.push_back(Curve2D::makeLine({u0, v0}, {u1, v1}));
      } else if (tag == "A") {
        const double cu = number(), cv = number(), r = number(), a0 = number(), a1 = number();
        curves.push_back(Curve2D::makeArc({cu, cv}, r, a0, a1));
      } else {
        BOOST_REQUIRE_EQUAL(tag, "B");
        int degree = 0;
        size_t poleCount = 0, weightCount = 0, knotCount = 0;
        in >> degree >> poleCount >> weightCount >> knotCount;
        std::vector<Vec2> poles(poleCount);
        for (auto& pole : poles) {
          pole.uCoord = number();
          pole.vCoord = number();
        }
        std::vector<double> weights(weightCount);
        for (auto& weight : weights) {
          weight = number();
        }
        std::vector<double> knots(knotCount);
        for (auto& knot : knots) {
          knot = number();
        }
        curves.push_back(Curve2D::makeBSpline(degree, poles, weights, knots));
      }
    }
    CurveWire wire;
    WireStatus status;
    BOOST_REQUIRE(wire.initialize(curves, role == 0 ? WireRole::Outer : WireRole::Inner, status));
    wires.emplace_back(part, std::move(wire));
  }
  return wires;
}
} // namespace

BOOST_AUTO_TEST_CASE(RealTrimsAgreeWithTheFullWalk, *boost::unit_test::label("model"))
{
  // the longest B-spline trim wires of four parts of model-01, their stored curves dumped exactly
  const auto wires = readRealWires(hepcad::test::testModel(HEPCAD_TRIM_WIRES));
  BOOST_REQUIRE(!wires.empty());
  std::mt19937_64 engine(17);
  std::uniform_real_distribution<double> unit(0., 1.);
  int mismatches = 0;
  for (const auto& [part, wire] : wires) {
    const TrimBox& box = wire.uvBox();
    const double size = std::max(box.uMax - box.uMin, box.vMax - box.vMin);
    for (double floor : {0., 1.e-4 * size, 1.e-2 * size}) {
      const double band = wire.boundaryBand(floor);
      std::vector<Vec2> points;
      for (int i = 0; i < 400; ++i) {
        points.push_back({box.uMin - 0.25 * (box.uMax - box.uMin) + 1.5 * (box.uMax - box.uMin) * unit(engine),
                          box.vMin - 0.25 * (box.vMax - box.vMin) + 1.5 * (box.vMax - box.vMin) * unit(engine)});
      }
      addBoxProbes(box, band, engine, points);
      mismatches += compareAll(wire, points, floor, part);
      for (size_t c = 0; c < wire.curves.size(); c += 1 + wire.curves.size() / 40) {
        if (wire.curves[c].kind != CurveKind::BSpline) {
          continue;
        }
        std::vector<Vec2> probes;
        addCurveProbes(wire.curves[c], band, engine, probes);
        mismatches += compareAll(wire, probes, floor, part, 20, static_cast<int>(c));
      }
    }
  }
  BOOST_CHECK_EQUAL(mismatches, 0);
}
