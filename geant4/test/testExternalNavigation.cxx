// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The BVH navigation behind G4VExternalNavigation must navigate exactly as Geant4's own voxel navigation does.

#define BOOST_TEST_MODULE Test external navigation
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/g4/G4CADExternalNavigation.hh"
#include "hepcad/g4/G4CADSurfaceSolid.hh"
#include "hepcad/g4/G4CADTessellated.hh"

#include "Fixtures.h"

#include "G4BrentLocator.hh"
#include "G4Box.hh"
#include "G4ChargeState.hh"
#include "G4ChordFinder.hh"
#include "G4BoundingEnvelope.hh"
#include "G4Cons.hh"
#include "G4DisplacedSolid.hh"
#include "G4EquationOfMotion.hh"
#include "G4FastSimulationManager.hh"
#include "G4FieldManager.hh"
#include "G4FieldTrack.hh"
#include "G4GeometryManager.hh"
#include "G4GeometryTolerance.hh"
#include "G4GeometryWorkspace.hh"
#include "G4IntersectionSolid.hh"
#include "G4SolidsWorkspace.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4NavigationHistory.hh"
#include "G4Navigator.hh"
#include "G4NormalNavigation.hh"
#include "G4MultiLevelLocator.hh"
#include "G4Orb.hh"
#include "G4PVParameterised.hh"
#include "G4PVPlacement.hh"
#include "G4PVReplica.hh"
#include "G4PropagatorInField.hh"
#include "G4ReflectionFactory.hh"
#include "G4Region.hh"
#include "G4RotationMatrix.hh"
#include "G4StateManager.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4Transform3D.hh"
#include "G4TransportationManager.hh"
#include "G4TouchableHistory.hh"
#include "G4Trd.hh"
#include "G4Tubs.hh"
#include "G4UniformMagField.hh"
#include "G4UnionSolid.hh"
#include "G4VExceptionHandler.hh"
#include "G4VPVParameterisation.hh"

#include <cmath>
#include <condition_variable>
#include <cstdlib>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <typeinfo>
#include <vector>

using namespace hepcad;

namespace
{
/// A fatal G4Exception, thrown by the test's exception handler so that a refusal can be checked.
struct Refusal : std::runtime_error {
  std::string code;
  Refusal(const std::string& c, const std::string& description) : std::runtime_error(c + ": " + description), code(c) {}
};

/// Throws Refusal for fatal G4Exceptions and records warnings.
class TestExceptionHandler final : public G4VExceptionHandler
{
 public:
  G4bool Notify(const char*, const char* code, G4ExceptionSeverity severity, const char* description) override
  {
    if (severity == JustWarning) {
      warnings.push_back(std::string(code) + ": " + description);
      return false;
    }
    throw Refusal(code, description);
  }
  /// Whether a warning with \a code (and \a text in its message) was raised since the last clear().
  bool warned(const std::string& code, const std::string& text = "") const
  {
    for (const auto& w : warnings) {
      if (w.rfind(code + ":", 0) == 0 && w.find(text) != std::string::npos) {
        return true;
      }
    }
    return false;
  }
  void clear() { warnings.clear(); }
  std::vector<std::string> warnings;
};

TestExceptionHandler& handler()
{
  static auto* instance = new TestExceptionHandler; // registers itself with the state manager
  return *instance;
}

struct InstallHandler {
  InstallHandler()
  {
    handler();
  }
};
} // namespace

BOOST_TEST_GLOBAL_FIXTURE(InstallHandler);

namespace
{
G4Material* air()
{
  static G4Material* material =
    new G4Material("ExtNavAir", 7., 14.0 * CLHEP::g / CLHEP::mole, 1.2e-3 * CLHEP::g / CLHEP::cm3);
  return material;
}

/// The test geometry: a world with many rotated daughters of several kinds, some with a daughter of their own, a
/// container box with daughters of its own, and two boxes that share a face.
struct Geometry {
  G4VPhysicalVolume* world = nullptr;
  G4LogicalVolume* worldLogical = nullptr;
  G4LogicalVolume* container = nullptr;
};

G4RotationMatrix* randomRotation(std::mt19937_64& engine)
{
  std::uniform_real_distribution<double> angle(0., CLHEP::twopi);
  auto* rotation = new G4RotationMatrix();
  rotation->rotateX(angle(engine));
  rotation->rotateY(angle(engine));
  rotation->rotateZ(angle(engine));
  return rotation;
}

const Geometry& geometry()
{
  static const Geometry built = [] {
    Geometry g;
    std::mt19937_64 engine(20261030);
    std::uniform_real_distribution<double> unit(0., 1.);
    auto in = [&](double lo, double hi) { return lo + (hi - lo) * unit(engine); };
    g.worldLogical = new G4LogicalVolume(new G4Box("extWorld", 1000., 1000., 1000.), air(), "extWorld");
    auto* nestedLogical = new G4LogicalVolume(new G4Box("extNested", 5., 5., 5.), air(), "extNested");
    constexpr int perAxis = 8;
    constexpr double pitch = 200.;
    int copy = 0;
    for (int ix = 0; ix < perAxis; ++ix) {
      for (int iy = 0; iy < perAxis; ++iy) {
        for (int iz = 0; iz < perAxis; ++iz, ++copy) {
          const G4ThreeVector centre((ix - 0.5 * (perAxis - 1)) * pitch + in(-5., 5.),
                                     (iy - 0.5 * (perAxis - 1)) * pitch + in(-5., 5.),
                                     (iz - 0.5 * (perAxis - 1)) * pitch + in(-5., 5.));
          const std::string name = "extD" + std::to_string(copy);
          if (copy == 0) {
            // the container, unrotated, with 27 daughters of its own
            g.container = new G4LogicalVolume(new G4Box("extContainer", 95., 95., 95.), air(), "extContainer");
            int inner = 0;
            for (int jx = -1; jx <= 1; ++jx) {
              for (int jy = -1; jy <= 1; ++jy) {
                for (int jz = -1; jz <= 1; ++jz, ++inner) {
                  G4VSolid* solid = inner % 2 == 0
                                      ? static_cast<G4VSolid*>(new G4Box("extC" + std::to_string(inner), 12., 18., 20.))
                                      : static_cast<G4VSolid*>(new G4Tubs("extC" + std::to_string(inner), 5., 20., 15.,
                                                                          0., CLHEP::twopi));
                  auto* logical = new G4LogicalVolume(solid, air(), "extC" + std::to_string(inner));
                  new G4PVPlacement(randomRotation(engine), G4ThreeVector(60. * jx, 60. * jy, 60. * jz), logical,
                                    "extC" + std::to_string(inner), g.container, false, inner);
                }
              }
            }
            new G4PVPlacement(nullptr, centre, g.container, "extContainer", g.worldLogical, false, copy);
            continue;
          }
          if (copy == 1) {
            // two unrotated boxes sharing the face x = centre.x
            auto* half = new G4LogicalVolume(new G4Box("extHalf", 25., 40., 40.), air(), "extHalf");
            new G4PVPlacement(nullptr, centre + G4ThreeVector(-25., 0., 0.), half, "extHalfA", g.worldLogical, false,
                              copy);
            new G4PVPlacement(nullptr, centre + G4ThreeVector(25., 0., 0.), half, "extHalfB", g.worldLogical, false,
                              copy + 10000);
            continue;
          }
          G4VSolid* solid = nullptr;
          bool hollow = false;
          switch (copy % 5) {
            case 0:
              solid = new G4Box(name, in(15., 50.), in(15., 50.), in(15., 50.));
              break;
            case 1: {
              const double rmin = copy % 2 == 0 ? 0. : in(5., 20.);
              hollow = rmin > 0.;
              const double dphi = copy % 3 == 0 ? CLHEP::twopi : in(1., 5.);
              hollow = hollow || dphi < CLHEP::twopi;
              solid = new G4Tubs(name, rmin, in(30., 55.), in(20., 45.), in(0., 1.), dphi);
              break;
            }
            case 2:
              solid = new G4Cons(name, 0., in(20., 40.), 0., in(5., 40.), in(20., 45.), 0., CLHEP::twopi);
              hollow = true;
              break;
            case 3:
              solid = new G4Orb(name, in(20., 85.));
              break;
            default:
              solid = new G4Trd(name, in(10., 40.), in(10., 40.), in(10., 40.), in(10., 40.), in(15., 40.));
              hollow = true;
              break;
          }
          auto* logical = new G4LogicalVolume(solid, air(), name);
          if (!hollow && copy % 7 == 0) {
            new G4PVPlacement(nullptr, {}, nestedLogical, name + "/nested", logical, false, 0);
          }
          new G4PVPlacement(randomRotation(engine), centre, logical, name, g.worldLogical, false, copy);
        }
      }
    }
    g.world = new G4PVPlacement(nullptr, {}, g.worldLogical, "extWorld", nullptr, false, 0);
    G4GeometryManager::GetInstance()->CloseGeometry(true, false, g.world);
    return g;
  }();
  return built;
}

struct Ray {
  G4ThreeVector start;
  G4ThreeVector direction;
  double meanFreePath; ///< physics limits each step to an exponential length of this mean; 0: no limit
};

std::vector<Ray> rays(long count, unsigned long seed, double extent = 990.)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> coordinate(-extent, extent);
  std::normal_distribution<double> gauss(0., 1.);
  std::vector<Ray> out(count);
  for (long index = 0; index < count; ++index) {
    auto& ray = out[index];
    // a quarter from the origin, the rest anywhere; every other ray with a physics limit
    if (index % 4 != 0) {
      ray.start.set(coordinate(engine), coordinate(engine), coordinate(engine));
    }
    ray.direction = G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit();
    ray.meanFreePath = index % 2 == 0 ? 0. : 60.;
  }
  return out;
}

/// One step as the tracking sees it: how far it went, whether geometry limited it, and where it ended.
struct StepRecord {
  double length = 0.;
  bool geometryLimited = false;
  bool entered = false;
  bool exited = false;
  const G4VPhysicalVolume* volume = nullptr;
  int depth = 0;
  bool normalValid = false;
  G4ThreeVector normal; ///< the navigator's global exit normal after a boundary
  bool operator==(const StepRecord&) const = default;
};

using Trace = std::vector<StepRecord>;

/// Follow \a ray with \a navigator as G4Transportation does, with a straight track.
Trace trace(G4Navigator& navigator, const Ray& ray, unsigned long seed)
{
  std::mt19937_64 engine(seed);
  std::exponential_distribution<double> free(ray.meanFreePath > 0. ? 1. / ray.meanFreePath : 1.);
  Trace out;
  G4ThreeVector point = ray.start;
  const G4ThreeVector& direction = ray.direction;
  const G4VPhysicalVolume* volume = navigator.LocateGlobalPointAndSetup(point, &direction, false);
  for (int step = 0; step < 5000 && volume != nullptr; ++step) {
    const double proposed = ray.meanFreePath > 0. ? free(engine) : kInfinity;
    double safety = 0.;
    const double length = navigator.ComputeStep(point, direction, proposed, safety);
    StepRecord record;
    record.entered = navigator.EnteredDaughterVolume();
    record.exited = navigator.ExitedMotherVolume();
    if (length == kInfinity && proposed == kInfinity) {
      break;
    }
    // a step of the proposed length that crosses nothing is not limited by geometry, whatever the navigator said
    record.geometryLimited = length < proposed || record.entered || record.exited;
    record.length = record.geometryLimited ? length : proposed;
    point += record.length * direction;
    if (record.geometryLimited) {
      navigator.SetGeometricallyLimitedStep();
      volume = navigator.LocateGlobalPointAndSetup(point, &direction, true);
    } else {
      navigator.LocateGlobalPointWithinVolume(point);
    }
    record.volume = volume;
    record.depth = volume != nullptr ? navigator.CreateTouchableHistoryHandle()->GetHistoryDepth() : -1;
    if (volume != nullptr && (record.entered || record.exited)) {
      record.normal = navigator.GetGlobalExitNormal(point, &record.normalValid);
    }
    out.push_back(record);
  }
  return out;
}

std::vector<Trace> traceAll(G4Navigator& navigator, const std::vector<Ray>& all)
{
  std::vector<Trace> out;
  out.reserve(all.size());
  for (std::size_t index = 0; index < all.size(); ++index) {
    out.push_back(trace(navigator, all[index], 1000 + index));
  }
  return out;
}

/// A navigator over the test world.
std::unique_ptr<G4Navigator> navigatorOver(G4VPhysicalVolume* world)
{
  auto navigator = std::make_unique<G4Navigator>();
  navigator->SetWorldVolume(world);
  navigator->SetVerboseLevel(0);
  navigator->SetPushVerbosity(false);
  return navigator;
}

struct Comparison {
  long rays = 0;
  long steps = 0;
  long differingRays = 0;
  long firstDifferingRay = -1;
};

Comparison compare(const std::vector<Trace>& test, const std::vector<Trace>& reference)
{
  Comparison result;
  result.rays = long(test.size());
  for (std::size_t index = 0; index < test.size(); ++index) {
    result.steps += long(test[index].size());
    if (test[index] != reference[index]) {
      ++result.differingRays;
      if (result.firstDifferingRay < 0) {
        result.firstDifferingRay = long(index);
      }
    }
  }
  return result;
}

std::string describe(const Trace& trace)
{
  std::string out;
  for (const auto& r : trace) {
    std::ostringstream normal;
    normal.precision(17);
    if (r.normalValid) {
      normal << "n(" << r.normal.x() << "," << r.normal.y() << "," << r.normal.z() << ")";
    }
    out += std::to_string(r.length) + (r.geometryLimited ? "g" : "p") + (r.entered ? "E" : "") + (r.exited ? "X" : "") +
           ":" + (r.volume != nullptr ? std::string(r.volume->GetName()) : "out") + "/" + std::to_string(r.depth) +
           normal.str() + " ";
  }
  return out;
}

/// The mothers the tests hand to the BVH navigation.
std::vector<G4LogicalVolume*> mothers()
{
  return {geometry().worldLogical, geometry().container};
}

/// An installed dispatcher on a fresh navigator; the volumes stay marked until the guard is destroyed.
struct External {
  std::unique_ptr<G4Navigator> navigator;
  G4CADNavigationDispatcher* dispatcher = nullptr;
  std::vector<G4LogicalVolume*> marked;
  explicit External(BVHNavigationOptions bvh = {}, std::vector<G4LogicalVolume*> volumes = mothers(),
                    G4VPhysicalVolume* world = geometry().world)
    : marked(std::move(volumes))
  {
    navigator = navigatorOver(world);
    ExternalNavigationOptions options;
    options.bvh = bvh;
    options.dropVoxels = false; // the reference navigation below needs them
    dispatcher = MakeExternalNavigation(marked, options);
    navigator->SetExternalNavigation(dispatcher);
  }
  ~External() { RestoreDaughtersType(marked); }
};

void expectSameTracks(Accel accel)
{
  const auto all = rays(20000, 4711);
  std::vector<Trace> reference;
  {
    auto navigator = navigatorOver(geometry().world);
    reference = traceAll(*navigator, all);
  }
  BVHNavigationOptions bvh;
  bvh.accel = accel;
  External external(bvh);
  const auto test = traceAll(*external.navigator, all);
  const Comparison c = compare(test, reference);
  BOOST_TEST_MESSAGE("rays " << c.rays << " steps " << c.steps << " differing rays " << c.differingRays);
  BOOST_CHECK_GT(c.steps, 5 * c.rays);
  BOOST_CHECK_EQUAL(c.differingRays, 0);
  if (c.firstDifferingRay >= 0) {
    BOOST_TEST_MESSAGE("ray " << c.firstDifferingRay << "\n test " << describe(test[c.firstDifferingRay])
                              << "\n  ref " << describe(reference[c.firstDifferingRay]));
  }
}
} // namespace

BOOST_AUTO_TEST_CASE(MothersAreSelected)
{
  const Geometry& g = geometry();
  BOOST_CHECK(SelectMothers(g.world, "").empty());
  const auto world = SelectMothers(g.world, "world");
  BOOST_REQUIRE_EQUAL(world.size(), 1u);
  BOOST_CHECK(world[0] == g.worldLogical);
  const auto many = SelectMothers(g.world, "daughters:20");
  BOOST_REQUIRE_EQUAL(many.size(), 2u);
  BOOST_CHECK(many[0] == g.worldLogical);
  BOOST_CHECK(many[1] == g.container);
  BOOST_CHECK_EQUAL(SelectMothers(g.world, "daughters:30").size(), 1u);
  const auto named = SelectMothers(g.world, "names:extContainer");
  BOOST_REQUIRE_EQUAL(named.size(), 1u);
  BOOST_CHECK(named[0] == g.container);
}

BOOST_AUTO_TEST_CASE(LocateIsGeant4s)
{
  const Geometry& g = geometry();
  std::mt19937_64 engine(99);
  std::uniform_real_distribution<double> coordinate(-1000., 1000.);
  std::vector<G4ThreeVector> points(100000);
  for (auto& p : points) {
    p.set(coordinate(engine), coordinate(engine), coordinate(engine));
  }
  std::vector<const G4VPhysicalVolume*> reference;
  {
    auto navigator = navigatorOver(g.world);
    for (const auto& p : points) {
      reference.push_back(navigator->LocateGlobalPointAndSetup(p, nullptr, false));
    }
  }
  External external;
  long differing = 0;
  long inDaughters = 0;
  for (std::size_t index = 0; index < points.size(); ++index) {
    const G4VPhysicalVolume* found = external.navigator->LocateGlobalPointAndSetup(points[index], nullptr, false);
    differing += found != reference[index];
    inDaughters += found != g.world;
  }
  BOOST_TEST_MESSAGE("points in daughters " << inDaughters);
  BOOST_CHECK_GT(inDaughters, 1000);
  BOOST_CHECK_EQUAL(differing, 0);
}

BOOST_AUTO_TEST_CASE(StepsAreGeant4sBvh2)
{
  expectSameTracks(Accel::Bvh2);
}

BOOST_AUTO_TEST_CASE(StepsAreGeant4sEmbree)
{
  if (!embreeAvailable()) {
    BOOST_TEST_MESSAGE("this build has no Embree");
    return;
  }
  expectSameTracks(Accel::Embree);
}

// Safety: never above the distance to a boundary in any direction, never below G4NormalNavigation's.
BOOST_AUTO_TEST_CASE(SafetyIsALowerBound)
{
  const Geometry& g = geometry();
  std::mt19937_64 engine(7);
  std::uniform_real_distribution<double> coordinate(-990., 990.);
  std::normal_distribution<double> gauss(0., 1.);
  std::vector<G4ThreeVector> points;
  {
    auto navigator = navigatorOver(g.world);
    while (points.size() < 3000) {
      const G4ThreeVector p(coordinate(engine), coordinate(engine), coordinate(engine));
      if (navigator->LocateGlobalPointAndSetup(p, nullptr, false) == g.world) {
        points.push_back(p);
      }
    }
  }
  // the shortest step to a boundary over many directions, and Geant4's voxel safety
  std::vector<double> shortest(points.size(), kInfinity);
  std::vector<double> voxel(points.size());
  std::vector<double> normal(points.size());
  {
    auto navigator = navigatorOver(g.world);
    G4NormalNavigation normalNavigation;
    G4NavigationHistory history;
    history.SetFirstEntry(g.world);
    for (std::size_t index = 0; index < points.size(); ++index) {
      navigator->LocateGlobalPointAndSetup(points[index], nullptr, false);
      voxel[index] = navigator->ComputeSafety(points[index]);
      normal[index] = normalNavigation.ComputeSafety(points[index], history);
      for (int k = 0; k < 200; ++k) {
        const G4ThreeVector direction = G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit();
        navigator->LocateGlobalPointAndSetup(points[index], &direction, false);
        double unused = 0.;
        shortest[index] = std::min(shortest[index], navigator->ComputeStep(points[index], direction, kInfinity, unused));
      }
    }
  }
  External external;
  long aboveShortest = 0, belowNormal = 0, belowVoxel = 0;
  double ratio = 0.;
  std::vector<double> exactSafety(points.size());
  for (std::size_t index = 0; index < points.size(); ++index) {
    external.navigator->LocateGlobalPointAndSetup(points[index], nullptr, false);
    exactSafety[index] = external.navigator->ComputeSafety(points[index]);
    aboveShortest += exactSafety[index] > shortest[index];
    belowNormal += exactSafety[index] < normal[index];
    belowVoxel += exactSafety[index] < voxel[index];
    ratio += exactSafety[index] / std::max(voxel[index], 1.e-9);
  }
  BOOST_TEST_MESSAGE("mean safety ratio to G4VoxelSafety " << ratio / points.size() << ", below it on " << belowVoxel);
  BOOST_CHECK_EQUAL(aboveShortest, 0);
  BOOST_CHECK_EQUAL(belowNormal, 0);
}

// G4Navigator::ComputeSafety(p, maxLength) is a search radius, not a cap: G4VoxelSafety looks only at daughters within
// it and answers above it, up to the mother's safety, and multiple scattering takes that answer (G4UrbanMscModel:
// tPathLength < presafety, tlimit from facsafety * presafety). Ours answers the same way; below the radius it is exact.
BOOST_AUTO_TEST_CASE(SafetySearchesWithinMaxLength)
{
  const Geometry& g = geometry();
  std::mt19937_64 engine(5);
  std::uniform_real_distribution<double> coordinate(-990., 990.);
  std::vector<G4ThreeVector> points(3000);
  std::vector<double> stockFull, stockShort;
  {
    // before anything is marked: a plain navigator dereferences a null external navigation in a marked volume
    auto stock = navigatorOver(g.world);
    for (auto& p : points) {
      p.set(coordinate(engine), coordinate(engine), coordinate(engine));
      stock->LocateGlobalPointAndSetup(p, nullptr, false);
      stockFull.push_back(stock->ComputeSafety(p));
      stockShort.push_back(stock->ComputeSafety(p, 1.));
    }
  }
  External external;
  long farPoints = 0, stockAbove = 0, stockOver = 0, capped = 0, over = 0, belowFull = 0, inexactNear = 0;
  for (std::size_t k = 0; k < points.size(); ++k) {
    external.navigator->LocateGlobalPointAndSetup(points[k], nullptr, false);
    const double full = external.navigator->ComputeSafety(points[k]);
    const double inRadius = external.navigator->ComputeSafety(points[k], 1.);
    belowFull += inRadius < full;
    if (full < 1.) {
      inexactNear += inRadius != full;
      continue;
    }
    if (stockFull[k] <= 2.) {
      continue;
    }
    ++farPoints;
    stockAbove += stockShort[k] > 1.;
    stockOver += stockShort[k] > stockFull[k] * (1. + 1.e-12);
    capped += inRadius <= 1.;
    over += inRadius > full * (1. + 1.e-12);
  }
  BOOST_TEST_MESSAGE("points with a safety above 2 mm " << farPoints << ", above the 1 mm radius: G4VoxelSafety "
                                                        << stockAbove << ", above its own unbounded answer "
                                                        << stockOver << ", ours above its unbounded answer " << over);
  BOOST_CHECK_GT(farPoints, 1000);
  BOOST_CHECK_EQUAL(stockAbove, farPoints);
  BOOST_CHECK_GT(stockOver, farPoints / 10);
  BOOST_CHECK_EQUAL(capped, 0);
  BOOST_CHECK_GT(over, farPoints / 10);
  BOOST_CHECK_EQUAL(belowFull, 0);
  BOOST_CHECK_EQUAL(inexactNear, 0);
}

// A bounded safety walk stops early but still returns a lower bound that reaches the bound.
BOOST_AUTO_TEST_CASE(BoundedSafety)
{
  const Geometry& g = geometry();
  G4CADBVHNavigation navigation(g.worldLogical, BVHNavigationOptions{Accel::Bvh2});
  std::mt19937_64 engine(3);
  std::uniform_real_distribution<double> coordinate(-990., 990.);
  long wrong = 0;
  for (int k = 0; k < 2000; ++k) {
    const G4ThreeVector p(coordinate(engine), coordinate(engine), coordinate(engine));
    const double exact = navigation.Safety(p);
    const double bound = 0.5 * exact + 1.;
    const double bounded = navigation.Safety(p, bound);
    wrong += bounded > exact || bounded < std::min(exact, bound);
  }
  BOOST_CHECK_EQUAL(wrong, 0);
  BOOST_CHECK_GT(navigation.Counters().safetyBounded, 0u);
}

// An accuracy-limited safety equals the unbounded walk below the limit and is at least min(walk, limit) everywhere.
// Above the limit it may exceed the walk, because a box distance can exceed a solid's conservative DistanceToIn(p);
// both are below the true distance.
BOOST_AUTO_TEST_CASE(AccuracyLimitedSafety)
{
  const Geometry& g = geometry();
  G4CADBVHNavigation navigation(g.worldLogical, BVHNavigationOptions{Accel::Bvh2});
  std::mt19937_64 engine(5);
  std::uniform_real_distribution<double> coordinate(-990., 990.);
  std::uniform_real_distribution<double> nudge(-2., 2.);
  long inexactBelow = 0, belowLimit = 0;
  G4ThreeVector last;
  for (int k = 0; k < 4000; ++k) {
    const G4ThreeVector p = k % 2 == 0 ? G4ThreeVector(coordinate(engine), coordinate(engine), coordinate(engine))
                                       : G4ThreeVector(nudge(engine), nudge(engine), nudge(engine));
    const G4ThreeVector q = k % 2 == 0 ? p : last + p;
    last = q;
    const double exact = navigation.Safety(q);
    const double limit = 0.3 * exact + 0.5;
    const double limited = navigation.LimitedSafety(q, limit);
    inexactBelow += exact < limit && std::abs(limited - exact) > 1.e-9 * (1. + exact);
    belowLimit += limited < std::min(exact, limit) * (1. - 1.e-12) - 1.e-12;
  }
  BOOST_TEST_MESSAGE("limit boxes " << navigation.Counters().safetyLimitBoxes);
  BOOST_CHECK_EQUAL(inexactBelow, 0);
  BOOST_CHECK_EQUAL(belowLimit, 0);
  BOOST_CHECK_GT(navigation.Counters().safetyLimitBoxes, 0u);
}

// Shadow mode answers with Geant4's voxel navigation and counts where ours would have differed: nowhere.
BOOST_AUTO_TEST_CASE(ShadowModeAgrees)
{
  const Geometry& g = geometry();
  const auto all = rays(5000, 17);
  std::vector<Trace> reference;
  {
    auto navigator = navigatorOver(g.world);
    reference = traceAll(*navigator, all);
  }
  BVHNavigationOptions bvh;
  bvh.shadow = true;
  External external(bvh);
  BOOST_CHECK(traceAll(*external.navigator, all) == reference);
  for (G4LogicalVolume* mother : mothers()) {
    auto* navigation = dynamic_cast<G4CADBVHNavigation*>(external.dispatcher->Find(mother));
    BOOST_REQUIRE(navigation != nullptr);
    const auto& c = navigation->Counters();
    BOOST_TEST_MESSAGE(mother->GetName() << ": steps " << c.steps << " phantom " << c.shadowStepPhantom);
    BOOST_CHECK_GT(c.steps, 0u);
    BOOST_CHECK_EQUAL(c.shadowLocateMismatch, 0u);
    BOOST_CHECK_EQUAL(c.shadowStepMismatch, 0u);
  }
}

namespace
{
/// An external navigation that only counts its calls and answers as G4NormalNavigation does.
class CountingNavigation final : public G4VExternalNavigation
{
 public:
  explicit CountingNavigation(int* clones) : fClones(clones) {}
  G4bool LevelLocate(G4NavigationHistory& history, const G4VPhysicalVolume* blockedVol, const G4int blockedNum,
                     const G4ThreeVector& globalPoint, const G4ThreeVector* globalDirection, const G4bool onEdge,
                     G4ThreeVector& localPoint) override
  {
    ++locates;
    return fNormal.LevelLocate(history, blockedVol, blockedNum, globalPoint, globalDirection, onEdge, localPoint);
  }
  G4double ComputeStep(const G4ThreeVector& p, const G4ThreeVector& v, const G4double proposed, G4double& safety,
                       G4NavigationHistory& history, G4bool& validExitNormal, G4ThreeVector& exitNormal,
                       G4bool& exiting, G4bool& entering, G4VPhysicalVolume*(*blocked), G4int& replica) override
  {
    ++steps;
    return fNormal.ComputeStep(p, v, proposed, safety, history, validExitNormal, exitNormal, exiting, entering,
                               blocked, replica);
  }
  G4double ComputeSafety(const G4ThreeVector& p, const G4NavigationHistory& history, const G4double max) override
  {
    ++safeties;
    return fNormal.ComputeSafety(p, history, max);
  }
  G4VExternalNavigation* Clone() override
  {
    ++*fClones;
    return new CountingNavigation(fClones);
  }
  long locates = 0, steps = 0, safeties = 0;

 private:
  G4NormalNavigation fNormal;
  int* fClones;
};
} // namespace

// Volumes not in the map go to the previous external navigation; Clone() copies the map and clones the chain.
BOOST_AUTO_TEST_CASE(DispatcherMapChainAndClone)
{
  const Geometry& g = geometry();
  int clones = 0;
  auto* previous = new CountingNavigation(&clones);
  // the previous navigation owns the container, ours the world
  g.container->ChangeDaughtersType(kExternal);
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  G4CADNavigationDispatcher* dispatcher = MakeExternalNavigation({g.worldLogical}, options, previous);
  BOOST_CHECK_EQUAL(dispatcher->Size(), 1u);
  BOOST_CHECK(dispatcher->Previous() == previous);
  BOOST_CHECK(dispatcher->Find(g.worldLogical) != nullptr);
  BOOST_CHECK(dispatcher->Find(g.container) == nullptr);

  auto navigator = navigatorOver(g.world);
  navigator->SetExternalNavigation(dispatcher);
  // rays through the container centre
  const G4ThreeVector centre = g.world->GetLogicalVolume()->GetDaughter(0)->GetTranslation();
  const auto all = rays(200, 5);
  std::vector<Ray> through;
  for (const auto& r : all) {
    through.push_back({centre - 300. * r.direction, r.direction, 0.});
  }
  const auto test = traceAll(*navigator, through);
  BOOST_CHECK_GT(previous->locates, 0);
  BOOST_CHECK_GT(previous->steps, 0);

  // a clone of the navigator clones the dispatcher, its map and the previous navigation
  std::unique_ptr<G4Navigator> clone(navigator->Clone());
  auto* cloned = dynamic_cast<G4CADNavigationDispatcher*>(clone->GetExternalNavigation());
  BOOST_REQUIRE(cloned != nullptr);
  BOOST_CHECK(cloned != dispatcher);
  BOOST_CHECK_EQUAL(cloned->Size(), 1u);
  BOOST_CHECK(cloned->Find(g.worldLogical) != nullptr);
  BOOST_CHECK(cloned->Find(g.worldLogical) != dispatcher->Find(g.worldLogical));
  BOOST_CHECK(cloned->Previous() != nullptr && cloned->Previous() != previous);
  BOOST_CHECK_EQUAL(clones, 1);
  clone->SetWorldVolume(g.world);
  const auto again = traceAll(*clone, through);
  BOOST_CHECK(again == test);

  // the same rays with Geant4's own navigation everywhere
  RestoreDaughtersType({g.worldLogical, g.container});
  auto stock = navigatorOver(g.world);
  BOOST_CHECK(traceAll(*stock, through) == test);
}

namespace
{
/// Points of a charged track through the geometry in a field, as G4Transportation would follow it.
std::vector<G4ThreeVector> fieldTrack(G4Navigator& navigator, G4PropagatorInField& propagator, const G4ThreeVector& start,
                                      const G4ThreeVector& direction)
{
  std::vector<G4ThreeVector> points;
  const double mass = 139.57 * CLHEP::MeV;
  const double kinetic = 200. * CLHEP::MeV;
  const double momentum = std::sqrt(kinetic * (kinetic + 2. * mass));
  G4ThreeVector position = start;
  G4ThreeVector dir = direction;
  propagator.ClearPropagatorState();
  propagator.GetChordFinder()->ResetStepEstimate();
  navigator.LocateGlobalPointAndSetup(position, &dir, false);
  for (int step = 0; step < 2000; ++step) {
    propagator.GetCurrentEquationOfMotion()->SetChargeMomentumMass(G4ChargeState(1., 0., 0.), momentum, mass);
    G4FieldTrack track(position, 0., dir, kinetic, mass, 1., G4ThreeVector(), 0., 0., 0.);
    double safety = 0.;
    const G4VPhysicalVolume* current = navigator.LocateGlobalPointAndSetup(position, &dir, true);
    if (current == nullptr) {
      break;
    }
    propagator.ComputeStep(track, 1000., safety);
    position = propagator.EndPosition();
    dir = propagator.EndMomentumDir();
    points.push_back(position);
    if (propagator.IsLastStepInVolume()) {
      navigator.SetGeometricallyLimitedStep();
    }
    if (navigator.LocateGlobalPointAndSetup(position, &dir, true) == nullptr) {
      break;
    }
  }
  return points;
}
} // namespace

// In a field the propagator's locator must use the dispatcher too: the install rebuilds it, and tracks are identical.
BOOST_AUTO_TEST_CASE(FieldPropagation)
{
  const Geometry& g = geometry();
  auto* manager = G4TransportationManager::GetTransportationManager();
  G4Navigator* navigator = manager->GetNavigatorForTracking();
  navigator->SetWorldVolume(g.world);
  navigator->SetPushVerbosity(false);
  auto* field = new G4UniformMagField(G4ThreeVector(0., 0., 1. * CLHEP::tesla));
  manager->GetFieldManager()->SetDetectorField(field);
  manager->GetFieldManager()->CreateChordFinder(field);
  G4PropagatorInField* propagator = manager->GetPropagatorInField();

  const auto all = rays(100, 11);
  std::vector<std::vector<G4ThreeVector>> reference;
  for (const auto& r : all) {
    reference.push_back(fieldTrack(*navigator, *propagator, r.start, r.direction));
  }
  long irreproducible = 0;
  for (std::size_t index = 0; index < all.size(); ++index) {
    irreproducible += fieldTrack(*navigator, *propagator, all[index].start, all[index].direction) != reference[index];
  }
  BOOST_REQUIRE_EQUAL(irreproducible, 0);
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  G4VIntersectionLocator* before = propagator->GetIntersectionLocator();
  G4CADNavigationDispatcher* dispatcher = InstallExternalNavigation(mothers(), options);
  BOOST_CHECK(navigator->GetExternalNavigation() == dispatcher);
  BOOST_CHECK(propagator->GetIntersectionLocator() != before);
  long differing = 0, points = 0;
  for (std::size_t index = 0; index < all.size(); ++index) {
    const auto test = fieldTrack(*navigator, *propagator, all[index].start, all[index].direction);
    differing += test != reference[index];
    points += long(test.size());
  }
  BOOST_TEST_MESSAGE("field points " << points);
  BOOST_CHECK_GT(points, 300);
  BOOST_CHECK_EQUAL(differing, 0);

  // a second install extends the same dispatcher instead of chaining a new one
  G4CADNavigationDispatcher* again = InstallExternalNavigation({g.container}, options);
  BOOST_CHECK(again == dispatcher);
  BOOST_CHECK_EQUAL(dispatcher->Size(), 2u);
  RestoreDaughtersType(mothers());
  manager->GetFieldManager()->SetDetectorField(nullptr);
}

namespace
{
/// Skips a test when Geant4 is built without multithreading.
boost::test_tools::assertion_result multithreaded(boost::unit_test::test_unit_id)
{
#ifdef G4MULTITHREADED
  return true;
#else
  boost::test_tools::assertion_result result(false);
  result.message() << "Geant4 is built without multithreading";
  return result;
#endif
}
} // namespace

// A thread's transportation manager clones the first tracking navigator and with it the dispatcher.
BOOST_AUTO_TEST_CASE(WorkerThreadClone, *boost::unit_test::precondition(multithreaded))
{
  const Geometry& g = geometry();
  auto* manager = G4TransportationManager::GetTransportationManager();
  G4Navigator* master = manager->GetNavigatorForTracking();
  master->SetWorldVolume(g.world);
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  G4CADNavigationDispatcher* dispatcher = InstallExternalNavigation(mothers(), options);
  BOOST_REQUIRE(dispatcher != nullptr);
  BOOST_REQUIRE(G4TransportationManager::GetFirstTrackingNavigator() == master);
  BOOST_REQUIRE(master->GetWorldVolume() == g.world);
  const auto all = rays(2000, 13);
  const auto onMaster = traceAll(*master, all);

  bool cloned = false, distinct = false, sameMap = false, sameTracks = false;
  std::thread worker([&] {
    // what G4WorkerThread does first: this thread's copy of the split geometry data
    G4GeometryWorkspace::GetPool()->CreateAndUseWorkspace();
    G4SolidsWorkspace::GetPool()->CreateAndUseWorkspace();
    G4Navigator* own = G4TransportationManager::GetTransportationManager()->GetNavigatorForTracking();
    auto* external = dynamic_cast<G4CADNavigationDispatcher*>(own->GetExternalNavigation());
    cloned = external != nullptr;
    if (!cloned) {
      return;
    }
    distinct = external != dispatcher && own != master;
    sameMap = external->Size() == dispatcher->Size() && external->Find(g.container) != nullptr &&
              external->Find(g.container) != dispatcher->Find(g.container);
    own->SetWorldVolume(g.world);
    own->SetPushVerbosity(false);
    sameTracks = traceAll(*own, all) == onMaster;
  });
  worker.join();
  BOOST_CHECK(cloned);
  BOOST_CHECK(distinct);
  BOOST_CHECK(sameMap);
  BOOST_CHECK(sameTracks);
  RestoreDaughtersType(mothers());
}

// ---------------------------------------------------------------------------------------------------------------------
// A dense geometry: touching, overlapping and very thin daughters, displaced, reflected, boolean and CAD solids,
// daughters without finite bounding limits, and marked mothers nested in marked mothers.

namespace
{
/// A solid that answers as \a inner but reports no bounding limits, as G4VSolid's default does.
class UnboundedSolid final : public G4VSolid
{
 public:
  explicit UnboundedSolid(G4VSolid* inner) : G4VSolid("unbounded_" + inner->GetName()), fInner(inner) {}
  EInside Inside(const G4ThreeVector& p) const override { return fInner->Inside(p); }
  G4ThreeVector SurfaceNormal(const G4ThreeVector& p) const override { return fInner->SurfaceNormal(p); }
  G4double DistanceToIn(const G4ThreeVector& p, const G4ThreeVector& v) const override
  {
    return fInner->DistanceToIn(p, v);
  }
  G4double DistanceToIn(const G4ThreeVector& p) const override { return fInner->DistanceToIn(p); }
  G4double DistanceToOut(const G4ThreeVector& p, const G4ThreeVector& v, const G4bool calcNorm, G4bool* validNorm,
                         G4ThreeVector* n) const override
  {
    return fInner->DistanceToOut(p, v, calcNorm, validNorm, n);
  }
  G4double DistanceToOut(const G4ThreeVector& p) const override { return fInner->DistanceToOut(p); }
  G4bool CalculateExtent(const EAxis axis, const G4VoxelLimits& limits, const G4AffineTransform& transform,
                         G4double& pMin, G4double& pMax) const override
  {
    return fInner->CalculateExtent(axis, limits, transform, pMin, pMax);
  }
  G4GeometryType GetEntityType() const override { return "UnboundedSolid"; }
  std::ostream& StreamInfo(std::ostream& os) const override { return fInner->StreamInfo(os); }
  void DescribeYourselfTo(G4VGraphicsScene& scene) const override { fInner->DescribeYourselfTo(scene); }

 private:
  G4VSolid* fInner;
};

struct Dense {
  G4VPhysicalVolume* world = nullptr;
  G4LogicalVolume* worldLogical = nullptr;
  G4LogicalVolume* cluster = nullptr; ///< marked, at the origin of the world
  G4LogicalVolume* inner = nullptr;   ///< marked, in the cluster
  std::vector<double> gridPlanes;     ///< the shared faces of the touching grid, the same along each axis
  std::vector<G4ThreeVector> surfacePoints; ///< points on daughter and mother surfaces, in the world frame
  std::vector<G4ThreeVector> innerPoints;   ///< points in the inner mother, in the world frame
};

G4LogicalVolume* logicalOf(G4VSolid* solid)
{
  return new G4LogicalVolume(solid, air(), solid->GetName());
}

const Dense& dense()
{
  static const Dense built = [] {
    geometry(); // closes first; everything is voxelised again below
    Dense d;
    std::mt19937_64 engine(4242);
    std::uniform_real_distribution<double> unit(0., 1.);
    auto in = [&](double lo, double hi) { return lo + (hi - lo) * unit(engine); };
    auto rotation = [&] { return randomRotation(engine); };
    d.worldLogical = logicalOf(new G4Box("dnWorld", 400., 400., 400.));
    d.cluster = logicalOf(new G4Box("dnCluster", 150., 150., 150.));

    // a grid of 5^3 boxes sharing their faces exactly
    auto* cell = logicalOf(new G4Box("dnCell", 10., 10., 10.));
    int copy = 0;
    for (int i = 0; i < 5; ++i) {
      for (int j = 0; j < 5; ++j) {
        for (int k = 0; k < 5; ++k) {
          new G4PVPlacement(nullptr, G4ThreeVector(-100. + 20. * i, -100. + 20. * j, -100. + 20. * k), cell, "dnCell",
                            d.cluster, false, copy++);
        }
      }
    }
    for (int i = 0; i <= 5; ++i) {
      d.gridPlanes.push_back(-110. + 20. * i);
    }
    // overlapping daughters
    new G4PVPlacement(nullptr, {50., 50., 50.}, logicalOf(new G4Orb("dnOrbA", 30.)), "dnOrbA", d.cluster, false, 0);
    new G4PVPlacement(nullptr, {70., 50., 50.}, logicalOf(new G4Orb("dnOrbB", 30.)), "dnOrbB", d.cluster, false, 0);
    new G4PVPlacement(nullptr, {60., 72., 50.}, logicalOf(new G4Orb("dnOrbC", 30.)), "dnOrbC", d.cluster, false, 0);
    new G4PVPlacement(rotation(), {60., 60., 75.}, logicalOf(new G4Box("dnOverBox", 20., 20., 20.)), "dnOverBox",
                      d.cluster, false, 0);
    // a stack of ten touching plates 2 um thick, a 10 nm plate and a rotated 1 um plate
    auto* plate = logicalOf(new G4Box("dnPlate", 30., 30., 1.e-3));
    for (int k = 0; k < 10; ++k) {
      new G4PVPlacement(nullptr, {60., -60., 100. + 1.e-3 + 2.e-3 * k}, plate, "dnPlate", d.cluster, false, k);
    }
    new G4PVPlacement(nullptr, {-60., 60., 100.}, logicalOf(new G4Box("dnFoil", 30., 30., 5.e-6)), "dnFoil", d.cluster,
                      false, 0);
    new G4PVPlacement(rotation(), {-60., 60., 50.}, logicalOf(new G4Box("dnSheet", 25., 25., 5.e-4)), "dnSheet",
                      d.cluster, false, 0);
    // booleans
    new G4PVPlacement(rotation(), {-60., 60., -60.},
                      logicalOf(new G4SubtractionSolid("dnSub", new G4Box("dnSubBox", 30., 30., 30.),
                                                       new G4Orb("dnSubOrb", 25.))),
                      "dnSub", d.cluster, false, 0);
    new G4PVPlacement(rotation(), {-60., -60., 60.},
                      logicalOf(new G4UnionSolid("dnUnion", new G4Box("dnUnionBox", 20., 20., 20.),
                                                 new G4Tubs("dnUnionTube", 0., 10., 35., 0., CLHEP::twopi), rotation(),
                                                 G4ThreeVector(0., 0., 10.))),
                      "dnUnion", d.cluster, false, 0);
    // a daughter without finite bounding limits
    new G4PVPlacement(nullptr, {115., -115., 115.}, logicalOf(new UnboundedSolid(new G4Orb("dnFreeOrbC", 20.))),
                      "dnFreeC", d.cluster, false, 0);
    // a daughter sharing the face x = 150 with the cluster, from inside
    new G4PVPlacement(nullptr, {140., 0., 0.}, logicalOf(new G4Box("dnFaceIn", 10., 10., 10.)), "dnFaceIn", d.cluster,
                      false, 0);

    // the inner marked mother, with a touching pair and small solids
    d.inner = logicalOf(new G4Box("dnInner", 40., 40., 40.));
    auto* half = logicalOf(new G4Box("dnInnerHalf", 10., 10., 10.));
    new G4PVPlacement(nullptr, {-10., 0., 0.}, half, "dnInnerHalfA", d.inner, false, 0);
    new G4PVPlacement(nullptr, {10., 0., 0.}, half, "dnInnerHalfB", d.inner, false, 1);
    new G4PVPlacement(rotation(), {0., 25., 20.}, logicalOf(new G4Tubs("dnInnerTube", 2., 8., 8., 0., 4.)),
                      "dnInnerTube", d.inner, false, 0);
    new G4PVPlacement(nullptr, {-25., -25., -25.}, logicalOf(new G4Orb("dnInnerOrb", 8.)), "dnInnerOrb", d.inner,
                      false, 0);
    new G4PVPlacement(rotation(), {25., -25., 25.},
                      logicalOf(new G4Cons("dnInnerCons", 0., 4., 0., 9., 8., 0., CLHEP::twopi)), "dnInnerCons",
                      d.inner, false, 0);
    new G4PVPlacement(rotation(), {-25., 25., -25.}, logicalOf(new G4Box("dnInnerBox", 6., 3., 5.)), "dnInnerBox",
                      d.inner, false, 0);
    const G4ThreeVector innerAt(60., -60., -60.);
    new G4PVPlacement(nullptr, innerAt, d.inner, "dnInner", d.cluster, false, 0);
    new G4PVPlacement(nullptr, {}, d.cluster, "dnCluster", d.worldLogical, false, 0);

    // daughters of the world: reflected, displaced, boolean, CAD, thin and unbounded, and one touching the cluster
    auto* cons = logicalOf(new G4Cons("dnCons", 0., 10., 0., 30., 25., 0., CLHEP::twopi));
    G4ReflectionFactory::Instance()->Place(G4Translate3D(-250., 0., 0.) * G4RotateZ3D(0.3) * G4RotateX3D(0.7) *
                                             G4ReflectZ3D(),
                                           "dnReflected", cons, d.worldLogical, false, 0);
    new G4PVPlacement(nullptr, {-250., 0., 120.}, cons, "dnConsPlain", d.worldLogical, false, 0);
    auto* displaced = new G4DisplacedSolid("dnDisplaced", new G4Box("dnDisplacedBox", 20., 10., 5.), rotation(),
                                           G4ThreeVector(15., 0., 0.));
    new G4PVPlacement(rotation(), {0., -250., 0.}, logicalOf(displaced), "dnDisplaced", d.worldLogical, false, 0);
    new G4PVPlacement(rotation(), {250., 0., -250.},
                      logicalOf(new G4IntersectionSolid("dnInter", new G4Box("dnInterBox", 30., 30., 30.),
                                                        new G4Orb("dnInterOrb", 38.))),
                      "dnInter", d.worldLogical, false, 0);
    static const auto surfaceTube = test::makeSurfaceTube("dnCadTube", 0.5, 1.0, 2.0);
    static const auto surfaceTorus = test::makeSurfaceTorus("dnCadTorus", 2.0, 0.6);
    static const auto meshPrism = test::makeMeshPrismTube("dnCadPrism", 12, 0.6, 1.5, 2.5);
    new G4PVPlacement(rotation(), {-250., -250., 0.},
                      logicalOf(new G4CADSurfaceSolid("dnCadTube", surfaceTube->GetSurfaceData())), "dnCadTube",
                      d.worldLogical, false, 0);
    new G4PVPlacement(rotation(), {-250., -250., 120.},
                      logicalOf(new G4CADSurfaceSolid("dnCadTorus", surfaceTorus->GetSurfaceData())), "dnCadTorus",
                      d.worldLogical, false, 0);
    new G4PVPlacement(rotation(), {-250., 250., 0.},
                      logicalOf(new G4CADTessellated("dnCadPrism", meshPrism->GetMeshData())), "dnCadPrism",
                      d.worldLogical, false, 0);
    new G4PVPlacement(nullptr, {0., 0., 250.}, logicalOf(new G4Box("dnThin", 100., 100., 5.e-4)), "dnThin",
                      d.worldLogical, false, 0);
    new G4PVPlacement(nullptr, {0., 0., 300.}, logicalOf(new G4Box("dnThinner", 50., 50., 5.e-6)), "dnThinner",
                      d.worldLogical, false, 0);
    new G4PVPlacement(nullptr, {250., 250., 250.}, logicalOf(new UnboundedSolid(new G4Orb("dnFreeOrb", 40.))),
                      "dnFree", d.worldLogical, false, 0);
    new G4PVPlacement(nullptr, {160., 0., 0.}, logicalOf(new G4Box("dnFaceOut", 10., 10., 10.)), "dnFaceOut",
                      d.worldLogical, false, 0);
    d.world = new G4PVPlacement(nullptr, {}, d.worldLogical, "dnWorld", nullptr, false, 0);
    auto* manager = G4GeometryManager::GetInstance();
    manager->OpenGeometry();
    manager->CloseGeometry(true, false);

    // points on surfaces: the grid's shared faces, the cluster's face, the plates, an orb, the inner pair's face
    for (int n = 0; n < 400; ++n) {
      const double plane = d.gridPlanes[n % d.gridPlanes.size()];
      const double a = in(-110., -10.), b = in(-110., -10.);
      d.surfacePoints.push_back(n % 3 == 0 ? G4ThreeVector(plane, a, b)
                                           : (n % 3 == 1 ? G4ThreeVector(a, plane, b) : G4ThreeVector(a, b, plane)));
    }
    for (int n = 0; n < 100; ++n) {
      d.surfacePoints.emplace_back(150., in(-10., 10.), in(-10., 10.));
      d.surfacePoints.emplace_back(in(40., 80.), in(-80., -40.), 100. + 2.e-3 * (n % 11));
      d.surfacePoints.emplace_back(in(-80., 80.), in(-80., 80.), 250. + (n % 2 == 0 ? 5.e-4 : -5.e-4));
      const G4ThreeVector onOrb = G4ThreeVector(in(-1., 1.), in(-1., 1.), in(-1., 1.)).unit() * 30.;
      d.surfacePoints.push_back(G4ThreeVector(50., 50., 50.) + onOrb);
      d.surfacePoints.push_back(innerAt + G4ThreeVector(0., in(-10., 10.), in(-10., 10.)));
    }
    // points of the inner mother outside its daughters, by rejection with Geant4's navigation
    auto navigator = navigatorOver(d.world);
    while (d.innerPoints.size() < 1500) {
      const G4ThreeVector p = innerAt + G4ThreeVector(in(-39.9, 39.9), in(-39.9, 39.9), in(-39.9, 39.9));
      if (navigator->LocateGlobalPointAndSetup(p, nullptr, false)->GetLogicalVolume() == d.inner) {
        d.innerPoints.push_back(p);
      }
    }
    return d;
  }();
  return built;
}

std::vector<G4LogicalVolume*> denseMothers()
{
  return {dense().worldLogical, dense().cluster, dense().inner};
}

/// Random rays, rays from the cluster, axis-parallel rays on the grid's planes, and rays from surface points.
std::vector<Ray> denseRays(unsigned long seed)
{
  const Dense& d = dense();
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> unit(0., 1.);
  std::normal_distribution<double> gauss(0., 1.);
  auto in = [&](double lo, double hi) { return lo + (hi - lo) * unit(engine); };
  auto direction = [&] { return G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit(); };
  const G4ThreeVector axes[6] = {{1., 0., 0.}, {-1., 0., 0.}, {0., 1., 0.}, {0., -1., 0.}, {0., 0., 1.}, {0., 0., -1.}};
  std::vector<Ray> out;
  for (int n = 0; n < 6000; ++n) {
    out.push_back({G4ThreeVector(in(-395., 395.), in(-395., 395.), in(-395., 395.)), direction(), 0.});
  }
  for (int n = 0; n < 4000; ++n) {
    out.push_back({G4ThreeVector(in(-149., 149.), in(-149., 149.), in(-149., 149.)), direction(), 0.});
  }
  // axis-parallel, from points whose coordinates lie on the grid's planes, at cell centres or anywhere
  auto coordinate = [&] {
    const int kind = int(3. * unit(engine));
    if (kind == 0) {
      return d.gridPlanes[std::size_t(unit(engine) * d.gridPlanes.size()) % d.gridPlanes.size()];
    }
    if (kind == 1) {
      return -100. + 20. * double(int(5. * unit(engine)));
    }
    return in(-140., 140.);
  };
  for (int n = 0; n < 4000; ++n) {
    out.push_back({G4ThreeVector(coordinate(), coordinate(), coordinate()), axes[n % 6], 0.});
  }
  for (std::size_t n = 0; n < d.surfacePoints.size(); ++n) {
    out.push_back({d.surfacePoints[n], n % 2 == 0 ? axes[(n / 2) % 6] : direction(), 0.});
  }
  for (std::size_t n = 0; n < out.size(); ++n) {
    out[n].meanFreePath = n % 2 == 0 ? 0. : 25.;
  }
  return out;
}

void expectSameDenseTracks(Accel accel)
{
  const Dense& d = dense();
  const auto all = denseRays(31);
  std::vector<Trace> reference;
  {
    auto navigator = navigatorOver(d.world);
    reference = traceAll(*navigator, all);
  }
  BVHNavigationOptions bvh;
  bvh.accel = accel;
  External external(bvh, denseMothers(), d.world);
  const auto test = traceAll(*external.navigator, all);
  const Comparison c = compare(test, reference);
  long normals = 0;
  for (const auto& t : reference) {
    for (const auto& r : t) {
      normals += r.normalValid;
    }
  }
  BOOST_TEST_MESSAGE("dense rays " << c.rays << " steps " << c.steps << " exit normals " << normals
                                   << " differing rays " << c.differingRays);
  BOOST_CHECK_GT(c.steps, 5 * c.rays);
  BOOST_CHECK_GT(normals, c.rays);
  BOOST_CHECK_EQUAL(c.differingRays, 0);
  for (std::size_t index = 0, shown = 0; index < test.size() && shown < 3; ++index) {
    if (test[index] != reference[index]) {
      ++shown;
      BOOST_TEST_MESSAGE("ray " << index << " from " << all[index].start << " along " << all[index].direction
                                << "\n test " << describe(test[index]) << "\n  ref " << describe(reference[index]));
    }
  }
}
} // namespace

BOOST_AUTO_TEST_CASE(DenseLocateIsGeant4s)
{
  const Dense& d = dense();
  std::mt19937_64 engine(98);
  std::uniform_real_distribution<double> coordinate(-400., 400.);
  std::uniform_real_distribution<double> nearCluster(-150., 150.);
  std::vector<G4ThreeVector> points = d.surfacePoints;
  for (int n = 0; n < 60000; ++n) {
    points.emplace_back(coordinate(engine), coordinate(engine), coordinate(engine));
    points.emplace_back(nearCluster(engine), nearCluster(engine), nearCluster(engine));
  }
  std::vector<const G4VPhysicalVolume*> reference;
  std::vector<int> referenceDepth;
  {
    auto navigator = navigatorOver(d.world);
    for (const auto& p : points) {
      reference.push_back(navigator->LocateGlobalPointAndSetup(p, nullptr, false));
      referenceDepth.push_back(navigator->CreateTouchableHistoryHandle()->GetHistoryDepth());
    }
  }
  for (const Accel accel : {Accel::Bvh2, Accel::Embree}) {
    if (accel == Accel::Embree && !embreeAvailable()) {
      continue;
    }
    BVHNavigationOptions bvh;
    bvh.accel = accel;
    External external(bvh, denseMothers(), d.world);
    long differing = 0;
    for (std::size_t index = 0; index < points.size(); ++index) {
      const G4VPhysicalVolume* found = external.navigator->LocateGlobalPointAndSetup(points[index], nullptr, false);
      differing += found != reference[index] ||
                   external.navigator->CreateTouchableHistoryHandle()->GetHistoryDepth() != referenceDepth[index];
    }
    BOOST_CHECK_EQUAL(differing, 0);
    // a daughter without finite limits is one candidate, not a reason to make every box infinite
    for (G4LogicalVolume* mother : {d.worldLogical, d.cluster}) {
      const auto& c = dynamic_cast<G4CADBVHNavigation*>(external.dispatcher->Find(mother))->Counters();
      const double perLocate = double(c.locateCandidates) / double(std::max(1ul, c.locates));
      BOOST_TEST_MESSAGE(mother->GetName() << ": candidates per locate " << perLocate);
      BOOST_CHECK_GT(c.locates, 1000u);
      BOOST_CHECK_LT(perLocate, 4.);
    }
  }
}

BOOST_AUTO_TEST_CASE(DenseStepsAreGeant4sBvh2)
{
  expectSameDenseTracks(Accel::Bvh2);
}

BOOST_AUTO_TEST_CASE(DenseStepsAreGeant4sEmbree)
{
  if (!embreeAvailable()) {
    BOOST_TEST_MESSAGE("this build has no Embree");
    return;
  }
  expectSameDenseTracks(Accel::Embree);
}

// In every marked mother, also one nested in two others: never above the shortest directional step, never below
// G4NormalNavigation's minimum.
BOOST_AUTO_TEST_CASE(NestedSafetyIsALowerBound)
{
  const Dense& d = dense();
  std::mt19937_64 engine(77);
  std::uniform_real_distribution<double> unit(0., 1.);
  std::normal_distribution<double> gauss(0., 1.);
  std::vector<G4ThreeVector> points = d.innerPoints;
  {
    // and points of the cluster and of the world outside their daughters
    auto navigator = navigatorOver(d.world);
    long cluster = 0, world = 0;
    while (cluster < 1500 || world < 1500) {
      const G4ThreeVector p(800. * unit(engine) - 400., 800. * unit(engine) - 400., 800. * unit(engine) - 400.);
      const G4LogicalVolume* found = navigator->LocateGlobalPointAndSetup(p, nullptr, false)->GetLogicalVolume();
      if (found == d.cluster && cluster < 1500) {
        ++cluster;
        points.push_back(p);
      } else if (found == d.worldLogical && world < 1500) {
        ++world;
        points.push_back(p);
      }
    }
  }
  std::vector<double> shortest(points.size(), kInfinity), normal(points.size());
  {
    auto navigator = navigatorOver(d.world);
    G4NormalNavigation normalNavigation;
    for (std::size_t index = 0; index < points.size(); ++index) {
      navigator->LocateGlobalPointAndSetup(points[index], nullptr, false);
      const auto touchable = navigator->CreateTouchableHistoryHandle();
      const G4NavigationHistory& history = *touchable->GetHistory();
      normal[index] = normalNavigation.ComputeSafety(history.GetTopTransform().TransformPoint(points[index]), history);
      for (int k = 0; k < 200; ++k) {
        const G4ThreeVector direction = G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit();
        navigator->LocateGlobalPointAndSetup(points[index], &direction, false);
        double unused = 0.;
        shortest[index] = std::min(shortest[index], navigator->ComputeStep(points[index], direction, kInfinity, unused));
      }
    }
  }
  External external({}, denseMothers(), d.world);
  long aboveShortest = 0, belowNormal = 0;
  for (std::size_t index = 0; index < points.size(); ++index) {
    external.navigator->LocateGlobalPointAndSetup(points[index], nullptr, false);
    const double safety = external.navigator->ComputeSafety(points[index]);
    aboveShortest += safety > shortest[index];
    belowNormal += safety < normal[index];
  }
  BOOST_TEST_MESSAGE("above the shortest step " << aboveShortest << ", below G4NormalNavigation " << belowNormal);
  BOOST_CHECK_EQUAL(aboveShortest, 0);
  BOOST_CHECK_EQUAL(belowNormal, 0);
}

// ---------------------------------------------------------------------------------------------------------------------
// Defaults, refusals and guards.

namespace
{
/// A world of its own with one mother of a few boxes, for the tests that change or refuse geometry.
struct Small {
  G4VPhysicalVolume* world = nullptr;
  G4LogicalVolume* mother = nullptr;
  std::vector<G4VPhysicalVolume*> boxes;
};

Small small(const std::string& name)
{
  Small s;
  auto* worldLogical = logicalOf(new G4Box(name + "World", 500., 500., 500.));
  s.mother = logicalOf(new G4Box(name + "Mother", 200., 200., 200.));
  for (int k = 0; k < 4; ++k) {
    s.boxes.push_back(new G4PVPlacement(nullptr, {-150. + 100. * k, 0., 0.},
                                        logicalOf(new G4Box(name + "Box" + std::to_string(k), 20., 20., 20.)),
                                        name + "Box" + std::to_string(k), s.mother, false, k));
  }
  new G4PVPlacement(nullptr, {}, s.mother, name + "Mother", worldLogical, false, 0);
  s.world = new G4PVPlacement(nullptr, {}, worldLogical, name + "World", nullptr, false, 0);
  auto* manager = G4GeometryManager::GetInstance();
  manager->OpenGeometry();
  manager->CloseGeometry(true, false);
  return s;
}

/// The code of the refusal \a call raises, or "none".
template <typename Call>
std::string refusalOf(Call&& call)
{
  try {
    call();
  } catch (const Refusal& refusal) {
    BOOST_TEST_MESSAGE("refused: " << refusal.what());
    return refusal.code;
  }
  return "none";
}
} // namespace

// Fast simulation makes its own plain G4Navigator (G4FastSimHitMaker, GFlashHitMaker), which would dereference a null
// external navigation in a marked volume: the install refuses, and so does the first navigation if it came later.
BOOST_AUTO_TEST_CASE(FastSimulationIsRefused)
{
  const Small s = small("fs");
  auto* region = new G4Region("fsRegion");
  region->AddRootLogicalVolume(s.boxes[0]->GetLogicalVolume());
  auto navigator = navigatorOver(s.world);
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  {
    auto* fastSimulation = new G4FastSimulationManager(region);
    BOOST_CHECK_EQUAL(refusalOf([&] { InstallExternalNavigation({s.mother}, options, navigator.get()); }), "HEPCADNav010");
    BOOST_CHECK(navigator->GetExternalNavigation() == nullptr);
    BOOST_CHECK(s.mother->CharacteriseDaughters() != kExternal);
    // the owner may allow it, with a warning
    handler().clear();
    options.allowFastSimulation = true;
    BOOST_CHECK_EQUAL(refusalOf([&] { InstallExternalNavigation({s.mother}, options, navigator.get()); }), "none");
    BOOST_CHECK(handler().warned("HEPCADNav010"));
    RestoreDaughtersType({s.mother});
    delete fastSimulation;
  }
  // installed first, fast simulation registered later: the first navigation refuses
  options.allowFastSimulation = false;
  auto late = navigatorOver(s.world);
  BOOST_CHECK_EQUAL(refusalOf([&] { InstallExternalNavigation({s.mother}, options, late.get()); }), "none");
  auto* fastSimulation = new G4FastSimulationManager(region);
  BOOST_CHECK_EQUAL(refusalOf([&] { late->LocateGlobalPointAndSetup({0., 0., 0.}, nullptr, false); }), "HEPCADNav010");
  delete fastSimulation;
  RestoreDaughtersType({s.mother});
}

// The propagator's locator is replaced only when it is Geant4's default type or corrects intersections with a helper
// navigator; the settings are copied, and a user's locator of another type is never replaced silently.
BOOST_AUTO_TEST_CASE(LocatorIsReplacedOnlyWhenNeeded)
{
  const Small s = small("loc");
  auto* manager = G4TransportationManager::GetTransportationManager();
  G4Navigator* tracking = manager->GetNavigatorForTracking();
  G4VPhysicalVolume* previousWorld = tracking->GetWorldVolume();
  G4VExternalNavigation* previousExternal = tracking->GetExternalNavigation();
  G4PropagatorInField* propagator = manager->GetPropagatorInField();
  G4VIntersectionLocator* original = propagator->GetIntersectionLocator();
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  auto install = [&] {
    // a fresh external navigation each time, so that every install starts from the same tracking navigator
    tracking->SetExternalNavigation(nullptr);
    tracking->SetWorldVolume(s.world);
    InstallExternalNavigation({s.mother}, options);
    RestoreDaughtersType({s.mother});
  };

  // the default type: replaced, settings copied
  auto* multi = new G4MultiLevelLocator(tracking);
  multi->SetDeltaIntersectionFor(0.0123);
  multi->SetEpsilonStepFor(0.00456);
  multi->SetVerboseFor(0);
  multi->SetCheckMode(true);
  propagator->SetIntersectionLocator(multi);
  handler().clear();
  install();
  G4VIntersectionLocator* replaced = propagator->GetIntersectionLocator();
  BOOST_CHECK(replaced != multi);
  BOOST_CHECK(typeid(*replaced) == typeid(G4MultiLevelLocator));
  BOOST_CHECK_EQUAL(replaced->GetDeltaIntersectionFor(), 0.0123);
  BOOST_CHECK_EQUAL(replaced->GetEpsilonStepFor(), 0.00456);
  BOOST_CHECK(replaced->GetCheckMode());
  BOOST_CHECK(!replaced->GetAdjustementOfFoundIntersection());
  BOOST_CHECK(handler().warnings.empty());

  // a user's locator of another type without intersection correction: kept, with a warning
  auto* brent = new G4BrentLocator(tracking);
  propagator->SetIntersectionLocator(brent);
  handler().clear();
  install();
  BOOST_CHECK(propagator->GetIntersectionLocator() == brent);
  BOOST_CHECK(handler().warned("HEPCADNav011"));

  // the same with intersection correction, which uses the helper navigator: replaced, with a warning
  brent->AddAdjustementOfFoundIntersection(true);
  handler().clear();
  install();
  BOOST_CHECK(propagator->GetIntersectionLocator() != brent);
  BOOST_CHECK(propagator->GetIntersectionLocator()->GetAdjustementOfFoundIntersection());
  BOOST_CHECK(handler().warned("HEPCADNav012"));

  propagator->SetIntersectionLocator(original);
  tracking->SetExternalNavigation(previousExternal);
  if (previousWorld != nullptr) {
    tracking->SetWorldVolume(previousWorld);
  }
}

// Placements read at the install that change afterwards are found when the geometry closes, and refused.
BOOST_AUTO_TEST_CASE(StaleGeometryIsRefused)
{
  const Small s = small("st");
  auto navigator = navigatorOver(s.world);
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  InstallExternalNavigation({s.mother}, options, navigator.get());
  BOOST_CHECK_EQUAL(refusalOf([] { CheckExternalNavigation(); }), "none");
  const G4ThreeVector at = s.boxes[2]->GetTranslation();
  auto* manager = G4GeometryManager::GetInstance();
  manager->OpenGeometry();
  s.boxes[2]->SetTranslation(at + G4ThreeVector(0., 30., 0.));
  manager->CloseGeometry(true, false);
  BOOST_CHECK_EQUAL(refusalOf([] { CheckExternalNavigation(); }), "HEPCADNav013");
  // the run manager closes the geometry before every run, which is where the check runs
  G4StateManager* state = G4StateManager::GetStateManager();
  const G4ApplicationState before = state->GetCurrentState();
  BOOST_CHECK_EQUAL(refusalOf([&] { state->SetNewState(G4State_GeomClosed); }), "HEPCADNav013");
  manager->OpenGeometry();
  s.boxes[2]->SetTranslation(at);
  manager->CloseGeometry(true, false);
  BOOST_CHECK_EQUAL(refusalOf([&] { state->SetNewState(G4State_GeomClosed); }), "none");
  state->SetNewState(before);
  RestoreDaughtersType({s.mother});
  BOOST_CHECK_EQUAL(refusalOf([] { CheckExternalNavigation(); }), "none");
}

// A mother deleted with its stores (ReinitializeGeometry) leaves its navigation inactive: no check fails on it and the
// statistics keep its name.
BOOST_AUTO_TEST_CASE(DeletedMotherIsInactive)
{
  auto* mother = logicalOf(new G4Box("delMother", 100., 100., 100.));
  new G4PVPlacement(nullptr, {}, logicalOf(new G4Box("delBox", 10., 10., 10.)), "delBox", mother, false, 0);
  new G4PVPlacement(nullptr, {50., 0., 0.}, logicalOf(new G4Box("delBox2", 10., 10., 10.)), "delBox2", mother, false, 0);
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  std::unique_ptr<G4CADNavigationDispatcher> dispatcher(MakeExternalNavigation({mother}, options));
  auto* navigation = dynamic_cast<G4CADBVHNavigation*>(dispatcher->Find(mother));
  BOOST_REQUIRE(navigation != nullptr);
  navigation->Safety({70., 70., 70.});
  delete mother; // leaves the store; its daughters stay
  BOOST_CHECK_EQUAL(refusalOf([] { CheckExternalNavigation(); }), "none");
  BOOST_CHECK(ExternalNavigationStatistics().find("\"delMother\"") != std::string::npos);
  dispatcher.reset();
  BOOST_CHECK(ExternalNavigationStatistics().find("\"delMother\"") != std::string::npos);
}

namespace
{
/// Copies along z, 30 mm apart.
class AlongZ final : public G4VPVParameterisation
{
 public:
  void ComputeTransformation(const G4int copy, G4VPhysicalVolume* physical) const override
  {
    physical->SetTranslation({0., 0., 30. * copy - 45.});
    physical->SetRotation(nullptr);
  }
};
} // namespace

// A mother placed as a replica or a parameterised volume is refused: the BVH of one copy is not another's.
BOOST_AUTO_TEST_CASE(ReplicatedAndParameterisedMothersAreRefused)
{
  auto* worldLogical = logicalOf(new G4Box("repWorld", 300., 300., 300.));
  auto* container = logicalOf(new G4Box("repContainer", 50., 50., 60.));
  auto* slice = logicalOf(new G4Box("repSlice", 50., 50., 15.));
  new G4PVPlacement(nullptr, {}, logicalOf(new G4Box("repSliceBox", 5., 5., 5.)), "repSliceBox", slice, false, 0);
  new G4PVPlacement(nullptr, {10., 10., 0.}, logicalOf(new G4Box("repSliceBox2", 3., 3., 3.)), "repSliceBox2", slice,
                    false, 0);
  new G4PVReplica("repSlices", slice, container, kZAxis, 4, 30.);
  new G4PVPlacement(nullptr, {-100., 0., 0.}, container, "repContainer", worldLogical, false, 0);
  auto* holder = logicalOf(new G4Box("parHolder", 50., 50., 60.));
  auto* cellLogical = logicalOf(new G4Box("parCell", 40., 40., 10.));
  new G4PVPlacement(nullptr, {}, logicalOf(new G4Box("parCellBox", 5., 5., 5.)), "parCellBox", cellLogical, false, 0);
  new G4PVPlacement(nullptr, {10., 10., 0.}, logicalOf(new G4Box("parCellBox2", 3., 3., 3.)), "parCellBox2",
                    cellLogical, false, 0);
  static AlongZ along;
  new G4PVParameterised("parCells", cellLogical, holder, kZAxis, 4, &along);
  new G4PVPlacement(nullptr, {100., 0., 0.}, holder, "parHolder", worldLogical, false, 0);
  auto* world = new G4PVPlacement(nullptr, {}, worldLogical, "repWorld", nullptr, false, 0);
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  BOOST_CHECK_EQUAL(refusalOf([&] { delete MakeExternalNavigation({slice}, options); }), "HEPCADNav014");
  BOOST_CHECK_EQUAL(refusalOf([&] { delete MakeExternalNavigation({cellLogical}, options); }), "HEPCADNav014");
  BOOST_CHECK(slice->CharacteriseDaughters() != kExternal);
  // a selection skips them, and says so when they were named
  for (G4LogicalVolume* selected : SelectMothers(world, "daughters:1")) {
    BOOST_CHECK(selected != slice && selected != cellLogical);
  }
  handler().clear();
  BOOST_CHECK(SelectMothers(world, "names:repSlice,parCell").empty());
  BOOST_CHECK(handler().warned("HEPCADNav015", "repSlice"));
}

// The voxels switched off at the install come back with RestoreDaughtersType.
BOOST_AUTO_TEST_CASE(RestoreGivesTheVoxelsBack)
{
  const Small s = small("vx");
  auto* manager = G4GeometryManager::GetInstance();
  manager->OpenGeometry();
  std::unique_ptr<G4CADNavigationDispatcher> dispatcher(MakeExternalNavigation({s.mother}));
  manager->CloseGeometry(true, false);
  BOOST_CHECK(!s.mother->IsToOptimise());
  BOOST_CHECK(s.mother->GetVoxelHeader() == nullptr);
  RestoreDaughtersType({s.mother});
  BOOST_CHECK(s.mother->IsToOptimise());
  BOOST_CHECK(s.mother->GetVoxelHeader() != nullptr);
  BOOST_CHECK(s.mother->CharacteriseDaughters() == kNormal);
}

// Shadow mode in a mother that has no voxels compares with G4NormalNavigation, which is what Geant4 uses there.
BOOST_AUTO_TEST_CASE(ShadowModeWithoutVoxels)
{
  const Small s = small("sh");
  auto* manager = G4GeometryManager::GetInstance();
  manager->OpenGeometry();
  s.mother->SetOptimisation(false);
  manager->CloseGeometry(true, false);
  BOOST_REQUIRE(s.mother->GetVoxelHeader() == nullptr);
  const auto all = rays(500, 23, 490.);
  std::vector<Trace> reference;
  {
    auto navigator = navigatorOver(s.world);
    reference = traceAll(*navigator, all);
  }
  BVHNavigationOptions bvh;
  bvh.shadow = true;
  External external(bvh, {s.mother}, s.world);
  BOOST_CHECK(traceAll(*external.navigator, all) == reference);
  auto* navigation = dynamic_cast<G4CADBVHNavigation*>(external.dispatcher->Find(s.mother));
  BOOST_REQUIRE(navigation != nullptr);
  BOOST_CHECK_GT(navigation->Counters().steps, 0u);
  BOOST_CHECK_EQUAL(navigation->Counters().shadowLocateMismatch, 0u);
  BOOST_CHECK_EQUAL(navigation->Counters().shadowStepMismatch, 0u);
  s.mother->SetOptimisation(true);
}

// A malformed daughters:N is refused with a message, and names that select nothing are reported.
BOOST_AUTO_TEST_CASE(MotherSpecificationIsValidated)
{
  const Geometry& g = geometry();
  for (const char* spec : {"daughters:", "daughters:abc", "daughters:-1", "daughters:5x", "daughters: 5"}) {
    BOOST_CHECK_EQUAL(refusalOf([&] { SelectMothers(g.world, spec); }), "HEPCADNav005");
  }
  handler().clear();
  const auto named = SelectMothers(g.world, "names:extContainer,noSuchVolume,extD2");
  BOOST_CHECK_EQUAL(named.size(), 1u);
  BOOST_CHECK(handler().warned("HEPCADNav015", "noSuchVolume"));
  BOOST_CHECK(handler().warned("HEPCADNav015", "extD2"));
}

// Counters of a navigation that lives on another thread are read only once it is gone, so that no read races its
// thread's increments.
BOOST_AUTO_TEST_CASE(StatisticsArePerThread, *boost::unit_test::precondition(multithreaded))
{
  auto* mother = logicalOf(new G4Box("thrMother", 100., 100., 100.));
  new G4PVPlacement(nullptr, {}, logicalOf(new G4Box("thrBox", 10., 10., 10.)), "thrBox", mother, false, 0);
  std::mutex mutex;
  std::condition_variable changed;
  int phase = 0;
  auto advance = [&](int to) {
    std::lock_guard<std::mutex> lock(mutex);
    phase = to;
    changed.notify_all();
  };
  auto await = [&](int at) {
    std::unique_lock<std::mutex> lock(mutex);
    changed.wait(lock, [&] { return phase >= at; });
  };
  std::thread worker([&] {
    G4GeometryWorkspace::GetPool()->CreateAndUseWorkspace();
    G4SolidsWorkspace::GetPool()->CreateAndUseWorkspace();
    auto navigation = std::make_unique<G4CADBVHNavigation>(mother);
    navigation->Safety({50., 50., 50.});
    advance(1);
    await(2);
    navigation.reset();
    advance(3);
  });
  await(1);
  const std::string during = ExternalNavigationStatistics();
  advance(2);
  await(3);
  worker.join();
  const std::string after = ExternalNavigationStatistics();
  BOOST_CHECK(during.find("\"thrMother\"") == std::string::npos);
  BOOST_CHECK(after.find("\"thrMother\"") != std::string::npos);
}

// A worker's navigator holds a clone of the master's dispatcher; installing again afterwards, or on a worker, would
// leave the workers with another navigation than the master, and is refused.
BOOST_AUTO_TEST_CASE(InstallAfterWorkersStartedIsRefused, *boost::unit_test::precondition(multithreaded))
{
  const Geometry& g = geometry();
  ExternalNavigationOptions options;
  options.dropVoxels = false;
  auto master = navigatorOver(g.world);
  BOOST_CHECK_EQUAL(refusalOf([&] { InstallExternalNavigation({g.worldLogical}, options, master.get()); }), "none");
  // a second install before any worker extends the dispatcher
  BOOST_CHECK_EQUAL(refusalOf([&] { InstallExternalNavigation({g.container}, options, master.get()); }), "none");
  std::string onWorker;
  std::thread worker([&] {
    G4GeometryWorkspace::GetPool()->CreateAndUseWorkspace();
    G4SolidsWorkspace::GetPool()->CreateAndUseWorkspace();
    // what G4TransportationManager does on a worker
    delete master->Clone();
    G4Threading::G4SetThreadId(0);
    TestExceptionHandler threadHandler; // the state manager, and with it the handler, is per thread
    auto own = navigatorOver(g.world);
    try {
      InstallExternalNavigation({g.container}, options, own.get());
      onWorker = "none";
    } catch (const Refusal& refusal) {
      onWorker = refusal.code;
    }
  });
  worker.join();
  BOOST_CHECK_EQUAL(onWorker, "HEPCADNav016");
  BOOST_CHECK_EQUAL(refusalOf([&] { InstallExternalNavigation({g.container}, options, master.get()); }), "HEPCADNav016");
  RestoreDaughtersType(mothers());
}
