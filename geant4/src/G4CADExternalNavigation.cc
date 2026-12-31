// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The external navigation: the dispatcher, the BVH navigation of one mother, and their install.

#include "hepcad/g4/G4CADExternalNavigation.hh"

#include "hepcad/core/Acceleration.h"
#ifdef HEPCAD_HAS_EMBREE
#include "hepcad/core/EmbreeBackend.h"
#endif

#include "G4AuxiliaryNavServices.hh"
#include "G4GeometryManager.hh"
#include "G4GeometryTolerance.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4MultiLevelLocator.hh"
#include "G4NavigationHistory.hh"
#include "G4Navigator.hh"
#include "G4NormalNavigation.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4ProductionCuts.hh"
#include "G4PropagatorInField.hh"
#include "G4Region.hh"
#include "G4RegionStore.hh"
#include "G4SmartVoxelHeader.hh"
#include "G4StateManager.hh"
#include "G4Threading.hh"
#include "G4TransportationManager.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VSolid.hh"
#include "G4VStateDependent.hh"
#include "G4VoxelNavigation.hh"
#include "G4VoxelSafety.hh"
#include "G4ios.hh"
#include "voxeldefs.hh"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <typeinfo>
#include <unordered_set>

namespace hepcad
{

void BVHNavigationCounters::add(const BVHNavigationCounters& o)
{
  locates += o.locates;
  locateCandidates += o.locateCandidates;
  steps += o.steps;
  stepCandidates += o.stepCandidates;
  stepDistanceCalls += o.stepDistanceCalls;
  physicsLimited += o.physicsLimited;
  safeties += o.safeties;
  safetyNodes += o.safetyNodes;
  safetyDistanceCalls += o.safetyDistanceCalls;
  safetyBounded += o.safetyBounded;
  safetyLimitBoxes += o.safetyLimitBoxes;
  shadowLocateMismatch += o.shadowLocateMismatch;
  shadowStepMismatch += o.shadowStepMismatch;
  shadowStepPhantom += o.shadowStepPhantom;
  shadowSafetyAbove += o.shadowSafetyAbove;
  shadowSafetyBelow += o.shadowSafetyBelow;
  shadowSafetyChecked += o.shadowSafetyChecked;
  shadowSafetyViolation += o.shadowSafetyViolation;
}

namespace
{
/// Every BVH navigation of the process, for the statistics and the geometry check; never destroyed, so that late
/// destructors still find it.
struct Registry {
  std::mutex mutex;
  std::map<const G4CADBVHNavigation*, std::thread::id> live; ///< with the thread that made each
  std::map<std::string, BVHNavigationCounters> retired;
  std::map<std::string, std::pair<std::size_t, Accel>> shape; ///< daughters and backend per mother name
  std::map<G4LogicalVolume*, bool> optimisation; ///< volumes whose voxels the install switched off, and their setting
  bool fastSimulationAllowed = false;
  std::FILE* shadowLog = nullptr;
  unsigned long shadowChecked = 0;
};

void writeStatisticsAtExit();

Registry& registry()
{
  static Registry* instance = [] {
    auto* created = new Registry;
    if (std::getenv("HEPCAD_NAV_STATS") != nullptr) {
      std::atexit(writeStatisticsAtExit);
    }
    return created;
  }();
  return *instance;
}

void writeStatisticsAtExit()
{
  const char* file = std::getenv("HEPCAD_NAV_STATS");
  if (file == nullptr) {
    return;
  }
  if (std::FILE* out = std::fopen(file, "w")) {
    std::fputs(ExternalNavigationStatistics().c_str(), out);
    std::fclose(out);
  }
}

/// The squared distance in double from the framed point \a q to the float box \a b.
inline double lowerBoundSq(const bvh2::BBox& b, const double* q)
{
  double sum = 0.;
  for (int k = 0; k < 3; ++k) {
    const double lo = b.min[k], hi = b.max[k];
    const double d = q[k] < lo ? lo - q[k] : (q[k] > hi ? q[k] - hi : 0.);
    sum += d * d;
  }
  return sum;
}

/// Where the line q + t v enters the float box \a b, in double; -1 if it misses, 0 from inside.
inline double boxEntry(const bvh2::BBox& b, const double* q, const double* v)
{
  double enter = 0.;
  double leave = std::numeric_limits<double>::infinity();
  for (int k = 0; k < 3; ++k) {
    const double lo = double(b.min[k]) - q[k], hi = double(b.max[k]) - q[k];
    if (v[k] == 0.) {
      if (lo > 0. || hi < 0.) {
        return -1.;
      }
      continue;
    }
    const double ta = lo / v[k], tb = hi / v[k];
    enter = std::max(enter, std::min(ta, tb));
    leave = std::min(leave, std::max(ta, tb));
  }
  return enter <= leave ? enter : -1.;
}

/// Whether bounding limits are a box: finite, and below the kInfinity of G4VSolid's default.
bool finiteLimits(const G4ThreeVector& lo, const G4ThreeVector& hi)
{
  for (int k = 0; k < 3; ++k) {
    if (!std::isfinite(lo[k]) || !std::isfinite(hi[k]) || std::abs(lo[k]) >= kInfinity ||
        std::abs(hi[k]) >= kInfinity || lo[k] > hi[k]) {
      return false;
    }
  }
  return true;
}

/// The names of the regions with a fast simulation manager on this thread.
std::string fastSimulationRegions()
{
  std::string names;
  for (const G4Region* region : *G4RegionStore::GetInstance()) {
    if (region->GetFastSimulationManager() != nullptr) {
      names += (names.empty() ? "" : ", ") + region->GetName();
    }
  }
  return names;
}

/// Refuse while fast simulation is registered; if \a allowed, warn instead when \a warn.
void refuseFastSimulation(bool allowed, bool warn, const char* where)
{
  if (allowed && !warn) {
    return;
  }
  const std::string regions = fastSimulationRegions();
  if (regions.empty()) {
    return;
  }
  const std::string message =
    "fast simulation is registered in region(s) " + regions +
    ". G4FastSimHitMaker and GFlashHitMaker place hits with a G4Navigator of their own, which has no external "
    "navigation and dereferences a null pointer in a volume marked kExternal (G4Navigator::LocateGlobalPointAndSetup)." +
    (allowed ? " Allowed by the options (HEPCAD_NAV_ALLOW_FASTSIM): safe only for models that make no hits below a "
               "marked volume."
             : " Run without the BVH navigation, or allow it (HEPCAD_NAV_ALLOW_FASTSIM=1) for models that make no hits "
               "below a marked volume.");
  G4Exception(where, "HEPCADNav010", allowed ? JustWarning : FatalException, message.c_str());
}

/// The logical volumes placed as replicas, parameterised volumes or divisions, with the name of one such placement.
std::map<const G4LogicalVolume*, std::string> copiedVolumes()
{
  std::map<const G4LogicalVolume*, std::string> out;
  for (const G4VPhysicalVolume* physical : *G4PhysicalVolumeStore::GetInstance()) {
    if (physical->IsReplicated() || physical->IsParameterised()) {
      out.emplace(physical->GetLogicalVolume(), physical->GetName());
    }
  }
  return out;
}

/// Why a volume cannot be a marked mother, with the exception code; no code if it can.
struct Ineligible {
  const char* code = nullptr;
  std::string reason;
};

Ineligible ineligible(const G4LogicalVolume* volume, const std::map<const G4LogicalVolume*, std::string>& copied)
{
  if (volume->GetNoDaughters() == 0) {
    return {"HEPCADNav004", "it has no daughters"};
  }
  for (std::size_t i = 0; i < volume->GetNoDaughters(); ++i) {
    if (volume->GetDaughter(i)->VolumeType() != kNormal) {
      return {"HEPCADNav004", "its daughter " + volume->GetDaughter(i)->GetName() + " is not a placement"};
    }
  }
  if (const auto it = copied.find(volume); it != copied.end()) {
    return {"HEPCADNav014", "it is placed by the replica or parameterised volume " + it->second +
                              ", whose copies may differ in solid and placement, which the BVH of one copy does "
                              "not follow"};
  }
  return {};
}

std::atomic<std::size_t> gActiveNavigations{0};

/// Checks the BVH navigations and fast simulation whenever this thread's geometry is closed for a run.
class GeometryWatch final : public G4VStateDependent
{
 public:
  G4bool Notify(G4ApplicationState requested) override
  {
    if (requested == G4State_GeomClosed) {
      CheckExternalNavigation();
      bool allowed = false;
      {
        std::lock_guard<std::mutex> lock(registry().mutex);
        allowed = registry().fastSimulationAllowed;
      }
      if (gActiveNavigations.load() > 0) {
        refuseFastSimulation(allowed, false, "hepcad::CheckExternalNavigation");
      }
    }
    return true;
  }
};

void watchGeometry()
{
  // the state manager owns and deletes its dependents
  static thread_local bool watching = false;
  if (!watching) {
    new GeometryWatch;
    watching = true;
  }
}

std::unordered_set<const G4LogicalVolume*> storedVolumes()
{
  const G4LogicalVolumeStore* store = G4LogicalVolumeStore::GetInstance();
  return {store->begin(), store->end()};
}
} // namespace

struct G4CADBVHNavigation::Shared {
  G4LogicalVolume* mother = nullptr;
  std::string motherName;
  const G4VSolid* motherSolid = nullptr;
  std::vector<G4VPhysicalVolume*> daughters;
  std::vector<const G4LogicalVolume*> logicals;  ///< for the geometry check
  std::vector<G4ThreeVector> translations;       ///< for the geometry check
  std::vector<G4RotationMatrix> rotations;       ///< for the geometry check
  std::vector<G4ThreeVector> limitsLo, limitsHi; ///< each solid's bounding limits, for the geometry check
  std::vector<G4AffineTransform> toLocal; ///< mother frame to daughter frame, as G4NormalNavigation computes it
  std::vector<const G4VSolid*> solids;
  std::vector<int> bounded;   ///< the daughter of each box
  std::vector<int> boxOf;     ///< the box of each daughter, -1 for those without finite limits
  std::vector<int> unbounded; ///< daughters without finite limits, candidates of every query
  std::vector<bvh2::BBox> boxes; ///< the boxes of the bounded daughters in the frame
  accel::Frame frame;
  accel::Bvh2Backend bvh;
#ifdef HEPCAD_HAS_EMBREE
  std::shared_ptr<const accel::EmbreeBackend> embree;
#endif
  Accel accel = Accel::Bvh2;
  double tolerance = 0.;
};

G4CADBVHNavigation::G4CADBVHNavigation(G4LogicalVolume* mother, BVHNavigationOptions options) : fOptions(options)
{
  auto shared = std::make_shared<Shared>();
  shared->mother = mother;
  shared->motherName = mother->GetName();
  shared->motherSolid = mother->GetSolid();
  shared->tolerance = G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();
  const std::size_t count = mother->GetNoDaughters();
  std::vector<double> lower, upper;
  double all[6] = {DBL_MAX, DBL_MAX, DBL_MAX, -DBL_MAX, -DBL_MAX, -DBL_MAX};
  for (std::size_t i = 0; i < count; ++i) {
    G4VPhysicalVolume* daughter = mother->GetDaughter(i);
    if (daughter->VolumeType() != kNormal) {
      G4Exception("G4CADBVHNavigation", "HEPCADNav001", FatalException,
                  ("daughter " + daughter->GetName() + " of " + mother->GetName() + " is not a placement").c_str());
    }
    shared->daughters.push_back(daughter);
    shared->logicals.push_back(daughter->GetLogicalVolume());
    shared->translations.push_back(daughter->GetTranslation());
    shared->rotations.push_back(daughter->GetRotation() != nullptr ? *daughter->GetRotation() : G4RotationMatrix());
    G4AffineTransform toMother(daughter->GetRotation(), daughter->GetTranslation());
    G4AffineTransform toLocal = toMother;
    toLocal.Invert();
    shared->toLocal.push_back(toLocal);
    const G4VSolid* solid = daughter->GetLogicalVolume()->GetSolid();
    shared->solids.push_back(solid);
    G4ThreeVector lo, hi;
    solid->BoundingLimits(lo, hi);
    shared->limitsLo.push_back(lo);
    shared->limitsHi.push_back(hi);
    double l[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, u[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    bool finite = finiteLimits(lo, hi);
    for (int corner = 0; finite && corner < 8; ++corner) {
      const G4ThreeVector c((corner & 1) ? hi.x() : lo.x(), (corner & 2) ? hi.y() : lo.y(),
                            (corner & 4) ? hi.z() : lo.z());
      const G4ThreeVector m = toMother.TransformPoint(c);
      for (int k = 0; k < 3; ++k) {
        l[k] = std::min(l[k], m[k]);
        u[k] = std::max(u[k], m[k]);
      }
    }
    finite = finite && finiteLimits(G4ThreeVector(l[0], l[1], l[2]), G4ThreeVector(u[0], u[1], u[2]));
    if (!finite) {
      shared->boxOf.push_back(-1);
      shared->unbounded.push_back(int(i));
      continue;
    }
    shared->boxOf.push_back(int(shared->bounded.size()));
    shared->bounded.push_back(int(i));
    for (int k = 0; k < 3; ++k) {
      lower.push_back(l[k]);
      upper.push_back(u[k]);
      all[k] = std::min(all[k], l[k]);
      all[3 + k] = std::max(all[3 + k], u[k]);
    }
  }
  if (!shared->unbounded.empty()) {
    G4Exception("G4CADBVHNavigation", "HEPCADNav017", JustWarning,
                (std::to_string(shared->unbounded.size()) + " daughters of " + mother->GetName() +
                 " have no finite bounding limits; they are tested in every query, as without a BVH")
                  .c_str());
  }
  std::vector<bvh2::Vec3f> centres;
  if (!shared->bounded.empty()) {
    shared->frame = accel::frameOf(all, all + 3);
    for (std::size_t b = 0; b < shared->bounded.size(); ++b) {
      // the surface band of a corner rotated into the mother frame, and the rounding of a placement this far out
      double magnitude = 0.;
      for (int k = 0; k < 3; ++k) {
        magnitude = std::max({magnitude, std::abs(lower[3 * b + k]), std::abs(upper[3 * b + k])});
      }
      const double pad = 2. * shared->tolerance + 1.e-9 * magnitude;
      shared->boxes.push_back(accel::framedBox(shared->frame, &lower[3 * b], &upper[3 * b], pad));
      centres.push_back(shared->boxes.back().get_center());
    }
    shared->bvh = accel::Bvh2Backend(shared->boxes, centres);
  }
  if (options.accel == Accel::Embree) {
#ifdef HEPCAD_HAS_EMBREE
    auto embree = std::make_shared<const accel::EmbreeBackend>(shared->boxes);
    if (!embree->empty()) {
      shared->embree = std::move(embree);
      shared->accel = Accel::Embree;
    }
#else
    accel::detail::warnOnce("Embree was asked for the navigation but this build has none; using bvh2");
#endif
  }
  fShared = std::move(shared);
  MakeShadow();
  std::lock_guard<std::mutex> lock(registry().mutex);
  registry().live.emplace(this, std::this_thread::get_id());
  registry().shape[fShared->motherName] = {count, fShared->accel};
}

G4CADBVHNavigation::G4CADBVHNavigation(std::shared_ptr<const Shared> shared, BVHNavigationOptions options)
  : fShared(std::move(shared)), fOptions(options)
{
  MakeShadow();
  std::lock_guard<std::mutex> lock(registry().mutex);
  registry().live.emplace(this, std::this_thread::get_id());
}

G4CADBVHNavigation::~G4CADBVHNavigation()
{
  std::lock_guard<std::mutex> lock(registry().mutex);
  registry().live.erase(this);
  registry().retired[fShared->motherName].add(fCounters);
}

void G4CADBVHNavigation::MakeShadow()
{
  if (fOptions.shadow) {
    fShadowNavigation = std::make_unique<G4VoxelNavigation>();
    fShadowNormal = std::make_unique<G4NormalNavigation>();
    fShadowSafety = std::make_unique<G4VoxelSafety>();
  }
}

G4VExternalNavigation* G4CADBVHNavigation::Clone()
{
  auto* clone = new G4CADBVHNavigation(fShared, fOptions);
  clone->SetVerboseLevel(GetVerboseLevel());
  return clone;
}

G4LogicalVolume* G4CADBVHNavigation::Mother() const
{
  return fShared->mother;
}

const std::string& G4CADBVHNavigation::MotherName() const
{
  return fShared->motherName;
}

std::size_t G4CADBVHNavigation::NumberOfDaughters() const
{
  return fShared->daughters.size();
}

Accel G4CADBVHNavigation::AccelUsed() const
{
  return fShared->accel;
}

void G4CADBVHNavigation::CheckMother(const G4VPhysicalVolume* motherPhysical) const
{
  if (motherPhysical->GetLogicalVolume() != fShared->mother) {
    G4Exception("G4CADBVHNavigation", "HEPCADNav002", FatalException,
                ("asked to navigate in " + motherPhysical->GetLogicalVolume()->GetName() + ", built for " +
                 fShared->motherName)
                  .c_str());
  }
}

void G4CADBVHNavigation::CollectContaining(const G4ThreeVector& localPoint)
{
  fCandidates.clear();
  const Shared& s = *fShared;
  fCandidates.insert(fCandidates.end(), s.unbounded.begin(), s.unbounded.end());
  if (!s.boxes.empty()) {
    const double framed[3] = {localPoint.x() - s.frame.centre[0], localPoint.y() - s.frame.centre[1],
                              localPoint.z() - s.frame.centre[2]};
    auto collect = [&](std::size_t primitive) {
      fCandidates.push_back(s.bounded[primitive]);
      return false;
    };
#ifdef HEPCAD_HAS_EMBREE
    if (s.embree) {
      accel::visitContaining(*s.embree, framed, collect);
    } else
#endif
    {
      accel::visitContaining(s.bvh, framed, collect);
    }
  }
  std::sort(fCandidates.begin(), fCandidates.end(), std::greater<int>());
}

void G4CADBVHNavigation::CollectCrossed(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection,
                                        double tmax)
{
  fCrossed.clear();
  const Shared& s = *fShared;
  for (const int daughter : s.unbounded) {
    fCrossed.emplace_back(0., daughter);
  }
  if (!s.boxes.empty()) {
    const double origin[3] = {localPoint.x(), localPoint.y(), localPoint.z()};
    const double direction[3] = {localDirection.x(), localDirection.y(), localDirection.z()};
    const accel::FramedRay walk = accel::frameRay(s.frame, s.bvh.rootBox(), origin, direction);
    if (!walk.misses) {
      float walkMax = accel::walkBound(walk, std::min(tmax, 1.e300) + s.frame.pad);
      auto collect = [&](std::size_t primitive, float&) {
        const double entry = boxEntry(s.boxes[primitive], walk.start, direction);
        if (entry < 0.) {
          return;
        }
        const double t = walk.advance + entry;
        if (t <= tmax + s.frame.pad) {
          fCrossed.emplace_back(t, s.bounded[primitive]);
        }
      };
#ifdef HEPCAD_HAS_EMBREE
      if (s.embree) {
        accel::visitRay(*s.embree, walk.start, direction, 0.f, walkMax, collect);
      } else
#endif
      {
        accel::visitRay(s.bvh, walk.start, direction, 0.f, walkMax, collect);
      }
    }
  }
  std::sort(fCrossed.begin(), fCrossed.end());
}

G4bool G4CADBVHNavigation::LevelLocate(G4NavigationHistory& history, const G4VPhysicalVolume* blockedVol,
                                       const G4int blockedNum, const G4ThreeVector& globalPoint,
                                       const G4ThreeVector* globalDirection, const G4bool pLocatedOnEdge,
                                       G4ThreeVector& localPoint)
{
  CheckMother(history.GetTopVolume());
  if (!fShadowNavigation) {
    return LocateOwn(history, blockedVol, globalPoint, globalDirection, pLocatedOnEdge, localPoint);
  }
  G4NavigationHistory ownHistory(history);
  G4ThreeVector ownPoint = localPoint;
  const G4bool own = LocateOwn(ownHistory, blockedVol, globalPoint, globalDirection, pLocatedOnEdge, ownPoint);
  // Geant4 navigates a volume without voxels with G4NormalNavigation
  const G4bool found = fShared->mother->GetVoxelHeader() != nullptr
                         ? fShadowNavigation->LevelLocate(history, blockedVol, blockedNum, globalPoint,
                                                          globalDirection, pLocatedOnEdge, localPoint)
                         : fShadowNormal->LevelLocate(history, blockedVol, blockedNum, globalPoint, globalDirection,
                                                      pLocatedOnEdge, localPoint);
  fCounters.shadowLocateMismatch += own != found || (found && ownHistory.GetTopVolume() != history.GetTopVolume());
  return found;
}

G4bool G4CADBVHNavigation::LocateOwn(G4NavigationHistory& history, const G4VPhysicalVolume* blockedVol,
                                     const G4ThreeVector& globalPoint, const G4ThreeVector* globalDirection,
                                     const G4bool pLocatedOnEdge, G4ThreeVector& localPoint)
{
  ++fCounters.locates;
  // the point the caller located in the mother, as G4VoxelNavigation uses it to pick its voxel
  CollectContaining(localPoint);
  fCounters.locateCandidates += fCandidates.size();
  for (const int index : fCandidates) {
    G4VPhysicalVolume* sample = fShared->daughters[index];
    if (sample == blockedVol) {
      continue;
    }
    history.NewLevel(sample, kNormal, sample->GetCopyNo());
    const G4ThreeVector samplePoint = history.GetTopTransform().TransformPoint(globalPoint);
    if (G4AuxiliaryNavServices::CheckPointOnSurface(fShared->solids[index], samplePoint, globalDirection,
                                                    history.GetTopTransform(), pLocatedOnEdge)) {
      localPoint = samplePoint;
      return true;
    }
    history.BackLevel();
  }
  return false;
}

G4double G4CADBVHNavigation::Safety(const G4ThreeVector& localPoint, G4double bound, bool searchRadius)
{
  return Walk(localPoint, bound, searchRadius ? Bound::SearchRadius : Bound::Ceiling);
}

G4double G4CADBVHNavigation::LimitedSafety(const G4ThreeVector& localPoint, G4double limit)
{
  return Walk(localPoint, limit, Bound::AccuracyLimit);
}

G4double G4CADBVHNavigation::StepSafetyLimit()
{
  if (fStepLimit < -1.5) {
    fStepLimit = fOptions.stepSafetyLimit;
    if (fStepLimit < 0.) {
      const G4Region* region = fShared->mother->GetRegion();
      const G4ProductionCuts* cuts = region != nullptr ? region->GetProductionCuts() : nullptr;
      fStepLimit = cuts != nullptr ? cuts->GetProductionCut("e-") : DBL_MAX;
    }
  }
  return fStepLimit;
}

G4double G4CADBVHNavigation::Walk(const G4ThreeVector& localPoint, G4double bound, Bound mode, G4double motherSafety)
{
  ++fCounters.safeties;
  const bool limit = mode == Bound::AccuracyLimit;
  const Shared& s = *fShared;
  if (motherSafety < 0.) {
    motherSafety = s.mother->GetSolid()->DistanceToOut(localPoint);
  }
  // daughters are looked at only nearer than the bound; as a search radius or an accuracy limit it does not cap the
  // answer, and as an accuracy limit what lies beyond it counts with its box distance
  double best = mode == Bound::Ceiling ? std::min(motherSafety, bound) : motherSafety;
  double reach = limit ? best : std::min(best, bound);
  const bool boundLimits = bound < motherSafety;
  for (std::size_t k = 0; k < s.unbounded.size() && best > 0.; ++k) {
    const int daughter = s.unbounded[k];
    ++fCounters.safetyDistanceCalls;
    best = std::min(best, s.solids[daughter]->DistanceToIn(s.toLocal[daughter].TransformPoint(localPoint)));
    reach = limit ? best : std::min(best, bound);
  }
  if (best > 0. && !s.boxes.empty()) {
    const double q[3] = {localPoint.x() - s.frame.centre[0], localPoint.y() - s.frame.centre[1],
                         localPoint.z() - s.frame.centre[2]};
    const auto& nodes = s.bvh.bvh().nodes;
    const auto& primitives = s.bvh.bvh().prim_ids;
    auto& stack = fSafetyStack;
    stack.clear();
    stack.emplace_back(0, lowerBoundSq(nodes[0].get_bbox(), q));
    while (!stack.empty()) {
      const auto [index, boundSq] = stack.back();
      stack.pop_back();
      if (boundSq >= reach * reach) {
        continue;
      }
      if (limit && boundSq > bound * bound) {
        ++fCounters.safetyLimitBoxes;
        best = std::min(best, std::sqrt(boundSq));
        reach = best;
        continue;
      }
      ++fCounters.safetyNodes;
      const auto& node = nodes[index];
      if (node.is_leaf()) {
        const std::size_t begin = node.index.first_id();
        const std::size_t end = begin + node.index.prim_count();
        for (std::size_t k = begin; k < end && best > 0.; ++k) {
          const std::size_t box = primitives[k];
          const double boxSq = lowerBoundSq(s.boxes[box], q);
          if (boxSq >= reach * reach) {
            continue;
          }
          if (limit && boxSq > bound * bound) {
            ++fCounters.safetyLimitBoxes;
            best = std::min(best, std::sqrt(boxSq));
            reach = best;
            continue;
          }
          const int daughter = s.bounded[box];
          ++fCounters.safetyDistanceCalls;
          const double d = s.solids[daughter]->DistanceToIn(s.toLocal[daughter].TransformPoint(localPoint));
          best = std::min(best, d);
          reach = limit ? best : std::min(best, bound);
        }
        if (best <= 0.) {
          break;
        }
        continue;
      }
      const std::size_t left = node.index.first_id();
      const std::size_t right = left + 1;
      const double leftSq = lowerBoundSq(nodes[left].get_bbox(), q);
      const double rightSq = lowerBoundSq(nodes[right].get_bbox(), q);
      // the nearer child is popped first
      if (leftSq <= rightSq) {
        if (rightSq < reach * reach) {
          stack.emplace_back(right, rightSq);
        }
        if (leftSq < reach * reach) {
          stack.emplace_back(left, leftSq);
        }
      } else {
        if (leftSq < reach * reach) {
          stack.emplace_back(left, leftSq);
        }
        if (rightSq < reach * reach) {
          stack.emplace_back(right, rightSq);
        }
      }
    }
  }
  best = std::max(best, 0.);
  const bool cut = boundLimits && best >= bound;
  fCounters.safetyBounded += cut;
  return best;
}

G4double G4CADBVHNavigation::ComputeSafety(const G4ThreeVector& localPoint, const G4NavigationHistory& history,
                                           const G4double pMaxLength)
{
  CheckMother(history.GetTopVolume());
  const G4double own = fOptions.fullComputeSafety ? Safety(localPoint) : Safety(localPoint, pMaxLength, true);
  if (!fShadowSafety) {
    return own;
  }
  const G4double geant4 = fShared->mother->GetVoxelHeader() != nullptr
                            ? fShadowSafety->ComputeSafety(localPoint, *history.GetTopVolume(), pMaxLength)
                            : fShadowNormal->ComputeSafety(localPoint, history, pMaxLength);
  fCounters.shadowSafetyAbove += own > geant4;
  fCounters.shadowSafetyBelow += own < geant4;
  if (own > geant4) {
    ExplainSafetyAbove(localPoint, own, geant4, fOptions.fullComputeSafety ? DBL_MAX : pMaxLength);
  }
  return geant4;
}

void G4CADBVHNavigation::ExplainSafetyAbove(const G4ThreeVector& p, double ours, double geant4, double radius)
{
  static const char* file = std::getenv("HEPCAD_NAV_SHADOW_LOG");
  constexpr unsigned long kMaxChecked = 2000;
  if (file == nullptr) {
    return;
  }
  {
    std::lock_guard<std::mutex> lock(registry().mutex);
    if (registry().shadowChecked >= kMaxChecked) {
      return;
    }
    ++registry().shadowChecked;
  }
  ++fCounters.shadowSafetyChecked;
  const Shared& s = *fShared;
  const double q[3] = {p.x() - s.frame.centre[0], p.y() - s.frame.centre[1], p.z() - s.frame.centre[2]};
  auto boxDistance = [&](std::size_t daughter) {
    const int box = s.boxOf[daughter];
    return box < 0 ? 0. : std::sqrt(lowerBoundSq(s.boxes[box], q));
  };
  // the daughter nearest by DistanceToIn(p), which is where Geant4's lower value comes from
  double nearestIn = kInfinity;
  int nearest = -1;
  std::vector<int> near;
  for (std::size_t i = 0; i < s.daughters.size(); ++i) {
    const double d = s.solids[i]->DistanceToIn(s.toLocal[i].TransformPoint(p));
    if (d < nearestIn) {
      nearestIn = d;
      nearest = int(i);
    }
    if (boxDistance(i) < ours) {
      near.push_back(int(i));
    }
  }
  // a directional probe, the first boundary along many directions; only daughters whose box is nearer than our
  // safety can hold a boundary nearer than it
  std::mt19937_64 engine(fCounters.shadowSafetyChecked);
  std::normal_distribution<double> gauss(0., 1.);
  double probe = kInfinity;
  for (int k = 0; k < 256; ++k) {
    const G4ThreeVector v = G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit();
    double t = s.motherSolid->DistanceToOut(p, v);
    for (const int i : near) {
      t = std::min(t, s.solids[i]->DistanceToIn(s.toLocal[i].TransformPoint(p), s.toLocal[i].TransformAxis(v)));
    }
    probe = std::min(probe, t);
  }
  // beyond the search radius the answer is not a lower bound, for Geant4 as for us
  const bool beyond = ours >= radius;
  const bool violation = !beyond && probe < ours - s.tolerance;
  fCounters.shadowSafetyViolation += violation;
  const double nearestBox = nearest >= 0 ? boxDistance(std::size_t(nearest)) : kInfinity;
  // legitimate when a daughter skipped by its box answers a DistanceToIn(p) below its box distance
  const char* verdict = violation ? "violation"
                        : beyond  ? "beyond_radius"
                                  : (nearestIn <= geant4 + s.tolerance && nearestBox >= ours - s.tolerance &&
                                         nearestIn < nearestBox
                                       ? "underestimate"
                                       : "other");
  std::lock_guard<std::mutex> lock(registry().mutex);
  Registry& r = registry();
  if (r.shadowLog == nullptr) {
    r.shadowLog = std::fopen(file, "w");
    if (r.shadowLog == nullptr) {
      return;
    }
    std::fputs("# mother x y z ours geant4 nearest nearest_distance_to_in nearest_box_distance probe "
               "verdict\n",
               r.shadowLog);
  }
  std::fprintf(r.shadowLog, "\"%s\" %.17g %.17g %.17g %.17g %.17g \"%s\" %.17g %.17g %.17g %s\n",
               s.motherName.c_str(), p.x(), p.y(), p.z(), ours, geant4,
               nearest >= 0 ? s.daughters[nearest]->GetName().c_str() : "", nearestIn, nearestBox, probe, verdict);
  std::fflush(r.shadowLog);
}

G4double G4CADBVHNavigation::ComputeStep(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection,
                                         const G4double currentProposedStepLength, G4double& newSafety,
                                         G4NavigationHistory& history, G4bool& validExitNormal,
                                         G4ThreeVector& exitNormal, G4bool& exiting, G4bool& entering,
                                         G4VPhysicalVolume*(*pBlockedPhysical), G4int& blockedReplicaNo)
{
  CheckMother(history.GetTopVolume());
  if (!fShadowNavigation) {
    return StepOwn(localPoint, localDirection, currentProposedStepLength, newSafety, history, validExitNormal,
                   exitNormal, exiting, entering, pBlockedPhysical, blockedReplicaNo);
  }
  // ours on copies of the state, then Geant4's on the real one, which is what the caller gets
  G4double ownSafety = newSafety;
  G4bool ownValid = validExitNormal, ownExiting = exiting, ownEntering = entering;
  G4ThreeVector ownNormal = exitNormal;
  G4VPhysicalVolume* ownBlocked = *pBlockedPhysical;
  G4int ownReplica = blockedReplicaNo;
  const G4double own = StepOwn(localPoint, localDirection, currentProposedStepLength, ownSafety, history, ownValid,
                               ownNormal, ownExiting, ownEntering, &ownBlocked, ownReplica);
  G4double geant4 = 0.;
  if (G4SmartVoxelHeader* header = fShared->mother->GetVoxelHeader()) {
    fShadowNavigation->VoxelLocate(header, localPoint);
    geant4 =
      fShadowNavigation->ComputeStep(localPoint, localDirection, currentProposedStepLength, newSafety, history,
                                     validExitNormal, exitNormal, exiting, entering, pBlockedPhysical, blockedReplicaNo);
  } else {
    geant4 = fShadowNormal->ComputeStep(localPoint, localDirection, currentProposedStepLength, newSafety, history,
                                        validExitNormal, exitNormal, exiting, entering, pBlockedPhysical,
                                        blockedReplicaNo);
  }
  const bool ownBoundary = ownEntering || ownExiting;
  const bool boundary = entering || exiting;
  if (ownBoundary || boundary) {
    fCounters.shadowStepMismatch += ownBoundary != boundary || own != geant4 || ownEntering != entering ||
                                    (entering && ownBlocked != *pBlockedPhysical);
  } else {
    fCounters.shadowStepPhantom += own != geant4;
  }
  return geant4;
}

G4double G4CADBVHNavigation::StepOwn(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection,
                                     const G4double currentProposedStepLength, G4double& newSafety,
                                     G4NavigationHistory& history, G4bool& validExitNormal,
                                     G4ThreeVector& exitNormal, G4bool& exiting, G4bool& entering,
                                     G4VPhysicalVolume*(*pBlockedPhysical), G4int& blockedReplicaNo)
{
  G4VPhysicalVolume* motherPhysical = history.GetTopVolume();
  ++fCounters.steps;
  const Shared& s = *fShared;
  const G4VSolid* motherSolid = s.mother->GetSolid();
  const double motherSafety = motherSolid->DistanceToOut(localPoint);
  double ourSafety = motherSafety;

  // the volume just exited stays blocked while the direction leaves it, as in G4NormalNavigation
  G4VPhysicalVolume* blockedExitedVol = nullptr;
  if (exiting && validExitNormal && localDirection.dot(exitNormal) >= kMinExitingNormalCosine) {
    blockedExitedVol = *pBlockedPhysical;
    ourSafety = 0.;
  }
  exiting = false;
  entering = false;

  double motherStep = DBL_MAX;
  G4bool motherValidExitNormal = false;
  G4ThreeVector motherExitNormal;
  if (motherSafety <= currentProposedStepLength) {
    motherStep =
      motherSolid->DistanceToOut(localPoint, localDirection, true, &motherValidExitNormal, &motherExitNormal);
  }
  const bool outsideMother = motherStep >= kInfinity || motherStep < 0.;

  // daughters in the order their boxes are met; the lowest index wins a tie, as in G4NormalNavigation
  double ourStep = currentProposedStepLength;
  int hit = -1;
  CollectCrossed(localPoint, localDirection,
                 outsideMother ? currentProposedStepLength : std::min(currentProposedStepLength, motherStep));
  fCounters.stepCandidates += fCrossed.size();
  for (const auto& [entry, index] : fCrossed) {
    if (entry > ourStep) {
      break;
    }
    G4VPhysicalVolume* sample = s.daughters[index];
    if (sample == blockedExitedVol) {
      continue;
    }
    const G4AffineTransform& tf = s.toLocal[index];
    ++fCounters.stepDistanceCalls;
    const double sampleStep =
      s.solids[index]->DistanceToIn(tf.TransformPoint(localPoint), tf.TransformAxis(localDirection));
    if (sampleStep < ourStep || (sampleStep == ourStep && (hit < 0 || index < hit))) {
      ourStep = sampleStep;
      hit = index;
    }
  }
  if (outsideMother && motherSafety <= ourStep) {
    // outside the mother, as G4NormalNavigation finds when it asks the mother
    exiting = true;
    entering = false;
    validExitNormal = false;
    *pBlockedPhysical = nullptr;
    blockedReplicaNo = 0;
    newSafety = 0.;
    return 0.;
  }
  const bool exitsMother = motherSafety <= ourStep && motherStep <= ourStep;

  if (ourSafety > 0.) {
    if (hit < 0 && !exitsMother) {
      // nothing met within the proposed step: is it guaranteed physics limited?
      const double stepSafety =
        fOptions.boundStepSafety
          ? Walk(localPoint, currentProposedStepLength + s.tolerance, Bound::Ceiling, motherSafety)
          : Walk(localPoint, StepSafetyLimit(), Bound::AccuracyLimit, motherSafety);
      ourSafety = std::min(ourSafety, stepSafety);
      if (currentProposedStepLength < ourSafety) {
        ++fCounters.physicsLimited;
        entering = false;
        exiting = false;
        *pBlockedPhysical = nullptr;
        newSafety = ourSafety;
        return kInfinity;
      }
    } else {
      ourSafety = std::min(ourSafety, fOptions.boundStepSafety
                                        ? Walk(localPoint, ourStep, Bound::Ceiling, motherSafety)
                                        : Walk(localPoint, StepSafetyLimit(), Bound::AccuracyLimit, motherSafety));
    }
  }

  if (hit >= 0) {
    entering = true;
    exiting = false;
    *pBlockedPhysical = s.daughters[hit];
    blockedReplicaNo = -1;
  }
  if (motherSafety <= ourStep) {
    if (motherStep <= ourStep) {
      ourStep = motherStep;
      exiting = true;
      entering = false;
      validExitNormal = motherValidExitNormal;
      exitNormal = motherExitNormal;
      if (motherValidExitNormal) {
        if (const G4RotationMatrix* rotation = motherPhysical->GetRotation()) {
          exitNormal *= rotation->inverse();
        }
      }
    } else {
      validExitNormal = false;
    }
  }
  newSafety = ourSafety;
  return ourStep;
}

G4CADNavigationDispatcher::G4CADNavigationDispatcher(G4VExternalNavigation* previous) : fPrevious(previous) {}

G4CADNavigationDispatcher::~G4CADNavigationDispatcher()
{
  for (auto& entry : fEntries) {
    delete entry.second;
  }
  delete fPrevious;
}

void G4CADNavigationDispatcher::Add(G4LogicalVolume* volume, G4VExternalNavigation* navigation)
{
  for (auto& entry : fEntries) {
    if (entry.first == volume) {
      delete entry.second;
      entry.second = navigation;
      fLastVolume = nullptr;
      return;
    }
  }
  fEntries.emplace_back(volume, navigation);
  fLastVolume = nullptr;
}

G4VExternalNavigation* G4CADNavigationDispatcher::Find(const G4LogicalVolume* volume) const
{
  for (const auto& entry : fEntries) {
    if (entry.first == volume) {
      return entry.second;
    }
  }
  return nullptr;
}

std::size_t G4CADNavigationDispatcher::RemoveDeletedVolumes()
{
  const auto stored = storedVolumes();
  const std::size_t before = fEntries.size();
  for (auto it = fEntries.begin(); it != fEntries.end();) {
    if (stored.count(it->first) == 0) {
      {
        std::lock_guard<std::mutex> lock(registry().mutex);
        registry().optimisation.erase(it->first);
      }
      delete it->second;
      it = fEntries.erase(it);
    } else {
      ++it;
    }
  }
  fLastVolume = nullptr;
  return before - fEntries.size();
}

G4VExternalNavigation* G4CADNavigationDispatcher::Route(const G4LogicalVolume* volume, const char* where)
{
  if (volume == fLastVolume) {
    return fLastNavigation;
  }
  if (!fFirstCallChecked) {
    // fast simulation registered after the install, as in a worker's ConstructSDandField
    fFirstCallChecked = true;
    refuseFastSimulation(fAllowFastSimulation, false, where);
  }
  G4VExternalNavigation* navigation = Find(volume);
  if (navigation == nullptr) {
    navigation = fPrevious;
  }
  if (navigation == nullptr) {
    G4Exception(where, "HEPCADNav003", FatalException,
                ("volume " + volume->GetName() + " is kExternal but has no external navigation").c_str());
  }
  fLastVolume = volume;
  fLastNavigation = navigation;
  return navigation;
}

G4bool G4CADNavigationDispatcher::LevelLocate(G4NavigationHistory& history, const G4VPhysicalVolume* blockedVol,
                                              const G4int blockedNum, const G4ThreeVector& globalPoint,
                                              const G4ThreeVector* globalDirection, const G4bool pLocatedOnEdge,
                                              G4ThreeVector& localPoint)
{
  return Route(history.GetTopVolume()->GetLogicalVolume(), "G4CADNavigationDispatcher::LevelLocate")
    ->LevelLocate(history, blockedVol, blockedNum, globalPoint, globalDirection, pLocatedOnEdge, localPoint);
}

G4double G4CADNavigationDispatcher::ComputeStep(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection,
                                                const G4double currentProposedStepLength, G4double& newSafety,
                                                G4NavigationHistory& history, G4bool& validExitNormal,
                                                G4ThreeVector& exitNormal, G4bool& exiting, G4bool& entering,
                                                G4VPhysicalVolume*(*pBlockedPhysical), G4int& blockedReplicaNo)
{
  return Route(history.GetTopVolume()->GetLogicalVolume(), "G4CADNavigationDispatcher::ComputeStep")
    ->ComputeStep(localPoint, localDirection, currentProposedStepLength, newSafety, history, validExitNormal,
                  exitNormal, exiting, entering, pBlockedPhysical, blockedReplicaNo);
}

G4double G4CADNavigationDispatcher::ComputeSafety(const G4ThreeVector& localPoint, const G4NavigationHistory& history,
                                                  const G4double pMaxLength)
{
  return Route(history.GetTopVolume()->GetLogicalVolume(), "G4CADNavigationDispatcher::ComputeSafety")
    ->ComputeSafety(localPoint, history, pMaxLength);
}

void G4CADNavigationDispatcher::RelocateWithinVolume(G4VPhysicalVolume* motherPhysical,
                                                     const G4ThreeVector& localPoint)
{
  Route(motherPhysical->GetLogicalVolume(), "G4CADNavigationDispatcher::RelocateWithinVolume")
    ->RelocateWithinVolume(motherPhysical, localPoint);
}

EInside G4CADNavigationDispatcher::Inside(const G4VSolid* solid, const G4ThreeVector& position,
                                          const G4ThreeVector& direction)
{
  // asked only for external physical volumes, which are never ours
  return fPrevious != nullptr ? fPrevious->Inside(solid, position, direction)
                              : G4VExternalNavigation::Inside(solid, position, direction);
}

void G4CADNavigationDispatcher::SetVerboseLevel(G4int level)
{
  G4VExternalNavigation::SetVerboseLevel(level);
  for (auto& entry : fEntries) {
    entry.second->SetVerboseLevel(level);
  }
  if (fPrevious != nullptr) {
    fPrevious->SetVerboseLevel(level);
  }
}

G4VExternalNavigation* G4CADNavigationDispatcher::Clone()
{
  if (std::this_thread::get_id() != fHome) {
    fClonedOnAnotherThread = true;
  }
  auto* clone = new G4CADNavigationDispatcher(fPrevious != nullptr ? fPrevious->Clone() : nullptr);
  for (auto& entry : fEntries) {
    clone->Add(entry.first, entry.second->Clone());
  }
  clone->fAllowFastSimulation = fAllowFastSimulation;
  clone->G4VExternalNavigation::SetVerboseLevel(GetVerboseLevel());
  return clone;
}

namespace
{
void addVolumes(G4CADNavigationDispatcher& dispatcher, const std::vector<G4LogicalVolume*>& volumes,
                const ExternalNavigationOptions& options)
{
  // every volume is checked first, so that a refusal leaves nothing marked
  const auto copied = copiedVolumes();
  for (const G4LogicalVolume* volume : volumes) {
    const Ineligible why = ineligible(volume, copied);
    if (why.code != nullptr) {
      G4Exception("hepcad::MakeExternalNavigation", why.code, FatalException,
                  ("volume " + volume->GetName() + " cannot have the BVH navigation: " + why.reason).c_str());
    }
  }
  for (G4LogicalVolume* volume : volumes) {
    dispatcher.Add(volume, new G4CADBVHNavigation(volume, options.bvh));
    volume->ChangeDaughtersType(kExternal);
    if (options.dropVoxels && !options.bvh.shadow) {
      {
        std::lock_guard<std::mutex> lock(registry().mutex);
        registry().optimisation.emplace(volume, volume->IsToOptimise()); // the first install's setting is kept
      }
      volume->SetOptimisation(false);
    }
  }
  watchGeometry();
}

/// Replace the propagator's locator where its helper navigator, a plain one, would be used in a marked volume.
void replaceLocator(G4PropagatorInField& propagator, G4Navigator* navigator)
{
  G4VIntersectionLocator* old = propagator.GetIntersectionLocator();
  const bool defaultType = old == nullptr || typeid(*old) == typeid(G4MultiLevelLocator);
  // the helper navigator serves only the correction of intersections (GetLocalSurfaceNormal)
  const bool corrects = old != nullptr && old->GetAdjustementOfFoundIntersection();
  const std::string type = old != nullptr ? typeid(*old).name() : "none";
  if (!defaultType && !corrects) {
    G4Exception("hepcad::InstallExternalNavigation", "HEPCADNav011", JustWarning,
                ("the field propagator's locator (type " + type +
                 ") is kept: its helper navigator has no external navigation, which is safe only while it does not "
                 "correct intersections (AddAdjustementOfFoundIntersection stays false)")
                  .c_str());
    return;
  }
  // a locator made after the install clones the navigator, and with it the dispatcher, as its helper
  auto* fresh = new G4MultiLevelLocator(navigator);
  if (old != nullptr) {
    fresh->SetDeltaIntersectionFor(old->GetDeltaIntersectionFor());
    fresh->SetEpsilonStepFor(old->GetEpsilonStepFor());
    fresh->SetChordFinderFor(old->GetChordFinderFor());
    fresh->SetVerboseFor(old->GetVerboseFor());
    fresh->SetCheckMode(old->GetCheckMode());
    fresh->AddAdjustementOfFoundIntersection(old->GetAdjustementOfFoundIntersection());
  }
  fresh->SetSafetyParametersFor(propagator.GetUseSafetyForOptimization());
  // the old locator may belong to someone else, so it is left alone
  propagator.SetIntersectionLocator(fresh);
  if (!defaultType) {
    G4Exception("hepcad::InstallExternalNavigation", "HEPCADNav012", JustWarning,
                ("the field propagator's locator (type " + type +
                 ") corrects intersections with a helper navigator that has no external navigation and would crash "
                 "in a marked volume; it is replaced by a G4MultiLevelLocator with its settings")
                  .c_str());
  }
}
} // namespace

std::vector<G4LogicalVolume*> SelectMothers(G4VPhysicalVolume* world, const std::string& spec)
{
  std::vector<G4LogicalVolume*> selected;
  if (spec.empty() || world == nullptr) {
    return selected;
  }
  std::vector<G4LogicalVolume*> order; // every logical volume once, the world first, depth first
  std::set<G4LogicalVolume*> seen;
  std::vector<G4LogicalVolume*> stack{world->GetLogicalVolume()};
  while (!stack.empty()) {
    G4LogicalVolume* volume = stack.back();
    stack.pop_back();
    if (!seen.insert(volume).second) {
      continue;
    }
    order.push_back(volume);
    for (std::size_t i = volume->GetNoDaughters(); i-- > 0;) {
      stack.push_back(volume->GetDaughter(i)->GetLogicalVolume());
    }
  }
  const auto copied = copiedVolumes();
  auto report = [](const std::string& message) {
    G4Exception("hepcad::SelectMothers", "HEPCADNav015", JustWarning, message.c_str());
  };
  if (spec == "world") {
    const Ineligible why = ineligible(world->GetLogicalVolume(), copied);
    if (why.code == nullptr) {
      selected.push_back(world->GetLogicalVolume());
    } else {
      report("world: " + world->GetLogicalVolume()->GetName() + " is not selected: " + why.reason);
    }
  } else if (spec.rfind("daughters:", 0) == 0) {
    const std::string number = spec.substr(10);
    if (number.empty() || number.size() > 9 || number.find_first_not_of("0123456789") != std::string::npos) {
      G4Exception("hepcad::SelectMothers", "HEPCADNav005", FatalException,
                  ("mother selection '" + spec + "': daughters:N needs N, a number of daughters, in digits").c_str());
    }
    const std::size_t minimum = std::stoul(number);
    for (G4LogicalVolume* volume : order) {
      if (volume->GetNoDaughters() > minimum && ineligible(volume, copied).code == nullptr) {
        selected.push_back(volume);
      }
    }
  } else if (spec.rfind("names:", 0) == 0) {
    std::vector<std::string> names;
    std::stringstream list(spec.substr(6));
    for (std::string name; std::getline(list, name, ',');) {
      if (!name.empty()) {
        names.push_back(name);
      }
    }
    std::map<std::string, std::string> refused; // why a named volume was not selected
    std::set<std::string> found;
    for (G4LogicalVolume* volume : order) {
      const std::string& name = volume->GetName();
      if (std::find(names.begin(), names.end(), name) == names.end()) {
        continue;
      }
      const Ineligible why = ineligible(volume, copied);
      if (why.code == nullptr) {
        selected.push_back(volume);
        found.insert(name);
      } else {
        refused[name] = why.reason;
      }
    }
    for (const std::string& name : names) {
      if (found.count(name) == 0) {
        report("names: '" + name + "' selects no volume: " +
               (refused.count(name) != 0 ? refused[name] : "there is no logical volume of that name below the world"));
      }
    }
  } else {
    G4Exception("hepcad::SelectMothers", "HEPCADNav005", FatalException,
                ("unknown mother selection '" + spec + "': use world, daughters:N or names:a,b").c_str());
  }
  return selected;
}

G4CADNavigationDispatcher* MakeExternalNavigation(const std::vector<G4LogicalVolume*>& volumes,
                                                  const ExternalNavigationOptions& options,
                                                  G4VExternalNavigation* previous)
{
  auto* dispatcher = new G4CADNavigationDispatcher(previous);
  dispatcher->AllowFastSimulation(options.allowFastSimulation);
  addVolumes(*dispatcher, volumes, options);
  return dispatcher;
}

G4CADNavigationDispatcher* InstallExternalNavigation(const std::vector<G4LogicalVolume*>& volumes,
                                                     const ExternalNavigationOptions& options, G4Navigator* navigator,
                                                     G4VPhysicalVolume* world)
{
  if (G4Threading::IsWorkerThread()) {
    G4Exception("hepcad::InstallExternalNavigation", "HEPCADNav016", FatalException,
                "called on a worker thread: install once on the master, before the workers start; each worker's "
                "navigator then clones the master's, and an install of its own would differ from it");
  }
  G4TransportationManager* manager = G4TransportationManager::GetTransportationManager();
  if (navigator == nullptr) {
    navigator = manager->GetNavigatorForTracking();
  }
  G4VExternalNavigation* existing = navigator->GetExternalNavigation();
  auto* dispatcher = dynamic_cast<G4CADNavigationDispatcher*>(existing);
  if (dispatcher != nullptr && dispatcher->ClonedOnAnotherThread()) {
    G4Exception("hepcad::InstallExternalNavigation", "HEPCADNav016", FatalException,
                "workers already navigate with clones of this navigator's external navigation, which an install now "
                "would not reach; install every mother before the workers start");
  }
  refuseFastSimulation(options.allowFastSimulation, true, "hepcad::InstallExternalNavigation");
  if (options.allowFastSimulation) {
    std::lock_guard<std::mutex> lock(registry().mutex);
    registry().fastSimulationAllowed = true;
  }
  if (navigator->GetWorldVolume() == nullptr) {
    if (world == nullptr) {
      G4Exception("hepcad::InstallExternalNavigation", "HEPCADNav006", FatalException,
                  "the navigator has no world yet; pass the world");
    }
    navigator->SetWorldVolume(world);
  }
  if (dispatcher != nullptr) {
    // after ReinitializeGeometry the old mothers are gone from the store
    dispatcher->RemoveDeletedVolumes();
    addVolumes(*dispatcher, volumes, options);
    dispatcher->AllowFastSimulation(options.allowFastSimulation);
  } else {
    dispatcher = MakeExternalNavigation(volumes, options, existing);
    navigator->SetExternalNavigation(dispatcher);
  }
  G4PropagatorInField* propagator = manager->GetPropagatorInField();
  if (propagator != nullptr && propagator->GetNavigatorForPropagating() == navigator) {
    replaceLocator(*propagator, navigator);
  }
  return dispatcher;
}

void RestoreDaughtersType(const std::vector<G4LogicalVolume*>& volumes)
{
  for (G4LogicalVolume* volume : volumes) {
    volume->ChangeDaughtersType(volume->DeduceDaughtersType());
    bool restore = false, before = true;
    {
      std::lock_guard<std::mutex> lock(registry().mutex);
      const auto it = registry().optimisation.find(volume);
      if (it != registry().optimisation.end()) {
        restore = true;
        before = it->second;
        registry().optimisation.erase(it);
      }
    }
    if (!restore) {
      continue;
    }
    volume->SetOptimisation(before);
    // a closed geometry gets the voxels CloseGeometry would have built
    if (before && G4Threading::IsMasterThread() && G4GeometryManager::GetInstance()->IsGeometryClosed() &&
        volume->GetVoxelHeader() == nullptr && volume->GetNoDaughters() >= std::size_t(kMinVoxelVolumesLevel1)) {
      volume->SetVoxelHeader(new G4SmartVoxelHeader(volume));
    }
  }
}

void CheckExternalNavigation()
{
  const auto stored = storedVolumes();
  std::vector<std::shared_ptr<const G4CADBVHNavigation::Shared>> shared;
  {
    std::lock_guard<std::mutex> lock(registry().mutex);
    std::set<const G4CADBVHNavigation::Shared*> seen;
    for (const auto& entry : registry().live) {
      if (seen.insert(entry.first->fShared.get()).second) {
        shared.push_back(entry.first->fShared);
      }
    }
  }
  std::size_t active = 0;
  std::string changed;
  for (const auto& s : shared) {
    // a deleted mother is never dereferenced; one no longer marked is not navigated by us
    if (stored.count(s->mother) == 0 || s->mother->CharacteriseDaughters() != kExternal) {
      continue;
    }
    ++active;
    std::string what;
    const G4LogicalVolume* mother = s->mother;
    if (mother->GetSolid() != s->motherSolid) {
      what = "its solid was replaced";
    } else if (mother->GetNoDaughters() != s->daughters.size()) {
      what = "it has " + std::to_string(mother->GetNoDaughters()) + " daughters, not " +
             std::to_string(s->daughters.size());
    }
    for (std::size_t i = 0; what.empty() && i < s->daughters.size(); ++i) {
      const G4VPhysicalVolume* daughter = mother->GetDaughter(i);
      if (daughter != s->daughters[i]) {
        what = "daughter " + std::to_string(i) + " is now " + daughter->GetName();
      } else if (daughter->GetLogicalVolume() != s->logicals[i] ||
                 daughter->GetLogicalVolume()->GetSolid() != s->solids[i]) {
        what = "daughter " + daughter->GetName() + " has another logical volume or solid";
      } else if (daughter->GetTranslation() != s->translations[i] ||
                 (daughter->GetRotation() != nullptr ? *daughter->GetRotation() : G4RotationMatrix()) !=
                   s->rotations[i]) {
        what = "daughter " + daughter->GetName() + " moved";
      } else if (s->boxOf[i] >= 0) {
        G4ThreeVector lo, hi;
        s->solids[i]->BoundingLimits(lo, hi);
        if (lo != s->limitsLo[i] || hi != s->limitsHi[i]) {
          what = "the solid of daughter " + daughter->GetName() + " changed its extent";
        }
      }
    }
    if (!what.empty()) {
      changed += (changed.empty() ? "" : "; ") + s->motherName + ": " + what;
    }
  }
  gActiveNavigations = active;
  if (!changed.empty()) {
    G4Exception("hepcad::CheckExternalNavigation", "HEPCADNav013", FatalException,
                ("the geometry changed after the BVH navigation was built (" + changed +
                 "). Give the volumes back with RestoreDaughtersType and install again after the change.")
                  .c_str());
  }
}

std::string ExternalNavigationStatistics()
{
  Registry& r = registry();
  std::map<std::string, BVHNavigationCounters> sums;
  std::map<std::string, std::pair<std::size_t, Accel>> shape;
  {
    std::lock_guard<std::mutex> lock(r.mutex);
    sums = r.retired;
    shape = r.shape;
    const std::thread::id here = std::this_thread::get_id();
    for (const auto& [navigation, thread] : r.live) {
      // another thread's counters are read only when that navigation retires
      if (thread == here) {
        sums[navigation->MotherName()].add(navigation->Counters());
      }
    }
  }
  std::ostringstream out;
  out << "# mother daughters accel locates locate_candidates steps step_candidates step_distance_calls physics_limited"
         " safeties safety_nodes safety_distance_calls safety_bounded shadow_locate_mismatch"
         " shadow_step_mismatch shadow_step_phantom shadow_safety_above shadow_safety_below shadow_safety_checked"
         " shadow_safety_violation safety_limit_boxes\n";
  for (const auto& [name, c] : sums) {
    out << '"' << name << "\" " << shape[name].first << ' ' << (shape[name].second == Accel::Embree ? "embree" : "bvh2")
        << ' ' << c.locates << ' ' << c.locateCandidates << ' ' << c.steps << ' ' << c.stepCandidates << ' '
        << c.stepDistanceCalls << ' ' << c.physicsLimited << ' ' << c.safeties << ' '
        << c.safetyNodes << ' ' << c.safetyDistanceCalls << ' ' << c.safetyBounded << ' ' << c.shadowLocateMismatch
        << ' ' << c.shadowStepMismatch << ' ' << c.shadowStepPhantom << ' ' << c.shadowSafetyAbove << ' '
        << c.shadowSafetyBelow << ' ' << c.shadowSafetyChecked << ' ' << c.shadowSafetyViolation << ' ' << c.safetyLimitBoxes << '\n';
  }
  return out.str();
}

} // namespace hepcad
