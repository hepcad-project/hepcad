// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Navigation among the daughters of chosen mother volumes through Geant4's G4VExternalNavigation hook.
//
// A G4Navigator holds one external navigation and calls it for every volume marked kExternal. The dispatcher is that
// one object: it maps each marked logical volume to its own navigation and hands all other kExternal volumes to the
// external navigation that was installed before it. The first per-volume navigation is a BVH over the daughter
// placements' boxes. Everything here is opt-in; nothing changes until installExternalNavigation() is called.

#ifndef HEPCAD_G4_G4CADEXTERNALNAVIGATION_HH
#define HEPCAD_G4_G4CADEXTERNALNAVIGATION_HH

#include "hepcad/core/AccelChoice.h"

#include "G4AffineTransform.hh"
#include "G4Exception.hh"
#include "G4ThreeVector.hh"
#include "G4VExternalNavigation.hh"

#include <atomic>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

class G4LogicalVolume;
class G4Navigator;
class G4NormalNavigation;
class G4VPhysicalVolume;
class G4VoxelNavigation;
class G4VoxelSafety;

namespace hepcad
{

/// Whether the environment variable \a name is set to anything but "" or "0".
inline bool environmentFlag(const char* name)
{
  const char* value = std::getenv(name);
  return value != nullptr && *value != '\0' && std::strcmp(value, "0") != 0;
}

/// The accuracy limit of ComputeStep's safety from HEPCAD_NAV_STEP_SAFETY_LIMIT: a length in mm, "inf" for none, or
/// by default "cut", the electron production cut of the mother's region (returned as a negative value).
inline double stepSafetyLimitFromEnvironment()
{
  const char* value = std::getenv("HEPCAD_NAV_STEP_SAFETY_LIMIT");
  if (value == nullptr || *value == '\0' || std::strcmp(value, "cut") == 0) {
    return -1.;
  }
  if (std::strcmp(value, "inf") == 0) {
    return DBL_MAX;
  }
  char* end = nullptr;
  const double limit = std::strtod(value, &end);
  if (end == value || *end != '\0' || !(limit > 0.) || !std::isfinite(limit)) {
    G4Exception("stepSafetyLimitFromEnvironment", "HEPCADNav018", JustWarning,
                (std::string("HEPCAD_NAV_STEP_SAFETY_LIMIT=\"") + value +
                 "\" is not a positive length in mm, \"cut\" or \"inf\"; using the region's electron cut")
                  .c_str());
    return -1.;
  }
  return limit;
}

/// How the BVH navigation is built and how it answers safety.
struct BVHNavigationOptions {
  Accel accel = accelFromEnvironment("HEPCAD_NAV_ACCEL"); ///< Embree serves the ray and containment queries if asked
  /// ComputeStep's safety stops at the step it found (or the proposed one), the former default kept as a control
  /// (HEPCAD_NAV_BOUND_STEP_SAFETY); off, it has the accuracy limit stepSafetyLimit
  bool boundStepSafety = environmentFlag("HEPCAD_NAV_BOUND_STEP_SAFETY");
  /// ComputeSafety ignores pMaxLength and walks to the nearest daughter (HEPCAD_NAV_FULL_SAFETY); off by default,
  /// when pMaxLength is a search radius as in G4VoxelSafety, whose answer multiple scattering is tuned with
  bool fullComputeSafety = environmentFlag("HEPCAD_NAV_FULL_SAFETY");
  /// Shadow mode, for validation: answer with Geant4's own navigation and count where ours differs
  bool shadow = std::getenv("HEPCAD_NAV_SHADOW") != nullptr;
  /// Without boundStepSafety, ComputeStep's safety is exact below this limit and a lower bound above it, where a
  /// daughter farther than the limit counts with its box distance; negative means the region's electron cut
  double stepSafetyLimit = stepSafetyLimitFromEnvironment();
};

/// What one BVH navigation did, per instance; the clones of a thread count apart.
struct BVHNavigationCounters {
  unsigned long locates = 0;
  unsigned long locateCandidates = 0; ///< daughters whose box held the point
  unsigned long steps = 0;
  unsigned long stepCandidates = 0;   ///< daughters whose box the ray met
  unsigned long stepDistanceCalls = 0; ///< DistanceToIn(p, v) calls
  unsigned long physicsLimited = 0;   ///< steps answered kInfinity from the safety
  unsigned long safeties = 0;         ///< safety queries, from ComputeSafety and ComputeStep
  unsigned long safetyNodes = 0;      ///< BVH nodes popped by the safety walk
  unsigned long safetyDistanceCalls = 0; ///< DistanceToIn(p) calls
  unsigned long safetyBounded = 0;    ///< safety walks cut short by the requested bound
  unsigned long safetyLimitBoxes = 0; ///< boxes or BVH nodes beyond the accuracy limit, counted with their distance
  unsigned long shadowLocateMismatch = 0; ///< shadow mode: locates that found another daughter
  unsigned long shadowStepMismatch = 0;   ///< shadow mode: steps with another boundary, length or volume
  unsigned long shadowStepPhantom = 0;    ///< shadow mode: no boundary in either, one kInfinity, one the proposed step
  unsigned long shadowSafetyAbove = 0;    ///< shadow mode: our safety above Geant4's
  unsigned long shadowSafetyBelow = 0;    ///< shadow mode: our safety below Geant4's
  unsigned long shadowSafetyChecked = 0;  ///< shadow mode: safeties above Geant4's checked with a directional probe
  unsigned long shadowSafetyViolation = 0; ///< shadow mode: of those, a boundary nearer than our safety
  void add(const BVHNavigationCounters& other);
};

/// A BVH over the daughters of one logical volume, answering locate, step and safety among them as G4NormalNavigation
/// does. The daughters must be placements; they may be any G4VSolid. The BVH is built once and shared by the clones.
class G4CADBVHNavigation final : public G4VExternalNavigation
{
 public:
  explicit G4CADBVHNavigation(G4LogicalVolume* mother, BVHNavigationOptions options = {});
  ~G4CADBVHNavigation() override;

  G4bool LevelLocate(G4NavigationHistory& history, const G4VPhysicalVolume* blockedVol, const G4int blockedNum,
                     const G4ThreeVector& globalPoint, const G4ThreeVector* globalDirection,
                     const G4bool pLocatedOnEdge, G4ThreeVector& localPoint) override;

  G4double ComputeStep(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection,
                       const G4double currentProposedStepLength, G4double& newSafety, G4NavigationHistory& history,
                       G4bool& validExitNormal, G4ThreeVector& exitNormal, G4bool& exiting, G4bool& entering,
                       G4VPhysicalVolume*(*pBlockedPhysical), G4int& blockedReplicaNo) override;

  G4double ComputeSafety(const G4ThreeVector& localPoint, const G4NavigationHistory& history,
                         const G4double pMaxLength = DBL_MAX) override;

  G4VExternalNavigation* Clone() override;

  /// The safety of \a localPoint in the mother from the daughters nearer than \a bound. Below \a bound it is a lower
  /// bound and the value of the unbounded walk. Beyond it the answer is \a bound, or with \a searchRadius, as
  /// G4VoxelSafety's, the mother's safety or the nearest daughter's found, which may be more.
  G4double Safety(const G4ThreeVector& localPoint, G4double bound = DBL_MAX, bool searchRadius = false);

  /// The safety of \a localPoint with accuracy limit \a limit: exact below it, and a lower bound everywhere, with
  /// a daughter farther than the limit counted at its box distance, as VecGeom's BVH safety does.
  G4double LimitedSafety(const G4ThreeVector& localPoint, G4double limit);

  /// The accuracy limit ComputeStep uses, with the region's electron cut resolved.
  G4double StepSafetyLimit();

  G4LogicalVolume* Mother() const;
  /// The mother's name, kept so that the counters can be reported after the volume is gone.
  const std::string& MotherName() const;
  std::size_t NumberOfDaughters() const;
  Accel AccelUsed() const;
  const BVHNavigationCounters& Counters() const { return fCounters; }
  void ResetCounters() { fCounters = {}; }

  struct Shared;

 private:
  friend void CheckExternalNavigation();
  G4CADBVHNavigation(std::shared_ptr<const Shared> shared, BVHNavigationOptions options);
  void MakeShadow();
  void CheckMother(const G4VPhysicalVolume* motherPhysical) const;
  G4bool LocateOwn(G4NavigationHistory& history, const G4VPhysicalVolume* blockedVol, const G4ThreeVector& globalPoint,
                   const G4ThreeVector* globalDirection, const G4bool pLocatedOnEdge, G4ThreeVector& localPoint);
  G4double StepOwn(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection,
                   const G4double currentProposedStepLength, G4double& newSafety, G4NavigationHistory& history,
                   G4bool& validExitNormal, G4ThreeVector& exitNormal, G4bool& exiting, G4bool& entering,
                   G4VPhysicalVolume*(*pBlockedPhysical), G4int& blockedReplicaNo);
  /// Daughters whose box holds the mother-frame point, in descending index order.
  void CollectContaining(const G4ThreeVector& localPoint);
  /// Daughters whose box the ray meets before \a tmax, with their box entry, in ascending entry and index order.
  void CollectCrossed(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection, double tmax);
  /// Shadow mode: why our safety is above Geant4's at \a localPoint, checked with a directional probe and logged.
  void ExplainSafetyAbove(const G4ThreeVector& localPoint, double ours, double geant4, double radius);
  /// What a bound means to the safety walk.
  enum class Bound { Ceiling, SearchRadius, AccuracyLimit };
  /// The safety walk; \a motherSafety is the mother's DistanceToOut(localPoint) when the caller has it, else negative.
  G4double Walk(const G4ThreeVector& localPoint, G4double bound, Bound mode, G4double motherSafety = -1.);

  std::shared_ptr<const Shared> fShared;
  BVHNavigationOptions fOptions;
  BVHNavigationCounters fCounters;
  std::vector<int> fCandidates;
  std::vector<std::pair<double, int>> fCrossed;
  std::vector<std::pair<std::size_t, double>> fSafetyStack;
  G4double fStepLimit = -2.; ///< the resolved step-safety limit, computed on first use
  std::unique_ptr<G4VoxelNavigation> fShadowNavigation;
  std::unique_ptr<G4NormalNavigation> fShadowNormal; ///< Geant4's navigation where the mother has no voxels
  std::unique_ptr<G4VoxelSafety> fShadowSafety;
};

/// The one external navigation a G4Navigator holds: a map from logical volume to its navigation, which it owns, and
/// the external navigation installed before it, which it also owns and which serves every kExternal volume not in the
/// map. Clone() clones every entry and the previous navigation, for a worker thread's navigator.
class G4CADNavigationDispatcher final : public G4VExternalNavigation
{
 public:
  explicit G4CADNavigationDispatcher(G4VExternalNavigation* previous = nullptr);
  ~G4CADNavigationDispatcher() override;
  G4CADNavigationDispatcher(const G4CADNavigationDispatcher&) = delete;
  G4CADNavigationDispatcher& operator=(const G4CADNavigationDispatcher&) = delete;

  /// Route \a volume to \a navigation, which the dispatcher then owns; a volume added twice keeps the newer one.
  void Add(G4LogicalVolume* volume, G4VExternalNavigation* navigation);
  /// The navigation of \a volume, or null if it is not in the map.
  G4VExternalNavigation* Find(const G4LogicalVolume* volume) const;
  /// Delete the entries whose volume is no longer in the logical volume store; returns how many.
  std::size_t RemoveDeletedVolumes();
  std::size_t Size() const { return fEntries.size(); }
  const std::vector<std::pair<G4LogicalVolume*, G4VExternalNavigation*>>& Entries() const { return fEntries; }
  G4VExternalNavigation* Previous() const { return fPrevious; }
  /// Whether a thread other than the one that made this dispatcher has cloned it, as a worker's navigator does.
  bool ClonedOnAnotherThread() const { return fClonedOnAnotherThread.load(); }
  /// Fast simulation registered when this dispatcher first navigates is tolerated (with a warning at the install).
  void AllowFastSimulation(bool allow) { fAllowFastSimulation = allow; }

  G4bool LevelLocate(G4NavigationHistory& history, const G4VPhysicalVolume* blockedVol, const G4int blockedNum,
                     const G4ThreeVector& globalPoint, const G4ThreeVector* globalDirection,
                     const G4bool pLocatedOnEdge, G4ThreeVector& localPoint) override;

  G4double ComputeStep(const G4ThreeVector& localPoint, const G4ThreeVector& localDirection,
                       const G4double currentProposedStepLength, G4double& newSafety, G4NavigationHistory& history,
                       G4bool& validExitNormal, G4ThreeVector& exitNormal, G4bool& exiting, G4bool& entering,
                       G4VPhysicalVolume*(*pBlockedPhysical), G4int& blockedReplicaNo) override;

  G4double ComputeSafety(const G4ThreeVector& localPoint, const G4NavigationHistory& history,
                         const G4double pMaxLength = DBL_MAX) override;

  void RelocateWithinVolume(G4VPhysicalVolume* motherPhysical, const G4ThreeVector& localPoint) override;

  EInside Inside(const G4VSolid* solid, const G4ThreeVector& position, const G4ThreeVector& direction) override;

  void SetVerboseLevel(G4int level) override;

  G4VExternalNavigation* Clone() override;

 private:
  G4VExternalNavigation* Route(const G4LogicalVolume* volume, const char* where);

  std::vector<std::pair<G4LogicalVolume*, G4VExternalNavigation*>> fEntries;
  G4VExternalNavigation* fPrevious = nullptr;
  const G4LogicalVolume* fLastVolume = nullptr;
  G4VExternalNavigation* fLastNavigation = nullptr;
  bool fFirstCallChecked = false;
  bool fAllowFastSimulation = false;
  std::thread::id fHome = std::this_thread::get_id();
  std::atomic<bool> fClonedOnAnotherThread{false};
};

/// The mothers named by \a spec below \a world: "world", "daughters:N" (every logical volume with more than N
/// daughters, all placements), or "names:a,b,c" (logical volumes by name). An empty spec selects nothing. Volumes
/// placed as replicas or parameterised volumes are never selected; names that select nothing are reported.
std::vector<G4LogicalVolume*> SelectMothers(G4VPhysicalVolume* world, const std::string& spec);

/// Options of the install.
struct ExternalNavigationOptions {
  BVHNavigationOptions bvh;
  bool dropVoxels = true; ///< switch off Geant4's voxels of the marked volumes, which nobody reads any more
  /// Install although fast simulation is registered (HEPCAD_NAV_ALLOW_FASTSIM): its hit makers' own navigators crash
  /// in a marked volume, so this is only for models that never place hits there
  bool allowFastSimulation = environmentFlag("HEPCAD_NAV_ALLOW_FASTSIM");
};

/// Mark \a volumes kExternal and build a dispatcher for them, chained to \a previous; nothing is registered.
G4CADNavigationDispatcher* MakeExternalNavigation(const std::vector<G4LogicalVolume*>& volumes,
                                                  const ExternalNavigationOptions& options = {},
                                                  G4VExternalNavigation* previous = nullptr);

/// Install the BVH navigation of \a volumes on \a navigator (the tracking navigator if null): mark the volumes, set
/// the dispatcher (chained to any external navigation already there, or extended if it is ours), and, where the
/// field propagator's locator would otherwise hold a plain helper navigator, give it a new G4MultiLevelLocator with
/// the old one's settings. Call it on the master before the workers start; their navigators are clones of it, and an
/// install on a worker or after a worker cloned the dispatcher is refused. A navigator without a world gets \a world,
/// since a clone of it must have one. Refused while fast simulation is registered, unless allowed.
G4CADNavigationDispatcher* InstallExternalNavigation(const std::vector<G4LogicalVolume*>& volumes,
                                                     const ExternalNavigationOptions& options = {},
                                                     G4Navigator* navigator = nullptr,
                                                     G4VPhysicalVolume* world = nullptr);

/// Give \a volumes back to Geant4's own navigation: their daughters type is deduced again, and the voxels the install
/// switched off are switched on again (and built, if the geometry is closed).
void RestoreDaughtersType(const std::vector<G4LogicalVolume*>& volumes);

/// Compare every active BVH navigation of this process with the geometry it was built from (daughters, solids,
/// placements, bounding limits) and refuse with a fatal exception if any changed. Runs whenever the master closes the
/// geometry for a run. A navigation whose mother is gone or no longer marked is inactive and not checked.
void CheckExternalNavigation();

/// The counters of the BVH navigations, summed per mother name: those already destroyed, and the live ones of the
/// calling thread (another thread's are added when they are destroyed, so that no read races their increments).
/// Written at exit to the file named by HEPCAD_NAV_STATS if it is set.
std::string ExternalNavigationStatistics();

} // namespace hepcad

#endif
