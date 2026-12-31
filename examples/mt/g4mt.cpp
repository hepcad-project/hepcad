// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A Geant4 multithreaded run of a DD4hep compact geometry with the CAD solids, recording per event and logical volume
// the step count and energy deposit, so that runs with different thread counts can be compared event by event.
//
// hepcad-g4mt --compact <file.xml> --out <file.txt> [--events N] [--threads N] [--run-manager mt|task|serial]
//             [--particle NAME] [--momentum GeV] [--multiplicity N] [--eta-max E] [--seed S] [--nav <mothers>|none]
//             [--no-field]
// --nav selects the mothers of the BVH navigation as NavMothers does ("world", "daughters:N", "names:a,b"); the
// default is $HEPCAD_NAV_MOTHERS, and "none" or empty keeps Geant4's own navigation. Each event is seeded from --seed
// and its event number, so its result does not depend on the thread that ran it.
// The output has one line per event "E <event> <steps> <edep>", per event and volume "V <event> <volume> <steps>
// <edep>", per event and Geant4 warning code "W <event> <code> <count>", and the volume names "L <volume> <name>";
// energies are in MeV, as exact hexadecimal floats. Nothing in it depends on the thread count, which goes to stdout.

#include "hepcad/g4/G4CADExternalNavigation.hh"
#include "hepcad/dd4hep/Geant4Converter.h"

#include <DD4hep/Detector.h>
#include <DD4hep/Fields.h>
#include <DD4hep/Printout.h>
#include <DDG4/Geant4GeometryInfo.h>
#include <DDG4/Geant4Mapping.h>

#include <FTFP_BERT.hh>
#include <G4AutoDelete.hh>
#include <G4ChordFinder.hh>
#include <G4ClassicalRK4.hh>
#include <G4Event.hh>
#include <G4ExceptionHandler.hh>
#include <G4FieldManager.hh>
#include <G4LogicalVolume.hh>
#include <G4LogicalVolumeStore.hh>
#include <G4Mag_UsualEqRhs.hh>
#include <G4MagneticField.hh>
#include <G4ParticleGun.hh>
#include <G4ParticleTable.hh>
#include <G4RunManager.hh>
#include <G4RunManagerFactory.hh>
#include <G4StateManager.hh>
#include <G4Step.hh>
#include <G4SystemOfUnits.hh>
#include <G4Threading.hh>
#include <G4TransportationManager.hh>
#include <G4UImanager.hh>
#include <G4UserEventAction.hh>
#include <G4UserSteppingAction.hh>
#include <G4VUserActionInitialization.hh>
#include <G4VUserDetectorConstruction.hh>
#include <G4VUserPrimaryGeneratorAction.hh>
#include <Randomize.hh>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{

/// The command line.
struct Options {
  std::string compact;
  std::string out;
  long events = 100;
  int threads = 1;
  std::string runManager = "mt";
  std::string particle = "pi+";
  double momentum = 2.; // GeV
  int multiplicity = 10;
  double etaMax = 1.;
  long seed = 4711;
  std::string nav;
  bool field = true;
};

/// The number of logical volumes, whose instance IDs index the tallies; fixed once the master has built the geometry.
std::size_t gVolumeCount = 0;

/// What one event did in one logical volume.
struct Tally {
  long steps = 0;
  double edep = 0.;
};

/// The finished events' output lines, by event number, written by the master at the end.
std::mutex gResultsMutex;
std::map<int, std::string> gResults;

/// Geant4 warnings by code: of the event the thread is running, and of everything outside events (which includes
/// primary generation, since Geant4 begins the event after it).
thread_local std::map<std::string, long>* tEventWarnings = nullptr;
std::mutex gWarningsMutex;
std::map<std::string, long> gWarningsOutsideEvents;
std::map<std::string, long> gWarningsTotal;

/// Geant4's exception handler, counting each exception by code before it acts as usual. A worker's G4cerr does not
/// reach the log here, so a worker's exceptions are also written to std::cerr.
class CountingExceptionHandler final : public G4ExceptionHandler
{
 public:
  G4bool Notify(const char* origin, const char* code, G4ExceptionSeverity severity, const char* description) override
  {
    if (tEventWarnings != nullptr) {
      ++(*tEventWarnings)[code];
    }
    {
      std::lock_guard<std::mutex> lock(gWarningsMutex);
      ++gWarningsTotal[code];
      if (tEventWarnings == nullptr) {
        ++gWarningsOutsideEvents[code];
      }
      if (G4Threading::IsWorkerThread()) {
        std::cerr << "hepcad-g4mt: worker " << G4Threading::G4GetThreadId() << " G4Exception " << code << " from "
                  << origin << ": " << description << std::endl;
      }
    }
    return G4ExceptionHandler::Notify(origin, code, severity, description);
  }
};

/// The DD4hep field, in Geant4 units.
class DD4hepMagneticField final : public G4MagneticField
{
 public:
  explicit DD4hepMagneticField(dd4hep::OverlayedField field) : fField(field) {}
  void GetFieldValue(const G4double point[4], G4double* bfield) const override
  {
    const double position[3] = {point[0] / CLHEP::mm * dd4hep::mm, point[1] / CLHEP::mm * dd4hep::mm,
                                point[2] / CLHEP::mm * dd4hep::mm};
    double field[3] = {0., 0., 0.};
    fField.magneticField(position, field);
    for (int i = 0; i < 3; ++i) {
      bfield[i] = field[i] / dd4hep::tesla * CLHEP::tesla;
    }
  }

 private:
  dd4hep::OverlayedField fField;
};

/// The geometry from the compact description, through our converter, with the BVH navigation on the master.
class DetectorConstruction final : public G4VUserDetectorConstruction
{
 public:
  DetectorConstruction(dd4hep::Detector& description, const Options& options)
    : fDescription(description), fOptions(options)
  {
  }

  G4VPhysicalVolume* Construct() override
  {
    hepcad::Geant4Converter converter(fDescription, dd4hep::INFO);
    dd4hep::sim::Geant4GeometryInfo* geometry = converter.create(fDescription.world()).detach();
    dd4hep::sim::Geant4Mapping::instance().attach(geometry); // keeps it, as the DDG4 construction does
    G4VPhysicalVolume* world = geometry->world();
    for (const G4LogicalVolume* volume : *G4LogicalVolumeStore::GetInstance()) {
      gVolumeCount = std::max(gVolumeCount, std::size_t(volume->GetInstanceID()) + 1);
    }
    if (!fOptions.nav.empty() && fOptions.nav != "none") {
      const auto mothers = hepcad::SelectMothers(world, fOptions.nav);
      if (mothers.empty()) {
        throw std::runtime_error("--nav '" + fOptions.nav + "' selects no volume");
      }
      hepcad::InstallExternalNavigation(mothers, hepcad::ExternalNavigationOptions{}, nullptr, world);
      for (const G4LogicalVolume* mother : mothers) {
        G4cout << "BVH navigation in " << mother->GetName() << " with " << mother->GetNoDaughters() << " daughters"
               << G4endl;
      }
    }
    return world;
  }

  /// The field of the compact description, per thread, with the stepping parameters of ddsim's defaults.
  void ConstructSDandField() override
  {
    if (!fOptions.field) {
      return;
    }
    // the field manager owns none of these
    auto* field = new DD4hepMagneticField(fDescription.field());
    auto* equation = new G4Mag_UsualEqRhs(field);
    auto* stepper = new G4ClassicalRK4(equation);
    auto* chordFinder = new G4ChordFinder(field, 0.01 * mm, stepper);
    G4AutoDelete::Register(field);
    G4AutoDelete::Register(equation);
    G4AutoDelete::Register(stepper);
    G4AutoDelete::Register(chordFinder);
    G4FieldManager* manager = G4TransportationManager::GetTransportationManager()->GetFieldManager();
    manager->SetDetectorField(field);
    manager->SetChordFinder(chordFinder);
    manager->GetChordFinder()->SetDeltaChord(0.25 * mm);
    manager->SetDeltaIntersection(0.001 * mm);
    manager->SetDeltaOneStep(0.01 * mm);
    manager->SetMinimumEpsilonStep(5.e-5);
    manager->SetMaximumEpsilonStep(1.e-3);
  }

 private:
  dd4hep::Detector& fDescription;
  const Options& fOptions;
};

/// Particles from the origin, flat in pseudorapidity and azimuth, after seeding the engine from the event number.
class PrimaryGenerator final : public G4VUserPrimaryGeneratorAction
{
 public:
  /// The particle exists only once the physics is built; main checks it after initialisation.
  explicit PrimaryGenerator(const Options& options) : fOptions(options) {}

  void GeneratePrimaries(G4Event* event) override
  {
    if (!fGunReady) {
      fGunReady = true;
      fGun.SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle(fOptions.particle));
      fGun.SetParticleMomentum(fOptions.momentum * GeV);
      fGun.SetParticlePosition(G4ThreeVector());
    }
    // MixMax takes the first two seeds, 32 bits each; no seed is zero, which would end the list for other engines
    const long seeds[3] = {fOptions.seed, long(event->GetEventID()) + 1, 0};
    G4Random::setTheSeeds(seeds);
    for (int i = 0; i < fOptions.multiplicity; ++i) {
      const double eta = fOptions.etaMax * (2. * G4UniformRand() - 1.);
      const double phi = CLHEP::twopi * G4UniformRand();
      const double theta = 2. * std::atan(std::exp(-eta));
      fGun.SetParticleMomentumDirection(
        G4ThreeVector(std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)));
      fGun.GeneratePrimaryVertex(event);
    }
  }

 private:
  const Options& fOptions;
  G4ParticleGun fGun{1};
  bool fGunReady = false; ///< the gun's messenger sets a geantino, so the definition cannot tell
};

/// The step count and energy deposit per logical volume of the thread's current event, written at its end.
class EventRecorder final : public G4UserEventAction
{
 public:
  void BeginOfEventAction(const G4Event*) override
  {
    fTallies.assign(gVolumeCount, Tally{});
    fWarnings.clear();
    tEventWarnings = &fWarnings;
  }

  void EndOfEventAction(const G4Event* event) override
  {
    tEventWarnings = nullptr;
    const int id = event->GetEventID();
    std::string lines;
    char buffer[160];
    long steps = 0;
    double edep = 0.;
    for (std::size_t i = 0; i < fTallies.size(); ++i) {
      const Tally& tally = fTallies[i];
      if (tally.steps == 0) {
        continue;
      }
      steps += tally.steps;
      edep += tally.edep;
      std::snprintf(buffer, sizeof buffer, "V %d %zu %ld %a\n", id, i, tally.steps, tally.edep / MeV);
      lines += buffer;
    }
    std::snprintf(buffer, sizeof buffer, "E %d %ld %a\n", id, steps, edep / MeV);
    lines.insert(0, buffer);
    for (const auto& [code, count] : fWarnings) {
      lines += "W " + std::to_string(id) + " " + code + " " + std::to_string(count) + "\n";
    }
    std::lock_guard<std::mutex> lock(gResultsMutex);
    gResults[id] = std::move(lines);
  }

  std::vector<Tally>& Tallies() { return fTallies; }

 private:
  std::vector<Tally> fTallies;
  std::map<std::string, long> fWarnings;
};

/// Adds each step to the tally of its pre-step logical volume.
class StepRecorder final : public G4UserSteppingAction
{
 public:
  explicit StepRecorder(EventRecorder& event) : fEvent(event) {}

  void UserSteppingAction(const G4Step* step) override
  {
    Tally& tally = fEvent.Tallies()[step->GetPreStepPoint()->GetPhysicalVolume()->GetLogicalVolume()->GetInstanceID()];
    ++tally.steps;
    tally.edep += step->GetTotalEnergyDeposit();
  }

 private:
  EventRecorder& fEvent;
};

class ActionInitialization final : public G4VUserActionInitialization
{
 public:
  explicit ActionInitialization(const Options& options) : fOptions(options) {}

  /// The master's exception handler, in multithreaded mode.
  void BuildForMaster() const override { InstallExceptionHandler(); }

  /// A worker's actions, or in serial mode the master's.
  void Build() const override
  {
    InstallExceptionHandler();
    SetUserAction(new PrimaryGenerator(fOptions));
    auto* event = new EventRecorder;
    SetUserAction(event);
    SetUserAction(new StepRecorder(*event));
  }

  /// One handler per thread, registering itself with the thread's state manager. It outlives the thread's kernel,
  /// which G4AutoDelete would not ensure: the task run manager clears those before it deletes the master's kernel.
  static void InstallExceptionHandler()
  {
    static thread_local CountingExceptionHandler handler;
    G4StateManager::GetStateManager()->SetExceptionHandler(&handler); // again, if the state manager is new
  }

 private:
  const Options& fOptions;
};

G4RunManagerType runManagerType(const std::string& name);

Options parse(int argc, char** argv)
{
  Options options;
  const char* nav = std::getenv("HEPCAD_NAV_MOTHERS");
  options.nav = nav != nullptr ? nav : "";
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto value = [&]() -> std::string {
      if (i + 1 >= argc) {
        throw std::runtime_error(arg + " needs a value");
      }
      return argv[++i];
    };
    if (arg == "--compact") {
      options.compact = value();
    } else if (arg == "--out") {
      options.out = value();
    } else if (arg == "--events") {
      options.events = std::stol(value());
    } else if (arg == "--threads") {
      options.threads = std::stoi(value());
    } else if (arg == "--run-manager") {
      options.runManager = value();
    } else if (arg == "--particle") {
      options.particle = value();
    } else if (arg == "--momentum") {
      options.momentum = std::stod(value());
    } else if (arg == "--multiplicity") {
      options.multiplicity = std::stoi(value());
    } else if (arg == "--eta-max") {
      options.etaMax = std::stod(value());
    } else if (arg == "--seed") {
      options.seed = std::stol(value());
    } else if (arg == "--nav") {
      options.nav = value();
    } else if (arg == "--no-field") {
      options.field = false;
    } else {
      throw std::runtime_error("unknown argument " + arg);
    }
  }
  if (options.compact.empty() || options.out.empty()) {
    throw std::runtime_error("--compact and --out are required");
  }
  if (options.threads < 1 || options.events < 1) {
    throw std::runtime_error("--threads and --events must be positive");
  }
  if (options.seed <= 0 || options.seed > 0xffffffffL) {
    throw std::runtime_error("--seed must be in 1 to 2^32-1, the range the engine takes");
  }
  runManagerType(options.runManager);
  return options;
}

G4RunManagerType runManagerType(const std::string& name)
{
  if (name == "mt") {
    return G4RunManagerType::MTOnly;
  }
  if (name == "task") {
    return G4RunManagerType::TaskingOnly;
  }
  if (name == "serial") {
    return G4RunManagerType::SerialOnly;
  }
  throw std::runtime_error("--run-manager '" + name + "' is not one of mt, task, serial");
}

} // namespace

int main(int argc, char** argv)
{
  Options options;
  try {
    options = parse(argc, argv);
  } catch (const std::exception& e) {
    std::cerr << "hepcad-g4mt: " << e.what() << std::endl;
    return 2;
  }

  dd4hep::Detector& description = dd4hep::Detector::getInstance();
  description.fromCompact(options.compact);

  G4RunManager* runManager = G4RunManagerFactory::CreateRunManager(runManagerType(options.runManager), options.threads);
  runManager->SetUserInitialization(new DetectorConstruction(description, options));
  runManager->SetUserInitialization(new FTFP_BERT(0));
  runManager->SetUserInitialization(new ActionInitialization(options));
  G4UImanager::GetUIpointer()->ApplyCommand("/run/verbose 1");
  runManager->Initialize();
  if (G4ParticleTable::GetParticleTable()->FindParticle(options.particle) == nullptr) {
    std::cerr << "hepcad-g4mt: no particle '" << options.particle << "'" << std::endl;
    delete runManager;
    return 2;
  }
  std::FILE* out = std::fopen(options.out.c_str(), "w");
  if (out == nullptr) {
    std::cerr << "hepcad-g4mt: cannot write " << options.out << std::endl;
    delete runManager;
    return 2;
  }

  const auto begin = std::chrono::steady_clock::now();
  runManager->BeamOn(int(options.events));
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
  std::cout << "hepcad-g4mt: " << gResults.size() << " events in " << seconds << " s with "
            << runManager->GetNumberOfThreads() << " threads, run manager " << options.runManager << std::endl;
  for (const auto& [code, count] : gWarningsTotal) {
    const auto outside = gWarningsOutsideEvents.find(code);
    std::cout << "hepcad-g4mt: exception " << code << " x" << count << " ("
              << (outside != gWarningsOutsideEvents.end() ? outside->second : 0) << " outside events)" << std::endl;
  }

  std::fprintf(out, "# hepcad-g4mt compact=%s events=%ld particle=%s momentum=%g GeV multiplicity=%d eta-max=%g "
               "seed=%ld nav=%s field=%s\n",
               options.compact.c_str(), options.events, options.particle.c_str(), options.momentum,
               options.multiplicity, options.etaMax, options.seed, options.nav.empty() ? "none" : options.nav.c_str(),
               options.field ? "on" : "off");
  for (const G4LogicalVolume* volume : *G4LogicalVolumeStore::GetInstance()) {
    std::fprintf(out, "L %d %s\n", volume->GetInstanceID(), volume->GetName().c_str());
  }
  for (const auto& entry : gResults) {
    std::fputs(entry.second.c_str(), out);
  }
  std::fclose(out);

  const bool complete = long(gResults.size()) == options.events;
  delete runManager;
  return complete ? 0 : 1;
}
