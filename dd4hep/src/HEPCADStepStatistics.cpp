// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A DDG4 stepping action that counts steps per particle, step status and limiting process, for physics comparisons.
//
// In a ddsim steering file:
//
//     SIM.action.step = {"name": "HEPCADStepStatistics", "parameter": {"Output": "steps.json"}}
//
// At the end of each run it writes, per particle (e-, e+, pi+, pi-, proton, gamma, other charged, other neutral):
// steps, steps ended on a geometry boundary, the "phantom" ones among them (the step ended on fGeomBoundary but the
// touchable did not change), track length, deposited energy, and steps per limiting process. One file per process;
// meant for sequential runs.

#include <DDG4/Factories.h>
#include <DDG4/Geant4Context.h>
#include <DDG4/Geant4RunAction.h>
#include <DDG4/Geant4SteppingAction.h>

#include <G4ParticleDefinition.hh>
#include <G4Run.hh>
#include <G4Step.hh>
#include <G4StepPoint.hh>
#include <G4Track.hh>
#include <G4VProcess.hh>
#include <G4VTouchable.hh>

#include <fstream>
#include <map>
#include <string>

namespace dd4hep::sim
{

class HEPCADStepStatistics final : public Geant4SteppingAction
{
 public:
  HEPCADStepStatistics(Geant4Context* context, const std::string& name) : Geant4SteppingAction(context, name)
  {
    declareProperty("Output", m_output);
    context->runAction().callAtEnd(this, &HEPCADStepStatistics::endRun);
  }

  void operator()(const G4Step* step, G4SteppingManager*) override
  {
    const G4ParticleDefinition* particle = step->GetTrack()->GetDefinition();
    Counts& c = m_counts[group(particle)];
    ++c.steps;
    const G4StepPoint* pre = step->GetPreStepPoint();
    const G4StepPoint* post = step->GetPostStepPoint();
    const G4VProcess* process = post->GetProcessDefinedStep();
    ++c.processes[process != nullptr ? process->GetProcessName() : "none"];
    if (post->GetStepStatus() == fGeomBoundary) {
      ++c.boundary;
      c.phantom += sameTouchable(pre->GetTouchable(), post->GetTouchable());
    }
    c.length += step->GetStepLength();
    c.edep += step->GetTotalEnergyDeposit();
  }

  void endRun(const G4Run*)
  {
    if (m_output.empty()) {
      return;
    }
    std::ofstream out(m_output);
    out << "{";
    const char* separator = "";
    for (const auto& [name, c] : m_counts) {
      out << separator << "\n \"" << name << "\": {\"steps\": " << c.steps << ", \"boundary\": " << c.boundary
          << ", \"phantom\": " << c.phantom << ", \"length_mm\": " << c.length << ", \"edep_MeV\": " << c.edep
          << ", \"processes\": {";
      const char* inner = "";
      for (const auto& [process, count] : c.processes) {
        out << inner << "\"" << process << "\": " << count;
        inner = ", ";
      }
      out << "}}";
      separator = ",";
    }
    out << "\n}\n";
  }

 private:
  struct Counts {
    unsigned long steps = 0, boundary = 0, phantom = 0;
    double length = 0., edep = 0.;
    std::map<std::string, unsigned long> processes;
  };

  static std::string group(const G4ParticleDefinition* particle)
  {
    const std::string& name = particle->GetParticleName();
    if (name == "e-" || name == "e+" || name == "pi+" || name == "pi-" || name == "proton" || name == "gamma") {
      return name;
    }
    return particle->GetPDGCharge() != 0. ? "other charged" : "other neutral";
  }

  /// The same volumes and copy numbers at every level.
  static bool sameTouchable(const G4VTouchable* a, const G4VTouchable* b)
  {
    if (a == nullptr || b == nullptr || a->GetHistoryDepth() != b->GetHistoryDepth()) {
      return false;
    }
    for (int depth = 0; depth <= a->GetHistoryDepth(); ++depth) {
      if (a->GetVolume(depth) != b->GetVolume(depth) || a->GetReplicaNumber(depth) != b->GetReplicaNumber(depth)) {
        return false;
      }
    }
    return true;
  }

  std::string m_output;
  std::map<std::string, Counts> m_counts;
};

} // namespace dd4hep::sim

DECLARE_GEANT4ACTION(HEPCADStepStatistics)
