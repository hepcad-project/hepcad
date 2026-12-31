// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Time per ray and work of each cell-solver policy on the research note's scenarios.
#include "FreeFormCases.h"
#include "hepcad/core/freeform/ReducedSolver.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

using namespace hepcad::freeform;

namespace
{
/// One cell with the policy's fixed-degree instance, or with the run-time degrees.
template <typename Cell>
CellResult solve(CellSolverKind kind, const Cell& cell, const RayQuery& ray, bool runTime,
                 const CellReduction* reduction = nullptr)
{
  if (reduction) {
    return solveCellReduced(kind, cell, *reduction, ray);
  }
  if (!runTime) {
    return solveCell(kind, cell, ray);
  }
  switch (kind) {
    case CellSolverKind::Krawczyk:
      return detail::solveFixed<KrawczykPolicy, 0, 0>(cell, ray, {});
    case CellSolverKind::Clipping:
      return detail::solveFixed<ClippingPolicy, 0, 0>(cell, ray, {});
    case CellSolverKind::SeededNewton:
      return detail::solveFixed<SeededNewtonPolicy, 0, 0>(cell, ray, {});
  }
  return {};
}
} // namespace

int main(int argc, char** argv)
{
  const auto set = testing::loadCases(argc > 1 ? argv[1] : HEPCAD_FREEFORM_CASES);
  const int repeats = argc > 2 ? std::stoi(argv[2]) : 20;
  // HEPCAD_FF_RUNTIME_DEGREES=1 times the run-time-degree path instead of the fixed instances
  const bool runTime = std::getenv("HEPCAD_FF_RUNTIME_DEGREES") != nullptr;
  // HEPCAD_FF_REDUCED=1 answers reducible cells with the reduced solve, the others with the policy
  const bool reduced = std::getenv("HEPCAD_FF_REDUCED") != nullptr;
  std::map<std::string, CellReduction> reductions;
  for (const auto& [name, cell] : set.patches) {
    reductions[name] = detectReduction(cell);
  }
  for (const auto& [name, cell] : set.widePatches) {
    reductions[name] = detectReduction(cell);
  }
  std::printf("%-10s %-10s %6s %10s %10s %8s%s\n", "policy", "scenario", "rays", "ns/ray", "work/ray", "newton",
              runTime ? "  (run-time degrees)" : reduced ? "  (reduced)" : "");
  const std::string only = argc > 3 ? argv[3] : "";
  for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping, CellSolverKind::SeededNewton}) {
    if (!only.empty() && only != toString(kind)) {
      continue;
    }
    for (const std::string scenario : {"random", "revolution", "tangent", "pole", "seam", "weights", "parallel", "edge"}) {
      int rays = 0;
      long work = 0, newton = 0;
      double hits = 0.; // keeps the solve from being optimised away
      const auto start = std::chrono::steady_clock::now();
      for (int r = 0; r < repeats; ++r) {
        for (const auto& c : set.rays) {
          if (c.scenario != scenario || !testing::decidable(c)) {
            continue;
          }
          RayResult result;
          for (const std::string& name : c.patches) {
            const RayQuery ray{c.origin, c.direction, -1e9, 1e9};
            const auto wide = set.widePatches.find(name);
            const CellReduction* reduction = reduced ? &reductions.at(name) : nullptr;
            result.add(wide != set.widePatches.end() ? solve(kind, wide->second, ray, runTime, reduction)
                                                     : solve(kind, set.patches.at(name), ray, runTime, reduction));
          }
          result.finish(SolverOptions{}.grazeMerge, SolverOptions{}.hitMerge);
          hits += result.hits.size();
          if (r == 0) {
            ++rays;
            work += result.work;
            newton += result.newtonSteps;
          }
        }
      }
      if (rays == 0) {
        continue;
      }
      const double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start).count();
      std::printf("%-10s %-10s %6d %10.0f %10.1f %8.1f%s\n", toString(kind), scenario.c_str(), rays,
                  ns / (repeats * rays), double(work) / rays, double(newton) / rays, hits < 0 ? "!" : "");
    }
  }
}
