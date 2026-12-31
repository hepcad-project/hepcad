// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The free-form cell solver: the policies behind one call, selectable at compile time or at run time.
#ifndef HEPCAD_CORE_FREEFORM_CELLSOLVER_H
#define HEPCAD_CORE_FREEFORM_CELLSOLVER_H

#include "hepcad/core/freeform/CellSolverPolicies.h"

#include <algorithm>
#include <vector>

namespace hepcad::freeform
{

/// The policies, for selection at run time.
enum class CellSolverKind { Krawczyk, Clipping, SeededNewton };

inline const char* toString(CellSolverKind kind)
{
  switch (kind) {
    case CellSolverKind::Krawczyk:
      return "krawczyk";
    case CellSolverKind::Clipping:
      return "clipping";
    case CellSolverKind::SeededNewton:
      return "newton";
  }
  return "?";
}

/// All crossings of \a ray with \a cell, with the policy chosen at run time.
template <int O>
inline CellResult solveCell(CellSolverKind kind, const BezierCellT<O>& cell, const RayQuery& ray,
                            const SolverOptions& options = {})
{
  switch (kind) {
    case CellSolverKind::Krawczyk:
      return solveCell<KrawczykPolicy>(cell, ray, options);
    case CellSolverKind::Clipping:
      return solveCell<ClippingPolicy>(cell, ray, options);
    case CellSolverKind::SeededNewton:
      return solveCell<SeededNewtonPolicy>(cell, ray, options);
  }
  return {};
}

/// The answers of several cells along one ray: hits sorted by t, graze sites merged.
struct RayResult {
  std::vector<CellHit> hits;
  std::vector<GrazeSite> grazes;
  int work = 0;
  int newtonSteps = 0;

  void add(const CellResult& r)
  {
    hits.insert(hits.end(), r.hits, r.hits + r.hitCount);
    grazes.insert(grazes.end(), r.sites, r.sites + r.siteCount);
    work += r.work;
    newtonSteps += r.newtonSteps;
  }

  /// Sorts and merges: hits of neighbouring cells within \a hitMerge times max(1, |t|) are one crossing.
  void finish(double merge, double hitMerge = SolverOptions{}.hitMerge)
  {
    // both merges run in place, so finishing allocates nothing
    std::sort(hits.begin(), hits.end(), [](const CellHit& a, const CellHit& b) { return a.t < b.t; });
    size_t kept = 0;
    for (const CellHit& h : hits) {
      if (kept == 0 || h.t - hits[kept - 1].t > hitMerge * std::max(1., std::abs(h.t))) {
        hits[kept++] = h;
      } else if (hits[kept - 1].strip && !h.strip) {
        hits[kept - 1] = h; // a strip continues the surface past its domain, so a cell's hit is the better one
      }
    }
    hits.resize(kept);
    std::sort(grazes.begin(), grazes.end(), [](const GrazeSite& a, const GrazeSite& b) { return a.tLow < b.tLow; });
    size_t merged = 0;
    for (const GrazeSite& g : grazes) {
      if (merged > 0 && g.tLow <= grazes[merged - 1].tHigh + merge) {
        grazes[merged - 1].tHigh = std::max(grazes[merged - 1].tHigh, g.tHigh);
      } else {
        grazes[merged++] = g;
      }
    }
    grazes.resize(merged);
  }
};

/// The crossings that count for parity, and whether containment should re-shoot the ray.
struct Crossings {
  std::vector<CellHit> hits;
  bool ambiguous = false;
};

/// The graze rule: drop every hit within \a merge of a graze site; a ray with a site is ambiguous.
inline Crossings applyGrazeRule(const RayResult& result, double merge)
{
  Crossings out;
  out.ambiguous = !result.grazes.empty();
  for (const CellHit& h : result.hits) {
    bool nearSite = false;
    for (const GrazeSite& g : result.grazes) {
      nearSite = nearSite || (h.t >= g.tLow - merge && h.t <= g.tHigh + merge);
    }
    if (!nearSite) {
      out.hits.push_back(h);
    }
  }
  return out;
}

} // namespace hepcad::freeform

#endif
