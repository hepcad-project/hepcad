// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The note's scenarios with their high-precision truth, and the note's scoring of a solver's answers.
#ifndef HEPCAD_CORE_TEST_FREEFORMCASES_H
#define HEPCAD_CORE_TEST_FREEFORMCASES_H

#include "hepcad/core/freeform/CellSolver.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace hepcad::freeform::testing
{

/// One ray of a scenario with the true crossings of its patches.
struct Case {
  std::string scenario;
  std::string label;
  double x = 0.;
  std::vector<std::string> patches;
  Vec origin;
  Vec direction;
  std::vector<double> roots;
};

/// The patches by name, up to degree 5 and of degree 6 or 7, and the rays of the data file.
struct CaseSet {
  std::map<std::string, BezierCell> patches;
  std::map<std::string, WideBezierCell> widePatches;
  std::vector<Case> rays;
};

inline CaseSet loadCases(const std::string& path)
{
  CaseSet set;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    std::istringstream s(line);
    std::string kind;
    s >> kind;
    if (kind == "patch") {
      std::string name;
      WideBezierCell cell;
      s >> name >> cell.degreeU >> cell.degreeV;
      for (int i = 0; i <= cell.degreeU; ++i) {
        for (int j = 0; j <= cell.degreeV; ++j) {
          for (int c = 0; c < 4; ++c) {
            s >> cell.h[i][j][c];
          }
        }
      }
      if (std::max(cell.degreeU, cell.degreeV) <= kNarrowOrder - 1) {
        BezierCell narrow;
        narrow.degreeU = cell.degreeU;
        narrow.degreeV = cell.degreeV;
        for (int i = 0; i <= cell.degreeU; ++i) {
          for (int j = 0; j <= cell.degreeV; ++j) {
            std::copy(cell.h[i][j], cell.h[i][j] + 4, narrow.h[i][j]);
          }
        }
        set.patches[name] = narrow;
      } else {
        set.widePatches[name] = cell;
      }
    } else if (kind == "ray") {
      Case c;
      std::string names;
      int count = 0;
      s >> c.scenario >> c.label >> c.x >> names >> c.origin.x >> c.origin.y >> c.origin.z >> c.direction.x >>
        c.direction.y >> c.direction.z >> count;
      std::istringstream n(names);
      for (std::string name; std::getline(n, name, ',');) {
        c.patches.push_back(name);
      }
      c.roots.resize(count);
      for (double& t : c.roots) {
        s >> t;
      }
      set.rays.push_back(c);
    }
  }
  return set;
}

/// Whether the case lies where double precision can decide it (the note's tiers).
inline bool decidable(const Case& c) { return c.scenario != "tangent" || std::abs(c.x) >= 1e-11; }

/// The note's scores of one ray.
struct Score {
  int missed = 0;
  int flagged = 0;
  int phantoms = 0;
  bool flipUndetected = false;
  bool ambiguous = false;
};

/// Scores \a result against \a roots with the note's rules: match 1e-8, dedup 1e-9, graze sites within 1e-6.
inline Score score(const std::vector<double>& roots, const RayResult& result)
{
  Score s;
  std::vector<double> hits; // the library's own hits: no extra deduplication here
  for (const CellHit& h : result.hits) {
    hits.push_back(h.t);
  }
  std::vector<bool> used(roots.size(), false);
  for (double t : hits) {
    bool matched = false;
    for (size_t i = 0; i < roots.size() && !matched; ++i) {
      if (!used[i] && std::abs(t - roots[i]) <= 1e-8) {
        used[i] = matched = true;
      }
    }
    bool duplicate = false;
    for (size_t i = 0; i < roots.size(); ++i) {
      duplicate = duplicate || std::abs(t - roots[i]) <= 1e-8;
    }
    s.phantoms += !matched && !duplicate;
  }
  for (size_t i = 0; i < roots.size(); ++i) {
    if (used[i]) {
      continue;
    }
    bool inGraze = false;
    for (const GrazeSite& g : result.grazes) {
      inGraze = inGraze || (roots[i] >= g.tLow - 1e-6 && roots[i] <= g.tHigh + 1e-6);
    }
    (inGraze ? s.flagged : s.missed) += 1;
  }
  const Crossings crossings = applyGrazeRule(result, 1e-6);
  const int kept = static_cast<int>(crossings.hits.size());
  s.ambiguous = crossings.ambiguous;
  s.flipUndetected = (kept % 2) != static_cast<int>(roots.size() % 2) && !s.ambiguous;
  return s;
}

/// All crossings of a case's patches, the hits sorted along the ray and graze sites merged.
inline RayResult solveCase(const CaseSet& set, const Case& c, CellSolverKind kind, const SolverOptions& options = {},
                           double back = 0.)
{
  RayResult all;
  const Vec origin = c.origin - c.direction * back; // a far origin when back > 0; roots move by back
  for (const std::string& name : c.patches) {
    const RayQuery ray{origin, c.direction, -1e9, 1e9};
    const auto wide = set.widePatches.find(name);
    all.add(wide != set.widePatches.end() ? solveCell(kind, wide->second, ray, options)
                                          : solveCell(kind, set.patches.at(name), ray, options));
  }
  all.finish(options.grazeMerge, options.hitMerge);
  return all;
}

} // namespace hepcad::freeform::testing

#endif
