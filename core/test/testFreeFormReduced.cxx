// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Dimensional reduction: the univariate root finder, detection of reducible cells, and the reduced solves against
// mpmath truth and against the general cell solver.
#define BOOST_TEST_MODULE FreeFormReduced
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "FreeFormCases.h"
#include "hepcad/core/freeform/FreeFormBoundedSurface.h"
#include "hepcad/core/freeform/ReducedSolver.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <utility>

using namespace hepcad::freeform;
using namespace hepcad::freeform::testing;

namespace
{
const CaseSet& reducedCases()
{
  static const CaseSet set = loadCases(HEPCAD_FREEFORM_CASES_REDUCED);
  return set;
}

const CaseSet& edgeCases()
{
  static const CaseSet set = loadCases(HEPCAD_FREEFORM_CASES_REDUCED_EDGES);
  return set;
}

const CaseSet& highCases()
{
  static const CaseSet set = loadCases(HEPCAD_FREEFORM_CASES_HIGH);
  return set;
}

/// Bernstein coefficients of the power-basis polynomial \a a (lowest first) of degree n.
std::vector<double> toBernstein(const std::vector<double>& a, int n)
{
  std::vector<double> c(n + 1, 0.);
  for (int k = 0; k <= n; ++k) {
    for (int i = 0; i <= k && i < static_cast<int>(a.size()); ++i) {
      c[k] += a[i] * std::exp(std::lgamma(k + 1.) - std::lgamma(i + 1.) - std::lgamma(k - i + 1.) -
                              (std::lgamma(n + 1.) - std::lgamma(i + 1.) - std::lgamma(n - i + 1.)));
    }
  }
  return c;
}

/// The power-basis product of the factors (x - r).
std::vector<double> fromRoots(const std::vector<double>& roots, double lead = 1.)
{
  std::vector<double> p{lead};
  for (double r : roots) {
    std::vector<double> q(p.size() + 1, 0.);
    for (size_t i = 0; i < p.size(); ++i) {
      q[i + 1] += p[i];
      q[i] -= r * p[i];
    }
    p.swap(q);
  }
  return p;
}

/// Solves one case, every patch through the reduced solver when it is reducible; counts fallbacks.
RayResult solveReducedCase(const CaseSet& set, const Case& c, double back, int* fallbacks = nullptr)
{
  RayResult all;
  const Vec origin = c.origin - c.direction * back;
  for (const std::string& name : c.patches) {
    const RayQuery ray{origin, c.direction, -1e9, 1e9};
    const auto solve = [&](const auto& cell) {
      const CellReduction r = detectReduction(cell);
      bool fellBack = false;
      const CellResult result = solveCellReduced(CellSolverKind::Krawczyk, cell, r, ray, {}, &fellBack);
      if (fallbacks && fellBack) {
        ++*fallbacks;
      }
      return result;
    };
    const auto wide = set.widePatches.find(name);
    all.add(wide != set.widePatches.end() ? solve(wide->second) : solve(set.patches.at(name)));
  }
  all.finish(SolverOptions{}.grazeMerge, SolverOptions{}.hitMerge);
  return all;
}

/// Rays the gate scores: the note's decidable tiers, and rays off the extrusion direction by at least 1e-6, or 1e-4
/// from 1000 farther, where the origin's rounding over the sine passes the match tolerance. From 1000 farther, a root
/// on the cell's own edge lies within rounding of the edge band, which a neighbouring cell would share, so edge rays
/// are scored near only.
bool gated(const Case& c, double back = 0.)
{
  return decidable(c) && (c.scenario != "parallel" || c.x >= (back > 0. ? 1e-4 : 1e-6)) &&
         (c.scenario != "edge" || back == 0.);
}

/// Roots of \a roots that \a general finds and \a reduced does not, matched within 1e-8.
int missedAgainst(const std::vector<double>& roots, const RayResult& general, const RayResult& reduced)
{
  const auto has = [](const RayResult& r, double t) {
    return std::any_of(r.hits.begin(), r.hits.end(), [t](const CellHit& h) { return std::abs(h.t - t) <= 1e-8; });
  };
  int missed = 0;
  for (double t : roots) {
    missed += has(general, t) && !has(reduced, t);
  }
  return missed;
}

struct Totals {
  int rays = 0, roots = 0, missed = 0, flagged = 0, phantoms = 0, flips = 0, fallbacks = 0, generalFlagged = 0;
  int fallbacksOnDecidedRays = 0; ///< fallbacks on rays the general solver answers without a flag
};

Totals runReduced(double back, const std::string& scenario = "")
{
  Totals t;
  for (const Case& c : reducedCases().rays) {
    if (!gated(c, back) || (!scenario.empty() && c.scenario != scenario)) {
      continue;
    }
    std::vector<double> roots = c.roots;
    for (double& r : roots) {
      r += back;
    }
    int fallbacks = 0;
    const Score s = score(roots, solveReducedCase(reducedCases(), c, back, &fallbacks));
    if (std::getenv("FF_DEBUG") && (s.missed || s.phantoms || s.flipUndetected || s.flagged || fallbacks)) {
      std::printf("  %s %s x=%g missed %d flagged %d phantoms %d fallbacks %d\n", c.scenario.c_str(), c.label.c_str(),
                  c.x, s.missed, s.flagged, s.phantoms, fallbacks);
    }
    ++t.rays;
    t.roots += static_cast<int>(c.roots.size());
    t.missed += s.missed;
    t.flagged += s.flagged;
    t.phantoms += s.phantoms;
    t.flips += s.flipUndetected;
    t.fallbacks += fallbacks;
    const int generalFlagged = score(roots, solveCase(reducedCases(), c, CellSolverKind::Krawczyk, {}, back)).flagged;
    t.generalFlagged += generalFlagged;
    t.fallbacksOnDecidedRays += fallbacks > 0 && generalFlagged == 0;
  }
  std::printf("reduced %-10s back %-6g rays %4d roots %4d missed %3d flagged %3d phantoms %3d flips %3d fallbacks %3d "
              "(Krawczyk flagged %d)\n",
              scenario.empty() ? "all" : scenario.c_str(), back, t.rays, t.roots, t.missed, t.flagged, t.phantoms,
              t.flips, t.fallbacks, t.generalFlagged);
  return t;
}
} // namespace

BOOST_AUTO_TEST_CASE(BernsteinRootsFindSimpleRoots)
{
  // the clustered pair's roots move by about eps over the pair's separation when the coefficients round
  for (const std::vector<double>& roots : {std::vector<double>{0.3, 0.7}, {0.5}, {0.1, 0.45, 0.46, 0.9},
                                           {0.5, 0.5 + 1e-6}, {0.05, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95}}) {
    const double tolerance = roots.size() == 2 && roots[1] - roots[0] < 1e-3 ? 1e-9 : 1e-12;
    const std::vector<double> p = fromRoots({-2., 3.}); // two roots outside the domain
    std::vector<double> q = fromRoots(roots);
    std::vector<double> all(p.size() + q.size() - 1, 0.);
    for (size_t i = 0; i < p.size(); ++i) {
      for (size_t j = 0; j < q.size(); ++j) {
        all[i + j] += p[i] * q[j];
      }
    }
    const int n = static_cast<int>(all.size()) - 1;
    const std::vector<double> c = toBernstein(all, n);
    RootSet found;
    int work = 0;
    BOOST_TEST_REQUIRE(bernsteinRoots(c.data(), n, 1e-15, -1e-6, 1. + 1e-6, found, work, 600, 1e-15));
    BOOST_TEST_REQUIRE(found.count == static_cast<int>(roots.size()));
    for (int k = 0; k < found.count; ++k) {
      BOOST_TEST(std::abs(found.x[k] - roots[k]) < tolerance, "root " << found.x[k] << " expected " << roots[k]);
    }
  }
}

BOOST_AUTO_TEST_CASE(BernsteinRootsAtTheDomainEndsAreFound)
{
  const std::vector<double> c = toBernstein(fromRoots({0., 0.5, 1.}), 3);
  RootSet found;
  int work = 0;
  BOOST_TEST_REQUIRE(bernsteinRoots(c.data(), 3, 1e-15, -1e-6, 1. + 1e-6, found, work, 600, 1e-15));
  BOOST_TEST_REQUIRE(found.count == 3);
  BOOST_TEST(std::abs(found.x[0]) < 1e-14);
  BOOST_TEST(std::abs(found.x[1] - 0.5) < 1e-14);
  BOOST_TEST(std::abs(found.x[2] - 1.) < 1e-14);
}

BOOST_AUTO_TEST_CASE(BernsteinRootsRefuseWhatTheyCannotDecide)
{
  RootSet found;
  int work = 0;
  // a double root
  const std::vector<double> twice = toBernstein(fromRoots({0.4, 0.4}), 2);
  BOOST_TEST(!bernsteinRoots(twice.data(), 2, 1e-15, -1e-6, 1. + 1e-6, found, work));
  // a pair closer than the error resolves
  const std::vector<double> close = toBernstein(fromRoots({0.4, 0.4 + 1e-9}), 2);
  BOOST_TEST(!bernsteinRoots(close.data(), 2, 1e-12, -1e-6, 1. + 1e-6, found, work));
  // values that the error swamps
  const std::vector<double> tiny = toBernstein(fromRoots({0.3}, 1e-20), 1);
  BOOST_TEST(!bernsteinRoots(tiny.data(), 1, 1e-15, -1e-6, 1. + 1e-6, found, work));
  // no root: decided, empty
  const std::vector<double> none = toBernstein({1., 0., 1.}, 2);
  BOOST_TEST_REQUIRE(bernsteinRoots(none.data(), 2, 1e-15, -1e-6, 1. + 1e-6, found, work));
  BOOST_TEST(found.count == 0);
}

namespace
{
CellReduction detectNamed(const CaseSet& set, const std::string& name)
{
  const auto narrow = set.patches.find(name);
  return narrow != set.patches.end() ? detectReduction(narrow->second) : detectReduction(set.widePatches.at(name));
}
} // namespace

BOOST_AUTO_TEST_CASE(ExtrusionCellsAreDetected)
{
  const std::map<std::string, int> lineAxis{{"ext51", 1}, {"ext15", 0}, {"ext55", 0}, {"ext71", 1}, {"ext31", 1}};
  for (const auto& [name, axis] : lineAxis) {
    const CellReduction r = detectNamed(reducedCases(), name);
    BOOST_TEST((r.kind == ReductionKind::Extrusion), name);
    BOOST_TEST(r.rowAxis == axis, name);
    BOOST_TEST(r.deviation < 1e-14, name);
  }
  for (const auto& [name, cell] : highCases().patches) {
    BOOST_TEST((detectReduction(cell).kind == ReductionKind::None), name);
  }
}

BOOST_AUTO_TEST_CASE(RevolutionCellsAreDetected)
{
  // the cells of the reduced data, and the revolution cells of the degree 6 and 7 data
  const std::map<std::string, int> arcAxis{{"rev22", 0}, {"rev22t", 1}, {"rev22s", 0}, {"rev25", 0},
                                           {"rev26w", 0}, {"revpole3", 0}};
  for (const auto& [name, axis] : arcAxis) {
    const CellReduction r = detectNamed(reducedCases(), name);
    BOOST_TEST((r.kind == ReductionKind::Revolution), name);
    BOOST_TEST(r.rowAxis == axis, name);
    BOOST_TEST(r.deviation < 1e-13, name << " deviation " << r.deviation);
    if (name != "rev22t") {
      // about the z axis through the origin
      BOOST_TEST(std::abs(std::abs(r.direction.z) - 1.) < 1e-14, name);
      BOOST_TEST(std::hypot(r.axisPoint.x, r.axisPoint.y) < 1e-13, name);
    }
  }
  const std::map<std::string, int> high{{"rev26", 0}, {"rev62", 1}, {"rev27", 0}, {"rev72", 1}, {"rev26_rho", 0},
                                        {"revpole", 0}};
  for (const auto& [name, axis] : high) {
    const CellReduction r = detectNamed(highCases(), name);
    BOOST_TEST((r.kind == ReductionKind::Revolution), name);
    BOOST_TEST(r.rowAxis == axis, name);
  }
  for (const auto& [name, cell] : highCases().widePatches) {
    if (name.rfind("graph", 0) == 0 || name.rfind("dome", 0) == 0) {
      BOOST_TEST((detectReduction(cell).kind == ReductionKind::None), name);
    }
  }
}

BOOST_AUTO_TEST_CASE(WeightsRoundedAsInAStepFileAreAccepted)
{
  // Biquadratic revolution faces can have weights separable to a few 1e-13 only, from the decimal digits of
  // a STEP file; the deviation enters the error bound, and the solve still matches the general solver
  for (const std::string name : {"rev22", "ext15"}) {
    BezierCell cell = reducedCases().patches.at(name);
    for (int c = 0; c < 4; ++c) {
      cell.h[1][1][c] *= 1. + 7e-13;
    }
    const CellReduction r = detectReduction(cell);
    BOOST_TEST((r.kind != ReductionKind::None), name);
    BOOST_TEST(r.weightDeviation > 1e-13, name);
    int compared = 0;
    for (const Case& c : reducedCases().rays) {
      if (c.patches[0] != name || c.scenario != "random") {
        continue;
      }
      const RayQuery ray{c.origin, c.direction, -1e9, 1e9};
      bool fellBack = false;
      const CellResult a = solveCell(CellSolverKind::Krawczyk, cell, ray);
      const CellResult b = solveCellReduced(CellSolverKind::Krawczyk, cell, r, ray, {}, &fellBack);
      if (a.siteCount > 0) {
        continue;
      }
      ++compared;
      BOOST_TEST(!fellBack);
      BOOST_TEST_REQUIRE(a.hitCount == b.hitCount);
      std::vector<double> ta, tb;
      for (int k = 0; k < a.hitCount; ++k) {
        ta.push_back(a.hits[k].t);
        tb.push_back(b.hits[k].t);
      }
      std::sort(ta.begin(), ta.end());
      std::sort(tb.begin(), tb.end());
      for (size_t k = 0; k < ta.size(); ++k) {
        BOOST_TEST(std::abs(ta[k] - tb[k]) <= 1e-12 * std::max(1., std::abs(ta[k])));
      }
    }
    BOOST_TEST(compared >= 25);
  }
}

BOOST_AUTO_TEST_CASE(NearRevolutionsAreRefused)
{
  const BezierCell base = reducedCases().patches.at("rev22");
  BezierCell moved = base;
  moved.h[1][1][2] += 1e-6 * moved.h[1][1][3];
  BOOST_TEST((detectReduction(moved).kind == ReductionKind::None));
  // a middle arc weight off the circle's
  BezierCell weights = base;
  for (int j = 0; j <= 2; ++j) {
    for (int c = 0; c < 4; ++c) {
      weights.h[1][j][c] *= 1. + 1e-6;
    }
  }
  BOOST_TEST((detectReduction(weights).kind == ReductionKind::None));
}

BOOST_AUTO_TEST_CASE(NearExtrusionsAreRefused)
{
  const BezierCell base = reducedCases().patches.at("ext15");
  // a control point moved off its line by 1e-6 of the cell
  BezierCell moved = base;
  moved.h[1][2][0] += 1e-6 * moved.h[1][2][3];
  BOOST_TEST((detectReduction(moved).kind == ReductionKind::None));
  // weights that are not a product of a line and a profile factor
  BezierCell weights = base;
  for (int c = 0; c < 4; ++c) {
    weights.h[1][3][c] *= 1.3;
  }
  BOOST_TEST((detectReduction(weights).kind == ReductionKind::None));
  // a line that turns back
  BezierCell back = reducedCases().patches.at("ext55");
  std::swap(back.h[2][1], back.h[3][1]);
  BOOST_TEST((detectReduction(back).kind == ReductionKind::None));
}

BOOST_AUTO_TEST_CASE(ExtrusionsKeepTheGateNearAndFar)
{
  for (double back : {0., 1000.}) {
    const Totals t = runReduced(back);
    BOOST_TEST(t.rays >= 390);
    BOOST_TEST(t.missed == 0);
    BOOST_TEST(t.phantoms == 0);
    BOOST_TEST(t.flips == 0);
    BOOST_TEST(t.flagged <= t.generalFlagged);
  }
}

BOOST_AUTO_TEST_CASE(NoRootOfTheGeneralSolverIsMissed)
{
  // every ray of the data, near and far, decidable or not: the reduced path finds each root the general one finds
  int missed = 0, rays = 0;
  for (double back : {0., 1000.}) {
    for (const Case& c : reducedCases().rays) {
      std::vector<double> roots = c.roots;
      for (double& r : roots) {
        r += back;
      }
      missed += missedAgainst(roots, solveCase(reducedCases(), c, CellSolverKind::Krawczyk, {}, back),
                              solveReducedCase(reducedCases(), c, back));
      ++rays;
    }
  }
  BOOST_TEST(rays == 2330);
  BOOST_TEST(missed == 0);
}

BOOST_AUTO_TEST_CASE(TransversalRaysNeedNoFallback)
{
  // transversal rays fall back only where the general solver flags too: near tangency and at a pole
  for (const std::string scenario : {"random", "edge"}) {
    const Totals t = runReduced(0., scenario);
    BOOST_TEST(t.fallbacksOnDecidedRays == 0, scenario);
    BOOST_TEST(t.flagged <= t.generalFlagged, scenario);
  }
  // rays off the extrusion direction by more than 1e-4 are reduced; closer ones go to the general solver
  int fallbacks = 0, rays = 0;
  for (const Case& c : reducedCases().rays) {
    if (c.scenario == "parallel" && c.x > 2e-4) {
      ++rays;
      solveReducedCase(reducedCases(), c, 0., &fallbacks);
    }
  }
  BOOST_TEST(rays == 15);
  BOOST_TEST(fallbacks == 0);
}

BOOST_AUTO_TEST_CASE(ReducedAnswersEqualTheGeneralSolver)
{
  // transversal rays: the same hits within 1e-12; tangent and near-parallel rays, where t itself is ill-conditioned:
  // the same hits, each as close to the truth as the general solver's within a factor 4, or within 2e-12 or the
  // tangent chord's own conditioning
  int compared = 0, hits = 0;
  for (double back : {0., 1000.}) {
    for (const Case& c : reducedCases().rays) {
      if (!gated(c, back)) {
        continue;
      }
      const RayResult general = solveCase(reducedCases(), c, CellSolverKind::Krawczyk, {}, back);
      const RayResult reduced = solveReducedCase(reducedCases(), c, back);
      if (!general.grazes.empty() || !reduced.grazes.empty()) {
        continue;
      }
      ++compared;
      BOOST_TEST_REQUIRE(general.hits.size() == reduced.hits.size(), c.scenario << " " << c.label << " x=" << c.x);
      const bool transversal = c.scenario == "random" || c.scenario == "edge" || c.scenario == "flat";
      for (size_t k = 0; k < general.hits.size(); ++k, ++hits) {
        const CellHit& a = general.hits[k];
        const CellHit& b = reduced.hits[k];
        if (transversal) {
          BOOST_TEST(std::abs(a.t - b.t) <= 1e-12 * std::max(1., std::abs(a.t)), c.label << " t " << a.t << " " << b.t);
          BOOST_TEST(std::abs(a.u - b.u) <= 1e-9, c.label);
          BOOST_TEST(std::abs(a.v - b.v) <= 1e-9, c.label);
        } else if (general.hits.size() == c.roots.size()) {
          // a chord at offset x from tangency moves by about eps / sqrt(x) when the surface rounds
          const double truth = c.roots[k] + back;
          const double errGeneral = std::abs(a.t - truth), errReduced = std::abs(b.t - truth);
          const double conditioning = c.scenario == "tangent" ? 1e-15 / std::sqrt(std::abs(c.x)) : 0.;
          BOOST_TEST(errReduced <= std::max({4. * errGeneral, 2e-12 * std::max(1., std::abs(truth)), conditioning}),
                     c.scenario << " " << c.label << " x=" << c.x << " errors " << errGeneral << " " << errReduced);
        }
      }
    }
  }
  std::printf("compared %d rays, %d hits\n", compared, hits);
  BOOST_TEST(compared > 800);
}

BOOST_AUTO_TEST_CASE(NonReducibleCellsTakeTheGeneralSolver)
{
  // a cell without a reduction is answered by the general solver, bit for bit
  for (const Case& c : highCases().rays) {
    if (c.scenario != "random") {
      continue;
    }
    const RayResult general = solveCase(highCases(), c, CellSolverKind::Krawczyk);
    const RayResult reduced = solveReducedCase(highCases(), c, 0.);
    BOOST_TEST_REQUIRE(general.hits.size() == reduced.hits.size());
    for (size_t k = 0; k < general.hits.size(); ++k) {
      BOOST_TEST(general.hits[k].t == reduced.hits[k].t);
    }
  }
}

namespace
{
/// The ext15 cell as a B-spline of two cells along its profile.
BSplineSurfaceData extrusionSpline()
{
  BSplineSurfaceData d;
  d.degreeU = 1;
  d.degreeV = 3;
  d.countU = 2;
  d.countV = 5;
  d.knotsU = {0., 0., 1., 1.};
  d.knotsV = {0., 0., 0., 0., 0.5, 1., 1., 1., 1.};
  const double profile[5][2] = {{0., 0.}, {0.3, 0.4}, {0.5, -0.3}, {0.8, 0.3}, {1., 0.}};
  const double beta[5] = {1., 0.8, 1.2, 0.9, 1.};
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 5; ++j) {
      d.poles.push_back({profile[j][0], profile[j][1], 1.2 * i});
      d.weights.push_back(beta[j]);
    }
  }
  return d;
}
} // namespace

BOOST_AUTO_TEST_CASE(TheFaceAnswersAsWithoutReduction)
{
  using hepcad::surface::Curve2D;
  using hepcad::surface::FreeFormBoundedSurface;
  using hepcad::surface::RayHit;
  using hepcad::surface::Vec3;
  const std::vector<Curve2D> square{Curve2D::makeLine({0., 0.}, {1., 0.}), Curve2D::makeLine({1., 0.}, {1., 1.}),
                                    Curve2D::makeLine({1., 1.}, {0., 1.}), Curve2D::makeLine({0., 1.}, {0., 0.})};
  std::string error;
  FreeFormBoundedSurface reduced, general;
  BOOST_TEST_REQUIRE(reduced.initialize(extrusionSpline(), square, {}, false, 0., error), error);
  gDimensionalReduction = false;
  BOOST_TEST_REQUIRE(general.initialize(extrusionSpline(), square, {}, false, 0., error), error);
  gDimensionalReduction = true;
  BOOST_TEST(reduced.reducedCellCount() == 2u);
  BOOST_TEST(general.reducedCellCount() == 0u);
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> uni(-1., 1.);
  int rays = 0, total = 0;
  for (int k = 0; k < 4000; ++k) {
    const Vec3 target{0.5 + 0.6 * uni(rng), 0.6 * uni(rng), 0.6 + 0.7 * uni(rng)};
    Vec3 dir{uni(rng), uni(rng), uni(rng)};
    if (hepcad::surface::normSq(dir) < 1e-3) {
      continue;
    }
    dir = hepcad::surface::normalized(dir);
    const Vec3 origin = target - dir * 2.;
    std::vector<RayHit> a, b;
    general.appendIntersections(origin, dir, 0., 1e30, a);
    reduced.appendIntersections(origin, dir, 0., 1e30, b);
    ++rays;
    BOOST_TEST_REQUIRE(a.size() == b.size());
    for (size_t h = 0; h < a.size(); ++h, ++total) {
      BOOST_TEST(std::abs(a[h].distance - b[h].distance) <= 1e-12 * std::max(1., a[h].distance));
      BOOST_TEST(a[h].outsideTrim == b[h].outsideTrim);
      BOOST_TEST(a[h].onTrimBoundary == b[h].onTrimBoundary);
    }
  }
  std::printf("face: %d rays, %d hits\n", rays, total);
  BOOST_TEST(total > 1000);
}

BOOST_AUTO_TEST_CASE(BernsteinRootsAtTheProductionPrecision)
{
  // the default precision polishes each root to the rounding of the evaluation
  for (const std::vector<double>& roots : {std::vector<double>{1e-7, 0.5}, {0.3, 1. - 1e-7}, {0.123456789}}) {
    const int n = static_cast<int>(roots.size()) + 2;
    std::vector<double> q = fromRoots(roots), p = fromRoots({-2., 3.});
    std::vector<double> all(p.size() + q.size() - 1, 0.);
    for (size_t i = 0; i < p.size(); ++i) {
      for (size_t j = 0; j < q.size(); ++j) {
        all[i + j] += p[i] * q[j];
      }
    }
    const std::vector<double> b = toBernstein(all, n);
    RootSet found;
    int work = 0;
    BOOST_TEST_REQUIRE(bernsteinRoots(b.data(), n, 0., -1e-6, 1. + 1e-6, found, work));
    BOOST_TEST_REQUIRE(found.count == static_cast<int>(roots.size()));
    for (int k = 0; k < found.count; ++k) {
      BOOST_TEST(std::abs(found.x[k] - roots[k]) < 1e-14, "root " << found.x[k] << " expected " << roots[k]);
    }
  }
}

BOOST_AUTO_TEST_CASE(BernsteinRootsRefuseARootTheErrorMayCarryOutOfTheCell)
{
  RootSet found;
  int work = 0;
  for (int n : {1, 3}) {
    std::vector<double> beyond{1. + 1e-6 + 1e-12}, below{-1e-6 - 1e-12};
    for (int k = 1; k < n; ++k) {
      beyond.push_back(-1. - k);
      below.push_back(2. + k);
    }
    // a simple root just beyond hi, with an error that may put it inside the cell: undecided
    const std::vector<double> c = toBernstein(fromRoots(beyond), n);
    BOOST_TEST(!bernsteinRoots(c.data(), n, 1e-4, -1e-6, 1. + 1e-6, found, work), n);
    // with an error that keeps it outside the cell: decided, no root
    BOOST_TEST(bernsteinRoots(c.data(), n, 1e-9, -1e-6, 1. + 1e-6, found, work), n);
    BOOST_TEST(found.count == 0, n);
    // just below lo, within the error of lo but not of the cell: decided, no root
    const std::vector<double> d = toBernstein(fromRoots(below), n);
    BOOST_TEST(bernsteinRoots(d.data(), n, 1e-9, -1e-6, 1. + 1e-6, found, work), n);
    BOOST_TEST(found.count == 0, n);
  }
}

BOOST_AUTO_TEST_CASE(TheEnvironmentSwitchesTheReductionOff)
{
  const char* saved = std::getenv("HEPCAD_DIMENSIONAL_REDUCTION");
  const std::string kept = saved ? saved : "";
  for (const auto& [value, on] : std::vector<std::pair<const char*, bool>>{
         {"0", false}, {"off", false}, {"false", false}, {"no", false}, {"1", true}, {"on", true}}) {
    setenv("HEPCAD_DIMENSIONAL_REDUCTION", value, 1);
    BOOST_TEST(detail::dimensionalReductionFromEnvironment() == on, value);
  }
  unsetenv("HEPCAD_DIMENSIONAL_REDUCTION");
  BOOST_TEST(detail::dimensionalReductionFromEnvironment());
  if (saved) {
    setenv("HEPCAD_DIMENSIONAL_REDUCTION", kept.c_str(), 1);
  }
}

BOOST_AUTO_TEST_CASE(ThinCellsAndFurtherShapesMatchTheTruth)
{
  // thin extrusions and arcs hit 1e-7 and 1e-5 inside their edges by near-parallel and flat rays, an arc of 2.9 rad,
  // a profile across the axis, weights from 0.1 to 10 and a profile of degree 7: every cell is reduced, and no root
  // of the truth is missed where the general solver finds it
  for (const auto& [name, cell] : edgeCases().patches) {
    BOOST_TEST((detectReduction(cell).kind != ReductionKind::None), name);
  }
  for (const auto& [name, cell] : edgeCases().widePatches) {
    BOOST_TEST((detectReduction(cell).kind != ReductionKind::None), name);
  }
  int rays = 0, roots = 0, missed = 0, phantoms = 0, flips = 0, flagged = 0, generalFlagged = 0, fallbacks = 0,
      missedAgainstGeneral = 0, fallbacksBeyondTheLimit = 0;
  for (const Case& c : edgeCases().rays) {
    if (!decidable(c)) {
      continue;
    }
    int f = 0;
    const RayResult general = solveCase(edgeCases(), c, CellSolverKind::Krawczyk);
    const RayResult reduced = solveReducedCase(edgeCases(), c, 0., &f);
    const Score s = score(c.roots, reduced), g = score(c.roots, general);
    if (std::getenv("FF_DEBUG") && (s.missed || s.phantoms || s.flipUndetected || f)) {
      std::printf("  %s %s x=%g missed %d phantoms %d fallbacks %d (general missed %d)\n", c.scenario.c_str(),
                  c.label.c_str(), c.x, s.missed, s.phantoms, f, g.missed);
    }
    ++rays;
    roots += static_cast<int>(c.roots.size());
    missed += s.missed;
    phantoms += s.phantoms;
    flips += s.flipUndetected;
    flagged += s.flagged;
    generalFlagged += g.flagged;
    fallbacks += f;
    // rays within 2e-4 of the lines or of the plane perpendicular to the axis are the general solver's by design
    fallbacksBeyondTheLimit += f > 0 && !((c.scenario == "flat" || c.scenario == "parallel") && c.x <= 2e-4);
    missedAgainstGeneral += missedAgainst(c.roots, general, reduced);
  }
  std::printf("edges: rays %d roots %d missed %d phantoms %d flips %d flagged %d (Krawczyk %d) fallbacks %d\n", rays,
              roots, missed, phantoms, flips, flagged, generalFlagged, fallbacks);
  BOOST_TEST(rays == 836);
  BOOST_TEST(missedAgainstGeneral == 0);
  BOOST_TEST(missed == 0);
  BOOST_TEST(phantoms == 0);
  BOOST_TEST(flips == 0);
  BOOST_TEST(flagged <= generalFlagged);
  BOOST_TEST(fallbacksBeyondTheLimit == 0);
  BOOST_TEST(fallbacks <= rays / 40);
}

namespace
{
/// Rays the general solver answers with more hits than the reduced solve, rays it decides with fewer, and fallbacks.
struct Sweep {
  int rays = 0, lost = 0, extra = 0, fallbacks = 0;
};

template <int O>
void sweepRay(const BezierCellT<O>& cell, const CellReduction& reduction, const RayQuery& ray, Sweep& s)
{
  bool fellBack = false;
  const CellResult general = solveCell(CellSolverKind::Krawczyk, cell, ray);
  const CellResult reduced = solveCellReduced(CellSolverKind::Krawczyk, cell, reduction, ray, {}, &fellBack);
  ++s.rays;
  s.fallbacks += fellBack;
  s.lost += reduced.hitCount < general.hitCount;
  s.extra += general.siteCount == 0 && reduced.hitCount > general.hitCount; // a flagged graze may be a reduced hit
}
} // namespace

BOOST_AUTO_TEST_CASE(ThinExtrusionsKeepHitsJustInsideTheirLineEnds)
{
  // a rational degree-5 profile of about 1.2 cm swept by L, hit 1e-7 and 1e-5 inside either line end by rays 1.5e-4
  // and 1e-3 off the lines, against the general solver: the review's probe
  const double prof[6][2] = {{0, 0}, {0.2, 0.35}, {0.4, -0.3}, {0.6, 0.4}, {0.8, -0.2}, {1.0, 0.1}};
  const double w[6] = {1.0, 0.8, 1.3, 0.7, 1.1, 1.0};
  Sweep all;
  for (double L : {0.2, 0.05, 0.01}) {
    Vec pts[12];
    double ws[12];
    for (int i = 0; i < 2; ++i) {
      for (int j = 0; j < 6; ++j) {
        pts[i * 6 + j] = Vec{prof[j][0], prof[j][1], i ? L : 0.};
        ws[i * 6 + j] = w[j];
      }
    }
    const BezierCell cell = makeCell(1, 5, pts, ws);
    const CellReduction red = detectReduction(cell);
    BOOST_TEST_REQUIRE((red.kind == ReductionKind::Extrusion));
    for (double sine : {1.5e-4, 1e-3}) {
      for (double s : {1e-7, 1e-5, 1. - 1e-5, 1. - 1e-7}) {
        Sweep one;
        for (int a = 0; a < 360; ++a) {
          for (double v : {0.13, 0.37, 0.61, 0.83}) {
            const double phi = a * M_PI / 180.;
            const Vec P = evaluateN(cell, 1, 5, s, v).point;
            const Vec d{sine * std::cos(phi), sine * std::sin(phi), std::sqrt(1. - sine * sine)};
            sweepRay(cell, red, RayQuery{P - d * (0.5 * L), d, 0., 1e9}, one);
          }
        }
        BOOST_TEST(one.lost == 0, "L " << L << " sine " << sine << " s " << s << " lost " << one.lost);
        BOOST_TEST(one.extra == 0, "L " << L << " sine " << sine << " s " << s << " extra " << one.extra);
        all.rays += one.rays;
        all.lost += one.lost;
        all.fallbacks += one.fallbacks;
      }
    }
  }
  std::printf("thin extrusions: rays %d lost %d fallbacks %d\n", all.rays, all.lost, all.fallbacks);
  BOOST_TEST(all.fallbacks <= all.rays / 100);
}

BOOST_AUTO_TEST_CASE(ThinArcsKeepHitsJustInsideTheirEnds)
{
  // a biquadratic revolution over 0.02 and 0.005 rad, hit 1e-7 and 1e-5 inside either arc end by rays 1.5e-4 to 1e-2
  // off the plane perpendicular to the axis, against the general solver
  const double th = M_PI / 3;
  const double er[3] = {1 + 0.3 * std::cos(-th), 1 + 0.6, 1 + 0.3 * std::cos(th)};
  const double ez[3] = {0.5 * std::sin(-th), 0., 0.5 * std::sin(th)}, eb[3] = {1., std::cos(th), 1.};
  Sweep all;
  for (double arc : {0.02, 0.005}) {
    const double half = arc / 2;
    Vec pts[9];
    double ws[9];
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        const double ang = i * half, rr = er[j] * (i == 1 ? 1 / std::cos(half) : 1.);
        pts[i * 3 + j] = Vec{rr * std::cos(ang), rr * std::sin(ang), ez[j]};
        ws[i * 3 + j] = (i == 1 ? std::cos(half) : 1.) * eb[j];
      }
    }
    const BezierCell cell = makeCell(2, 2, pts, ws);
    const CellReduction red = detectReduction(cell);
    BOOST_TEST_REQUIRE((red.kind == ReductionKind::Revolution));
    for (double dz : {1.5e-4, 1e-3, 1e-2}) {
      for (double s : {1e-7, 1e-5, 1. - 1e-5, 1. - 1e-7}) {
        Sweep one;
        for (int a = 0; a < 360; ++a) {
          for (double v : {0.13, 0.37, 0.61, 0.83}) {
            const double phi = a * M_PI / 180.;
            const Vec P = evaluateN(cell, 2, 2, s, v).point;
            const Vec d{std::sqrt(1. - dz * dz) * std::cos(phi), std::sqrt(1. - dz * dz) * std::sin(phi), dz};
            sweepRay(cell, red, RayQuery{P - d * 0.5, d, 0., 1e9}, one);
          }
        }
        BOOST_TEST(one.lost == 0, "arc " << arc << " dz " << dz << " s " << s << " lost " << one.lost);
        BOOST_TEST(one.extra == 0, "arc " << arc << " dz " << dz << " s " << s << " extra " << one.extra);
        all.rays += one.rays;
        all.lost += one.lost;
        all.fallbacks += one.fallbacks;
      }
    }
  }
  std::printf("thin arcs: rays %d lost %d fallbacks %d\n", all.rays, all.lost, all.fallbacks);
  BOOST_TEST(all.fallbacks <= all.rays / 100);
}
