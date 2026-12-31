// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The free-form cell solver's policies against the note's scenarios and their high-precision truth.
#define BOOST_TEST_MODULE FreeFormSolver
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "FreeFormCases.h"
#include "FreeFormFixtures.h"

#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <pthread.h>
#include <random>

using namespace hepcad::freeform;
using namespace hepcad::freeform::testing;

namespace
{
const CaseSet& cases()
{
  static const CaseSet set = loadCases(HEPCAD_FREEFORM_CASES);
  return set;
}

/// The cases of degree 6 and 7 (export_high_degree_cases.py).
const CaseSet& highCases()
{
  static const CaseSet set = loadCases(HEPCAD_FREEFORM_CASES_HIGH);
  return set;
}

/// Totals of one policy over the decidable and the robustness-only rays.
struct Totals {
  int rays = 0, roots = 0, missed = 0, flagged = 0, phantoms = 0, flips = 0, ambiguous = 0;
};

Totals run(CellSolverKind kind, bool decidableOnly, const std::string& scenario = "", double back = 0.,
           const CaseSet& set = cases())
{
  Totals t;
  for (const Case& c : set.rays) {
    if (decidable(c) != decidableOnly || (!scenario.empty() && c.scenario != scenario)) {
      continue;
    }
    const RayResult r = solveCase(set, c, kind, {}, back);
    std::vector<double> roots = c.roots;
    for (double& t : roots) {
      t += back;
    }
    const Score s = score(roots, r);
    if (std::getenv("FF_DEBUG") && (s.missed || s.flagged || s.phantoms || s.flipUndetected)) {
      std::printf("  %s %s x=%g roots", c.scenario.c_str(), c.label.c_str(), c.x);
      for (double t : c.roots) {
        std::printf(" %.15g", t);
      }
      std::printf(" | hits");
      for (const CellHit& h : r.hits) {
        std::printf(" %.15g(%.3g,%.3g)", h.t, h.u, h.v);
      }
      std::printf(" | grazes");
      for (const GrazeSite& g : r.grazes) {
        std::printf(" [%.15g,%.15g]", g.tLow, g.tHigh);
      }
      std::printf(" | work %d\n", r.work);
    }
    ++t.rays;
    t.roots += static_cast<int>(c.roots.size());
    t.missed += s.missed;
    t.flagged += s.flagged;
    t.phantoms += s.phantoms;
    t.flips += s.flipUndetected;
    t.ambiguous += s.ambiguous;
  }
  std::printf("%-12s %-10s %-10s back %-6g rays %4d roots %4d missed %3d flagged %3d phantoms %3d flips %3d ambiguous %3d\n",
              toString(kind), decidableOnly ? "decidable" : "robustness", scenario.empty() ? "all" : scenario.c_str(), back, t.rays, t.roots, t.missed, t.flagged,
              t.phantoms, t.flips, t.ambiguous);
  return t;
}
} // namespace

BOOST_AUTO_TEST_CASE(TheDataHoldsTheNotesScenarios)
{
  BOOST_TEST(cases().rays.size() == 618u);
  BOOST_TEST(cases().patches.size() == 13u);
}

BOOST_AUTO_TEST_CASE(EveryPolicyFindsATransversalHit)
{
  const BezierCell cell = sphereOctant(1., 3., 1.);
  const Vec target = evaluate(cell, 0.4, 0.55).point;
  const Vec dir{-0.48, -0.6, -0.64};
  const RayQuery ray{target - dir * 2., dir, 0., 10.};
  for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping, CellSolverKind::SeededNewton}) {
    const CellResult r = solveCell(kind, cell, ray);
    BOOST_TEST_REQUIRE(r.hitCount == 1, toString(kind));
    BOOST_TEST(std::abs(r.hits[0].t - 2.) < 1e-10, toString(kind));
    BOOST_TEST(std::abs(r.hits[0].u - 0.4) < 1e-9, toString(kind));
    BOOST_TEST(std::abs(r.hits[0].v - 0.55) < 1e-9, toString(kind));
  }
}

BOOST_AUTO_TEST_CASE(HitsOutsideTheRayIntervalAreDropped)
{
  const BezierCell cell = sphereOctant();
  const Vec dir{-0.48, -0.6, -0.64};
  const Vec target = evaluate(cell, 0.4, 0.55).point;
  for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping, CellSolverKind::SeededNewton}) {
    BOOST_TEST(solveCell(kind, cell, {target - dir * 2., dir, 2.5, 10.}).hitCount == 0, toString(kind));
  }
}

BOOST_AUTO_TEST_CASE(KrawczykIsSilentFreeOnTheDecidableCases)
{
  const Totals t = run(CellSolverKind::Krawczyk, true);
  BOOST_TEST(t.missed == 0);
  BOOST_TEST(t.phantoms == 0);
  BOOST_TEST(t.flips == 0);
  run(CellSolverKind::Krawczyk, false);
}

BOOST_AUTO_TEST_CASE(KrawczykProvesRootsOnSeams)
{
  BOOST_TEST(run(CellSolverKind::Krawczyk, true, "seam").flagged == 0);
}

BOOST_AUTO_TEST_CASE(FatClippingIsSilentFreeOnTheDecidableCases)
{
  const Totals t = run(CellSolverKind::Clipping, true);
  BOOST_TEST(t.missed == 0);
  BOOST_TEST(t.flips == 0);
  run(CellSolverKind::Clipping, false);
}

BOOST_AUTO_TEST_CASE(SeededNewtonIsRecordedNotGated)
{
  run(CellSolverKind::SeededNewton, true); // recorded: its misses near tangency are the note's failure mode
  BOOST_TEST(run(CellSolverKind::SeededNewton, true, "random").missed <= 2);
}

BOOST_AUTO_TEST_CASE(SeamRootsAreCountedOnce)
{
  const auto quarters = cylinderQuarters();
  for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping}) {
    RayResult all;
    for (const BezierCell& q : quarters) {
      all.add(solveCell(kind, q, {{0., -3., 0.3}, {0., 1., 0.}, -1e9, 1e9}));
    }
    all.finish(SolverOptions{}.grazeMerge);
    const Crossings crossings = applyGrazeRule(all, 1e-6);
    BOOST_TEST(crossings.hits.size() == 2u, toString(kind));
    BOOST_TEST(!crossings.ambiguous, toString(kind));
  }
}

BOOST_AUTO_TEST_CASE(FarOriginsKeepTheGate)
{
  for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping}) {
    const Totals near = run(kind, true);
    const Totals far = run(kind, true, "", 1e3);
    BOOST_TEST(far.missed == 0, toString(kind));
    BOOST_TEST(far.phantoms == 0, toString(kind));
    BOOST_TEST(far.flips == 0, toString(kind));
    // far away the ray is known only to about eps times its distance, so more near-tangent rays become re-shot
    // grazes; that is recorded, not gated
    BOOST_TEST(far.rays == near.rays, toString(kind));
  }
}

BOOST_AUTO_TEST_CASE(KrawczykProvesRootsOnASplitLine)
{
  // a parabolic trough linear in u; the ray lies in the plane u = 1/2, where the first split falls
  Vec points[6];
  const double weights[6] = {1., 1., 1., 1., 1., 1.};
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 3; ++j) {
      points[i * 3 + j] = {double(i), j / 2., j == 1 ? 2. : 0.};
    }
  }
  const BezierCell trough = makeCell(1, 2, points, weights);
  const CellResult r = solveCell<KrawczykPolicy>(trough, {{0.5, -1., 0.5}, {0., 1., 0.}, -1e9, 1e9});
  BOOST_TEST(r.hitCount == 2);
  BOOST_TEST(r.siteCount == 0);
}

BOOST_AUTO_TEST_CASE(InvalidCellsAreReportedAsGrazes)
{
  Vec points[6];
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 3; ++j) {
      points[i * 3 + j] = {double(i), j / 2., j == 1 ? 2. : 0.};
    }
  }
  const double zero[6] = {1., 0., 1., 1., 1., 1.}, negative[6] = {1., -0.5, 1., 1., -0.5, 1.};
  const Vec curve[3] = {{0., 0., 0.}, {0., 0.5, 2.}, {0., 1., 0.}};
  const double ones[3] = {1., 1., 1.};
  for (const BezierCell& cell : {makeCell(1, 2, points, zero), makeCell(1, 2, points, negative),
                                 makeCell(0, 2, curve, ones)}) {
    BOOST_TEST(!isValid(cell));
    for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping, CellSolverKind::SeededNewton}) {
      const CellResult r = solveCell(kind, cell, {{0.3, -1., 0.5}, {0., 1., 0.}, 0., 10.});
      BOOST_TEST(r.hitCount == 0);
      BOOST_TEST(r.siteCount == 1);
      BOOST_TEST(r.capped);
    }
  }
}

BOOST_AUTO_TEST_CASE(TheHighDegreeDataHoldsDegreesSixAndSeven)
{
  BOOST_TEST(highCases().rays.size() == 616u);
  BOOST_TEST(highCases().widePatches.size() == 13u);
  BOOST_TEST(highCases().patches.empty());
}

BOOST_AUTO_TEST_CASE(DegreesSixAndSevenKeepTheGateNearAndFar)
{
  for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping}) {
    for (double back : {0., 1e3}) {
      const Totals t = run(kind, true, "", back, highCases());
      BOOST_TEST(t.rays > 500, toString(kind) << " back " << back);
      BOOST_TEST(t.missed == 0, toString(kind) << " back " << back);
      BOOST_TEST(t.phantoms == 0, toString(kind) << " back " << back);
      BOOST_TEST(t.flips == 0, toString(kind) << " back " << back);
      for (const char* scenario : {"random", "revolution", "tangent", "pole"}) {
        run(kind, true, scenario, back, highCases());
      }
      run(kind, false, "", back, highCases());
    }
  }
  run(CellSolverKind::SeededNewton, true, "", 0., highCases()); // recorded only
}

BOOST_AUTO_TEST_CASE(KrawczykProvesTheTransversalRootsOfDegreesSixAndSeven)
{
  BOOST_TEST(run(CellSolverKind::Krawczyk, true, "random", 0., highCases()).flagged == 0);
  BOOST_TEST(run(CellSolverKind::Krawczyk, true, "revolution", 0., highCases()).flagged == 0);
}

namespace
{
/// Whether two cell answers are the same in every bit.
bool same(const CellResult& a, const CellResult& b)
{
  bool equal = a.hitCount == b.hitCount && a.siteCount == b.siteCount && a.work == b.work &&
               a.newtonSteps == b.newtonSteps && a.capped == b.capped;
  for (int k = 0; equal && k < a.hitCount; ++k) {
    equal = a.hits[k].t == b.hits[k].t && a.hits[k].u == b.hits[k].u && a.hits[k].v == b.hits[k].v;
  }
  for (int k = 0; equal && k < a.siteCount; ++k) {
    equal = a.sites[k].tLow == b.sites[k].tLow && a.sites[k].tHigh == b.sites[k].tHigh;
  }
  return equal;
}

template <typename Policy, typename Cell>
int differencesToRunTimeDegrees(const Cell& cell, const Case& c, double back)
{
  const RayQuery ray{c.origin - c.direction * back, c.direction, -1e9, 1e9};
  return !same(solveCell<Policy>(cell, ray), detail::solveFixed<Policy, 0, 0>(cell, ray, {}));
}
} // namespace

BOOST_AUTO_TEST_CASE(RunTimeDegreesAnswerAsTheFixedInstances)
{
  // the run-time path is the fixed instances' arithmetic: bit-identical answers, work and Newton steps
  for (const CaseSet* set : {&cases(), &highCases()}) {
    int differences = 0, solves = 0;
    for (const Case& c : set->rays) {
      for (const std::string& name : c.patches) {
        for (double back : {0., 1e3}) {
          const auto wide = set->widePatches.find(name);
          if (wide != set->widePatches.end()) {
            differences += differencesToRunTimeDegrees<KrawczykPolicy>(wide->second, c, back);
            differences += differencesToRunTimeDegrees<ClippingPolicy>(wide->second, c, back);
            differences += differencesToRunTimeDegrees<SeededNewtonPolicy>(wide->second, c, back);
          } else {
            const BezierCell& cell = set->patches.at(name);
            differences += differencesToRunTimeDegrees<KrawczykPolicy>(cell, c, back);
            differences += differencesToRunTimeDegrees<ClippingPolicy>(cell, c, back);
            differences += differencesToRunTimeDegrees<SeededNewtonPolicy>(cell, c, back);
          }
          solves += 3;
        }
      }
    }
    BOOST_TEST(solves > 3000);
    BOOST_TEST(differences == 0);
  }
}

BOOST_AUTO_TEST_CASE(ElevatedSphereOctantsHitTheSphere)
{
  // the octant with its meridian or arc raised to degree 6 or 7 is still the sphere: rational patches of 2 x 6 like
  // the converter's revolution faces, and of 6 x 2, 6 x 6 and 7 x 7
  std::mt19937_64 rng(23);
  std::uniform_real_distribution<double> unit(0.03, 0.97);
  int solves = 0, grazes = 0, controlGrazes = 0;
  for (const auto& [n, m] : {std::pair{2, 6}, std::pair{6, 2}, std::pair{2, 7}, std::pair{7, 2}, std::pair{6, 6},
                             std::pair{7, 7}, std::pair{3, 7}}) {
    const WideBezierCell cell = elevatedSphereOctant(n, m);
    BOOST_TEST_REQUIRE(isValid(cell));
    const BezierCell base = sphereOctant();
    for (int k = 0; k < 200; ++k) {
      const Vec onCell = evaluate(cell, unit(rng), unit(rng)).point;
      BOOST_TEST(std::abs(std::sqrt(hepcad::dot(onCell, onCell)) - 1.) < 1e-13);
      const Vec target = evaluate(base, unit(rng), unit(rng)).point;
      Vec d{unit(rng) - 0.5, unit(rng) - 0.5, -unit(rng)};
      d = d * (1. / std::sqrt(hepcad::dot(d, d)));
      for (double back : {2., 2e3}) {
        const Vec origin = target - d * back;
        // the sphere's crossings that lie in the octant, away from its edges
        const double b = hepcad::dot(origin, d), c = hepcad::dot(origin, origin) - 1.;
        const double root = std::sqrt(b * b - c);
        std::vector<double> truth;
        bool nearEdge = false;
        for (double t : {-b - root, -b + root}) {
          const Vec p = origin + d * t;
          const double low = std::min({p.x, p.y, p.z});
          nearEdge = nearEdge || std::abs(low) < 1e-6;
          if (low > 0.) {
            truth.push_back(t);
          }
        }
        if (nearEdge || root < 1e-3) {
          continue;
        }
        for (CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping}) {
          const CellResult r = solveCell(kind, cell, {origin, d, 0., 1e9});
          const CellResult control = solveCell(kind, base, {origin, d, 0., 1e9});
          ++solves;
          grazes += r.siteCount > 0;
          controlGrazes += control.siteCount > 0;
          if (std::getenv("FF_DEBUG") && (r.siteCount > 0) != (control.siteCount > 0)) {
            std::printf("%dx%d %s back %g: graze %d, degree-2 graze %d\n", n, m, toString(kind), back,
                        r.siteCount > 0, control.siteCount > 0);
          }
          if (r.siteCount > 0 || control.siteCount > 0) {
            continue; // re-shot by containment
          }
          BOOST_TEST_REQUIRE(r.hitCount == int(truth.size()), n << "x" << m << " " << toString(kind));
          BOOST_TEST_REQUIRE(control.hitCount == r.hitCount);
          std::vector<double> hits, controlHits;
          for (int h = 0; h < r.hitCount; ++h) {
            hits.push_back(r.hits[h].t);
            controlHits.push_back(control.hits[h].t);
          }
          std::sort(hits.begin(), hits.end());
          std::sort(controlHits.begin(), controlHits.end());
          for (size_t h = 0; h < hits.size(); ++h) {
            // the closed form loses digits far away, so there the degree-2 octant is the reference
            BOOST_TEST(std::abs(hits[h] - truth[h]) < (back < 10. ? 1e-12 * back : 1e-6), n << "x" << m);
            BOOST_TEST(std::abs(hits[h] - controlHits[h]) < 1e-12 * back, n << "x" << m << " " << toString(kind));
          }
        }
      }
    }
  }
  BOOST_TEST_MESSAGE("elevated octants: " << grazes << " of " << solves << " solves reported a graze, the degree-2 "
                                           "octant on the same rays " << controlGrazes);
  // grazes come from the far rays near the octant's pole, as for the degree-2 octant
  BOOST_TEST(grazes <= controlGrazes + solves / 500);
}

namespace
{
/// Runs \a f on a thread with \a bytes of stack; false when the thread cannot be made.
template <typename F>
bool onSmallStack(size_t bytes, F&& f)
{
  pthread_attr_t attr;
  pthread_attr_init(&attr);
  pthread_attr_setstacksize(&attr, bytes);
  pthread_t thread;
  auto run = [](void* arg) -> void* {
    (*static_cast<F*>(arg))();
    return nullptr;
  };
  const bool made = pthread_create(&thread, &attr, run, &f) == 0;
  pthread_attr_destroy(&attr);
  if (made) {
    pthread_join(thread, nullptr);
  }
  return made;
}
} // namespace

BOOST_AUTO_TEST_CASE(AWideSolveFitsASmallThreadStack)
{
  // a degree 7 x 7 cell on a thread with 160 KB of stack, less than a wide solve once put on the stack; a degree
  // 5 x 5 cell runs there as before
  const WideBezierCell wide = elevatedSphereOctant(7, 7, 2.);
  const BezierCell narrow = sphereOctant(2.);
  const RayQuery ray{{0.8, 0.9, -5.}, {0., 0., 1.}, -1e9, 1e9};
  for (const CellSolverKind kind : {CellSolverKind::Krawczyk, CellSolverKind::Clipping}) {
    const CellResult wideHere = solveCell(kind, wide, ray), narrowHere = solveCell(kind, narrow, ray);
    BOOST_TEST(wideHere.hitCount == 1);
    CellResult wideThere, narrowThere;
    BOOST_REQUIRE(onSmallStack(160 * 1024, [&] {
      wideThere = solveCell(kind, wide, ray);
      narrowThere = solveCell(kind, narrow, ray);
    }));
    BOOST_TEST(same(wideThere, wideHere), toString(kind));
    BOOST_TEST(same(narrowThere, narrowHere), toString(kind));
  }
}
