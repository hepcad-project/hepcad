// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Checks a solid against a reference solid of the same body on the queries Geant4 navigation relies on.

#ifndef HEPCAD_TGEO_TEST_CONTRACTCHECK_H
#define HEPCAD_TGEO_TEST_CONTRACTCHECK_H

#include "G4VSolid.hh"
#include "G4ThreeVector.hh"

#include <cmath>
#include <iosfwd>
#include <ostream>
#include <random>

namespace hepcad::test
{

/// Tolerances in mm. The ray tolerance covers the kernels' own intersection clustering (1e-7 cm).
struct ContractTolerances {
  double ray = 1.e-6;       ///< agreement of ray distances
  double onSurface = 1.e-6; ///< largest distance a solid may report towards the side it is already on
  double normal = 1.e-6;    ///< 1 - cos of the angle between the two normals
  double minChord = 1.e-3;  ///< chords shorter than this are corner grazes and are not followed
};

/// How often each rule was broken, out of how many trials.
struct ContractReport {
  long points = 0;
  long surfacePoints = 0;
  long insideMismatch = 0;        ///< Inside() differs from the reference away from the surface
  long distanceToInMismatch = 0;  ///< DistanceToIn(p, v) from outside differs
  long distanceToOutMismatch = 0; ///< DistanceToOut(p, v) from inside differs
  long safetyNegative = 0;        ///< an isotropic safety below zero
  long safetyOverestimate = 0;    ///< an isotropic safety above a ray distance from the same point
  long entryNotSurface = 0;       ///< Inside() at an entry point is not kSurface
  long entryNotZero = 0;          ///< DistanceToIn at an entry point, moving in, is not about zero
  long chordMismatch = 0;         ///< DistanceToOut at an entry point, moving in, differs
  long entryBackwardMismatch = 0; ///< DistanceToIn at an entry point, moving away, differs
  long normalMismatch = 0;        ///< SurfaceNormal at an entry point differs
  long exitNotSurface = 0;        ///< Inside() at an exit point is not kSurface
  long exitNotZero = 0;           ///< DistanceToOut at an exit point, moving out, is not about zero
  long reentryMismatch = 0;       ///< DistanceToIn at an exit point, moving out, differs
  long exitBackwardMismatch = 0;  ///< DistanceToOut at an exit point, moving back in, differs

  long failures() const
  {
    return insideMismatch + distanceToInMismatch + distanceToOutMismatch + safetyNegative + safetyOverestimate +
           entryNotSurface + entryNotZero + chordMismatch + entryBackwardMismatch + normalMismatch + exitNotSurface +
           exitNotZero + reentryMismatch + exitBackwardMismatch;
  }
};

inline std::ostream& operator<<(std::ostream& os, const ContractReport& r)
{
  os << "points " << r.points << ", surface points " << r.surfacePoints << "; failures: inside " << r.insideMismatch
     << ", toIn " << r.distanceToInMismatch << ", toOut " << r.distanceToOutMismatch << ", safety<0 "
     << r.safetyNegative << ", safety>ray " << r.safetyOverestimate << ", entry!surface " << r.entryNotSurface
     << ", entry!0 " << r.entryNotZero << ", chord " << r.chordMismatch << ", entryBack " << r.entryBackwardMismatch
     << ", normal " << r.normalMismatch << ", exit!surface " << r.exitNotSurface << ", exit!0 " << r.exitNotZero
     << ", reentry " << r.reentryMismatch << ", exitBack " << r.exitBackwardMismatch;
  return os;
}

inline bool sameDistance(double a, double b, double tolerance)
{
  if (a == kInfinity || b == kInfinity) {
    return a == b;
  }
  return std::abs(a - b) <= tolerance;
}

/// Compare \a solid with \a reference on \a trials random points in a cube of half side \a extent (mm) and random directions.
inline ContractReport checkContract(const G4VSolid& solid, const G4VSolid& reference, double extent, long trials,
                                    const ContractTolerances& tol = {}, unsigned long seed = 12345)
{
  std::mt19937_64 engine(seed);
  std::uniform_real_distribution<double> coordinate(-extent, extent);
  std::normal_distribution<double> gauss(0., 1.);
  ContractReport report;

  for (long trial = 0; trial < trials; ++trial) {
    const G4ThreeVector p(coordinate(engine), coordinate(engine), coordinate(engine));
    const G4ThreeVector v = G4ThreeVector(gauss(engine), gauss(engine), gauss(engine)).unit();
    const EInside where = reference.Inside(p);
    if (where == kSurface) {
      continue;
    }
    ++report.points;
    report.insideMismatch += solid.Inside(p) != where;

    if (where == kInside) {
      const double expected = reference.DistanceToOut(p, v);
      report.distanceToOutMismatch += !sameDistance(solid.DistanceToOut(p, v), expected, tol.ray);
      const double safety = solid.DistanceToOut(p);
      report.safetyNegative += safety < 0.;
      report.safetyOverestimate += safety > expected + tol.ray;
      continue;
    }

    const double toEntry = reference.DistanceToIn(p, v);
    report.distanceToInMismatch += !sameDistance(solid.DistanceToIn(p, v), toEntry, tol.ray);
    const double safety = solid.DistanceToIn(p);
    report.safetyNegative += safety < 0.;
    report.safetyOverestimate += toEntry != kInfinity && safety > toEntry + tol.ray;
    if (toEntry == kInfinity) {
      continue;
    }

    // Follow the ray onto the surface and through the solid.
    const G4ThreeVector entry = p + toEntry * v;
    const double chord = reference.DistanceToOut(entry, v);
    if (chord < tol.minChord) {
      continue;
    }
    ++report.surfacePoints;
    report.entryNotSurface += solid.Inside(entry) != kSurface;
    report.entryNotZero += solid.DistanceToIn(entry, v) > tol.onSurface;
    report.chordMismatch += !sameDistance(solid.DistanceToOut(entry, v), chord, tol.ray);
    report.entryBackwardMismatch += !sameDistance(solid.DistanceToIn(entry, -v), reference.DistanceToIn(entry, -v), tol.ray);
    report.normalMismatch += solid.SurfaceNormal(entry).dot(reference.SurfaceNormal(entry)) < 1. - tol.normal;

    const G4ThreeVector exit = entry + chord * v;
    report.exitNotSurface += solid.Inside(exit) != kSurface;
    report.exitNotZero += solid.DistanceToOut(exit, v) > tol.onSurface;
    report.reentryMismatch += !sameDistance(solid.DistanceToIn(exit, v), reference.DistanceToIn(exit, v), tol.ray);
    report.exitBackwardMismatch += !sameDistance(solid.DistanceToOut(exit, -v), reference.DistanceToOut(exit, -v), tol.ray);
  }
  return report;
}

/// Exits from inside points where DistanceToOut(p, v, true) claims a valid normal, returns a normal other than the
/// reference solid's SurfaceNormal at the exit point, or where the solid's own SurfaceNormal there is not that normal.
inline long exitNormalMismatches(const G4VSolid& solid, const G4VSolid& reference, double extent, int trials,
                                 const ContractTolerances& tol = {}, unsigned seed = 11)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  long mismatches = 0;
  for (int i = 0; i < trials; ++i) {
    const G4ThreeVector p(extent * unit(engine), extent * unit(engine), extent * unit(engine));
    const G4ThreeVector v = G4ThreeVector(unit(engine), unit(engine), unit(engine)).unit();
    if (reference.Inside(p) != kInside) {
      continue;
    }
    G4bool valid = true;
    G4ThreeVector n;
    const double d = solid.DistanceToOut(p, v, true, &valid, &n);
    const G4ThreeVector exit = p + d * v;
    mismatches += valid || n.dot(reference.SurfaceNormal(exit)) < 1. - tol.normal || solid.SurfaceNormal(exit) != n;
  }
  return mismatches;
}

/// Answers of a solid with the face x = \a face (mm) at its surface: distances there that are not exactly 0, and
/// leaving rays given a finite DistanceToIn.
struct ZeroStepReport {
  long outNonZero = 0, inNonZero = 0, leavingFinite = 0;
  long failures() const { return outNonZero + inNonZero + leavingFinite; }
};

inline ZeroStepReport zeroStepResidues(const G4VSolid& solid, double face, double halfY, double halfZ, int trials = 2000,
                                       unsigned seed = 11)
{
  std::mt19937 engine(seed);
  std::uniform_real_distribution<double> unit(-1., 1.);
  ZeroStepReport report;
  for (int i = 0; i < trials; ++i) {
    // a point of the face at coordinates that do not round to a whole data unit
    const G4ThreeVector p(face, 0.95 * halfY * unit(engine), 0.95 * halfZ * unit(engine));
    const G4ThreeVector v = G4ThreeVector(std::abs(unit(engine)) + 0.1, unit(engine), unit(engine)).unit();
    report.outNonZero += solid.DistanceToOut(p, v) != 0.;
    report.inNonZero += solid.DistanceToIn(p, -v) != 0.;
    report.leavingFinite += solid.DistanceToIn(p, v) != kInfinity;
  }
  return report;
}

} // namespace hepcad::test

#endif
