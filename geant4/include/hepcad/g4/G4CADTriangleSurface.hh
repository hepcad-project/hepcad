// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Triangles of a CAD solid in Geant4 units: its polyhedron, its area and area-weighted points on it.

#ifndef HEPCAD_G4_G4CADTRIANGLESURFACE_HH
#define HEPCAD_G4_G4CADTRIANGLESURFACE_HH

#include "G4Polyhedron.hh"
#include "G4ThreeVector.hh"

#include <array>
#include <vector>

namespace hepcad
{

class G4CADTriangleSurface
{
 public:
  /// Triangles over \a vertices, each with a \a tags entry (its patch, or -1); triangles of zero area are dropped.
  G4CADTriangleSurface(std::vector<G4ThreeVector> vertices, const std::vector<std::array<int, 3>>& triangles,
                       const std::vector<int>& tags);

  G4double Area() const { return fCumulativeArea.empty() ? 0. : fCumulativeArea.back(); }
  size_t TriangleCount() const { return fTriangles.size(); }
  const std::array<int, 3>& Triangle(size_t index) const { return fTriangles[index]; }
  const G4ThreeVector& Vertex(int index) const { return fVertices[static_cast<size_t>(index)]; }
  int Tag(size_t index) const { return fTags[index]; }

  /// Reverse the winding of every triangle whose tag has \a flip set.
  void FlipTags(const std::vector<char>& flip);

  /// A triangle drawn with probability proportional to its area, with G4QuickRand.
  size_t SampleTriangle() const;
  /// A point uniform over triangle \a index, with G4QuickRand.
  G4ThreeVector SamplePointOn(size_t index) const;

  /// The triangles as a polyhedron, vertices welded; edges inside a patch or between coplanar triangles are hidden.
  G4Polyhedron* CreatePolyhedron() const;

 private:
  /// A triangle polyhedron with its edge neighbours set directly; open edges stay open without a warning.
  class G4CADPolyhedron : public G4Polyhedron
  {
   public:
    G4CADPolyhedron(const std::vector<G4ThreeVector>& vertices, const std::vector<std::array<int, 3>>& facets,
                    const std::vector<int>& tags);
  };

  std::vector<G4ThreeVector> fVertices;
  std::vector<std::array<int, 3>> fTriangles;
  std::vector<int> fTags;
  std::vector<G4double> fCumulativeArea; ///< running sum of triangle areas, for sampling
};

} // namespace hepcad

#endif
