// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

#ifndef HEPCAD_TGEO_HEPCADTESSELLATED_H
#define HEPCAD_TGEO_HEPCADTESSELLATED_H

#include "TGeoTessellated.h"

#include "hepcad/tgeo/PointClass.h"

#include <atomic>
#include <memory>
#include <string>
#include <vector>

namespace hepcad::mesh
{
struct MeshData;
}

namespace hepcad
{

/// ROOT's TGeoTessellated navigated by the core's mesh kernels. ROOT keeps the vertices and facets; this class keeps
/// the outward normals and the mesh data. CloseShape(), CheckClosure(), FlipFacets() and ResizeCenter() hide ROOT's,
/// which are not virtual: a shape closed through a TGeoTessellated pointer has no mesh data and finds nothing, and
/// a closure check through one flips facets without their normals.
class HEPCadTessellated : public TGeoTessellated
{
 public:
  using Vertex_t = TGeoTessellated::Vertex_t;

  /// A CAD shape cannot be divided: the division inherited from TGeoBBox would fill it with boxes.
  TGeoVolume* Divide(TGeoVolume*, const char*, Int_t, Int_t, Double_t, Double_t) override
  {
    Error("Divide", "the CAD shape %s cannot be divided", GetName());
    return nullptr;
  }
  /// A CAD shape has no runtime form: the one inherited from TGeoBBox would be a box.
  TGeoShape* GetMakeRuntimeShape(TGeoShape*, TGeoMatrix*) const override { return nullptr; }

  HEPCadTessellated() = default;
  /// An empty shape. ROOT's facet count is never given, since ROOT would close the shape itself past this class.
  explicit HEPCadTessellated(const char* name) : TGeoTessellated(name, 0) {}
  /// An empty shape, as written by the converter's macros; the facet count is not passed on to ROOT.
  HEPCadTessellated(const char* name, int /*nfacets*/) : TGeoTessellated(name, 0) {}
  /// A shape over \a vertices, whose facets are added by vertex index.
  HEPCadTessellated(const char* name, const std::vector<Vertex_t>& vertices) : TGeoTessellated(name, vertices) {}
  /// A closed copy of \a other.
  explicit HEPCadTessellated(const TGeoTessellated& other, bool check = false, bool verbose = true);
  /// No shape from a name with closure flags: it would be a closed copy of an empty TGeoTessellated.
  HEPCadTessellated(const char*, int, bool, bool = true) = delete;
  ~HEPCadTessellated() override = default;

  HEPCadTessellated(const HEPCadTessellated&) = delete;
  HEPCadTessellated& operator=(const HEPCadTessellated&) = delete;

  /// ROOT's closing, and its closure check with \a check; then the shells are turned outward and the mesh data built.
  void CloseShape(bool check = true, bool fixFlipped = true, bool verbose = true);
  /// ROOT's closure check, with the normals of the facets it flips flipped too.
  bool CheckClosure(bool fixFlipped = true, bool verbose = true);
  /// Flip all facets and their normals; ROOT's own flips copies of the facets.
  void FlipFacets();
  /// Wind each shell consistently and turn the shells of negative volume outward.
  void OrientOutward();
  /// Resize and center the shape in a box of size \a maxsize.
  void ResizeCenter(double maxsize);

  /// ROOT's reader of the .obj format, closed as this class.
  static HEPCadTessellated* ImportFromObjFormat(const char* objfile, bool check = false, bool verbose = false);

  /// The data the kernels run on, shared with any other front-end of this mesh; null before CloseShape().
  std::shared_ptr<const hepcad::mesh::MeshData> GetMeshData() const { return fMeshData; }
  /// Whether the mesh answers queries. It does not before CloseShape(), nor after one that refused the mesh, such as a
  /// file whose stored normals do not match its facets, nor when it was closed as a plain TGeoTessellated: it then
  /// answers as empty, with one Error. A host can refuse it.
  bool IsUsable() const { return fMeshData != nullptr; }
  /// The acceleration of the mesh data, "embree" or "bvh2"; empty: HEPCAD_MESH_ACCEL decides. Set before CloseShape().
  void SetMeshAccel(const char* name) { fMeshAccel = name == nullptr ? "" : name; }
  /// The crossing pairs the converter counted, which replace the search at CloseShape(); -1 searches. Set before CloseShape().
  void SetKnownCrossingPairs(long pairs) { fKnownCrossingPairs = pairs; }

  /// Fill \a array with \a npoints points on this solid's boundary: every vertex, then deterministic R2 samples on facet interiors.
  Bool_t GetPointsOnSegments(Int_t npoints, Double_t* array) const override;

  Double_t DistFromOutside(const Double_t* point, const Double_t* dir, Int_t iact = 1,
                           Double_t step = TGeoShape::Big(), Double_t* safe = nullptr) const override;
  Double_t DistFromInside(const Double_t* point, const Double_t* dir, Int_t iact = 1, Double_t step = TGeoShape::Big(),
                          Double_t* safe = nullptr) const override;
  Bool_t Contains(const Double_t* point) const override;
  /// Where \a point is: on the boundary if within \a tolerance (cm) of a facet, else inside or outside by parity.
  hepcad::PointClass Classify(const Double_t* point, double tolerance = 1.e-9) const;
  Double_t Safety(const Double_t* point, Bool_t in = kTRUE) const override;

  /// Below this distance (cm) SafetyApprox() is the exact distance; beyond it, it may stop at a box of the BVH.
  static constexpr double kSafetyApproxThreshold = 0.03;
  /// A lower bound of the distance to the nearest facet, cheaper than the exact one: boxes further away than
  /// kSafetyApproxThreshold are not opened. For navigators, which only need a step that is safe.
  Double_t SafetyApprox(const Double_t* point) const;
  /// The distance to the nearest facet, from anywhere, without shortcut or cache.
  Double_t SafetyExact(const Double_t* point) const;
  void ComputeNormal(const Double_t* point, const Double_t* dir, Double_t* norm) const override;

  /// Loops over all facets without the BVH, to check the kernels.
  Double_t DistFromInside_Loop(const Double_t* point, const Double_t* dir) const;
  Double_t DistFromOutside_Loop(const Double_t* point, const Double_t* dir) const;
  bool Contains_Loop(const Double_t* point) const;

  Double_t Capacity() const override;

 private:
  /// A facet to flip: ROOT hands out const references to facets that are not const objects.
  TGeoFacet& MutableFacet(int i) { return const_cast<TGeoFacet&>(GetFacet(i)); }
  /// Vertices 0 and 2 of each facet, which ROOT's flip swaps.
  std::vector<std::pair<int, int>> FlipKeys() const;
  /// Flip the normal of each facet whose vertices 0 and 2 changed since \a before; whether any did.
  bool FollowFlips(const std::vector<std::pair<int, int>>& before);

  /// One Error per shape that ROOT's CloseShape() closed past this class, so that it has no mesh data.
  void ReportNoMeshData() const;
  void BuildMeshData();
  /// Rebuilds the data after a change once closed: a build-time call, never while other threads navigate.
  void RebuildMeshData();
  void CalculateNormals();
  /// Turn the outward normal of a facet that was flipped.
  void FlipNormal(int facet);

  std::vector<Vertex_t> fOutwardNormals;                   // the outward normals, one per facet
  bool fIsClosed = false;                                  //! closed by CloseShape()
  std::shared_ptr<const hepcad::mesh::MeshData> fMeshData; //! the shared data the core kernels answer from
  std::string fMeshAccel;                                  //! the acceleration asked for, empty for the environment
  long fKnownCrossingPairs = -1;     //! the converter's count of crossing pairs, -1 to search at CloseShape()
  unsigned long long fSafetyKey = 0; //! the key of the inside-safety cache, new at every CloseShape(), 0 before
  mutable std::atomic<bool> fReportedNoMeshData{false}; //! ReportNoMeshData() has printed its Error

  ClassDefOverride(HEPCadTessellated, 2) // tessellated shape navigated by the mesh kernels
};

} // namespace hepcad

#endif
