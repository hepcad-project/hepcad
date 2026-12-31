// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0
/// \author Sandro Wenzel <sandro.wenzel@cern.ch>
/// \since 2026-08

#ifndef HEPCAD_TGEO_HEPCADASSEMBLY_H
#define HEPCAD_TGEO_HEPCADASSEMBLY_H

#include "TGeoShapeAssembly.h"

class TGeoVolumeAssembly;

namespace hepcad
{

/// A BVH-accelerated drop-in for ROOT's `TGeoShapeAssembly`: a BVH over the daughter boxes answers Contains, DistFromOutside and Safety.
/// Install it with MakeBVHAssembly(volume) after `TGeoManager::CloseGeometry()`, or construct it on the volume and call `SetShape`.
/// Each query has a `_Loop` twin over all daughters in index order; the lowest-indexed daughter wins ties, as in ROOT.
/// Unlike ROOT, DistFromOutside also answers from outside the bounding box of a voxelized assembly.
class HEPCadAssembly : public TGeoShapeAssembly
{
 public:
  HEPCadAssembly();
  /// Build over the daughters \a volume has *now*; later daughters trigger a lazy rebuild.
  explicit HEPCadAssembly(TGeoVolumeAssembly* volume);
  ~HEPCadAssembly() override;

  HEPCadAssembly(const HEPCadAssembly&) = delete;
  HEPCadAssembly& operator=(const HEPCadAssembly&) = delete;

  /// (Re)build the acceleration structure from the volume's current daughter list.
  void BuildBVH();
  /// Number of daughter placements the current BVH covers, -1 if it was never built.
  int GetNbuilt() const { return fNbuilt; }
  /// Bytes held by the BVH nodes and the primitive-index permutation.
  size_t GetBVHMemory() const;

  // ---- the accelerated part of the TGeoShapeAssembly contract ----------------------------
  Bool_t Contains(const Double_t* point) const override;
  Double_t DistFromOutside(const Double_t* point, const Double_t* dir, Int_t iact = 1,
                           Double_t step = TGeoShape::Big(), Double_t* safe = nullptr) const override;
  Double_t Safety(const Double_t* point, Bool_t in = kTRUE) const override;

  // ---- the reference twins: same answer, all daughters, index order ----------------------
  Bool_t Contains_Loop(const Double_t* point) const;
  Double_t DistFromOutside_Loop(const Double_t* point, const Double_t* dir,
                                Double_t step = TGeoShape::Big()) const;
  Double_t Safety_Loop(const Double_t* point, Bool_t in = kTRUE) const;

  /// Replace \a volume's shape by a HEPCadAssembly and return it.
  static HEPCadAssembly* MakeBVHAssembly(TGeoVolumeAssembly* volume);

 private:
  /// Rebuild if the daughter count changed since the last build; not thread-safe while the geometry is being assembled.
  void EnsureBuilt() const;

  void* fBVH = nullptr; //! bvh::v2::Bvh over the daughter placement boxes
  int fNbuilt = -1;     //! daughter count the BVH was built for; -1 = never built
  int fTreeDepth = 0;   //! node levels of the BVH, which size the traversal stacks

  ClassDefOverride(HEPCadAssembly, 1) // BVH-accelerated assembly shape
};

} // namespace hepcad

#endif
