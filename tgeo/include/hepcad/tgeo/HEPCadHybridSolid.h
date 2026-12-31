// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A TGeo shape over hybrid data: the exact solid's answers, with the mesh choosing the patches.
#ifndef HEPCAD_TGEO_HEPCADHYBRIDSOLID_H
#define HEPCAD_TGEO_HEPCADHYBRIDSOLID_H

#include "hepcad/hybrid/HybridSolid.h"

#include "TBuffer.h"
#include "TBuffer3D.h"
#include "TBuffer3DTypes.h"
#include "TError.h"
#include "TGeoBBox.h"

#include <cstdlib>
#include <memory>

namespace hepcad
{

/// Navigation as HEPCadSurfaceSolid on the same exact data; the safety is the hybrid lower bound. Not streamed: it
/// lives in a navigation run, so it has no dictionary and its class is TGeoBBox's to ROOT I/O, which is why writing it
/// aborts instead of storing a box.
class HEPCadHybridSolid : public TGeoBBox
{
 public:
  /// A CAD shape cannot be divided: the division inherited from TGeoBBox would fill it with boxes.
  TGeoVolume* Divide(TGeoVolume*, const char*, Int_t, Int_t, Double_t, Double_t) override
  {
    Error("Divide", "the CAD shape %s cannot be divided", GetName());
    return nullptr;
  }
  /// A CAD shape has no runtime form: the one inherited from TGeoBBox would be a box.
  TGeoShape* GetMakeRuntimeShape(TGeoShape*, TGeoMatrix*) const override { return nullptr; }

  HEPCadHybridSolid(const char* name, std::shared_ptr<const hybrid::HybridData> data)
    : TGeoBBox(name, 0., 0., 0.), mData(std::move(data))
  {
    ComputeBBox();
  }

  const hybrid::HybridData& GetHybridData() const { return *mData; }
  std::shared_ptr<const hybrid::HybridData> GetHybridDataPtr() const { return mData; }

  /// The exact solid's box, so that both shapes sit in the same voxels.
  void ComputeBBox() override
  {
    double half[3];
    surface::computeBounds(*mData->exact, fOrigin, half);
    fDX = half[0];
    fDY = half[1];
    fDZ = half[2];
  }

  Bool_t Contains(const Double_t* point) const override { return classify(*mData, point) != PointClass::Outside; }

  Double_t DistFromOutside(const Double_t* point, const Double_t* dir, Int_t iact = 1, Double_t step = TGeoShape::Big(),
                           Double_t* safe = nullptr) const override
  {
    if (iact < 3 && safe != nullptr) {
      *safe = Safety(point, kFALSE);
      if (iact == 0 || (iact == 1 && step < *safe)) {
        return TGeoShape::Big();
      }
    }
    return distanceToIn(*mData, point, dir, step);
  }

  Double_t DistFromInside(const Double_t* point, const Double_t* dir, Int_t iact = 1, Double_t step = TGeoShape::Big(),
                          Double_t* safe = nullptr) const override
  {
    if (iact < 3 && safe != nullptr) {
      *safe = Safety(point, kTRUE);
      if (iact == 0 || (iact == 1 && step < *safe)) {
        return TGeoShape::Big();
      }
    }
    return distanceToOut(*mData, point, dir, step);
  }

  /// A lower bound of the distance to the surface: the mesh distance less epsilon.
  Double_t Safety(const Double_t* point, Bool_t = kTRUE) const override { return safety(*mData, point, false); }

  /// The exact solid's normal.
  void ComputeNormal(const Double_t* point, const Double_t* dir, Double_t* norm) const override
  {
    surface::normal(*mData->exact, point, dir, norm, false);
  }

  Double_t Capacity() const override { return surface::capacity(*mData->exact); }

  /// \name Drawing from the hybrid's own triangles, which are closed and finer than the exact solid's display mesh.
  /// @{
  void GetMeshNumbers(Int_t& nvert, Int_t& nsegs, Int_t& npols) const override
  {
    nvert = GetNmeshVertices();
    npols = static_cast<Int_t>(mData->triangles.size());
    nsegs = 3 * npols;
  }
  Int_t GetNmeshVertices() const override { return static_cast<Int_t>(mData->vertices.size()); }
  void SetPoints(Double_t* points) const override { fillPoints(points); }
  void SetPoints(Float_t* points) const override { fillPoints(points); }
  void SetSegsAndPols(TBuffer3D& buff) const override
  {
    const Int_t color = GetBasicColor();
    Int_t segment = 0;
    Int_t segmentData = 0;
    Int_t polygonData = 0;
    for (const auto& triangle : mData->triangles) {
      buff.fPols[polygonData++] = color;
      buff.fPols[polygonData++] = 3;
      for (int edge = 0; edge < 3; ++edge) {
        buff.fSegs[segmentData++] = color;
        buff.fSegs[segmentData++] = triangle[edge];
        buff.fSegs[segmentData++] = triangle[(edge + 1) % 3];
        buff.fPols[polygonData + 2 - edge] = segment++;
      }
      polygonData += 3;
    }
  }
  TBuffer3D* MakeBuffer3D() const override
  {
    Int_t nvert = 0, nsegs = 0, npols = 0;
    GetMeshNumbers(nvert, nsegs, npols);
    auto* buff = new TBuffer3D(TBuffer3DTypes::kGeneric, nvert, 3 * nvert, nsegs, 3 * nsegs, npols, 6 * npols);
    SetPoints(buff->fPnts);
    SetSegsAndPols(*buff);
    return buff;
  }
  const TBuffer3D& GetBuffer3D(Int_t reqSections, Bool_t localFrame) const override
  {
    static thread_local TBuffer3D buffer(TBuffer3DTypes::kGeneric);
    FillBuffer3D(buffer, reqSections, localFrame);
    Int_t nvert = 0, nsegs = 0, npols = 0;
    GetMeshNumbers(nvert, nsegs, npols);
    if ((reqSections & TBuffer3D::kRawSizes) && buffer.SetRawSizes(nvert, 3 * nvert, nsegs, 3 * nsegs, npols, 6 * npols)) {
      buffer.SetSectionsValid(TBuffer3D::kRawSizes);
    }
    if ((reqSections & TBuffer3D::kRaw) && buffer.SectionsValid(TBuffer3D::kRawSizes)) {
      SetPoints(buffer.fPnts);
      if (!buffer.fLocalFrame) {
        TransformPoints(buffer.fPnts, buffer.NbPnts());
      }
      SetSegsAndPols(buffer);
      buffer.SetSectionsValid(TBuffer3D::kRaw);
    }
    return buffer;
  }
  /// @}

  /// Writing is fatal, naming the solid, since ROOT would store it as a TGeoBBox; a file never holds one to read.
  /// It aborts rather than throws: ROOT has already listed the key being written, and unwinding leaves the file
  /// with a dangling key that crashes when it is closed.
  void Streamer(TBuffer& buffer) override
  {
    if (buffer.IsWriting()) {
      ::Fatal("HEPCadHybridSolid::Streamer",
              "the hybrid solid '%s' cannot be written to a ROOT file: it has no dictionary, so ROOT would store it "
              "as a TGeoBBox; build the geometry with solid=\"exact\" to write it",
              GetName());
      std::abort(); // in case gErrorAbortLevel lets Fatal return
    }
    TGeoBBox::Streamer(buffer);
  }

 private:
  template <typename Real>
  void fillPoints(Real* points) const
  {
    size_t index = 0;
    for (const auto& vertex : mData->vertices) {
      points[index++] = static_cast<Real>(vertex.xCoord);
      points[index++] = static_cast<Real>(vertex.yCoord);
      points[index++] = static_cast<Real>(vertex.zCoord);
    }
  }

  std::shared_ptr<const hybrid::HybridData> mData;
};

} // namespace hepcad

#endif
