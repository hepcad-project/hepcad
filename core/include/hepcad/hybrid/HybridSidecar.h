// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid sidecar, hybrid_<part>.bin: the mesh, its patch ids and epsilons made at conversion, loaded unsampled.
#ifndef HEPCAD_HYBRID_HYBRIDSIDECAR_H
#define HEPCAD_HYBRID_HYBRIDSIDECAR_H

#include "hepcad/hybrid/HybridSolid.h"
#include "hepcad/hybrid/Sha256.h"

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace hepcad::hybrid
{

/// Version 3, every value little endian whatever the host: magic, uint32 version, uint32 kernel version, float64
/// trim band factor, float64 largest boundary tolerance of the surfaces (cm), the 32-byte SHA-256 of the
/// surfaces_*.bin it was made for, int64 crossing pairs left after repair (-1: not looked for), uint32 patch count,
/// per patch float64 epsilon, deflection, mesh-to-patch and patch-to-mesh deviation (cm), int64 samples and uint8
/// status (covered, widened, fallback), uint32 vertex count, float64 xyz per vertex (cm), uint32 triangle count,
/// int32 three corners and a patch per triangle, and last the SHA-256 of every byte before it.
/// Version 4, for a solid with free-form faces, inserts before the digest the cover of those faces: uint32 cell count
/// per patch (0 for a face that is not free-form), float64 epsilon per triangle, uint32 cell offsets per triangle and
/// one past, uint32 cell count and the cells, uint32 cell box count and per box int32 patch, uint32 cell and float64
/// lower and upper corner (cm). A solid without them stays version 3. Every sidecar carries kHybridKernelVersion.
/// Versions 5 and 6 are versions 3 and 4 with the preference of a part that prefers the exact solid inserted before the
/// digest: uint8 preference (1 exact), uint8 free-form, float64 threshold, int64 queries, exact candidates, hybrid
/// candidates and hybrid leaves (-1 not counted). A part that prefers the hybrid keeps version 3 or 4 unchanged, since
/// a sidecar without a preference prefers the hybrid.
inline constexpr char kSidecarMagic[8] = {'H', 'C', 'A', 'D', 'H', 'Y', 'B', 'R'};
inline constexpr uint32_t kSidecarVersion = 3;
inline constexpr uint32_t kSidecarFreeFormVersion = 4;
inline constexpr uint32_t kSidecarPreferenceVersion = 5;
inline constexpr uint32_t kSidecarFreeFormPreferenceVersion = 6;
/// The converter's per-face mesh, hybridmesh_*.bin; see write_hybrid_mesh_bin in converter/hepcad/convert.py.
inline constexpr char kConverterMeshMagic[8] = {'H', 'C', 'A', 'D', 'H', 'M', 'S', 'H'};
inline constexpr uint32_t kConverterMeshVersion = 1;

/// SHA-256 of a file as 64 lower-case hexadecimal digits, empty if it cannot be read.
inline std::string sha256Hex(const std::string& path)
{
  return sha::sha256OfFile(path);
}

namespace detail
{
inline std::string toHex(const unsigned char* bytes, size_t count)
{
  std::string text;
  char digits[3];
  for (size_t k = 0; k < count; ++k) {
    std::snprintf(digits, sizeof(digits), "%02x", bytes[k]);
    text += digits;
  }
  return text;
}

inline bool fromHex(const std::string& text, unsigned char* bytes, size_t count)
{
  if (text.size() != 2 * count) {
    return false;
  }
  for (size_t k = 0; k < count; ++k) {
    unsigned value = 0;
    if (std::sscanf(text.c_str() + 2 * k, "%2x", &value) != 1) {
      return false;
    }
    bytes[k] = static_cast<unsigned char>(value);
  }
  return true;
}

/// Appends little-endian values to a byte buffer.
struct Writer {
  std::string bytes;
  void raw(const void* data, size_t count) { bytes.append(static_cast<const char*>(data), count); }
  void u64(uint64_t value)
  {
    for (int k = 0; k < 8; ++k) {
      bytes.push_back(static_cast<char>((value >> (8 * k)) & 0xff));
    }
  }
  void u32(uint32_t value)
  {
    for (int k = 0; k < 4; ++k) {
      bytes.push_back(static_cast<char>((value >> (8 * k)) & 0xff));
    }
  }
  void u8(uint8_t value) { bytes.push_back(static_cast<char>(value)); }
  void f64(double value) { u64(std::bit_cast<uint64_t>(value)); }
  void i64(int64_t value) { u64(static_cast<uint64_t>(value)); }
  void i32(int32_t value) { u32(static_cast<uint32_t>(value)); }
};

/// Reads little-endian values from a byte buffer; any read past the end, or a count that the remaining bytes
/// cannot hold, leaves it failed and returns zeros.
struct Reader {
  const std::string& bytes;
  size_t at = 0;
  size_t end = 0;
  bool ok = true;
  Reader(const std::string& buffer, size_t limit) : bytes(buffer), end(limit) {}
  bool take(size_t count)
  {
    ok = ok && count <= end - at;
    return ok;
  }
  uint64_t u64()
  {
    if (!take(8)) {
      return 0;
    }
    uint64_t value = 0;
    for (int k = 0; k < 8; ++k) {
      value |= uint64_t(static_cast<unsigned char>(bytes[at + k])) << (8 * k);
    }
    at += 8;
    return value;
  }
  uint32_t u32()
  {
    if (!take(4)) {
      return 0;
    }
    uint32_t value = 0;
    for (int k = 0; k < 4; ++k) {
      value |= uint32_t(static_cast<unsigned char>(bytes[at + k])) << (8 * k);
    }
    at += 4;
    return value;
  }
  uint8_t u8()
  {
    if (!take(1)) {
      return 0;
    }
    return static_cast<uint8_t>(bytes[at++]);
  }
  double f64() { return std::bit_cast<double>(u64()); }
  int64_t i64() { return static_cast<int64_t>(u64()); }
  int32_t i32() { return static_cast<int32_t>(u32()); }
  /// Whether \a count records of \a size bytes fit in what is left.
  bool fits(uint64_t count, uint64_t size)
  {
    ok = ok && size > 0 && count <= (end - at) / size;
    return ok;
  }
  void raw(void* data, size_t count)
  {
    if (take(count)) {
      std::memcpy(data, bytes.data() + at, count);
      at += count;
    }
  }
};

inline bool readFile(const std::string& path, std::string& bytes)
{
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    return false;
  }
  bytes.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  return true;
}

inline std::array<unsigned char, 32> digestOf(const std::string& bytes, size_t count)
{
  sha::Sha256 hash;
  hash.update(reinterpret_cast<const unsigned char*>(bytes.data()), count);
  return hash.bytes();
}

/// The largest boundary tolerance of the exact surfaces: the trim band epsilon was measured under.
inline double boundaryToleranceOf(const hs::SurfaceData& exact)
{
  double tolerance = 0.;
  for (const auto& surface : exact.surfaces) {
    tolerance = std::max(tolerance, surface->boundaryTolerance());
  }
  return tolerance;
}

/// Warn once per process about a sidecar that is not used.
inline void warnSidecar(const std::string& message)
{
  static std::atomic<bool> warned{false};
  if (!warned.exchange(true)) {
    std::fprintf(stderr, "Warning: hybrid solid: %s; the exact solid is used (further warnings suppressed)\n",
                 message.c_str());
  }
}
} // namespace detail

/// Write \a h as hybrid_<part>.bin, bound to the surfaces file whose SHA-256 is \a surfacesSha256, with \a preference
/// when it prefers the exact solid.
inline bool writeHybridSidecar(const std::string& path, const HybridData& h, const std::string& surfacesSha256,
                               const HybridPreference* preference = nullptr)
{
  unsigned char digest[32];
  if (!detail::fromHex(surfacesSha256, digest, sizeof(digest))) {
    return false;
  }
  const bool withPreference = preference != nullptr && preference->preferExact;
  detail::Writer out;
  out.raw(kSidecarMagic, sizeof(kSidecarMagic));
  out.u32(h.hasFreeFormCover() ? (withPreference ? kSidecarFreeFormPreferenceVersion : kSidecarFreeFormVersion)
                               : (withPreference ? kSidecarPreferenceVersion : kSidecarVersion));
  out.u32(kHybridKernelVersion);
  out.f64(kTrimBandFactor);
  out.f64(detail::boundaryToleranceOf(*h.exact));
  out.raw(digest, sizeof(digest));
  out.i64(h.crossingsLeft);
  const size_t patchCount = h.patchEpsilon.size();
  out.u32(uint32_t(patchCount));
  for (size_t p = 0; p < patchCount; ++p) {
    out.f64(h.patchEpsilon[p]);
    out.f64(p < h.patchDeflection.size() ? h.patchDeflection[p] : 0.);
    out.f64(h.meshToPatch[p]);
    out.f64(h.patchToMesh[p]);
    out.i64(h.patchSamples[p]);
    out.u8(uint8_t(p < h.patchStatus.size() ? h.patchStatus[p] : PatchStatus::Covered));
  }
  out.u32(uint32_t(h.vertices.size()));
  for (const auto& v : h.vertices) {
    out.f64(v.xCoord);
    out.f64(v.yCoord);
    out.f64(v.zCoord);
  }
  out.u32(uint32_t(h.triangles.size()));
  for (size_t t = 0; t < h.triangles.size(); ++t) {
    for (int corner : h.triangles[t]) {
      out.i32(corner);
    }
    out.i32(h.trianglePatch[t]);
  }
  if (h.hasFreeFormCover()) {
    for (size_t p = 0; p < patchCount; ++p) {
      out.u32(h.freeForm[p] != nullptr ? uint32_t(h.freeForm[p]->cellCount()) : 0u);
    }
    for (double epsilon : h.triangleEpsilon) {
      out.f64(epsilon);
    }
    for (uint32_t offset : h.triangleCellOffset) {
      out.u32(offset);
    }
    out.u32(uint32_t(h.triangleCells.size()));
    for (uint32_t cell : h.triangleCells) {
      out.u32(cell);
    }
    out.u32(uint32_t(h.cellBoxes.size()));
    for (const CellBox& box : h.cellBoxes) {
      out.i32(box.patch);
      out.u32(box.cell);
      for (const hs::Vec3& corner : {box.lower, box.upper}) {
        out.f64(corner.xCoord);
        out.f64(corner.yCoord);
        out.f64(corner.zCoord);
      }
    }
  }
  if (withPreference) {
    out.u8(1);
    out.u8(preference->freeForm ? 1 : 0);
    out.f64(preference->threshold);
    out.i64(preference->queries);
    out.i64(preference->exactCandidates);
    out.i64(preference->hybridCandidates);
    out.i64(preference->hybridLeaves);
  }
  const auto checksum = detail::digestOf(out.bytes, out.bytes.size());
  out.raw(checksum.data(), checksum.size());
  std::ofstream file(path, std::ios::binary);
  file.write(out.bytes.data(), std::streamsize(out.bytes.size()));
  return bool(file);
}

/// Load hybrid_<part>.bin for the exact data loaded from \a surfacesPath. Nothing is sampled. Null, with one warning,
/// when the sidecar is not intact (checksum, sizes, trailing bytes), holds an impossible value (an epsilon that is
/// not finite and non-negative, an unknown status, an index out of range), was measured under other kernels or
/// another trim band, or was made for other surfaces (their digest or patch count differs) or other cells (a free-form
/// face's cell count differs), or when its mesh fails the volume guard (checkVolume), since a sidecar's mesh may come
/// from another conversion. A version 3 or 5 sidecar is refused for surfaces with a free-form face: an older build
/// wrote it without the cover. A version 5 or 6 sidecar sets HybridData::preference. With \a reason, the refusal is
/// written there instead of warned.
inline std::shared_ptr<const HybridData> loadHybrid(const std::string& sidecarPath, const std::string& surfacesPath,
                                                    std::shared_ptr<const hs::SurfaceData> exact,
                                                    HybridBuildOptions options = {}, std::string* reason = nullptr)
{
  auto refuse = [&](const std::string& why) {
    if (reason != nullptr) {
      *reason = sidecarPath + ": " + why;
    } else {
      detail::warnSidecar(sidecarPath + ": " + why);
    }
    return std::shared_ptr<const HybridData>();
  };
  std::string bytes;
  if (!detail::readFile(sidecarPath, bytes)) {
    return refuse("cannot be read");
  }
  if (bytes.size() < sizeof(kSidecarMagic) + 32 ||
      std::memcmp(bytes.data(), kSidecarMagic, sizeof(kSidecarMagic)) != 0) {
    return refuse("is not a hybrid sidecar");
  }
  const size_t payload = bytes.size() - 32;
  if (std::memcmp(detail::digestOf(bytes, payload).data(), bytes.data() + payload, 32) != 0) {
    return refuse("is damaged: its checksum does not match");
  }
  detail::Reader in(bytes, payload);
  char magic[8];
  in.raw(magic, sizeof(magic));
  const uint32_t version = in.u32();
  if (version < kSidecarVersion || version > kSidecarFreeFormPreferenceVersion) {
    return refuse("has another format version");
  }
  const bool coverLayout = version == kSidecarFreeFormVersion || version == kSidecarFreeFormPreferenceVersion;
  const bool withPreference = version >= kSidecarPreferenceVersion;
  const uint32_t kernel = in.u32();
  if (kernel != kHybridKernelVersion ||
      in.f64() != kTrimBandFactor) {
    return refuse("was measured under other kernels or another trim band");
  }
  std::vector<size_t> cellCounts(exact->surfaces.size(), 0);
  for (size_t p = 0; p < cellCounts.size(); ++p) {
    if (const auto* face = dynamic_cast<const hs::FreeFormBoundedSurface*>(exact->surfaces[p].get())) {
      cellCounts[p] = face->cellCount();
    }
  }
  const bool freeFormFaces = std::any_of(cellCounts.begin(), cellCounts.end(), [](size_t n) { return n > 0; });
  if (!coverLayout && freeFormFaces) {
    return refuse("is a sidecar without a cover of the free-form faces these surfaces have; prepare it again");
  }
  if (in.f64() != detail::boundaryToleranceOf(*exact)) {
    return refuse("was measured under another boundary tolerance than these surfaces have");
  }
  unsigned char digest[32];
  in.raw(digest, sizeof(digest));
  if (!in.ok || detail::toHex(digest, sizeof(digest)) != sha256Hex(surfacesPath)) {
    return refuse("was made for other surfaces than " + surfacesPath);
  }
  const long crossingsLeft = long(in.i64());
  const uint32_t patchCount = in.u32();
  if (!in.ok || patchCount != exact->surfaces.size() || !in.fits(patchCount, 5 * 8 + 1)) {
    return refuse("does not have the solid's " + std::to_string(exact->surfaces.size()) + " patches");
  }
  std::vector<double> epsilon(patchCount), deflection(patchCount), meshToPatch(patchCount), patchToMesh(patchCount);
  std::vector<long> samples(patchCount);
  std::vector<PatchStatus> status(patchCount);
  for (uint32_t p = 0; p < patchCount; ++p) {
    epsilon[p] = in.f64();
    deflection[p] = in.f64();
    meshToPatch[p] = in.f64();
    patchToMesh[p] = in.f64();
    samples[p] = long(in.i64());
    const uint8_t code = in.u8();
    if (!(std::isfinite(epsilon[p]) && epsilon[p] >= 0.) || !(std::isfinite(deflection[p]) && deflection[p] >= 0.)) {
      return refuse("holds an epsilon or deflection that is not a finite non-negative length");
    }
    if (code > 2) {
      return refuse("holds an unknown patch status");
    }
    status[p] = static_cast<PatchStatus>(code);
  }
  const uint32_t vertexCount = in.u32();
  if (!in.fits(vertexCount, 3 * 8)) {
    return refuse("is truncated in its vertices");
  }
  std::vector<hs::Vec3> vertices(vertexCount);
  for (auto& v : vertices) {
    v.xCoord = in.f64();
    v.yCoord = in.f64();
    v.zCoord = in.f64();
    if (!hs::finite(v)) {
      return refuse("holds a vertex that is not finite");
    }
  }
  const uint32_t triangleCount = in.u32();
  if (!in.fits(triangleCount, 4 * 4)) {
    return refuse("is truncated in its triangles");
  }
  std::vector<std::array<int, 3>> triangles(triangleCount);
  std::vector<int> patches(triangleCount);
  for (uint32_t t = 0; t < triangleCount; ++t) {
    for (int k = 0; k < 3; ++k) {
      const int corner = in.i32();
      if (corner < 0 || uint32_t(corner) >= vertexCount) {
        return refuse("has a corner out of range");
      }
      triangles[t][k] = corner;
    }
    patches[t] = in.i32();
  }
  FreeFormCoverData cover;
  if (coverLayout) {
    for (uint32_t p = 0; p < patchCount; ++p) {
      if (in.u32() != cellCounts[p] || !in.ok) {
        return refuse("was made for free-form faces cut into other cells than these surfaces'");
      }
    }
    if (!in.fits(triangleCount, 8 + 4)) {
      return refuse("is truncated in its free-form cover");
    }
    cover.triangleEpsilon.resize(triangleCount);
    for (double& e : cover.triangleEpsilon) {
      e = in.f64();
    }
    cover.offset.resize(size_t(triangleCount) + 1);
    for (uint32_t& o : cover.offset) {
      o = in.u32();
    }
    const uint32_t cellCount = in.u32();
    if (!in.fits(cellCount, 4)) {
      return refuse("is truncated in its free-form cells");
    }
    cover.cells.resize(cellCount);
    for (uint32_t& c : cover.cells) {
      c = in.u32();
    }
    const uint32_t boxCount = in.u32();
    if (!in.fits(boxCount, 4 + 4 + 6 * 8)) {
      return refuse("is truncated in its free-form cell boxes");
    }
    cover.boxes.resize(boxCount);
    for (CellBox& box : cover.boxes) {
      box.patch = in.i32();
      box.cell = in.u32();
      for (hs::Vec3* corner : {&box.lower, &box.upper}) {
        corner->xCoord = in.f64();
        corner->yCoord = in.f64();
        corner->zCoord = in.f64();
      }
    }
  }
  std::optional<HybridPreference> preference;
  if (withPreference) {
    HybridPreference read;
    const uint8_t code = in.u8();
    const uint8_t freeForm = in.u8();
    read.threshold = in.f64();
    read.queries = in.i64();
    read.exactCandidates = in.i64();
    read.hybridCandidates = in.i64();
    read.hybridLeaves = in.i64();
    if (!in.ok || code > 1 || freeForm > 1) {
      return refuse("holds an unknown preference");
    }
    read.preferExact = code == 1;
    read.freeForm = freeForm == 1;
    preference = read;
  }
  if (!in.ok || in.at != payload) {
    return refuse(in.ok ? "has trailing bytes" : "is truncated");
  }
  const bool withCover = !cover.offset.empty();
  auto h = std::const_pointer_cast<HybridData>(assembleHybrid(std::move(exact), std::move(vertices),
                                                              std::move(triangles), std::move(patches),
                                                              std::move(epsilon), options, std::move(status),
                                                              crossingsLeft, std::move(cover)));
  if (!h) {
    return refuse(withCover ? "has a patch id out of range or a free-form cover that does not fit"
                            : "has a patch id out of range");
  }
  h->patchDeflection = std::move(deflection);
  h->meshToPatch = std::move(meshToPatch);
  h->patchToMesh = std::move(patchToMesh);
  h->patchSamples = std::move(samples);
  h->preference = preference;
  if (const VolumeCheck check = checkVolume(*h); !check.passes()) {
    return refuse(volumeCheckFailure(check));
  }
  return h;
}

/// The hybrid_<part>.bin beside surfaces_<part>.bin.
inline std::string hybridSidecarPathFor(const std::string& surfacesPath)
{
  const std::filesystem::path surfaces(surfacesPath);
  const std::string stem = surfaces.stem().string();
  const std::string part = stem.rfind("surfaces_", 0) == 0 ? stem.substr(9) : stem;
  return (surfaces.parent_path() / ("hybrid_" + part + ".bin")).string();
}

/// The hybrid_<part>.bin beside surfaces_<part>.bin, loaded; null, with one warning or the refusal in \a reason, when
/// there is none or it does not belong to these surfaces.
inline std::shared_ptr<const HybridData> loadHybridFor(const std::string& surfacesPath,
                                                       std::shared_ptr<const hs::SurfaceData> exact,
                                                       HybridBuildOptions options = {}, std::string* reason = nullptr)
{
  const std::string sidecar = hybridSidecarPathFor(surfacesPath);
  if (!std::filesystem::exists(sidecar)) {
    if (reason != nullptr) {
      *reason = "no " + sidecar;
    } else {
      detail::warnSidecar("no " + sidecar);
    }
    return nullptr;
  }
  return loadHybrid(sidecar, surfacesPath, std::move(exact), options, reason);
}

/// The converter's per-face mesh, welded on bit-identical vertices; degenerate triangles are dropped with their face.
struct ConverterMesh {
  std::string surfacesSha256;
  std::vector<hs::Vec3> vertices;
  std::vector<std::array<int, 3>> triangles;
  std::vector<int> face;          ///< per triangle: its OCCT face, which is its surface record
  std::vector<double> deflection; ///< per face: OCCT's Poly_Triangulation::Deflection(), cm
  long degenerate = 0;
};

/// Read hybridmesh_<part>.bin; false on a format error, a count the file cannot hold, or trailing bytes.
inline bool readConverterMesh(const std::string& path, ConverterMesh& mesh)
{
  std::string bytes;
  if (!detail::readFile(path, bytes) || bytes.size() < 8 ||
      std::memcmp(bytes.data(), kConverterMeshMagic, sizeof(kConverterMeshMagic)) != 0) {
    return false;
  }
  detail::Reader in(bytes, bytes.size());
  char magic[8];
  in.raw(magic, sizeof(magic));
  if (in.u32() != kConverterMeshVersion) {
    return false;
  }
  unsigned char digest[32];
  in.raw(digest, sizeof(digest));
  mesh.surfacesSha256 = detail::toHex(digest, sizeof(digest));
  const uint32_t faces = in.u32();
  if (!in.fits(faces, 8)) {
    return false;
  }
  mesh.deflection.resize(faces);
  for (auto& d : mesh.deflection) {
    d = in.f64();
  }
  const uint32_t count = in.u32();
  if (!in.fits(count, 9 * 4 + 4)) {
    return false;
  }
  std::vector<float> xyz(9 * size_t(count));
  for (auto& c : xyz) {
    c = std::bit_cast<float>(in.u32());
  }
  std::vector<uint32_t> faceOf(count);
  for (auto& f : faceOf) {
    f = in.u32();
  }
  if (!in.ok || in.at != bytes.size()) {
    return false;
  }
  struct KeyHash {
    size_t operator()(const std::array<float, 3>& key) const
    {
      uint32_t bits[3];
      std::memcpy(bits, key.data(), sizeof(bits));
      return (size_t(bits[0]) * 73856093u) ^ (size_t(bits[1]) * 19349663u) ^ (size_t(bits[2]) * 83492791u);
    }
  };
  std::unordered_map<std::array<float, 3>, int, KeyHash> index;
  mesh.vertices.clear();
  mesh.triangles.clear();
  mesh.face.clear();
  for (uint32_t t = 0; t < count; ++t) {
    std::array<int, 3> triangle{};
    for (int corner = 0; corner < 3; ++corner) {
      const float* v = &xyz[9 * size_t(t) + 3 * corner];
      const std::array<float, 3> key = {v[0] + 0.f, v[1] + 0.f, v[2] + 0.f}; // + 0 folds -0 into 0
      const auto [it, inserted] = index.emplace(key, int(mesh.vertices.size()));
      if (inserted) {
        mesh.vertices.push_back({double(key[0]), double(key[1]), double(key[2])});
      }
      triangle[corner] = it->second;
    }
    if (triangle[0] == triangle[1] || triangle[1] == triangle[2] || triangle[2] == triangle[0]) {
      ++mesh.degenerate;
      continue;
    }
    mesh.triangles.push_back(triangle);
    mesh.face.push_back(int(faceOf[t]));
  }
  return true;
}

} // namespace hepcad::hybrid

#endif
