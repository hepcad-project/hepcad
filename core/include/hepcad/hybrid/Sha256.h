// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// SHA-256 of a file or a buffer, binding a hybrid sidecar to its surfaces and to itself. FIPS 180-4.
// A copy of tgeo/src/Sha256.h in the example's own namespace, so that the example needs no private header.

#ifndef HEPCAD_HYBRID_SHA256_H
#define HEPCAD_HYBRID_SHA256_H

#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace hepcad::hybrid::sha
{

class Sha256
{
 public:
  void update(const unsigned char* data, std::size_t length)
  {
    mLength += length;
    while (length > 0) {
      const std::size_t take = std::min(length, sizeof(mBlock) - mFill);
      std::copy(data, data + take, mBlock + mFill);
      mFill += take;
      data += take;
      length -= take;
      if (mFill == sizeof(mBlock)) {
        compress();
        mFill = 0;
      }
    }
  }

  /// The digest as 32 bytes; the object is finished afterwards.
  std::array<unsigned char, 32> bytes()
  {
    const std::string text = hex();
    std::array<unsigned char, 32> digest{};
    for (int index = 0; index < 32; ++index) {
      digest[index] = static_cast<unsigned char>(std::stoi(text.substr(2 * index, 2), nullptr, 16));
    }
    return digest;
  }

  /// The digest as 64 lower-case hexadecimal digits; the object is finished afterwards.
  std::string hex()
  {
    const std::uint64_t bits = mLength * 8;
    const unsigned char one = 0x80;
    update(&one, 1);
    const unsigned char zero = 0;
    while (mFill != 56) {
      update(&zero, 1);
    }
    unsigned char length[8];
    for (int index = 0; index < 8; ++index) {
      length[index] = static_cast<unsigned char>(bits >> (56 - 8 * index));
    }
    update(length, 8);
    char text[65];
    for (int index = 0; index < 8; ++index) {
      std::snprintf(text + 8 * index, 9, "%08x", mState[index]);
    }
    return text;
  }

 private:
  static std::uint32_t rotate(std::uint32_t value, int by) { return (value >> by) | (value << (32 - by)); }

  void compress()
  {
    static constexpr std::uint32_t k[64] = {
      0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be,
      0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa,
      0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85,
      0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3,
      0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f,
      0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
    std::uint32_t w[64];
    for (int index = 0; index < 16; ++index) {
      w[index] = (std::uint32_t(mBlock[4 * index]) << 24) | (std::uint32_t(mBlock[4 * index + 1]) << 16) |
                 (std::uint32_t(mBlock[4 * index + 2]) << 8) | std::uint32_t(mBlock[4 * index + 3]);
    }
    for (int index = 16; index < 64; ++index) {
      const std::uint32_t s0 = rotate(w[index - 15], 7) ^ rotate(w[index - 15], 18) ^ (w[index - 15] >> 3);
      const std::uint32_t s1 = rotate(w[index - 2], 17) ^ rotate(w[index - 2], 19) ^ (w[index - 2] >> 10);
      w[index] = w[index - 16] + s0 + w[index - 7] + s1;
    }
    std::uint32_t v[8];
    std::copy(mState.begin(), mState.end(), v);
    for (int index = 0; index < 64; ++index) {
      const std::uint32_t s1 = rotate(v[4], 6) ^ rotate(v[4], 11) ^ rotate(v[4], 25);
      const std::uint32_t choose = (v[4] & v[5]) ^ (~v[4] & v[6]);
      const std::uint32_t t1 = v[7] + s1 + choose + k[index] + w[index];
      const std::uint32_t s0 = rotate(v[0], 2) ^ rotate(v[0], 13) ^ rotate(v[0], 22);
      const std::uint32_t majority = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
      const std::uint32_t t2 = s0 + majority;
      v[7] = v[6];
      v[6] = v[5];
      v[5] = v[4];
      v[4] = v[3] + t1;
      v[3] = v[2];
      v[2] = v[1];
      v[1] = v[0];
      v[0] = t1 + t2;
    }
    for (int index = 0; index < 8; ++index) {
      mState[index] += v[index];
    }
  }

  std::array<std::uint32_t, 8> mState{0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
  unsigned char mBlock[64];
  std::size_t mFill = 0;
  std::uint64_t mLength = 0;
};

/// SHA-256 of a file as hexadecimal digits, or an empty string if the file cannot be read.
inline std::string sha256OfFile(const std::string& path)
{
  std::ifstream input(path, std::ios::binary);
  if (!input) {
    return "";
  }
  Sha256 hash;
  std::vector<unsigned char> buffer(1 << 20);
  while (input.read(reinterpret_cast<char*>(buffer.data()), buffer.size()) || input.gcount() > 0) {
    hash.update(buffer.data(), static_cast<std::size_t>(input.gcount()));
  }
  return hash.hex();
}

} // namespace hepcad::hybrid::sha

#endif
