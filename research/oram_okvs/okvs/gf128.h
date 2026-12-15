// Copyright 2026 Google LLC
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     https://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#ifndef PRIVATE_MEMBERSHIP_RESEARCH_ORAM_OKVS_OKVS_GF128_H_
#define PRIVATE_MEMBERSHIP_RESEARCH_ORAM_OKVS_OKVS_GF128_H_

#if defined(__x86_64__) || defined(_M_X64)
#include <emmintrin.h>
#include <smmintrin.h>
#include <wmmintrin.h>
#endif
#include <stdint.h>

#include <array>
#include <cstring>
#include <ostream>
#include <random>
#include <string>
#include <utility>

#include "absl/numeric/int128.h"
#include "absl/status/status.h"
#include "absl/status/statusor.h"
#include "absl/strings/str_format.h"
#include "absl/strings/string_view.h"

namespace oram_okvs::okvs {

// GF(2^128) represents elements of the Galois Field GF(2^128) with the
// standard AES-GCM / cryptographic irreducible reduction polynomial:
//   P(x) = x^128 + x^7 + x^2 + x + 1 (low-order coefficient byte 0x87).
//
// Arithmetic:
// - Addition / Subtraction: Bitwise XOR (characteristic 2).
// - Multiplication: Carryless polynomial multiplication with PCLMULQDQ
//   intrinsics, reduced modulo P(x).
// - Inversion: Constant-time field inversion via Fermat's Little Theorem /
//   Itoh-Tsujii addition chain (a^(2^128 - 2)).
// - Division: a * b^(-1).
namespace internal {

inline void Clmul64(uint64_t a, uint64_t b, uint64_t& r_low, uint64_t& r_high) {
  r_low = 0;
  r_high = 0;
  if (a == 0 || b == 0) return;
  if (__builtin_popcountll(a) < __builtin_popcountll(b)) {
    std::swap(a, b);
  }
  while (b != 0) {
    int i = __builtin_ctzll(b);
    r_low ^= (a << i);
    if (i > 0) {
      r_high ^= (a >> (64 - i));
    }
    b &= (b - 1);
  }
}

inline void Reduce256(uint64_t p3, uint64_t p2, uint64_t p1, uint64_t p0,
                      uint64_t& r_high, uint64_t& r_low) {
  constexpr uint64_t kMod = 0x87ULL;
  // Step 1: reduce p3
  uint64_t t1_low = 0, t1_high = 0;
  Clmul64(p3, kMod, t1_low, t1_high);
  p1 ^= t1_low;
  p2 ^= t1_high;

  // Step 2: reduce p2
  uint64_t t2_low = 0, t2_high = 0;
  Clmul64(p2, kMod, t2_low, t2_high);
  r_low = p0 ^ t2_low;
  r_high = p1 ^ t2_high;
}

}  // namespace internal

class Gf128 {
 public:
  // Default constructor: creates field element 0.
  Gf128() : low_(0), high_(0) {}

  // Constructs from a 64-bit unsigned integer (low 64 bits).
  explicit Gf128(uint64_t low) : low_(low), high_(0) {}

  // Constructs from high and low 64-bit words.
  Gf128(uint64_t high, uint64_t low) : low_(low), high_(high) {}

#if defined(__x86_64__) || defined(_M_X64)
  // Constructs from __m128i intrinsic register.
  explicit Gf128(__m128i val) {
    low_ = static_cast<uint64_t>(_mm_cvtsi128_si64(val));
    high_ = static_cast<uint64_t>(_mm_cvtsi128_si64(_mm_srli_si128(val, 8)));
  }
#endif

  // Constructs from absl::uint128.
  explicit Gf128(absl::uint128 val)
      : low_(absl::Uint128Low64(val)), high_(absl::Uint128High64(val)) {}

  // Constructs from raw byte array or string_view (at least 16 bytes, or
  // 0-padded).
  explicit Gf128(absl::string_view bytes);

  // Constructs from 16-byte std::array.
  explicit Gf128(const std::array<uint8_t, 16>& bytes) {
    std::memcpy(&low_, bytes.data(), 8);
    std::memcpy(&high_, bytes.data() + 8, 8);
  }

  // Load from raw memory (16 bytes).
  static Gf128 Load(const void* ptr) {
    uint64_t low = 0;
    uint64_t high = 0;
    std::memcpy(&low, ptr, 8);
    std::memcpy(&high, static_cast<const char*>(ptr) + 8, 8);
    return Gf128(high, low);
  }

  // Store to raw memory (16 bytes).
  void Store(void* ptr) const {
    std::memcpy(ptr, &low_, 8);
    std::memcpy(static_cast<char*>(ptr) + 8, &high_, 8);
  }

  // Factory methods.
  static Gf128 Zero() { return Gf128(); }
  static Gf128 One() { return Gf128(1ULL); }

  // Parses a 32-character hexadecimal string into a Gf128 element.
  static absl::StatusOr<Gf128> FromHexString(absl::string_view hex);

  // Creates from a 16-byte raw string.
  static absl::StatusOr<Gf128> FromBytes(absl::string_view bytes);

  // Generates a uniform random field element using a given PRNG.
  template <typename URBG>
  static Gf128 Random(URBG& gen) {
    std::uniform_int_distribution<uint64_t> dist;
    uint64_t low = dist(gen);
    uint64_t high = dist(gen);
    return Gf128(high, low);
  }

  // Element state checks.
  bool IsZero() const { return (low_ | high_) == 0; }

  bool IsOne() const { return low_ == 1 && high_ == 0; }

  // Accessors and conversions.
#if defined(__x86_64__) || defined(_M_X64)
  __m128i to_m128i() const {
    return _mm_set_epi64x(static_cast<int64_t>(high_),
                          static_cast<int64_t>(low_));
  }
  explicit operator __m128i() const { return to_m128i(); }
#endif

  uint64_t low64() const { return low_; }

  uint64_t high64() const { return high_; }

  absl::uint128 to_uint128() const { return absl::MakeUint128(high_, low_); }

  explicit operator absl::uint128() const { return to_uint128(); }

  std::string ToHexString() const {
    return absl::StrFormat("%016x%016x", high_, low_);
  }

  std::string ToBytes() const {
    std::string s(16, '\0');
    std::memcpy(s.data(), &low_, 8);
    std::memcpy(s.data() + 8, &high_, 8);
    return s;
  }

  std::array<uint8_t, 16> ToByteArray() const {
    std::array<uint8_t, 16> arr;
    std::memcpy(arr.data(), &low_, 8);
    std::memcpy(arr.data() + 8, &high_, 8);
    return arr;
  }

  // Field addition and subtraction (both are bitwise XOR in characteristic 2).
  Gf128 operator+(const Gf128& other) const {
    return Gf128(high_ ^ other.high_, low_ ^ other.low_);
  }

  Gf128 operator-(const Gf128& other) const {
    return Gf128(high_ ^ other.high_, low_ ^ other.low_);
  }

  Gf128 operator^(const Gf128& other) const {
    return Gf128(high_ ^ other.high_, low_ ^ other.low_);
  }

  Gf128& operator+=(const Gf128& other) {
    high_ ^= other.high_;
    low_ ^= other.low_;
    return *this;
  }

  Gf128& operator-=(const Gf128& other) {
    high_ ^= other.high_;
    low_ ^= other.low_;
    return *this;
  }

  Gf128& operator^=(const Gf128& other) {
    high_ ^= other.high_;
    low_ ^= other.low_;
    return *this;
  }

  // Field multiplication modulo P(x).
  Gf128 operator*(const Gf128& other) const;

  Gf128& operator*=(const Gf128& other) {
    *this = *this * other;
    return *this;
  }

  // Fast squaring in GF(2^128) using Frobenius endomorphism / no cross terms.
  Gf128 Square() const;

  // Multiplicative inverse in GF(2^128). Returns 0 for 0.
  Gf128 Inverse() const;

  // Field division: *this * other.Inverse().
  Gf128 operator/(const Gf128& other) const { return *this * other.Inverse(); }

  Gf128& operator/=(const Gf128& other) {
    *this = *this / other;
    return *this;
  }

  // Exponentiation by unsigned 128-bit integer exponent.
  Gf128 Pow(absl::uint128 exp) const;

  // Equality and ordering.
  bool operator==(const Gf128& other) const {
    return low_ == other.low_ && high_ == other.high_;
  }

  bool operator!=(const Gf128& other) const { return !(*this == other); }

  bool operator<(const Gf128& other) const {
    if (high_ != other.high_) return high_ < other.high_;
    return low_ < other.low_;
  }

  // AbslHashValue support.
  template <typename H>
  friend H AbslHashValue(H h, const Gf128& v) {
    return H::combine(std::move(h), v.high64(), v.low64());
  }

  // Stream output operator for logging and test assertions.
  friend std::ostream& operator<<(std::ostream& os, const Gf128& v) {
    return os << v.ToHexString();
  }

 private:
  uint64_t low_ = 0;
  uint64_t high_ = 0;

  static constexpr uint64_t kModulus = 0x87ULL;
};

// ================= Inline implementations =================

inline Gf128 Gf128::operator*(const Gf128& other) const {
#if defined(__x86_64__) && defined(__PCLMUL__)
  const __m128i a = to_m128i();
  const __m128i b = other.to_m128i();
  const __m128i modulus = _mm_set_epi64x(0, static_cast<int64_t>(kModulus));

  __m128i mul256_high = _mm_clmulepi64_si128(a, b, 0x11);
  __m128i mul256_low = _mm_clmulepi64_si128(a, b, 0x00);
  __m128i mul256_mid1 = _mm_clmulepi64_si128(a, b, 0x01);
  __m128i mul256_mid2 = _mm_clmulepi64_si128(a, b, 0x10);

  __m128i mul256_mid = _mm_xor_si128(mul256_mid1, mul256_mid2);
  mul256_high = _mm_xor_si128(mul256_high, _mm_srli_si128(mul256_mid, 8));
  mul256_low = _mm_xor_si128(mul256_low, _mm_slli_si128(mul256_mid, 8));

  // Reduce w.r.t. high 64 bits of mul256_high
  __m128i tmp = _mm_clmulepi64_si128(mul256_high, modulus, 0x01);
  mul256_low = _mm_xor_si128(mul256_low, _mm_slli_si128(tmp, 8));
  mul256_high = _mm_xor_si128(mul256_high, _mm_srli_si128(tmp, 8));

  // Reduce w.r.t. low 64 bits of mul256_high
  tmp = _mm_clmulepi64_si128(mul256_high, modulus, 0x00);
  mul256_low = _mm_xor_si128(mul256_low, tmp);

  return Gf128(mul256_low);
#else
  uint64_t c00_l = 0, c00_h = 0;
  uint64_t c11_l = 0, c11_h = 0;
  uint64_t c01_l = 0, c01_h = 0;
  uint64_t c10_l = 0, c10_h = 0;

  internal::Clmul64(low_, other.low_, c00_l, c00_h);
  internal::Clmul64(high_, other.high_, c11_l, c11_h);
  internal::Clmul64(low_, other.high_, c01_l, c01_h);
  internal::Clmul64(high_, other.low_, c10_l, c10_h);

  uint64_t m_l = c01_l ^ c10_l;
  uint64_t m_h = c01_h ^ c10_h;

  uint64_t p0 = c00_l;
  uint64_t p1 = c00_h ^ m_l;
  uint64_t p2 = c11_l ^ m_h;
  uint64_t p3 = c11_h;

  uint64_t r_high = 0, r_low = 0;
  internal::Reduce256(p3, p2, p1, p0, r_high, r_low);
  return Gf128(r_high, r_low);
#endif
}

inline Gf128 Gf128::Square() const {
#if defined(__x86_64__) && defined(__PCLMUL__)
  const __m128i a = to_m128i();
  const __m128i modulus = _mm_set_epi64x(0, static_cast<int64_t>(kModulus));

  // In GF(2)[x], (a1*x^64 + a0)^2 = a1^2 * x^128 + a0^2 (no middle cross
  // terms).
  __m128i mul256_high = _mm_clmulepi64_si128(a, a, 0x11);
  __m128i mul256_low = _mm_clmulepi64_si128(a, a, 0x00);

  // Reduce w.r.t. high 64 bits of mul256_high
  __m128i tmp = _mm_clmulepi64_si128(mul256_high, modulus, 0x01);
  mul256_low = _mm_xor_si128(mul256_low, _mm_slli_si128(tmp, 8));
  mul256_high = _mm_xor_si128(mul256_high, _mm_srli_si128(tmp, 8));

  // Reduce w.r.t. low 64 bits of mul256_high
  tmp = _mm_clmulepi64_si128(mul256_high, modulus, 0x00);
  mul256_low = _mm_xor_si128(mul256_low, tmp);

  return Gf128(mul256_low);
#else
  uint64_t c00_l = 0, c00_h = 0;
  uint64_t c11_l = 0, c11_h = 0;

  internal::Clmul64(low_, low_, c00_l, c00_h);
  internal::Clmul64(high_, high_, c11_l, c11_h);

  uint64_t p0 = c00_l;
  uint64_t p1 = c00_h;
  uint64_t p2 = c11_l;
  uint64_t p3 = c11_h;

  uint64_t r_high = 0, r_low = 0;
  internal::Reduce256(p3, p2, p1, p0, r_high, r_low);
  return Gf128(r_high, r_low);
#endif
}

}  // namespace oram_okvs::okvs

#endif  // PRIVATE_MEMBERSHIP_RESEARCH_ORAM_OKVS_OKVS_GF128_H_
