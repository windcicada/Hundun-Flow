// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "io_case_detail.hpp"
#include <cstring>
#include <type_traits>

namespace hundun::case_input {

inline constexpr std::uint64_t kFnvOffset = 14695981039346656037ULL;

inline constexpr std::uint64_t kFnvPrime = 1099511628211ULL;

class Hash64 {
 public:
  void bytes(const void* data, std::size_t size) noexcept {
    const auto* input = static_cast<const unsigned char*>(data);
    for (std::size_t index = 0; index < size; ++index) {
      value_ ^= static_cast<std::uint64_t>(input[index]);
      value_ *= kFnvPrime;
    }
    if (mirror_ != nullptr) mirror_->bytes(data, size);
  }

  void text(std::string_view value) noexcept {
    const std::uint64_t size = static_cast<std::uint64_t>(value.size());
    integer(size);
    bytes(value.data(), value.size());
  }

  template <class Integer>
  void integer(Integer value) noexcept {
    using Unsigned = std::make_unsigned_t<Integer>;
    Unsigned bits = static_cast<Unsigned>(value);
    for (std::size_t byte = 0; byte < sizeof(Unsigned); ++byte) {
      const unsigned char part =
          static_cast<unsigned char>((bits >> (byte * 8U)) & 0xffU);
      bytes(&part, 1U);
    }
  }

  void real(double value) noexcept {
    if (value == 0.0) {
      value = 0.0;
    }
    std::uint64_t bits = 0U;
    std::memcpy(&bits, &value, sizeof(bits));
    integer(bits);
  }

  // Both lanes consume the remaining physical inputs exactly once. The
  // second lane has already hashed its own time method at the branch point.
  void mirror_remaining(Hash64& other) noexcept { mirror_ = &other; }

  Hash64 detached() const noexcept {
    Hash64 result;
    result.value_ = value_;
    return result;
  }

  PlanFingerprint finish() const noexcept {
    return value_ == 0U ? 1U : value_;
  }

 private:
  std::uint64_t value_{kFnvOffset};
  Hash64* mirror_{};
};

void hash_mesh(Hash64& hash, const CartesianMeshSpec& mesh) noexcept;

void hash_transported_scalars(
    Hash64& hash,
    const std::vector<TransportedScalarSpec>& scalars) noexcept;

void hash_boundary(Hash64& hash, const BoundaryFaceSpec& face) noexcept;

void hash_schemes(Hash64& hash, const SchemeSpec& value) noexcept;

void hash_solver(Hash64& hash, const SolverSpec& value) noexcept;

void hash_time(Hash64& hash, const TimeControlSpec& value) noexcept;

}  // namespace hundun::case_input
