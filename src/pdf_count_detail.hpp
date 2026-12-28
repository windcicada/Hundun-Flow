// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <cstddef>
namespace hundun::esf {
// Number of stochastic realizations, independent of the species count.
// The native restart catalog separately accounts for the mean and caches.
inline constexpr std::size_t maximum_fields = 64;
inline constexpr bool valid_field_count(std::size_t n) noexcept {
  return n >= 2 && n <= maximum_fields && n % 2 == 0;
}
} // namespace hundun::esf
