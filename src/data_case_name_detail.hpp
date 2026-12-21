// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <cstddef>
#include <string_view>

namespace hundun::detail {

// Stable scalar identifiers may carry a mechanism state such as CH2(S).
// File and directory names use their own, independent validation.
inline bool scalar_name(std::string_view name, std::size_t limit) noexcept {
  if (name.empty() || name.size() > limit) return false;
  std::size_t depth = 0;
  char previous{};
  for (char ch : name) {
    if (ch == '(') ++depth;
    else if (ch == ')') {
      if (depth == 0 || previous == '(') return false;
      --depth;
    } else if (!((ch >= 'a' && ch <= 'z') || (ch >= 'A' && ch <= 'Z') ||
                 (ch >= '0' && ch <= '9') || ch == '_' || ch == '-'))
      return false;
    previous = ch;
  }
  return depth == 0;
}

}  // namespace hundun::detail
