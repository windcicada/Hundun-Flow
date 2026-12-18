// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <string_view>
#include <system_error>
#include <vector>

namespace hundun::v04::partition {

// A launch-time layout, never part of the physical mesh or restart identity.
// HF_P10_CUTS supplies three colon-separated axes. Each is "-" for ordinary
// splitting or a comma-separated list of global face indices including 0,N.
struct Axis {
  std::vector<int> faces;
  int smallest{};
  int largest{};

  bool parse(std::string_view s) {
    if (s == "-") return true;
    for (;;) {
      int face{};
      const auto end = s.data() + s.size();
      const auto result = std::from_chars(s.data(), end, face);
      if (result.ec != std::errc{} ||
          (faces.empty() ? face != 0 : face <= faces.back())) return false;
      if (!faces.empty()) {
        const int width = face - faces.back();
        smallest = smallest ? std::min(smallest, width) : width;
        largest = std::max(largest, width);
      }
      faces.push_back(face);
      if (result.ptr == end) return faces.size() > 1;
      if (*result.ptr != ',') return false;
      s.remove_prefix(static_cast<std::size_t>(result.ptr - s.data()) + 1);
    }
  }

  bool matches(int n, int parts) const noexcept {
    return faces.empty() || (faces.size() == static_cast<std::size_t>(parts) + 1 &&
                             faces.back() == n);
  }
};

struct Layout {
  std::array<Axis, 3> axes;
  bool valid{true};

  Layout() noexcept {
    const char* value = std::getenv("HF_P10_CUTS");
    if (!value) return;
    valid = false;
    try {
      std::string_view text(value);
      for (int d = 0; d < 3; ++d) {
        const auto end = text.find(':');
        if ((end == text.npos) != (d == 2) ||
            !axes[d].parse(text.substr(0, end))) return;
        if (d < 2) text.remove_prefix(end + 1);
      }
      valid = true;
    } catch (...) {
      // Propagate allocation failure through the collective plan check.
    }
  }
};

inline const Layout& layout() noexcept {
  static const Layout plan;
  return plan;
}

inline int min_width(int axis, int n, int parts) noexcept {
  const auto& a = layout().axes[axis];
  return a.faces.empty() ? n / parts : a.smallest;
}

inline int max_width(int axis, int n, int parts) noexcept {
  const auto& a = layout().axes[axis];
  if (!layout().valid || !a.matches(n, parts)) return 0;
  return a.faces.empty() ? n / parts + (n % parts != 0) : a.largest;
}

inline void split(int axis, int n, int parts, int coord,
                  std::int32_t& begin, std::int32_t& count) noexcept {
  const auto& a = layout().axes[axis];
  if (!layout().valid || !a.matches(n, parts)) {
    begin = count = -1;
  } else if (!a.faces.empty()) {
    begin = a.faces[coord];
    count = a.faces[coord + 1] - begin;
  } else {
    begin = coord * (n / parts) + std::min(coord, n % parts);
    count = n / parts + (coord < n % parts);
  }
}

// Use the same half-open intervals for IBM donors, projection and parcels.
inline int owner(int axis, int i, int n, int parts) noexcept {
  const auto& a = layout().axes[axis];
  if (!a.faces.empty())
    return static_cast<int>(std::upper_bound(a.faces.begin(), a.faces.end(), i)
                            - a.faces.begin()) - 1;
  const int base = n / parts;
  const int extra = n % parts;
  const std::int64_t wide = static_cast<std::int64_t>(base) + 1;
  const auto end = extra * wide;
  return i < end ? static_cast<int>(i / wide)
                 : extra + static_cast<int>((i - end) / base);
}

}  // namespace hundun::v04::partition
