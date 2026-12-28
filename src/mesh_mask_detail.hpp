// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "app_case_detail.hpp"

#include <algorithm>
#include <cstdint>
#include <string_view>

namespace hundun::detail {

// Shared Cartesian marker contract. This is one byte per physical cell,
// with x running fastest. It has no MPI overlap or ghost layers.
inline std::size_t marker_size(Int3 n) noexcept {
  if(n.x<1 || n.y<1 || n.z<1) return 0;
  const auto xy=std::uint64_t(n.x)*n.y;
  return xy<=kMaxReferencedFileBytes/n.z ? std::size_t(xy*n.z) : 0;
}

inline bool valid_marker(Int3 n,std::string_view bytes) noexcept {
  return !bytes.empty() && bytes.size()==marker_size(n) &&
         std::all_of(bytes.begin(),bytes.end(),[](unsigned char c){return c<=1U;});
}

inline std::size_t marker_index(Int3 n,int x,int y,int z) noexcept {
  return x+std::size_t(n.x)*(y+std::size_t(n.y)*z);
}
}  // namespace hundun::detail
