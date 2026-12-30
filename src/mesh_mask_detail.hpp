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

// A link is addressed by its gas cell and outward Cartesian normal.
// This is independent of the rank owning the neighbouring solid cell.
inline bool solid_neighbor(Int3 n,std::size_t owner,unsigned side,std::size_t& solid) noexcept {
  if(side>=6 || owner>=marker_size(n)) return false;
  const std::size_t stride[]{1,std::size_t(n.x),std::size_t(n.x)*n.y};
  const int dim[]{n.x,n.y,n.z};
  const unsigned d=side/2;
  const int pos=int((owner/stride[d])%dim[d]);
  if(side%2 ? pos+1==dim[d] : pos==0) return false;
  solid=side%2 ? owner+stride[d] : owner-stride[d];
  return true;
}

inline Int3 marker_cell(Int3 n,std::size_t i) noexcept {
  return {int(i%n.x),int((i/n.x)%n.y),int(i/(std::size_t(n.x)*n.y))};
}
}  // namespace hundun::detail
