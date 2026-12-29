// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "mesh_mask_detail.hpp"
#include <charconv>
#include <sstream>
#include <vector>

namespace hundun::detail {

// A coarse cell with both phases is always covered. Its marker describes
// support, never an effective open area or a fraction in a flux formula.
struct Subcells {
  struct Entry {
    Int3 parent{};
    std::size_t index{};
    std::uint64_t bits{};
    int wet{};
  };
  int ratio{2};
  std::vector<Entry> mixed;

  // Explicit geometry is restricted to interior parents. Boundary rates
  // and the set of exposed port faces still come from the base marker.
  bool read(const std::string& text,Int3 n,std::string_view marker) {
    std::istringstream in(text);
    std::string name,word;
    int version{},r{};
    Int3 size{};
    std::size_t count{};
    if(marker.empty() || !(in>>name>>version>>size.x>>size.y>>size.z>>r>>count) ||
       name!="HUNDUN_SUBCELLS" || version!=1 || size.x!=n.x || size.y!=n.y || size.z!=n.z ||
       (r!=2 && r!=4) || !count || count>marker.size() || count>text.size()/7) return false;
    ratio=r;
    mixed.clear();
    const auto full=r==2?std::uint64_t{255}:UINT64_MAX;
    for(std::size_t t=0;t<count;++t) {
      Entry e;
      auto& p=e.parent;
      if(!(in>>p.x>>p.y>>p.z>>word) || word.size()>16 ||
         p.x<1 || p.y<1 || p.z<1 || p.x>=n.x-1 || p.y>=n.y-1 || p.z>=n.z-1)
        return false;
      e.index=marker_index(n,p.x,p.y,p.z);
      const auto end=word.data()+word.size();
      const auto parsed=std::from_chars(word.data(),end,e.bits,16);
      if(parsed.ec!=std::errc{} || parsed.ptr!=end || !e.bits || e.bits>=full ||
         marker[e.index]!=1 || (t && e.index<=mixed.back().index)) return false;
      for(auto bits=e.bits;bits;bits&=bits-1) ++e.wet;
      mixed.push_back(e);
    }
    return !(in>>word) && in.eof();
  }

  bool gas(std::size_t id,int x,int y,int z) const noexcept {
    const auto it=std::lower_bound(mixed.begin(),mixed.end(),id,
        [](const Entry& a,std::size_t b){return a.index<b;});
    const int bit=x+ratio*(y+ratio*z);
    return it!=mixed.end() && it->index==id && ((it->bits>>bit)&1U);
  }

  double missing(Int3 lo,Int3 hi) const noexcept {
    long long slots{};
    for(const auto& e:mixed) {
      const auto p=e.parent;
      if(p.x>=lo.x && p.y>=lo.y && p.z>=lo.z && p.x<hi.x && p.y<hi.y && p.z<hi.z)
        slots+=ratio*ratio*ratio-e.wet;
    }
    return double(slots)/(ratio*ratio*ratio);
  }
};

}  // namespace hundun::detail
