// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "case.hpp"
#include <algorithm>

namespace hundun::detail {

inline bool valid_inlet_rows(const InletRows& rows,Int3 n,unsigned side) noexcept {
  if(side>=6 || rows.empty()) return false;
  const int nu=side<2?n.y:n.x, nv=side<4?n.z:n.y;
  int last=-1,stop=0;
  for(const auto& [j,lo,hi]:rows) {
    if(j<0 || j>=nv || lo<0 || lo>=hi || hi>nu ||
       j<last || (j==last && lo<stop)) return false;
    last=j;
    stop=hi;
  }
  return true;
}

// Both sets must already be ordered. Do not mix representations on a side.
inline bool disjoint_inlet_rows(const InletRows& a,const InletRows& b) noexcept {
  if(a.empty() || b.empty()) return false;
  auto i=a.begin(),j=b.begin();
  while(i!=a.end() && j!=b.end()) {
    if((*i)[0]<(*j)[0] || ((*i)[0]==(*j)[0] && (*i)[2]<=(*j)[1])) ++i;
    else if((*j)[0]<(*i)[0] || (*j)[2]<=(*i)[1]) ++j;
    else return false;
  }
  return true;
}

inline bool inlet_contains(const InletRows& rows,int u,int v) noexcept {
  const auto it=std::lower_bound(rows.begin(),rows.end(),v,[u](const auto& row,int j){
    return row[0]<j || (row[0]==j && row[2]<=u);
  });
  return it!=rows.end() && (*it)[0]==v && (*it)[1]<=u;
}

// Use the same face ownership rule for both fixed-grid solvers. The caller
// supplies the tangential offsets and extent of its own exterior plane.
template<class Assign>
bool fill_inlet(const std::array<std::int32_t,4>& box,const InletRows& rows,
                int u0,int v0,int nu,int nv,Assign assign) {
  auto span=[&](int j,int lo,int hi) {
    for(int i=std::max(lo,u0);i<std::min(hi,u0+nu);++i)
      if(!assign(i-u0,j-v0)) return false;
    return true;
  };
  if(rows.empty()) {
    for(int j=std::max(box[1],v0);j<std::min(box[3],v0+nv);++j)
      if(!span(j,box[0],box[2])) return false;
  } else {
    for(const auto& [j,lo,hi]:rows) {
      if(j>=v0+nv) break;
      if(j>=v0 && !span(j,lo,hi)) return false;
    }
  }
  return true;
}

}  // namespace hundun::detail
