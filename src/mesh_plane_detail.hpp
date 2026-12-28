// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "case.hpp"
#ifndef HUNDUN_AMREX_RUNNER
#include "io_case_files_detail.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
// No snapping of unresolved features to cell centres. Allow only floating
// point conversion error in the coordinate of a specified grid plane.
inline bool mesh_plane(const CartesianMeshSpec& mesh,unsigned d,double x,int& index) {
  if(d>=3 || !std::isfinite(x)) return false;
  const auto n=mesh.exact_cells;
  const auto cells=d==0?n.x:d==1?n.y:n.z;
  if(mesh.kind==GeometryKind::runtime_axes_v1) {
#ifdef HUNDUN_AMREX_RUNNER
    return false;
#else
    const auto& axis=mesh.runtime_faces[d];
    const double value=case_input::reference_binary32_value(x);
    const auto point=std::lower_bound(axis.begin(),axis.end(),value);
    if(point==axis.end() || *point!=value) return false;
    index=int(point-axis.begin());
    return true;
#endif
  }
  const auto axis=[d](Real3 p){ return d==0?p.x:d==1?p.y:p.z; };
  const double low=axis(mesh.lower),high=axis(mesh.upper);
  const double f=(x-low)/(high-low)*cells, nearest=std::round(f);
  if(!(x>=low && x<=high &&
       std::abs(f-nearest)<=32.*std::numeric_limits<double>::epsilon()*std::max(f,1.))) return false;
  index=int(nearest);
  return true;
}
}  // namespace hundun::detail
