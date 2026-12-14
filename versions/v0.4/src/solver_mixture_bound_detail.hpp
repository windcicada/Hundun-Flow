// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09
#pragma once
#include "solver_equation_detail.hpp"
#include "hundun/v04_ibm.hpp"

namespace hundun::v04::detail {
// A directed mass flux can only drive its donor's neighbour coefficient
// D - phi_out*(1-owner) negative. The receiver already has a positive
// convective contribution. A second violation restores all incident faces.
// Both owners use the same oriented face and the same exchanged marks.
inline bool requires_upwind_bound(double phi, double low, double high,
                                  bool donor_only) noexcept {
  if (phi == 0.) return false;
  if (!donor_only) return low != 0. || high != 0.;
  return low == 2. || high == 2. || (phi > 0. ? low : high) != 0.;
}

inline double advance_transport_bound(double mark, bool donor_only) noexcept {
  return donor_only && mark != 0. ? 2. : 1.;
}

// Repair a frozen high-order candidate by raising the COMMON face conductance
// around inadmissible cells to its upwind value. Both face owners exchange the
// cell mask before this call. Every species and h then solve again from the
// same accepted history; no cell value or conserved inventory is clipped.
inline Status constrain_mixture_bounds(const CartesianKernelPlan& kernels,
    ConstFieldView marked, ConstFieldView gamma, ConstFaceFluxView flux,
    FaceFluxView extra, const IbmEquationInterfacePlan* immersed,
    bool donor_only = false) noexcept {
  const auto cells=kernels.cells();
  if(!valid_cell_view(marked,cells,0,1,1) || !valid_cell_view(gamma,cells,0,1,1))
    return {StatusCode::invalid_plan,17876};
  const std::array<ConstFaceFieldView,3> mass{flux.x,flux.y,flux.z};
  const std::array<FaceFieldView,3> faces{extra.x,extra.y,extra.z};
  // Inputs and the writable coefficient storage belong to the immediately
  // preceding prepare_cartesian_mixture_transport call.
  for(unsigned a=0;a<3;++a) {
    const auto axis=static_cast<CartesianAxis>(a);
    for(int z=0;z<faces[a].extents.z;++z)
      for(int y=0;y<faces[a].extents.y;++y)
        for(int x=0;x<faces[a].extents.x;++x) {
          const Int3 face{x,y,z};auto lower=face;
          (a==0 ? lower.x : a==1 ? lower.y : lower.z)--;
          const double low=marked.unchecked(lower,0), high=marked.unchecked(face,0);
          if(low==0 && high==0)continue;
          const auto normal=a==0 ? x : a==1 ? y : z;
          const double phi=mass[a].unchecked(face);double imposed{};
          if(!requires_upwind_bound(phi,low,high,donor_only) ||
              kernels.physical_inlet_material(a,normal) ||
              (immersed && immersed->prescribed_face_flux(axis,face,imposed)))continue;
          const double weight=interpolate_face(kernels,axis,normal,1.,0.);
          const double physical=positive_transmissibility(kernels,gamma,axis,face);
          const double upwind=(phi>0 ? 1-weight : weight)*std::abs(phi);
          const double value=std::max(faces[a].unchecked(face),upwind-physical);
          if(!std::isfinite(value) || value<0)return {StatusCode::numerical_failure,17877};
          faces[a].unchecked(face)=value;
        }
  }
  return {};
}
} // namespace hundun::v04::detail
