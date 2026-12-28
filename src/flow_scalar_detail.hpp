// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "pdf_transport_detail.hpp"

#include <array>
#include <vector>

namespace hundun::detail {

// Main flow transport uses a centered spatial operator and the density at
// the time midpoint. Keep the spatial source at full weight and accumulate
// the six old-state contributions in their original single-precision order.
inline void centered_time(PdfRow& row, const float* history, int p, int sy,
                          int sz, float rho, float dt) noexcept {
  row.center *= .5f;
  row.xm *= .5f;
  row.xp *= .5f;
  row.ym *= .5f;
  row.yp *= .5f;
  row.zm *= .5f;
  row.zp *= .5f;
  row.rhs += row.xm*history[p-1];
  row.rhs += row.xp*history[p+1];
  row.rhs += row.ym*history[p-sy];
  row.rhs += row.yp*history[p+sy];
  row.rhs += row.zm*history[p-sz];
  row.rhs += row.zp*history[p+sz];
  row.rhs -= row.center*history[p];
  const float rate = rho/dt;
  row.center += rate;
  row.rhs += rate*history[p];
}

// Use exchanged cell diffusivities. Physical boundary values are cleared
// before interpolation here. Each transported variable has its own limiter.
template<class Boundary>
void scalar_faces(const PdfGrid& grid, const PdfLayout& box, float* gamma,
                  const float* value, std::array<float*,3> face, bool tvd,
                  float small, float epsilon, Boundary patch) {
  box.each(0,[&](const int* pos,int p,int) {
    for (int d=0; d<3; ++d) {
      const int s = grid.stride(d);
      const auto& axis = grid.axis[d];
      const bool low = pos[d]==0 && pdf_patch(patch,2*d,pos,0).marker!=-100;
      const bool high = pos[d]==grid.size[d]-1 &&
                        pdf_patch(patch,2*d+1,pos,0).marker!=-100;
      if (low) gamma[p-s] = 0.f;
      if (high) gamma[p+s] = 0.f;
      auto build = [&](int i,bool left,bool right) {
        const float w = axis.weight[i];
        if (!tvd) {
          face[d][i] = w*gamma[i]+(1.f-w)*gamma[i+s];
          return;
        }
        const PdfFace f{w,axis.flux[i+s],axis.metric[d][i],grid.volume[i],
                        left ? 0.f : grid.distance(i-s,s),grid.distance(i,s),
                        right ? 0.f : grid.distance(i+s,s),gamma[i],gamma[i+s],
                        grid.open(i),grid.open(i+s),grid.open(i+2*s)};
        face[d][i] = kTvd.face(f,1,small,epsilon,[&](int,int offset) {
          return value[i+offset*s];
        });
      };
      if (pos[d]==0) build(p-s,low,false);
      build(p,false,high);
    }
  });
}

// The fourth transport solve in a reacting PDF outer iteration advances
// mixture fraction. Enthalpy was already advanced in the PDF sweeps.
// grid.density is the centered carrier density for this stage.
template<class Boundary, class Exchange, class Emit>
bool assemble_scalar(SolverMode mode, const PdfGrid& grid, float dt,
                     float* gamma, const float* value, const float* history,
                     bool tvd, float small, float epsilon, Boundary patch,
                     Exchange exchange, Emit emit) {
  if (mode!=SolverMode::coast || !(dt>0)) return false;
  const auto& n = grid.size;
  const PdfLayout box{n[0],n[1],n[2]};
  for (int p=0; p<box.cells(); ++p)
    gamma[p] = grid.turbulent[p]/.70f+grid.molecular[p]/.70f;
  exchange(gamma);
  std::array<std::vector<float>,3> storage;
  std::array<const float*,3> faces;
  for (int d=0; d<3; ++d) {
    storage[d].resize(box.cells());
    faces[d] = storage[d].data();
  }
  scalar_faces(grid,box,gamma,value,
               {storage[0].data(),storage[1].data(),storage[2].data()},
               tvd,small,epsilon,patch);
  bool valid = true;
  box.each(0,[&](const int* pos,int p,int q) {
    const auto spatial = pdf_spatial(grid,gamma,faces,value,p);
    std::array<PdfBoundary,6> bc{};
    for (int d=0; d<3; ++d) {
      if (pos[d]==0) bc[2*d] = pdf_patch(patch,2*d,pos,0);
      if (pos[d]==grid.size[d]-1) bc[2*d+1] = pdf_patch(patch,2*d+1,pos,0);
      bc[2*d].fluid = grid.open(p-grid.stride(d));
      bc[2*d+1].fluid = grid.open(p+grid.stride(d));
    }
    auto boundary = spatial;
    if (!pdf_boundary(boundary,grid.open(p),bc)) {
      valid = false;
      return;
    }
    if (grid.inlet && grid.inlet[p] && grid.open(p)) {
      if (grid.feed) {
        const float feed=grid.feed_rate(p);
        boundary.center+=feed;
        boundary.rhs+=feed; // The entering fuel stream has Z = 1.
      } else boundary={};
    }
    auto row = boundary;
    centered_time(row,history,p,grid.stride(1),grid.stride(2),grid.density[p],dt);
    emit(p,q,spatial,boundary,row);
  });
  return valid;
}

// Retain the pressure work history throughout the outer iterations. Only
// after the last correction form the rate in Pa/s for the next PDF sweep.
inline float pressure_rate(float incoming, float corrected, float previous,
                           float dt, bool last) noexcept {
  return last ? (corrected-previous)/dt : incoming;
}

}  // namespace hundun::detail
