// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "bc_pdf_detail.hpp"
#include "pdf_mix_iem_detail.hpp"
#include "discrete_tvd_detail.hpp"

#include <array>
#include <cstddef>

namespace hundun::detail {

// Cell and face views use x-fast storage with two halo layers, including
// partition overlaps. A face metric is indexed on the low side, its flux
// on the high side. Signed volumes and metrics retain their input signs.
struct PdfAxis {
  const float *weight, *flux, *coordinate;
  std::array<const float*,3> metric;
};

struct PdfGrid {
  std::array<int,3> size;
  std::array<PdfAxis,3> axis;
  const float *volume, *density, *molecular, *turbulent;
  const float *fluid;
  const int *marker;
  const unsigned char* inlet; // Immersed inlet owners, not ordinary fluid walls.
  const float* pressure_rate;
  std::array<const float*,3> velocity, gradient;
  const float* feed{};     // imposed PDF composition [kmol/kg] and h [J/kg]
  const float* supply{};   // imposed +y mass flux [kg/s]

  float feed_rate(int p) const {
    return open(p-stride(1)) ? 0.f : supply[p]/std::abs(volume[p]);
  }

  int stride(int d) const {
    return d == 0 ? 1 : (d == 1 ? size[0]+4 : (size[0]+4)*(size[1]+4));
  }

  bool open(int p) const { return fluid[p] >= .5f; }

  float distance(int p, int s) const {
    auto delta = [&](int d) {
      const float* x = axis[d].coordinate;
      return x[p+s]-x[p];
    };
    return pdf_distance(delta(0),delta(1),delta(2));
  }

  float work(int p, float rhs) const {
    if (!pressure_rate || !open(p)) return rhs;
    if (marker[p] == 3 || marker[p] == 4) return rhs;
    for (int d=0; d<3; ++d)
      if (!open(p-stride(d)) || !open(p+stride(d))) return rhs;
    // The paired executable applies one interface guard to both terms.
    rhs += pressure_rate[p];
    for (int d=0; d<3; ++d) rhs += velocity[d][p]*gradient[d][p];
    return rhs;
  }
};

// One component. All components retain their own time history for both
// passes. The auxiliary field has no stochastic forcing.
struct PdfScalar {
  float* value;
  const float *history, *noise;
  float scale, tolerance;
  unsigned limit;
};

// Current parcel exchange. One halo matches the compact row index.
struct PdfLiquid {
  const float *mass, *heat;
  int vapor;
  float weight;
};

struct DeviceRun;
struct PdfTime {
  float dt, small, epsilon;
  comb::PdfIem mixing;
  bool split{};
  const PdfLiquid* liquid{};
  // Species coefficients at the accepted time level, in cell-major
  // mechanism order. Both are absent on the initial shared sweep.
  const float *cd{}, *root{};
  bool current_overlap{}; // Use the just-solved plane in the next TVD stencil.
  DeviceRun* device{};
};

// Boundary queries take face number, two transverse coordinates (zero
// based, cyclic), and scalar index. Return -100 on partition boundaries.
template<class Boundary>
PdfBoundary pdf_patch(Boundary& patch, int face, const int* pos, int slot) {
  const int d = face/2;
  return patch(face,pos[(d+1)%3],pos[(d+2)%3],slot);
}

template<class Boundary>
std::array<PdfBoundary,6> scalar_boundaries(const PdfGrid& grid,Boundary& patch,
                                            const int* pos,int p,int slot) {
  std::array<PdfBoundary,6> bc{};
  for (int d=0; d<3; ++d) {
    if (pos[d]==0) bc[2*d]=pdf_patch(patch,2*d,pos,slot);
    if (pos[d]==grid.size[d]-1) bc[2*d+1]=pdf_patch(patch,2*d+1,pos,slot);
    bc[2*d].fluid=grid.open(p-grid.stride(d));
    bc[2*d+1].fluid=grid.open(p+grid.stride(d));
  }
  return bc;
}

template<std::size_t N>
inline std::array<float,N> pdf_cross(const PdfGrid& grid, const float* gamma,
                                     const std::array<const float*,N>& values, int d, int p) {
  const auto& a = grid.axis[d];
  const int s = grid.stride(d);
  const float w = a.weight[p];
  const float g = w*gamma[p]+(1.f-w)*gamma[p+s];
  std::array<float,N> flux{};
  for (int t=0; t<3; ++t) {
    if (t == d) continue;
    const int r = grid.stride(t);
    const float weight = a.metric[t][p]*g;
    for (std::size_t j=0; j<N; ++j) {
      const auto* x = values[j];
      const float slope = .25f*(x[p+r]+x[p+s+r]-x[p-r]-x[p+s-r]);
      flux[j] += weight*slope;
    }
  }
  return flux;
}

// One stencil, independent non-orthogonal corrections in component order.
template<std::size_t N>
inline PdfRow pdf_spatial(const PdfGrid& grid, const float* gamma,
                          const std::array<const float*,3>& faces,
                          const std::array<const float*,N>& values, int p,
                          std::array<float,N>& rhs,
                          const PdfBoundary* scalar=nullptr) {
  PdfRow a{};
  float* link[] = {&a.xm,&a.xp,&a.ym,&a.yp,&a.zm,&a.zp};
  for (int d=0; d<3; ++d) {
    const int s = grid.stride(d);
    const auto& dir = grid.axis[d];
    const auto diffusion = [&](int i) { return dir.metric[d][i]*faces[d][i]; };
    *link[2*d] = (diffusion(p-s)+dir.weight[p-s]*dir.flux[p])/grid.volume[p];
    *link[2*d+1] = (diffusion(p)-(1.f-dir.weight[p])*dir.flux[p+s])/grid.volume[p];
    // The cross term is explicit. Deleting a link in pdf_boundary
    // cannot remove a flux already added to the right-hand side.
    const auto hi = scalar && scalar[2*d+1].no_diffusion()
        ? std::array<float,N>{} : pdf_cross(grid,gamma,values,d,p);
    const auto lo = scalar && scalar[2*d].no_diffusion()
        ? std::array<float,N>{} : pdf_cross(grid,gamma,values,d,p-s);
    for (std::size_t j=0; j<N; ++j) rhs[j] += (hi[j]-lo[j])/grid.volume[p];
  }
  a.center = a.xp+a.xm+a.yp+a.ym+a.zp+a.zm;
  a.rhs = rhs[0];
  return a;
}

inline PdfRow pdf_spatial(const PdfGrid& grid, const float* gamma,
                          const std::array<const float*,3>& faces,
                          const float* x, int p, const PdfBoundary* scalar=nullptr) {
  std::array<float,1> rhs{};
  return pdf_spatial(grid,gamma,faces,std::array<const float*,1>{x},p,rhs,scalar);
}

inline void pdf_time(PdfRow& row, const PdfGrid& grid, const PdfTime& time,
                     int p, float past, float beta, const float* target) {
  const float rate = grid.density[p]/time.dt;
  row.center += rate;
  row.rhs += rate*past;
  if (target) {
    row.center += beta;
    row.rhs += beta*target[p];
  }
}

}  // namespace hundun::detail
