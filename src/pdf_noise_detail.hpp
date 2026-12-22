// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "flow_grid_detail.hpp"
#include "turb_vreman_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace hundun::detail {

// The immersed scalar gradient zeros a computational derivative when
// either neighbor is blocked. It does not extrapolate pressure jumps.
inline CorrectionGrid::Vector noise_gradient(const CorrectionGrid& g, int p,
                                              const float* value) {
  auto delta = [&](int s) {
    if (g.flag[p]!=1 || g.flag[p-s]!=1 || g.flag[p+s]!=1) return 0.f;
    return .5f*(value[p+s]-value[p-s]);
  };
  const auto i = g.tangent(p,g.stride[0]);
  const auto j = g.tangent(p,g.stride[1]);
  const auto k = g.tangent(p,g.stride[2]);
  const float di = delta(g.stride[0]), dj = delta(g.stride[1]), dk = delta(g.stride[2]);
  // Form the unsigned minors before applying their alternating signs.
  // Keeping both subtractions in y preserves signed zero at rest.
  const float xx = j[1]*k[2]-k[1]*j[2], yx = i[1]*k[2]-k[1]*i[2], zx = i[1]*j[2]-j[1]*i[2];
  const float xy = j[0]*k[2]-k[0]*j[2], yy = i[0]*k[2]-k[0]*i[2], zy = i[0]*j[2]-j[0]*i[2];
  const float xz = j[0]*k[1]-k[0]*j[1], yz = i[0]*k[1]-k[0]*i[1], zz = i[0]*j[1]-j[0]*i[1];
  const float det = i[0]*xx-j[0]*yx+k[0]*zx;
  return {di*(xx/det)-dj*(yx/det)+dk*(zx/det),
          dj*(yy/det)-di*(xy/det)-dk*(zy/det),
          di*(xz/det)-dj*(yz/det)+dk*(zz/det)};
}

// Random signs are supplied by the step
// controller, with the field index varying fastest in each direction.
template<class View>
bool stochastic_source(View& a,float resolution=0.f) {
  const int fields=a.pdf.fields, components=a.pdf.components, main_fields=a.pdf.flow;
  if (!(a.dt>0.f) || (a.has("ibm_sharp_wall_g1") && *a.i("ibm_sharp_wall_g1")))
    return false;
  const auto g = flow_grid(a);
  const auto* sign = a.f("xrand");
  const auto* fluid = a.f("imbflag_real");
  const auto* turbulent = a.f("gam_sgs");
  const auto* molecular = a.f("visc");
  const auto* state = a.f("f")+main_fields*a.n;
  auto* source = a.f("stochastic_source");
  std::fill_n(source,std::size_t(a.n)*(fields+1)*components,0.f);
  const auto* schmidt=a.has("spray_schmidt") ? a.f("spray_schmidt") : nullptr;
  const bool baseline = !a.has("pdf_mix_model") || *a.i("pdf_mix_model")==0;

  // Physical cells adjacent to external patches participate in the
  // extrema. The boundary mask is applied after the common limiter.
  std::vector<float> low(fields*components), high(fields*components);
  for (int c=0; c<fields*components; ++c) {
    const auto* value = state+(components+c)*a.n;
    float lo = std::numeric_limits<float>::max(), hi = -lo;
    for (int i=0; i<a.nx; ++i)
      for (int j=0; j<a.ny; ++j)
        for (int k=0; k<a.nz; ++k) {
          const int p = i+2+(j+2)*a.sy+(k+2)*a.sz;
          if (g.flag[p]!=1) continue;
          lo = std::min(lo,value[p]);
          hi = std::max(hi,value[p]);
        }
    high[c] = a.maximum(hi);
    low[c] = a.minimum(lo);
    if (c%components!=components-1) low[c] = std::max(0.f,low[c]);
  }

  std::array<std::vector<float>,3> grad;
  for (auto& v : grad) v.resize(a.n);
  for (int c=0; c<fields*components; ++c) {
    const int field = c/components;
    const auto* value = state+(components+c)*a.n;
    auto* rhs = source+(components+c)*a.n;
    a.each([&](int p,int,int,int) {
      if (g.flag[p]!=1) return;
      const auto v = noise_gradient(g,p,value);
      for (int d=0; d<3; ++d) grad[d][p] = v[d];
    });
    for (auto& v : grad) exchange_inner(a,v.data());
    a.each([&](int p,int,int,int) {
      if (g.flag[p]!=1) return;
      const float rho = g.density[p];
      const float gamma = schmidt ? turbulent[p]/.7f+molecular[p]/(*schmidt)
                          : baseline ? turbulent[p]/.5f+molecular[p]/.7f
                                   : (turbulent[p]+molecular[p])/.7f;
      const float speed = std::sqrt(2.f*gamma/(rho*a.dt));
      const auto term = [&](int d) { return rho*sign[d*fields+field]*speed*grad[d][p]; };
      rhs[p] = term(0)+term(1)+term(2);
    });
  }

  // Optional scratch for the four-field spray commit only. Evaluate
  // the limiter at both signs of the *same* draw, without advancing RNG.
  float* odd=a.has("spray_odd") ? a.f("spray_odd") : nullptr;
  if (odd && (fields!=4 || components!=8 || resolution!=0.f)) return false;
  bool valid = true;
  flow_each(a,[&](int p,const auto& marks,const auto&) {
    const bool masked = fluid[p]!=1.f ||
        std::any_of(marks.begin(),marks.end(),[](int mark) { return mark!=-100; });
    if (g.flag[p]!=1) return;
    const float scale = a.dt/g.density[p];
    for (int f=0; f<fields; ++f) {
      float factor = 1.f, reverse = 1.f;
      bool local = false;
      for (int s=0; s<components; ++s) {
        const int c = f*components+s, q = p+(components+c)*a.n;
        const float x = state[q], delta = scale*source[q];
        if (!std::isfinite(delta)) valid = false;
        if (odd) {
          if (delta>0.f && x-delta<low[c])
            reverse=std::min(reverse,std::max(0.f,(x-low[c])/delta));
          if (delta<0.f && x-delta>high[c])
            reverse=std::min(reverse,std::max(0.f,(x-high[c])/delta));
        }
        if (delta>0.f && x+delta>high[c])
          factor = std::min(factor,std::max(0.f,(high[c]-x)/delta));
        else if (delta<0.f && x+delta<low[c]) {
          // A species below the molar integration resolution can hit
          // zero even for a subnormal increment. Bound it separately
          // without switching off the whole field's enthalpy gradient.
          if (resolution>0.f && s+1<components && x<resolution) {
            local = true;
            factor = std::min(factor,(resolution-low[c])/(-delta));
          } else {
            factor = std::min(factor,std::max(0.f,(low[c]-x)/delta));
          }
        }
      }
      for (int s=0; s<components; ++s) {
        const int c=f*components+s, q=p+(components+c)*a.n;
        auto& v = source[q];
        // (limited(+W) - limited(-W)) / 2, in state units.
        if (odd) odd[p+c*a.n]=masked ? 0.f : (.5f*(factor+reverse))*(scale*v);
        v = masked ? 0.f : factor*v;
        if (local && s+1<components && v<0.f && state[q]<resolution &&
            state[q]+scale*v<low[c]) {
          v = std::min(0.f,(low[c]-state[q])/scale);
          if (state[q]+scale*v<low[c]) v = std::nextafter(v,0.f);
        }
      }
    }
  });
  return a.maximum(valid ? 0.f : 1.f)==0.f;
}

}  // namespace hundun::detail
