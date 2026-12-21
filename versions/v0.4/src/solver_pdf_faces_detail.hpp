// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <algorithm>
#include <cmath>
#include <utility>

namespace hundun::v04::detail {

// Face between offsets 0 and 1. Weight, normal metric and signed volume
// belong to cell 0, mass flux to the face indexed by cell 1.
struct PdfFace {
  float weight, flux, metric, volume;
  float left_distance, center_distance, right_distance;
  float left_gamma, right_gamma;
  int left_flag=1, right_flag=1, next_flag=1;
};

inline float pdf_distance(float dx, float dy, float dz) noexcept {
  return std::sqrt(dx*dx+dy*dy+dz*dz);
}

// Read q(component, offset) from the beginning of this field sweep. The
// components share one diffusivity, including the enthalpy contribution.
// Set the outer spacing to zero where a physical boundary ends the stencil.
template<class Read>
float pdf_face(const PdfFace& f, int components, float small, float uround, Read q) {
  const float w=f.weight;
  float gamma=w*f.left_gamma+(1.f-w)*f.right_gamma;
  if (f.left_flag==0 && f.right_flag==1) gamma=f.right_gamma;
  if (f.left_flag==1 && f.right_flag==0) gamma=f.left_gamma;
  gamma=std::max(0.f,gamma);

  // The immersed-boundary test checks offsets 0, 1, 2 even for positive
  // flux. A blocked stencil selects the right slope, not zero diffusion.
  const bool left=f.flux*f.volume>0.f && f.left_flag==1 &&
                  f.right_flag==1 && f.next_flag==1;
  const float ds=left ? f.left_distance : f.right_distance;
  const float weight=left ? 1.f-w : w;
  // Preserve the reference single-precision product before division.
  const float scale=weight*std::abs(f.flux)/f.metric;
  if (scale<=gamma) return gamma;
  if (ds==0.f) return scale;

  for (int c=0; c<components; ++c) {
    const float a=q(c,0), b=q(c,1);
    const float neighbor=q(c,left ? -1 : 2);
    const float center=(b-a)/f.center_distance;
    const float outer=(left ? a-neighbor : neighbor-b)/ds;
    const float eps=std::max(small,uround*std::max(std::abs(center),std::abs(outer)));
    const float ratio=outer/(center+std::copysign(eps,center));
    const float limit=1.f-std::clamp(2.f*ratio,0.f,1.f);
    gamma=std::max(gamma,scale*limit);
  }
  return gamma;
}

// COAST stores an equation's TVD switch as a logical, independently of
// the diagnostic ID. Zero keeps the centered interpolation. Recompute the
// limiter on each sweep from the current scalar and the two halo layers.
struct TvdScheme {
  unsigned id;
  const char* name;
  int flag;

  constexpr bool selected(int value) const noexcept { return value==flag; }
  constexpr bool supports(int value) const noexcept { return value==0 || selected(value); }

  template<class Read>
  float face(const PdfFace& f, int components, float small, float epsilon, Read&& q) const {
    return pdf_face(f,components,small,epsilon,std::forward<Read>(q));
  }
};

inline constexpr TvdScheme kTvd{1U,"tvd",1};

}  // namespace hundun::v04::detail
