// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "solver_mode_detail.hpp"
#include "solver_pdf_linear_detail.hpp"

#include <vector>

namespace hundun::v04::detail {

// At entry to a new outer sweep noise reduction has already selected the
// transport density. This replaces the moment-based midpoint from chemistry.
inline float centered_density(float transport, float previous) noexcept {
  return .5f*(transport+previous);
}

// Outer patches on this compressible branch either fix the pressure
// correction or eliminate an equal neighbor. Internal partition faces
// are supplied by the same exchange as the pressure solve.
inline void correction_patch(float* dp, int cell, int step, int mark) noexcept {
  if (mark==-100) return;
  dp[cell+step]=(mark==-6 || mark==-60 || mark==-62) ? 0.f : dp[cell];
}

// Pressure rows use the same one-halo layout as the transport solve.
// Keep the unscaled RHS for the error norm. CG solves for an increment
// with a volume-scaled residual and block-local incomplete factorization.
template<class Comm>
PdfResult solve_projection(SolverMode mode, const PdfRow* rows, float* x,
                           const float* volume, const int* fluid,
                           int nx, int ny, int nz, float scale, float tol,
                           unsigned cap, float small, Comm& comm) {
  constexpr float failure = std::numeric_limits<float>::infinity();
  PdfResult result{0,failure,failure,false};
  if (mode!=SolverMode::coast || !rows || !x || !volume || !fluid ||
      nx<=0 || ny<=0 || nz<=0 || !(scale>0 && tol>=0 && small>0)) return result;
  const std::size_t sy=std::size_t(nx)+2, height=std::size_t(ny)+2, depth=std::size_t(nz)+2;
  if (sy>std::numeric_limits<std::ptrdiff_t>::max()/sizeof(PdfRow)/height/depth)
    return result;
  const std::size_t sz=sy*height, count=sz*depth;
  std::vector<PdfRow> matrix(count);
  std::vector<float> r(count), d(count), p(count), z(count), best(count);
  auto each = [&](auto visit) {
    for (std::size_t k=1; k+1<depth; ++k)
      for (std::size_t j=1; j+1<height; ++j)
        for (std::size_t i=1; i+1<sy; ++i) visit(k*sz+j*sy+i);
  };
  float peak=0;
  each([&](std::size_t q) {
    const float vol=std::abs(volume[q]);
    const auto& b=rows[q];
    auto& a=matrix[q];
    a={b.center*vol,b.xm*vol,b.xp*vol,b.ym*vol,b.yp*vol,b.zm*vol,b.zp*vol,b.rhs};
    r[q]=a.rhs*vol;
    best[q]=x[q];
    const float pivot=a.center-d[q-sy]*(a.ym*a.ym)
                       -d[q-1]*(a.xm*a.xm)-d[q-sz]*(a.zm*a.zm);
    if (!(pivot>0 && vol>0 && std::isfinite(pivot) && std::isfinite(r[q])))
      peak=failure;
    else d[q]=1.f/pivot;
    peak=std::max(peak,std::abs(a.rhs));
  });
  float minimum=comm.maximum(peak);
  if (!std::isfinite(minimum)) return result;
  result.initial=minimum;
  result.error=minimum/scale;
  float previous=0;
  while (result.error>tol && result.iterations<cap) {
    each([&](std::size_t q) {
      const auto& a=matrix[q];
      z[q]=(r[q]+a.ym*z[q-sy]+a.xm*z[q-1]+a.zm*z[q-sz])*d[q];
    });
    each([&](std::size_t q) { z[q]/=d[q]+small; });
    for (std::size_t k=depth-2; k; --k)
      for (std::size_t j=height-2; j; --j)
        for (std::size_t i=sy-2; i; --i) {
          const auto q=k*sz+j*sy+i;
          const auto& a=matrix[q];
          z[q]=(z[q]+a.yp*z[q+sy]+a.xp*z[q+1]+a.zp*z[q+sz])*d[q];
        }
    float dot=0;
    each([&](std::size_t q) { dot+=r[q]*z[q]; });
    const float product=comm.sum(dot);
    if (!(product>0 && std::isfinite(product))) return result;
    const float ratio=result.iterations ? product/previous : 0.f;
    each([&](std::size_t q) { p[q]=z[q]+ratio*p[q]; });
    comm.exchange(p.data());
    each([&](std::size_t q) { if (fluid[q]!=1) p[q]=0; });
    dot=0;
    each([&](std::size_t q) {
      const auto& a=matrix[q];
      z[q]=a.center*p[q]-a.yp*p[q+sy]-a.ym*p[q-sy]
           -a.xp*p[q+1]-a.xm*p[q-1]-a.zp*p[q+sz]-a.zm*p[q-sz];
      dot+=p[q]*z[q];
    });
    const float denominator=comm.sum(dot);
    if (!(denominator>0 && std::isfinite(denominator))) return result;
    const float factor=product/denominator;
    peak=0;
    each([&](std::size_t q) {
      x[q]+=factor*p[q];
      r[q]-=factor*z[q];
      const float error=std::abs(r[q]/(volume[q]+small));
      peak=std::isfinite(error) && std::isfinite(x[q]) ? std::max(peak,error) : failure;
    });
    previous=product;
    ++result.iterations;
    const float norm=comm.maximum(peak);
    result.error=norm/scale;
    if (!std::isfinite(result.error)) return result;
    if (norm<minimum) {
      minimum=norm;
      each([&](std::size_t q) { best[q]=x[q]; });
    }
  }
  // On exhaustion the original solver restores the best iterate while
  // retaining the final normalized diagnostic. The caller owns acceptance.
  if (result.error>tol)
    each([&](std::size_t q) { x[q]=best[q]; });
  result.valid=true;
  return result;
}

}  // namespace hundun::v04::detail
