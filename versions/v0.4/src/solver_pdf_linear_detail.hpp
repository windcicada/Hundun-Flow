// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <new>

namespace hundun::v04::detail {

struct PdfRow {
  float center, xm, xp, ym, yp, zm, zp, rhs;
};

struct PdfResult {
  unsigned iterations;
  float initial, error;
  bool valid;
};

// One workspace per block. All ranks reset it together before the matrix,
// partition or sweep changes. Only the right hand side and the initial
// solution may vary within a group. No Krylov state survives a solve.
struct PdfWorkspace {
  std::unique_ptr<float[]> data;
  std::size_t cells{}, width{}, plane{};
  bool valid{};

  void reset() noexcept { valid = false; }
  bool factored() const noexcept { return valid; }
};

// Single precision BiCGStab with a block-local incomplete factorization.
// All ranks supply identical scale, tol, cap and small. The caller provides
// current x halos. Only preconditioned corrections exchange halos here.
// Preserve FP32 evaluation order with contraction and reassociation disabled.
template<class Comm>
PdfResult solve_pdf(const PdfRow* rows, float* x, int nx, int ny, int nz,
                    float scale, float tol, unsigned cap, float small, Comm& comm,
                    bool allow_best = false, PdfWorkspace* shared = nullptr) {
  constexpr float failure = std::numeric_limits<float>::infinity();
  const std::size_t sy = nx > 0 ? std::size_t(nx)+2 : 0;
  const std::size_t height = ny > 0 ? std::size_t(ny)+2 : 0;
  const std::size_t depth = nz > 0 ? std::size_t(nz)+2 : 0;
  constexpr auto limit = std::numeric_limits<std::ptrdiff_t>::max()/(8*sizeof(float));
  const bool ready = rows && x && sy && height && depth && sy <= limit/height/depth &&
      scale > 0 && std::isfinite(scale) && tol >= 0 && std::isfinite(tol) &&
      small >= 0 && std::isfinite(small);
  const std::size_t sz = sy*height;
  const std::size_t n = ready ? sz*depth : 0;
  PdfWorkspace local;
  auto& work = shared ? *shared : local;
  const bool reuse = work.factored();
  work.reset(); // Only a successful solve can publish a valid factor.
  const bool same = work.data && work.cells == n && work.width == sy && work.plane == sz;
  if (n && !same && !reuse) {
    work.data.reset(new(std::nothrow) float[8*n]);
    work.cells = n;
    work.width = sy;
    work.plane = sz;
  }

  const auto each = [&](auto visit) {
    for (std::size_t k=1; k+1<depth; ++k)
      for (std::size_t j=1; j+1<height; ++j)
        for (std::size_t i=1; i+1<sy; ++i)
          visit(k*sz+j*sy+i);
  };
  // Fold local setup and non-finite residual failures into the first max.
  // A shape change without a collective reset must fail here, before any
  // rank can skip the factor check while a peer tries to enter it.
  float* r = n && (!reuse || same) ? work.data.get() : nullptr;
  float peak = r ? 0.f : failure;
  if (r) each([&](std::size_t q) {
    const auto& a = rows[q];
    r[q] = a.zp*x[q+sz] + a.zm*x[q-sz] + a.xp*x[q+1] + a.xm*x[q-1]
         + a.yp*x[q+sy] + a.ym*x[q-sy] - a.center*x[q] + a.rhs;
    peak = std::isfinite(r[q]) ? std::max(peak, std::abs(r[q])) : failure;
  });
  const float initial = comm.maximum(peak);
  PdfResult result{0, initial, failure, false};
  if (!std::isfinite(initial)) return result;
  result.error = initial/scale;
  if (!std::isfinite(result.error)) return result;
  if (result.error < tol) {
    work.valid = reuse;
    result.valid = true;
    return result;
  }

  float* shadow = r+n;
  float* d = shadow+n;
  float* p = d+n;
  float* v = p+n;
  float* s = v+n;
  float* t = s+n;
  float* best = t+n;
  if (!reuse) std::fill_n(d,n,0.f);
  float bad = 0;
  each([&](std::size_t q) {
    shadow[q] = r[q];
    best[q] = x[q];
    p[q] = v[q] = 0.f;
    if (reuse) return;
    const auto& a = rows[q];
    // The zero diagonal halo excludes off-rank couplings from the factors.
    float pivot = a.center;
    if (d[q-sy]) pivot -= d[q-sy]*a.ym*rows[q-sy].yp;
    if (d[q-1])  pivot -= d[q-1]*a.xm*rows[q-1].xp;
    if (d[q-sz]) pivot -= d[q-sz]*a.zm*rows[q-sz].zp;
    if (pivot > 0) d[q] = 1.f/pivot;
    if (!(d[q] > 0) || !std::isfinite(d[q]+small)) bad = 1;
  });
  if (!reuse && comm.maximum(bad) != 0) return result;

  const auto dot = [&](const float* a, const float* b) {
    float value = 0;
    each([&](std::size_t q) { value += a[q]*b[q]; });
    return comm.sum(value);
  };
  const auto apply = [&](const float* input, float* output) {
    std::fill_n(s,n,0.f);
    each([&](std::size_t q) {
      const auto& a = rows[q];
      s[q] = (input[q] + a.ym*s[q-sy] + a.xm*s[q-1] + a.zm*s[q-sz])*d[q];
    });
    each([&](std::size_t q) { s[q] /= d[q]+small; });
    for (std::size_t k=depth-2; k>0; --k)
      for (std::size_t j=height-2; j>0; --j)
        for (std::size_t i=sy-2; i>0; --i) {
          const auto q = k*sz+j*sy+i;
          const auto& a = rows[q];
          s[q] = (s[q] + a.yp*s[q+sy] + a.xp*s[q+1] + a.zp*s[q+sz])*d[q];
        }
    comm.exchange(s);
    each([&](std::size_t q) {
      const auto& a = rows[q];
      output[q] = a.center*s[q] - a.yp*s[q+sy] - a.ym*s[q-sy]
                - a.xp*s[q+1] - a.xm*s[q-1] - a.zp*s[q+sz] - a.zm*s[q-sz];
    });
  };

  float minimum = initial;
  float rho = 1, alpha = 1, omega = 1;
  while (result.error > tol && result.iterations < cap) {
    ++result.iterations;
    // All scalar breakdown decisions use globally reduced quantities.
    const float denom = omega*rho;
    if (denom == 0 || !std::isfinite(denom)) return result;
    const float ratio = alpha/denom;
    rho = dot(shadow,r);
    const float beta = rho*ratio;
    if (rho == 0 || !std::isfinite(beta)) return result;
    each([&](std::size_t q) { p[q] = r[q]+beta*(p[q]-omega*v[q]); });
    apply(p,v);
    const float projection = dot(shadow,v);
    if (projection == 0 || !std::isfinite(projection)) return result;
    alpha = rho/projection;
    if (!std::isfinite(alpha)) return result;
    each([&](std::size_t q) {
      x[q] += alpha*s[q];
      r[q] -= alpha*v[q];
    });
    apply(r,t);
    const float tr = dot(t,r);
    const float tt = dot(t,t);
    if (!std::isfinite(tr) || !std::isfinite(tt)) return result;
    omega = tt <= small || std::abs(tr) > 2.f*std::abs(tt) ? 1.f : tr/tt;
    peak = 0;
    each([&](std::size_t q) {
      x[q] += omega*s[q];
      r[q] -= omega*t[q];
      peak = std::isfinite(r[q]) && std::isfinite(x[q])
               ? std::max(peak, std::abs(r[q])) : failure;
    });
    const float norm = comm.maximum(peak);
    result.error = norm/scale;
    if (!std::isfinite(result.error)) return result;
    if (norm < minimum) {
      minimum = norm;
      each([&](std::size_t q) { best[q] = x[q]; });
    }
  }
  // Only the auxiliary equation permits recovery at the iteration limit.
  if (result.error > tol) {
    if (!allow_best) return result;
    each([&](std::size_t q) { x[q] = best[q]; });
    result.error = minimum/scale;
  }
  work.valid = true;
  result.valid = true;
  return result;
}

// The transport equations select this stateless solver by equation role.
// Its compact rows have one overlap layer. Without a caller workspace each
// solve is independent. Pressure uses a separate volume-scaled operator.
struct TransportSolver {
  unsigned id;
  const char* name;
  const char* preconditioner;

  template<class Comm>
  PdfResult solve(const PdfRow* rows, float* x, int nx, int ny, int nz,
                  float scale, float tol, unsigned cap, float small, Comm& comm,
                  bool allow_best=false, PdfWorkspace* shared=nullptr) const {
    return solve_pdf(rows,x,nx,ny,nz,scale,tol,cap,small,comm,allow_best,shared);
  }
};

inline constexpr TransportSolver kBicgstab{1U,"bicgstab","dilu"};

} // namespace hundun::v04::detail
