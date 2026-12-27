// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <cmath>

#if defined(__CUDACC__)
#define HUNDUN_POINT __host__ __device__ inline
#else
#define HUNDUN_POINT inline
#endif

namespace hundun::detail::point {
HUNDUN_POINT bool finite_value(double x) noexcept {
#ifdef __CUDA_ARCH__
  return ::isfinite(x);
#else
  return std::isfinite(x);
#endif
}
HUNDUN_POINT double smaller(double x,double y) noexcept { return y<x?y:x; }
HUNDUN_POINT double larger(double x,double y) noexcept { return x<y?y:x; }
HUNDUN_POINT double smaller(double x,double y,double z) noexcept { return smaller(smaller(x,y),z); }
HUNDUN_POINT double larger(double x,double y,double z) noexcept { return larger(larger(x,y),z); }
HUNDUN_POINT double larger(double a,double b,double c,double d) noexcept {
  return larger(larger(a,b,c),d);
}
}  // namespace hundun::detail::point
