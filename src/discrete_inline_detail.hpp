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
// Compensate the sum of nonnegative components. The closure species
// can be much smaller than a rounding error in the independent sum.
struct FractionSum {
  double sum{},error{};
  HUNDUN_POINT void add(double y) noexcept {
    const double next=sum+y;
    error+=sum>=y?(sum-next)+y:(y-next)+sum;
    sum=next;
  }
  HUNDUN_POINT double value() const noexcept { return sum+error; }
};

HUNDUN_POINT double smaller(double x,double y) noexcept { return y<x?y:x; }
HUNDUN_POINT double larger(double x,double y) noexcept { return x<y?y:x; }
HUNDUN_POINT double smaller(double x,double y,double z) noexcept { return smaller(smaller(x,y),z); }
HUNDUN_POINT double larger(double x,double y,double z) noexcept { return larger(larger(x,y),z); }
HUNDUN_POINT double larger(double a,double b,double c,double d) noexcept {
  return larger(larger(a,b,c),d);
}
}  // namespace hundun::detail::point
