// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "types.hpp"

#include <cmath>
#include <cstdint>
#include <limits>

namespace hundun::detail {

// Half-open level-zero indices. Geometry protection and initial material
// regions are independent: selecting a refinement box never resets a state.
struct FineBox {
  Int3 lower{},upper{};
  bool keep{};
};

// Physical tag times stay on the lattice k*period even if the maximum
// number of accepted steps forces an intervening check.
struct RegridClock {
  std::uint64_t periods{};
  unsigned elapsed{};

  double next(double period) const noexcept {return (double(periods)+1.)*period;}
  static double roundoff(double target) noexcept {
    return 8.*std::numeric_limits<double>::epsilon()*target;
  }
  bool valid(double period,double time) const noexcept {
    const auto target=next(period);
    const auto tol=roundoff(target);
    return std::isfinite(target) && period>2.*tol &&
           double(periods)*period<=time+tol && target-time>tol;
  }
  double limit(double period,double time,double proposed) const noexcept {
    const auto target=next(period);
    // Never enlarge a trial or insert a step just to absorb one ulp.
    return time+proposed>target+roundoff(target)?target-time:proposed;
  }
  // Update a copy only. Publish it together with an accepted hierarchy.
  bool accept(double period,unsigned interval,double time) noexcept {
    const auto target=next(period);
    const bool due=target-time<=roundoff(target);
    ++elapsed;
    if(!due && elapsed<interval) return false;
    if(due) ++periods;
    elapsed=0;
    return true;
  }
};

}  // namespace hundun::detail
