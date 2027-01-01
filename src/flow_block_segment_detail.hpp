// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_ark_detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace hundun::detail::block_ark::segment {

// h = H/6 throughout. The physical duration of each interval is 2h.
// Arrays use block_ark's signed, volume-normalized rate layout. They and
// the previous physical endpoint must be disjoint from the output storage.
// S0, S1 and S2 are the actual retained advective corrections. S1 remains
// immutable until construction of the third RHS. No endpoint is published.
[[nodiscard]] inline bool known(unsigned level,double h,const GasConserved& previous,
                                const double* last_slow,const double* first_slow,
                                GasConserved& out) noexcept {
  if(level<1 || level>3 || !(h>0.) || !std::isfinite(h) || !last_slow ||
     (level==3 && !first_slow)) return false;
  if(!write_trial(previous,out,[&](double v,std::size_t k) {
       const double c=level==3?3.*last_slow[k]-2.*first_slow[k]:last_slow[k];
       return v+h*c;
     })) return false;
  // B is algebraic. It may have a negative component. W = B + h I must
  // still pass the complete physical trial and pressure checks.
  for(std::size_t j=0;j<out.species_density.size;++j)
    if(!std::isfinite(out.species_density.data[j])) return false;
  return true;
}

// Pass F_i = I_i + retained S_i from the accepted complete assembly.
// As in block_ark::accept, success still requires a separate gas.recover,
// collective checks and a fresh physical endpoint scan by the caller.
[[nodiscard]] inline bool end(double h,const GasConserved& previous,const double* full,
                              GasConserved& out) noexcept {
  if(!(h>0.) || !std::isfinite(h) || !full) return false;
  return write_trial(previous,out,[&](double v,std::size_t k) {
    return v+(2.*h)*full[k];
  }) && admissible(out);
}

// For one partial density, including the dependent species. The first
// limit protects V_i, the second B_(i+1). Unused entries are ignored.
// i = 0: next = V0.  i = 1: both = V0+2h I1.
// i = 2: endpoint = V1+2h I2, next = endpoint-2h S1.
// i = 3: endpoint = V2+2h I3. The stored S1 is never limited again.
struct Bases { double endpoint{},next{}; };

inline Bases bases(unsigned i,double h,double previous,double implicit,
                   double first_slow) noexcept {
  if(!i) return {0.,previous};
  const double v=previous+(2.*h)*implicit;
  return {v,i==2?v-(2.*h)*first_slow:v};
}

struct Allowance {
  double keep{1.};
  bool seed{};
  bool negative_base{};
};

// rate is current S_i [kg/(m3 s)], debit the sum of OUTGOING face
// corrections only [kg/s], volume [m3]. No credit for incoming terms.
// For each physical face use one common minimum over all donor-side
// components. A negative base is diagnostic, not evidence of positivity.
// Combine the seed flag collectively before revisiting any faces.
[[nodiscard]] inline bool allowance(unsigned i,double h,Bases low,double rate,
                                    double debit,double volume,Allowance& out) noexcept {
  if(i>3 || !(h>0.) || !(volume>0.) || !(debit>=0.) ||
     !std::isfinite(h) || !std::isfinite(volume) ||
     !std::isfinite(rate) || !std::isfinite(debit)) return false;
  out={};
  const auto reserve=[&](double base,double span) {
    const double candidate=base+span*rate;
    const double loss=(span/volume)*debit;
    if(!std::isfinite(base) || !std::isfinite(candidate) || !std::isfinite(loss)) return false;
    out.seed|=candidate<0. && rate<0.;
    out.negative_base|=base<0.;
    if(loss>0. && base<loss) {
      constexpr double margin=32.*std::numeric_limits<double>::epsilon();
      out.keep=std::min(out.keep,std::max(0.,base/loss-margin));
    }
    return true;
  };
  if(i && !reserve(low.endpoint,2.*h)) return false;
  return i==3 || reserve(low.next,(2.*i+1.)*h);
}

}  // namespace hundun::detail::block_ark::segment
