// SPDX-License-Identifier: Apache-2.0
#include "mesh_refine_detail.hpp"

#include <cmath>

int main() {
  using hundun::detail::RegridClock;
  constexpr double period=2.e-7;
  RegridClock clock;
  if(!clock.valid(period,0.) || clock.limit(period,0.,2.5e-7)!=period) return 1;
  // Reject the candidate on a copy. A shorter retry has its original target.
  auto trial=clock;
  if(!trial.accept(period,2,period) || clock.accept(period,2,period/4.)) return 2;
  if(!clock.accept(period,2,period/2.) || clock.next(period)!=period) return 3;
  const double below=std::nextafter(period,0.);
  if(!clock.accept(period,2,below) || !clock.valid(period,below)) return 4;
  if(clock.next(period)!=2.*period || clock.elapsed || clock.periods!=1) return 5;
  if(clock.valid(period,2.*period) || clock.valid(period,period/2.)) return 6;
  if(clock.limit(period,period,period/3.)!=period/3.) return 7;
  return 0;
}
