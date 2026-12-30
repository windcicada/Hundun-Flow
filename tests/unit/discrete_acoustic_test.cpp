// SPDX-License-Identifier: Apache-2.0
#include "discrete_acoustic_detail.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>

namespace {
using namespace hundun::detail::ark;
using Z=std::complex<double>;

void check(bool ok) {
  if (!ok) std::exit(1);
}

Z advance(Z explicit_rate,Z implicit_rate) {
  const Z sum=explicit_rate+implicit_rate;
  const Z a=1.;
  const auto b=known(1,a,1.,a*sum,a*explicit_rate,Z{},Z{})/(1.-gamma_ark*implicit_rate);
  const auto c=known(2,a,1.,a*sum,a*explicit_rate,b*sum,b*explicit_rate)/
               (1.-gamma_ark*implicit_rate);
  return accept(a,1.,a*sum,b*sum,c*sum);
}
}  // namespace

int main() {
  using namespace hundun::detail::ark;
  check(abscissa(0)==0. && abscissa(1)==2.*gamma_ark && abscissa(2)==1.);
  check(diagonal(0)==0. && diagonal(1)==gamma_ark && diagonal(2)==gamma_ark);
  // Q0 and the actual stage volume flux have opposite signs.
  const double slow=upwind(3.,2.,5.),full=upwind(-4.,2.,5.);
  check(slow==6. && full==-20. && slow+(full-slow)==full);
  check(upwind(4.,5.,2.)==-full);
  check(normal(3.,5.,10.,10.,320.)==4.);
  check(normal(5.,-5.,10.,0.,320.)<0.);
  // No pressure history may be dropped when the first diagonal is zero.
  const double cfl=6.982;
  const double pi_mode=-2.*cfl;
  const double g=advance(0.,pi_mode).real();
  check(g<0. && std::abs(g)<.2);
  const Z z{0.,.342736};
  const Z exact=(1.+(1.-2.*gamma_ark)*z)/std::pow(1.-gamma_ark*z,2);
  check(std::abs(advance(0.,z)-exact)<5.e-16);
  double previous{};
  for (const int n:{8,16,32}) {
    const Z a{-.2,.3},b{-.7,-.5};
    const double error=std::abs(std::pow(advance(a/double(n),b/double(n)),n)-std::exp(a+b));
    if (previous) check(previous/error>3.8 && previous/error<4.2);
    previous=error;
  }
  // The final explicit weights are not the last explicit row.
  const double stage=known(2,1.,.1,2.,2.,4.,4.);
  const double updated=accept(1.,.1,2.,4.,8.);
  check(std::abs(stage-updated)>.01);
  double inward=0.,outward=0.;
  for (unsigned k=0;k<3;++k) {
    const double rate=k==1?-3.:2.;
    inward+=weight(k)*std::max(0.,rate);
    outward+=weight(k)*std::max(0.,-rate);
  }
  check(inward>0. && outward>0. && std::abs(inward-outward-accept(0.,1.,2.,-3.,2.))<1.e-15);
  std::printf("stage_weights=ok split=ok reversal=ok checker=%.9g wave=%.9g order=ok\n",
              g,std::abs(exact));
}
