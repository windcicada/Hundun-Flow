// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "pdf_shared_detail.hpp"
#include "io_coast_detail.hpp"
#include "pdf_counter_detail.hpp"

#include <cmath>
#include <stdexcept>

namespace hundun::detail {

void SharedMix::bind(CoastBlock& a) {
  if (a.pdf.fields!=4 || !control)
    throw std::runtime_error("shared closure needs four physical fields");
  const auto& id=phase.identity();
  const auto& w=id.molecular_weights_kg_per_kmol;
  const int n=a.pdf.species, nitrogen=phase.index("N2");
  oxygen=phase.index("O2");
  z.assign(n,0.);
  bilger.assign(n,0.);
  for (std::size_t j=0;j<id.element_names.size();++j) {
    const auto& e=id.element_names[j];
    for (int k=0;k<n;++k) {
      const double count=id.element_counts[k*id.element_names.size()+j];
      if (e=="C") z[k]=count;
      bilger[k]+=count*(e=="C" ? 2. : e=="H" ? .5 : e=="O" ? -1. : 0.);
    }
  }
  constexpr double ratio=.264f;
  if (paired()) {
    const auto* ref=a.arrays.at("two_stream").get<double>(6*n+5);
    for (int j=0;j<6*n+5;++j) if (!std::isfinite(ref[j]))
      throw std::runtime_error("nonfinite research reference");
    for (int j=0;j<n;++j)
      if (std::abs(ref[2*n+j]-w[j])>2.e-6*w[j])
        throw std::runtime_error("molecular weight differs from archived reference");
    const auto lo=ref[3*n],hi=ref[3*n+1];
    if (lo==hi || ref[6*n+3]!=oxygen || ref[6*n+2]<0 || ref[6*n+2]>=n)
      throw std::runtime_error("invalid archived oxidizer or scalar endpoints");
    fuel=int(ref[6*n+2]);
    consumed=ref[6*n+4];
    if (consumed<0.) throw std::runtime_error("invalid mass threshold");
    weights.assign(ref,ref+n);
    reaction.assign(ref+3*n+2,ref+4*n+2);
    lean.assign(ref+4*n+2,ref+5*n+2);
    rich.assign(ref+5*n+2,ref+6*n+2);
    offset=-lo/(hi-lo);
    for (int j=0;j<n;++j) z[j]=ref[n+j]/(hi-lo);
  } else if (bluff()) {
    // Propane observer defined by the original premix at phi=0.85.
    fuel=phase.index("C3H8");
    basis=w[fuel]+(5./.85)*(w[oxygen]+w[nitrogen]/ratio);
  } else {
    // The jet observer measures carbon relative to the two feed
    // streams, not to pure fuel and air. The slope can be negative.
    fuel=phase.index("CH4");
    basis=(.06846*w[fuel]+.19558*w[oxygen]+.73596*w[nitrogen])/.06846;
    const double pilot=.08633/(.08633*w[phase.index("CO2")]+.17266*w[phase.index("H2O")]+
                               .72183*w[nitrogen]+.01918*w[oxygen]);
    offset=-pilot/(1./basis-pilot);
    for (auto& b:z) b/=(1./basis-pilot);
  }
  const double o=2./(w[oxygen]+w[nitrogen]/ratio);
  const double span=bilger[fuel]/w[fuel]+o;
  if (!(span>o)) throw std::runtime_error("invalid fuel reference for mixture fraction");
  for (auto& x:bilger) x/=span;
  air=o/span;
  if (bluff()) {z=bilger;offset=air;}
}

bool SharedMix::noise(CoastBlock& a) const {
  const int step=*a.i("istep"),age=step-control.first,scale=control.refine;
  if (*a.i("last_mix")!=step-1 || age<0 || a.dt!=control.dt) return false;
  auto* sample=a.f("xrand");
  for (int d=1;d<=3;++d)
    for (int pair=1;pair<=a.pdf.fields/2;++pair) {
      const auto sign=[&](int level,int divisor) {
        return counter_sign(control.seed+7919LL*level,control.first+age/divisor,pair,d);
      };
      float y=sign(0,scale);
      for (int div=scale,level=1;div>1;div/=2,++level) {
        const float bridge=sign(level,div);
        y=(y+((age/(div/2))%2 ? -bridge : bridge))/std::sqrt(2.f);
      }
      const int j=(d-1)*a.pdf.fields+2*(pair-1);
      sample[j]=y;
      sample[j+1]=-y;
    }
  return true;
}
}  // namespace hundun::detail
