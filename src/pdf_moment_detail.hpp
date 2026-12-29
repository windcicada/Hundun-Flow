// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "pdf_state_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>

namespace hundun::detail {

using MomentCell=PdfState<7,4>;

// Round a sub-ULP correction toward the staged moment. Both values must
// bracket the exact target. The interval is specific to this species,
// so a major component cannot hide a resolved change of a trace.
inline float moment_target(double target,float previous) noexcept {
  const float nearest=float(target);
  if(previous>0.f && nearest>0.f &&
     ((previous<target && target<nearest) || (nearest<target && target<previous)) &&
     std::nextafter(previous,nearest)==nearest)return previous;
  return nearest;
}

struct CoastBlock;
struct ReactingFields;
bool align_moment(CoastBlock&,const ReactingFields&,const MomentCell::Moles&,float&);

// Near a tie, subtracting top from every trace and then comparing
// rounded differences can re-admit a removed field. Instead place the
// origin at the weakest retained field. Test each sorted prefix at most
// once, subtracting the largest value from the prescribed sum first.
inline bool project_trace(MomentCell::Ensemble& y,int j,double total) {
  std::array<double,std::tuple_size_v<MomentCell::Ensemble>> sorted{};
  for(std::size_t i=0;i<sorted.size();++i) sorted[i]=y[i][j];
  std::sort(sorted.begin(),sorted.end(),[](double a,double b){return a>b;});
  for(std::size_t n=sorted.size();n>0;--n) {
    const double pivot=sorted[n-1];
    double remaining=n==1 ? total : (total-sorted[0])+pivot;
    for(std::size_t k=1;k+1<n;++k) remaining+=pivot-sorted[k];
    if(!(remaining>0.)) continue;
    const double share=remaining/double(n);
    for(auto& field:y) {
      const double q=field[j];
      field[j]=q>=pivot ? float((q-pivot)+share) : 0.f;
    }
    return true;
  }
  return false;
}

// Project four equally weighted fields onto a prescribed mean in kmol/kg and J/kg.
// For each independent species the least-change nonnegative projection is
// x_i = max(y_i - shift, 0), with sum(x_i) = 4 * target. The enthalpy
// shift is unconstrained and leaves all pairwise differences intact.
inline bool match_moment(const MomentCell::Scalar& target, MomentCell::Ensemble& y,
                         const MomentCell::Moles& weight, int inert,bool shift_h=true) {
  constexpr int count=std::tuple_size_v<MomentCell::Ensemble>;
  double rest[count]{}, base=0.;
  for (int j=0;j<8;++j) {
    if (j==inert || (!shift_h && j==7)) continue;
    // Subtract the largest entry first so a trace target remains
    // representable even if one field carries the entire species.
    double top=j==7 ? 0. : y[0][j];
    if (j!=7) for (const auto& field:y) top=std::max(top,double(field[j]));
    double sum=0.;
    for (const auto& field:y) sum+=field[j]-top;
    const double total=count*double(target[j]);
    double shift=(sum-total)/count;
    if (j==7) {
      for (auto& field:y) field[j]=float(field[j]-shift);
      continue;
    }
    if (total==0.) {
      for (auto& field:y) field[j]=0.f;
      continue;
    }
    bool direct=false;
    for (int active=count;active>1;) {
      int kept=0;
      sum=0.;
      for (const auto& field:y) if (field[j]-top>shift) {
        ++kept;
        sum+=field[j]-top;
      }
      if (kept==active) break;
      // An exact active set can only shrink. Do not iterate a rounded
      // equality back and forth or truncate a legitimate trace species.
      if (kept>active || !kept) {
        if (!project_trace(y,j,total)) return false;
        direct=true;
        break;
      }
      active=kept;
      shift=(sum-total)/active;
    }
    base+=target[j]*weight[j];
    for (int i=0;i<count;++i) {
      if (!direct) y[i][j]=float(std::max(0.,(y[i][j]-top)-shift));
      rest[i]+=y[i][j]*weight[j];
    }
  }
  // A negative nitrogen remainder requires contracting the deviations
  // about the target, never independently normalizing the realizations.
  const double peak=*std::max_element(rest,rest+count);
  if (peak>1.) {
    if (base>1.+std::numeric_limits<float>::epsilon()) return false;
    const double factor=base<1. ? (1.-base)/(peak-base) : 0.;
    for (auto& field:y)
      for (int j=0;j<7;++j) if (j!=inert)
        field[j]=float((1.-factor)*target[j]+factor*field[j]);
  }
  for (auto& field:y) {
    double used=0.;
    for (int j=0;j<7;++j) if (j!=inert) used+=field[j]*weight[j];
    field[inert]=float(std::max(0.,1.-used)/weight[inert]);
  }
  return true;
}

}  // namespace hundun::detail
