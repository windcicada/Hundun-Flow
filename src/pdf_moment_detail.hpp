// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "pdf_state_detail.hpp"

#include <algorithm>
#include <limits>
#include <tuple>

namespace hundun::detail {

using MomentCell=PdfState<7,4>;

struct CoastBlock;
struct ReactingFields;
bool align_moment(CoastBlock&,const ReactingFields&,const MomentCell::Moles&,float&);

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
    for (int active=count;active>1;) {
      int kept=0;
      sum=0.;
      for (const auto& field:y) if (field[j]-top>shift) {
        ++kept;
        sum+=field[j]-top;
      }
      if (kept==active) break;
      if (!kept) return false;
      active=kept;
      shift=(sum-total)/active;
    }
    base+=target[j]*weight[j];
    for (int i=0;i<count;++i) {
      y[i][j]=float(std::max(0.,(y[i][j]-top)-shift));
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
