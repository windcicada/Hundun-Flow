// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_pressure_stage_detail.hpp"
#include "flow_block_limit_detail.hpp"
#include <mpi.h>
#include <climits>
#include <cstdio>

namespace hundun::detail {

// Trace peaks using the original collective. A location encodes (local
// interior cell, rank); an oversized index omits the cell, never the value.
struct BlockDefect {
  int at[3]{};
  double explicit_change{};
  static constexpr int component[3]={0,1,7};

  bool collect(MPI_Comm comm,int size,int rank,double* peak,int count,
               const int* cells,bool trace) noexcept {
    if(!trace)
      return MPI_Allreduce(MPI_IN_PLACE,peak,count,MPI_DOUBLE,MPI_MAX,comm)==MPI_SUCCESS;
    struct Located { double value; int location; } loc[11]{};
    for(int k=0;k<count;++k) loc[k]={peak[k],INT_MAX};
    for(int i=0;i<3;++i) if(cells[i]>=0) {
      const auto code=static_cast<long long>(cells[i])*size+rank;
      loc[component[i]].location=code<INT_MAX?int(code):-rank-1;
    }
    if(MPI_Allreduce(MPI_IN_PLACE,loc,count,MPI_DOUBLE_INT,MPI_MAXLOC,comm)!=MPI_SUCCESS) return false;
    for(int k=0;k<count;++k) peak[k]=loc[k].value;
    for(int i=0;i<3;++i) at[i]=loc[component[i]].location;
    explicit_change=count>10?peak[10]:0.;
    return true;
  }

  void report(int size,const GasStepReport& step,unsigned level,unsigned pass,
              bool inner,bool implicit_pass,bool refresh,bool valid,bool again,
              double reason,double tolerance) const noexcept {
    const auto rank=[&](int v){return v==INT_MAX?-1:v<0?-1-v:v%size;};
    const auto cell=[&](int v){return v==INT_MAX || v<0?-1:v/size;};
    const bool converged=step.predictor_error<=tolerance &&
                         step.conserved_error<=tolerance;
    const char* action=!valid?"reject":again?"rebuild":
        step.pressure_error>tolerance?"solve":
        converged && !inner && !implicit_pass?"accept":"repeat";
    std::fprintf(stdout,"GAS pressure_eval stage=%u pass=%u mode=%s eos=%.17g velocity=%.17g state=%.17g "
                 "eos_at=%d:%d velocity_at=%d:%d state_at=%d:%d action=%s explicit=%.17g guard=%s threshold=%.17g\n",
                 level,pass,inner?"inner":implicit_pass?"implicit":refresh?"refresh":"full",
                 step.pressure_error,step.predictor_error,step.conserved_error,
                 rank(at[0]),cell(at[0]),rank(at[1]),cell(at[1]),rank(at[2]),cell(at[2]),
                 action,explicit_change,imex::reason(reason),tolerance);
  }
};

}  // namespace hundun::detail
