// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_pdf_detail.hpp"
#include "device_state.cuh"

namespace hundun::detail::device {

// Input controls exclude flow slots and use phase order. Consume each
// report before recycling the borrowed workspace for the next assembly.
// The caller owns the trial and decides how to handle a rejected step.
template<class Report>
bool transport_pdf(Resident& run,const PdfTransport& input,PdfScratch scratch,
                   const Control* controls,int count,Report report) {
  const auto step=view(run);
  if(!step.trial.f || !controls || count!=width*(step.layout.fields+1) ||
     !prepare_pdf(run,input,scratch))return false;
  for(int field=0;field<=step.layout.fields;++field) {
    Batch batch{};
    batch.count=width;
    batch.allow_best=field==0;
    batch.small=input.small;
    for(int j=0;j<width;++j)batch.control[j]=controls[field*width+j];
    const int first=step.layout.flow+field*width;
    for(int pass=0;pass<2;++pass) {
      Result result{};
      if(!assemble_pdf(run,input,scratch,field) || !transport(run,batch,first,true) ||
         !collect(run,result) || !report(field,pass,result))return false;
    }
  }
  return true;
}

}  // namespace hundun::detail::device
