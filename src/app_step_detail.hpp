// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "app_driver_detail.hpp"
#include "io_coast_screen_detail.hpp"
#include "io_coast_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "flow_step_detail.hpp"

namespace hundun::detail {

struct SprayRun;
struct CaseConfig {
  int step{}, sweeps{};
  float time{};
  std::uint64_t identity{}, expected_case{}, expected_state{};
  SprayRun* spray{};
  // Numeric controls are independent of reporting and input syntax.
  float tvd_mach{.6f}, cap{}, growth{};

  float time_step(float proposal,float previous) const {
    if (growth>1.f && proposal>previous) proposal=std::min(proposal,previous*growth);
    return cap>0.f ? std::min(proposal,cap) : proposal;
  }
};

struct CoastStepLog {
  CoastScreen* screen{};
  std::vector<FlowSweep> flow;
  std::vector<PdfResult> rows;
  float dt_before{};
};

std::uint64_t coast_state_id(const CoastBlock&);
int random_seed_length();
void seed_pdf(CoastBlock&,std::array<int,8>);
void read_coast_manifest(CoastBlock&,std::filesystem::path,CaseConfig&);
bool sample_pdf(CoastBlock&);
void read_coast_case(CoastBlock&,const ApplicationRunOptions&,CaseConfig&,ReactingModel&);
bool checkpoint(CoastBlock&,const std::filesystem::path&,const CaseConfig&);
Status advance_step(CoastBlock&,CaseConfig&,ReactingModel&,bool,LocalPhaseTimer<9U>&,CoastStepLog&);

}  // namespace hundun::detail
