// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "app_driver_detail.hpp"
#include "io_coast_screen_detail.hpp"
#include "io_coast_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "flow_step_detail.hpp"

namespace hundun::detail {

struct CaseConfig {
  int step{}, sweeps{};
  float time{};
  std::uint64_t identity{}, expected_case{}, expected_state{};
};

struct SprayRun;
struct CoastStepLog {
  SprayRun* spray{};
  CoastScreen* screen{};
  std::vector<FlowSweep> flow;
  std::vector<PdfResult> rows;
  float dt_before{}, tvd_mach{.6f}, cap{}, growth{};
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
