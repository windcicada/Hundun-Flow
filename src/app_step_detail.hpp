// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "app_driver_detail.hpp"
#include "io_coast_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "flow_step_detail.hpp"

namespace hundun::detail {

struct CaseConfig {
  int step{}, sweeps{};
  float time{};
};

int random_seed_length();
bool sample_pdf(CoastBlock&);
void read_coast_case(CoastBlock&,const ApplicationRunOptions&,CaseConfig&,ReactingModel&);
bool checkpoint(CoastBlock&,const std::filesystem::path&,const CaseConfig&);
Status advance_step(CoastBlock&,CaseConfig&,ReactingModel&,bool,LocalPhaseTimer<9U>&);

}  // namespace hundun::detail
