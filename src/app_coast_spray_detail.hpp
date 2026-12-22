// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "app_archive_detail.hpp"
#include "spray_coast_step_detail.hpp"

namespace hundun::detail {

// Original fixed-pressure restart. The grid and both particle clocks must
// outlive the step, including the last statistics and source updates.
struct SprayRun {
  CoastDecomp layout;
  CoastGrid grid;
  CoastSprayPlan injection;
  CoastSprayState state;
  CoastSprayReport exchange;
  std::unique_ptr<CoastKerosene> gas;
  int seed{};
  float pressure{};
  void noise(CoastBlock& a) const;
  bool finish(CoastBlock& a);
  bool publish(CoastBlock& a,const CoastRestartLayout& restart,const CaseConfig& c,
               const std::filesystem::path& output) const;
  void inventory(CoastBlock& a,int step) const;
};

void open_spray_archive(CoastBlock&,const ApplicationRunOptions&,CaseConfig&,
                        CoastArchive&,SprayRun&);
void coast_controls(CoastBlock&,const CoastCase&);
void allocate_coast_fields(CoastBlock&);

}  // namespace hundun::detail
