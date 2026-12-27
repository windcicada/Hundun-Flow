// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once
#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)

#include "app_step_detail.hpp"
#include "device_setup_detail.hpp"
#include <memory>

namespace hundun::detail {

// The normal application owns the clock, input, screen and archive policy.
// The accelerator owns the current and tentative numerical states.
struct GasRun {
  std::unique_ptr<device::Resident,decltype(&device::release)> run{nullptr,device::release};
  device::GasStep gas{};
  device::StepLog data{};

  bool open(CoastBlock&,const CaseConfig&,const ReactingModel&);
  Status advance(CoastBlock&,CaseConfig&,CoastStepLog&,LocalPhaseTimer<9U>&,bool trace);
  bool output(CoastBlock&,bool visit);
};

}  // namespace hundun::detail
#endif
