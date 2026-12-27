// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once
#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)

#include "app_step_detail.hpp"
#include "device_setup_detail.hpp"
#include "device_group_detail.hpp"
#include "device_sample_detail.hpp"
#include "io_coast_samples_detail.hpp"
#include <memory>

namespace hundun::detail {

// The normal application owns the clock, input, screen and archive policy.
// The accelerator owns the current and tentative numerical states.
struct GasBlock {
  std::unique_ptr<device::Resident,decltype(&device::release)> run{nullptr,device::release};
  device::GasStep gas{};
  device::Sampling sampling{};
  std::vector<std::size_t> probe_index;
  std::vector<ProbeReading> points;
  bool bind(CoastBlock&,const CaseConfig&,const ReactingModel&);
};

struct GasRun : GasBlock {
  device::StepLog data{};
  GasBlock adjacent;
  std::unique_ptr<CoastBlock> mirror;
  std::unique_ptr<device::Domain,decltype(&device::disconnect)> domain{nullptr,device::disconnect};
  device::Observation partial[2]{};
  bool paired{};
  std::vector<std::string> peer_state;

  std::vector<ProbeReading> readings;
  std::vector<double> peer_moments;
  bool bind_samples(CoastBlock&,const CoastCase&,const CoastSamples&);
  bool take_samples(CoastBlock&,const CoastCase&,const CaseConfig&);
  bool output_samples(CoastBlock&);

  bool bind_pair(CoastBlock&,const CaseConfig&,const ReactingModel&);
  bool advance_pair(CoastBlock&,int step);
  bool output_pair(CoastBlock&,bool visit);

  bool open(CoastBlock&,const CaseConfig&,const ReactingModel&);
  Status advance(CoastBlock&,CaseConfig&,CoastStepLog&,LocalPhaseTimer<9U>&,bool trace);
  bool output(CoastBlock&,bool visit);
};

}  // namespace hundun::detail
#endif
