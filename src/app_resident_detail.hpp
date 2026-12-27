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

// The GPU leader holds one original rank layout per nonlocal tile.
// A reader keeps its own immutable tables, file names and sample clock.
struct GasPeer : GasBlock {
  std::unique_ptr<CoastBlock> mesh;
  std::vector<std::string> keys;
  std::vector<double> moments;
};

struct GasRun : GasBlock {
  device::StepLog data{};
  std::vector<GasPeer> peers;
  std::unique_ptr<device::Domain,decltype(&device::disconnect)> domain{nullptr,device::disconnect};
  std::vector<device::Observation> partial;
  device::Observation local{};
  bool grouped{};
  std::vector<std::string> output_keys;
  std::vector<ProbeReading> readings;
  bool bind_samples(CoastBlock&,const CoastCase&,const CoastSamples&);
  bool take_samples(CoastBlock&,const CoastCase&,const CaseConfig&);
  bool output_samples(CoastBlock&);

  bool bind_grid(CoastBlock&,const CaseConfig&,const ReactingModel&);
  bool advance_grid(CoastBlock&,int step);
  bool output_grid(CoastBlock&,bool visit);

  bool open(CoastBlock&,const CaseConfig&,const ReactingModel&);
  Status advance(CoastBlock&,CaseConfig&,CoastStepLog&,LocalPhaseTimer<9U>&,bool trace);
  bool output(CoastBlock&,bool visit);
};

}  // namespace hundun::detail
#endif
