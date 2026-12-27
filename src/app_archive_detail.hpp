// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "app_step_detail.hpp"
#include "io_coast_case_detail.hpp"
#include "io_coast_restart_detail.hpp"
#include "io_coast_screen_detail.hpp"
#include "io_coast_samples_detail.hpp"
#include "io_coast_visit_detail.hpp"

namespace hundun::detail {
struct CoastArchive {
  CoastCase input;
  CoastRestartLayout layout;
  CoastVisit visit;
  CoastLogOptions log;
  CoastScreen screen;
  CoastSamples samples;
  int initial{};
  double start{};
};

std::uint64_t coast_case_id(const CoastBlock&,const CoastCase&);
void coast_controls(CoastBlock&,const CoastCase&);
void allocate_coast_fields(CoastBlock&);
void trace_coast_start(CoastBlock&,const CoastCase&);
void trace_import_pressure(CoastBlock&);
void trace_import_velocity(CoastBlock&);
void open_coast_archive(CoastBlock&, const ApplicationRunOptions&, CaseConfig&, ReactingModel&, CoastArchive&);
bool save_coast_archive(CoastBlock&, const CaseConfig&, CoastArchive&, CoastStepLog&, bool, bool saved=false);
}  // namespace hundun::detail
