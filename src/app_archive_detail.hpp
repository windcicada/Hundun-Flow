// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "app_step_detail.hpp"
#include "io_coast_case_detail.hpp"
#include "io_coast_restart_detail.hpp"
#include "io_coast_screen_detail.hpp"
#include "io_coast_visit_detail.hpp"

namespace hundun::detail {
struct CoastArchive {
  CoastCase input;
  CoastRestartLayout layout;
  CoastVisit visit;
  CoastLogOptions log;
  CoastScreen screen;
  int initial{};
  double start{};
};

void trace_coast_start(CoastBlock&,const CoastCase&);
void open_coast_archive(CoastBlock&, const ApplicationRunOptions&, CaseConfig&, ReactingModel&, CoastArchive&);
bool save_coast_archive(CoastBlock&, const CaseConfig&, CoastArchive&, CoastStepLog&, bool);
}  // namespace hundun::detail
