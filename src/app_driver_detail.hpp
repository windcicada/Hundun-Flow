// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09

#pragma once
#include "app.hpp"
#include "app_mode_detail.hpp"
#include "app_timing_detail.hpp"

namespace hundun::detail {
struct RunPlan {
  SolverMode mode{SolverMode::strict};
  bool trace_stages{};
};

// The numerical driver owns each trial and its histories. Advance the
// public clock only for accepted states, before any output observes them.
struct RunWindow {
  const ApplicationRunOptions& options;
  ApplicationRunReport& report;
  std::uint64_t first;
  bool stop{};

  void commit(std::uint64_t step,double time) {
    report.accepted_steps=step;
    report.final_time=time;
  }
  bool last() const {
    return report.accepted_steps-first>=options.steps ||
           (options.end_time>0 && report.final_time>=options.end_time);
  }
  bool checkpoint(std::uint64_t index,bool final) const {
    return options.restart_interval && (final || index%options.restart_interval==0);
  }
};

template<class Advance>
Status run_window(const ApplicationRunOptions& options,ApplicationRunReport& report,
                  Advance advance) {
  RunWindow window{options,report,report.accepted_steps};
  for (std::uint64_t index=0;index<options.steps && !window.stop && !window.last();++index) {
    const auto status=advance(window,index);
    if (!status) return status;
  }
  return {};
}

SolverMode case_mode(const std::filesystem::path& root) noexcept;

Status run_coast(MPI_Comm, const ApplicationRunOptions&, ApplicationRunReport&, bool,
                 LocalPhaseTimer<9U>&);

Status run_plan(MPI_Comm communicator, const ApplicationRunOptions& options,
                const RunPlan& plan, ApplicationRunReport& report) noexcept;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
void arm_application_local_allocation_failure_for_test(
    ApplicationFailurePhase phase, int rank) noexcept;
#endif
}  // namespace hundun::detail
