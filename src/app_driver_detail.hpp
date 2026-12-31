// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09

#pragma once
#include "app.hpp"
#include "app_mode_detail.hpp"
#include "app_timing_detail.hpp"

namespace hundun::detail {
int mesh_info(MPI_Comm comm,const char* path,const char* surface,const char* masks,
              const char* internal);

// This choice affects cell assignment for one invocation, never the case identity.
enum class ChemistryDistribution { configured, native, striped };

struct RunPlan {
  SolverMode mode{SolverMode::strict};
  bool trace_stages{};
  std::string_view case_inputs{}; // rank zero only, managed start/resume
  ChemistryDistribution chemistry_distribution{ChemistryDistribution::configured};
};

// Algorithms rotate their own histories. One accepted stamp crosses the
// boundary into the run clock, irrespective of how many trials were needed.
struct StepStamp {
  std::uint64_t step{};
  double time{};
  bool accepted{};
};

struct WriteRequest {
  bool stop{}, visit{}, restart{};
};

struct WriteSchedule {
  std::uint64_t index{};
  bool last{}, stopping{}, visit{}, restart{}, monitor{}, diagnostics{};
  bool done() const noexcept { return last || stopping; }
};

enum class IntervalOrigin { start, absolute };

struct RunWindow {
  const ApplicationRunOptions& options;
  ApplicationRunReport& report;
  std::uint64_t first;
  IntervalOrigin origin;

  bool last() const noexcept {
    return report.accepted_steps-first>=options.steps ||
           (options.end_time>0 && report.final_time>=options.end_time);
  }

  // Partition snapshots count from invocation. Existing product snapshots
  // retain their absolute step cadence, including after a restart.
  WriteSchedule schedule(WriteRequest request) const noexcept {
    const auto count=report.accepted_steps-first;
    const auto ordinal=origin==IntervalOrigin::start ? count : report.accepted_steps;
    const bool final=last();
    const auto due=[&](std::uint64_t every,bool on_stop=true) {
      return every && (final || (on_stop && request.stop) || ordinal%every==0);
    };
    return {count-1,final,request.stop,request.visit || due(options.output_interval),
            request.restart || due(options.restart_interval),due(options.monitor_interval),
            due(options.diagnostics_interval,false)};
  }
};

template<class Advance,class Poll,class Publish>
Status run_window(const ApplicationRunOptions& options,ApplicationRunReport& report,
                  IntervalOrigin origin,Advance advance,Poll poll,Publish publish) {
  const RunWindow window{options,report,report.accepted_steps,origin};
  while (!window.last()) {
    StepStamp next{};
    auto status=advance(next);
    // A later observer or resource failure must not roll back the public
    // clock of a step that the numerical driver already committed.
    if (next.accepted) {
      if (next.step<=report.accepted_steps || next.step-report.accepted_steps!=1)
        return {StatusCode::invalid_plan,10506U};
      report.accepted_steps=next.step;
      report.final_time=next.time;
    }
    if (!status) return status;
    if (!next.accepted) return {StatusCode::invalid_plan,10506U};
    WriteRequest request{};
    status=poll(request);
    if (!status) return status;
    const auto writes=window.schedule(request);
    status=publish(writes);
    if (!status || writes.done()) return status;
  }
  return {};
}

SolverMode case_mode(const std::filesystem::path& root) noexcept;

Status run_coast(MPI_Comm, const ApplicationRunOptions&, ApplicationRunReport&, bool,
                 LocalPhaseTimer<9U>&);
Status run_supersonic(MPI_Comm, const ApplicationRunOptions&, ApplicationRunReport&, bool,
                      LocalPhaseTimer<9U>&,
                      ChemistryDistribution = ChemistryDistribution::configured);

Status run_plan(MPI_Comm communicator, const ApplicationRunOptions& options,
                const RunPlan& plan, ApplicationRunReport& report) noexcept;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
void arm_application_local_allocation_failure_for_test(
    ApplicationFailurePhase phase, int rank) noexcept;
#endif
}  // namespace hundun::detail
