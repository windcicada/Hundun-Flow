// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09

#pragma once
#include "hundun/v04_app.hpp"
#include "solver_mode_detail.hpp"
#include "local_timing_detail.hpp"

namespace hundun::v04::detail {
struct RunPlan {
  SolverMode mode{SolverMode::strict};
  bool trace_stages{};
};

SolverMode case_mode(const std::filesystem::path& root) noexcept;

Status run_coast(MPI_Comm, const ApplicationRunOptions&, ApplicationRunReport&, bool,
                 LocalPhaseTimer<9U>&);

Status run_plan(MPI_Comm communicator, const ApplicationRunOptions& options,
                const RunPlan& plan, ApplicationRunReport& report) noexcept;

#if defined(HUNDUN_V04_ENABLE_TEST_ACCESS)
void arm_application_local_allocation_failure_for_test(
    ApplicationFailurePhase phase, int rank) noexcept;
#endif
}  // namespace hundun::v04::detail
