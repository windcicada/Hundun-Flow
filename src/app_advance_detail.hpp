// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "app.hpp"

#include <array>
#include <cstdint>
#include <cstdio>

namespace hundun::detail {

// One order for an attempted physical step. A stage may defer a local
// failure to its collective gate. Only an explicit false gate may skip
// the following equations. The caller owns any retry and history rotation.
template<class Trial>
Status advance_equations(Trial& trial,bool trace=false) {
  if (!trial.begin_fields()) return trial.status;
  if (trace) std::puts("STAGE fields");
  if (!trial.prepare_sources()) return trial.status;
  if (trace) std::puts("STAGE sources");
  if (!trial.solve_material()) return trial.status;
  if (trace) std::puts("STAGE material");
  const auto status=trial.solve_flow();
  if (trace && status) std::puts("STAGE flow");
  return status;
}

// Collective preparation issues a certificate without rotating any state.
Status review_attempt(MPI_Comm communicator, AttemptTransaction& transaction,
                      Status local, PreparedAttemptFinish& attempt) noexcept;

enum class StepAction { accept, retry, fatal, conflict };

struct StepReview {
  Status status;
  StepAction action;
};

StepReview review_step(MPI_Comm communicator, TimeControllerState& time,
                       const StepTime& proposal, Status outcome,
                       const PreparedAttemptFinish& attempt,
                       PreparedTimeFinish& clock) noexcept;

struct SweepWork {
  bool target_species_evaluated;
  bool provisional_target_species;
  bool accelerated_coupling_guess;
  double initial_species_residual;
  unsigned iterations;
};

void record_work(DriverStepReport& candidate, Status attempt_status,
                 std::uint32_t scalar_sweep, const SweepWork& sweep,
                 const std::array<std::uint64_t, 3U>& audit_ns) noexcept;

}  // namespace hundun::detail
