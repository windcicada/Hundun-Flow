// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow.hpp"
#include "ibm.hpp"

#include "data_terminal_audit.h"
#include "data_view_interval_detail.hpp"
#include "discrete_cartesian_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "flow_piso_detail.hpp"
#include "flow_mass_source_detail.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <new>
#include <utility>

#include "flow_piso_identity_detail.hpp"
#include "flow_piso_state_detail.hpp"

namespace hundun {

using piso_detail::collective_status;
using piso_detail::kPisoSolve;
using piso_detail::same_cells;
using piso_detail::same_field_identity;
using piso_detail::same_pressure_certificate;
using piso_detail::valid_control;

class PressureContinuityConvergenceAudit final
    : public LinearConvergenceAudit {
 public:
  struct Provisional {
    bool valid{};
    PressureCorrectionCertificate pressure{};
    double alpha{};
    ConstFieldView audited_workspace{};
  };

  PressureContinuityConvergenceAudit(
      PressureVelocityCoupler& coupler,
      PressureCorrectionCertificate pressure,
      ConstFieldView sealed_rhs) noexcept
      : coupler_(&coupler), pressure_(pressure), sealed_rhs_(sealed_rhs) {}

  LinearConvergenceAuditCertificate certificate() const noexcept override {
    return coupler_ == nullptr
               ? LinearConvergenceAuditCertificate{}
               : coupler_->pressure_convergence_certificate(pressure_);
  }

  Status evaluate(ConstFieldView solution, ConstFieldView true_residual,
                  ReductionEngine& reductions,
                  LinearConvergenceAuditResult& result) noexcept override {
    provisional_ = {};
    if (coupler_ == nullptr)
      return {StatusCode::invalid_plan, kPisoSolve};
    double selected_alpha = 1.0;
    Status status = coupler_->audit_pressure_convergence(
        pressure_, solution, true_residual, reductions, selected_alpha,
        result);
    if (status && result.terminal_rejection) {
      status = coupler_->capture_pressure_failure_provenance(
          pressure_, solution, sealed_rhs_, reductions, result);
    }
    if (status && result.accepted) {
      provisional_.valid = true;
      provisional_.pressure = pressure_;
      provisional_.alpha = selected_alpha;
      provisional_.audited_workspace = solution;
    }
    return status;
  }

  bool take_provisional(Provisional& out) noexcept {
    out = provisional_;
    provisional_ = {};
    return out.valid;
  }

 private:
  PressureVelocityCoupler* coupler_{};
  PressureCorrectionCertificate pressure_{};
  ConstFieldView sealed_rhs_{};
  Provisional provisional_{};
};

namespace {

bool same_linear_identity(const LinearIdentity& left,
                          const LinearIdentity& right) noexcept {
  return left.symbolic == right.symbolic && left.numeric == right.numeric &&
         left.hierarchy == right.hierarchy && left.workspace == right.workspace &&
         left.fingerprint == right.fingerprint;
}

bool empty_pressure_energy_refinement_report(
    const PisoPressureEnergyRefinementSolveReport& report) noexcept {
  return report.target_generation == 0U && report.collective_lineage == 0U &&
         report.pressure_state == 0U && report.linear_identity.symbolic == 0U &&
         report.linear_identity.numeric == 0U &&
         report.linear_identity.hierarchy == 0U &&
         report.linear_identity.workspace == 0U &&
         report.linear_identity.fingerprint == 0U && report.ordinal == 0U &&
         report.solve.status.code == StatusCode::ok &&
         report.solve.status.detail == 0U &&
         report.solve.termination == LinearTermination::invalid_plan;
}

bool valid_pressure_energy_refinement_prefix(
    const std::array<PisoPressureEnergyRefinementSolveReport,
                     kPressureEnergyRefinementCapacity>& reports,
    std::uint8_t count) noexcept {
  if (count > kPressureEnergyRefinementCapacity) return false;
  RevisionToken target_generation = 0U;
  for (std::size_t index = 0U; index < reports.size(); ++index) {
    if (index >= count) {
      if (!empty_pressure_energy_refinement_report(reports[index]))
        return false;
      continue;
    }
    const PisoPressureEnergyRefinementSolveReport& report = reports[index];
    if (!report.valid() || report.ordinal != index + 1U) {
      return false;
    }
    if (index == 0U)
      target_generation = report.target_generation;
    else if (report.target_generation != target_generation)
      return false;
    for (std::size_t prior = 0U; prior < index; ++prior)
      if (reports[prior].collective_lineage == report.collective_lineage)
        return false;
  }
  return true;
}

bool valid_pressure_energy_refinement_termination(
    PressureEnergyRefinementTermination termination,
    std::uint8_t count) noexcept {
  switch (termination) {
    case PressureEnergyRefinementTermination::none:
      return count == 0U;
    case PressureEnergyRefinementTermination::component_residuals_converged:
      return count <= kPressureEnergyRefinementCapacity;
    case PressureEnergyRefinementTermination::iteration_capacity_exhausted:
      return count == kPressureEnergyRefinementCapacity;
    case PressureEnergyRefinementTermination::rejected_candidate:
      return false;
  }
  return false;
}

bool same_linear_operator_certificate(
    const LinearOperatorCertificate& left,
    const LinearOperatorCertificate& right) noexcept {
  return same_linear_identity(left.identity, right.identity) &&
         left.collective_fingerprint == right.collective_fingerprint &&
         same_cells(left.local_shape, right.local_shape) &&
         left.operator_class == right.operator_class;
}

}  // namespace

PisoPressureSolveEpoch::~PisoPressureSolveEpoch() noexcept {
  discard_workspace();
}

void PisoPressureSolveEpoch::discard_workspace() noexcept {
  SolverWorkspace* const prepared_workspace = prepared_.workspace;
  SolverWorkspace* const epoch_workspace = epoch_workspace_;
  if (workspace_ != nullptr) workspace_->recycle_clear();
  if (prepared_workspace != nullptr && prepared_workspace != workspace_)
    prepared_workspace->recycle_clear();
  if (epoch_workspace != nullptr && epoch_workspace != workspace_ &&
      epoch_workspace != prepared_workspace)
    epoch_workspace->recycle_clear();
  epoch_coupler_ = nullptr;
  epoch_workspace_ = nullptr;
  workspace_ = nullptr;
  epoch_communicator_ = MPI_COMM_NULL;
  epoch_rank_ = -1;
  epoch_size_ = 0;
  refinement_target_generation_ = 0U;
  prepared_ = {};
}

Status PisoPressureSolveEpoch::begin(const PisoPlan& plan) noexcept {
  const bool valid_restart =
      plan.pressure_algorithm() == LinearAlgorithm::fgmres
          ? plan.pressure_solve().restart != 0U
          : plan.pressure_algorithm() == LinearAlgorithm::bicgstab &&
                plan.pressure_solve().restart == 0U;
  if (active_ || epoch_coupler_ != nullptr || epoch_workspace_ != nullptr ||
      workspace_ != nullptr || epoch_communicator_ != MPI_COMM_NULL ||
      epoch_rank_ != -1 || epoch_size_ != 0 || prepared_.valid ||
      refinement_target_generation_ != 0U || plan.fingerprint() == 0U ||
      !valid_restart) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  results_ = {};
  refinement_results_ = {};
  epoch_coupler_ = nullptr;
  epoch_workspace_ = nullptr;
  epoch_communicator_ = MPI_COMM_NULL;
  epoch_rank_ = -1;
  epoch_size_ = 0;
  plan_ = plan.fingerprint();
  refinement_target_generation_ = 0U;
  solve_calls_ = 0U;
  refinement_solve_calls_ = 0U;
  latest_solve_outcome_available_ = false;
  latest_solve_lowest_failing_rank_ = -1;
  failed_ = false;
  active_ = true;
  return {};
}

Status PisoPressureSolveEpoch::prepare_linear_lifecycle(
    const PisoPlan& plan, std::uint8_t corrector,
    const PressureCorrectionCertificate& pressure,
    LinearIdentity identity,
    MgCoefficientIdentity coefficients,
    PressureVelocityCoupler& coupler,
    PressureLinearOperator& lifecycle_operator,
    NativeCartesianMgPlan& preconditioner,
    PressureCorrectionSystemView system,
    FieldView correction,
    SolverWorkspace& workspace,
    MgPlanCounters* mg_counters) noexcept {
  const auto reject = [&](Status status) noexcept {
    if (coupler.implementation_ != nullptr)
      coupler.implementation_->sealed = {};
    discard_workspace();
    workspace.recycle_clear();
    active_ = false;
    failed_ = true;
    return status;
  };
  const std::uint8_t expected = static_cast<std::uint8_t>(solve_calls_ + 1U);
  if (!active_ || failed_ || prepared_.valid ||
      plan.fingerprint() != plan_ || corrector != expected ||
      corrector > 2U || !pressure.valid() ||
      pressure.corrector != corrector ||
      pressure.pressure_energy_refinement != 0U ||
      pressure.pressure_energy_refinement_collective_lineage != 0U ||
      pressure.pressure_energy_refinement_lineage != 0U ||
      (corrector == 1U
           ? epoch_coupler_ != nullptr || epoch_workspace_ != nullptr ||
                 epoch_communicator_ != MPI_COMM_NULL || epoch_rank_ != -1 ||
                 epoch_size_ != 0
           : epoch_coupler_ != &coupler || epoch_workspace_ != &workspace ||
                 workspace_ != &workspace) ||
      !detail::valid_cell_view(correction, system.rhs.interior, 0U, 1U)) {
    return reject({StatusCode::invalid_plan, kPisoSolve});
  }
  Status status = coupler.refresh_pressure_linear_lifecycle(
      pressure, identity, coefficients, system, lifecycle_operator,
      preconditioner, mg_counters);
  if (!status) return reject(status);

  const LinearOperatorCertificate lifecycle_certificate =
      lifecycle_operator.certificate();
  const LinearPreconditionerCertificate preconditioner_certificate =
      preconditioner.certificate();
  if (!same_linear_identity(lifecycle_certificate.identity, identity) ||
      lifecycle_certificate.collective_fingerprint == 0U ||
      !same_cells(lifecycle_certificate.local_shape, system.rhs.interior) ||
      !same_linear_identity(preconditioner_certificate.identity, identity) ||
      preconditioner_certificate.collective_fingerprint == 0U) {
    return reject({StatusCode::invalid_plan, kPisoSolve});
  }

  prepared_.plan = &plan;
  prepared_.pressure = pressure;
  prepared_.identity = identity;
  prepared_.coupler = &coupler;
  prepared_.lifecycle_operator = &lifecycle_operator;
  prepared_.preconditioner = &preconditioner;
  prepared_.system = system;
  prepared_.correction = correction;
  prepared_.workspace = &workspace;
  prepared_.lifecycle_certificate = lifecycle_certificate;
  prepared_.preconditioner_certificate = preconditioner_certificate;
  prepared_.corrector = corrector;
  if (corrector == 1U) {
    const PressureVelocityCoupler::Impl& impl = *coupler.implementation_;
    epoch_coupler_ = &coupler;
    epoch_workspace_ = &workspace;
    epoch_communicator_ = impl.communicator;
    epoch_rank_ = impl.rank;
    epoch_size_ = impl.size;
  } else {
    refinement_target_generation_ = pressure.time;
  }
  prepared_.valid = true;
  return {};
}

Status PisoPressureSolveEpoch::
    prepare_pressure_energy_refinement_lifecycle(
        const PisoPlan& plan, std::uint8_t refinement_iteration,
        const PressureCorrectionCertificate& pressure,
        LinearIdentity identity, MgCoefficientIdentity coefficients,
        PressureVelocityCoupler& coupler,
        PressureLinearOperator& lifecycle_operator,
        NativeCartesianMgPlan& preconditioner,
        PressureCorrectionSystemView system, FieldView correction,
        SolverWorkspace& workspace, MgPlanCounters* mg_counters) noexcept {
  const auto reject = [&](Status status) noexcept {
    if (coupler.implementation_ != nullptr)
      coupler.implementation_->sealed = {};
    discard_workspace();
    workspace.recycle_clear();
    active_ = false;
    failed_ = true;
    return status;
  };
  const std::uint8_t expected =
      static_cast<std::uint8_t>(refinement_solve_calls_ + 1U);
  const bool epoch_collective_available =
      epoch_communicator_ != MPI_COMM_NULL && epoch_rank_ >= 0 &&
      epoch_size_ > 0 && epoch_rank_ < epoch_size_;
  Status local;
  bool prefix_valid = valid_pressure_energy_refinement_prefix(
      refinement_results_, refinement_solve_calls_);
  bool lineage_unique = true;
  for (std::uint8_t index = 0U; index < refinement_solve_calls_; ++index)
    lineage_unique =
        lineage_unique &&
        refinement_results_[index].collective_lineage !=
            pressure.pressure_energy_refinement_collective_lineage;
  if (!active_ || failed_ || prepared_.valid || solve_calls_ != 2U ||
      plan.fingerprint() != plan_ || refinement_iteration != expected ||
      refinement_iteration > kPressureEnergyRefinementCapacity ||
      !pressure.valid() || pressure.corrector != 2U ||
      refinement_target_generation_ == 0U ||
      pressure.time != refinement_target_generation_ || !prefix_valid ||
      !lineage_unique ||
      pressure.pressure_energy_refinement != refinement_iteration ||
      pressure.pressure_energy_refinement_collective_lineage == 0U ||
      pressure.pressure_energy_refinement_lineage == 0U ||
      epoch_coupler_ != &coupler ||
      epoch_workspace_ != &workspace || workspace_ != nullptr ||
      coupler.implementation_ == nullptr ||
      !detail::valid_cell_view(correction, system.rhs.interior, 0U, 1U)) {
    local = {StatusCode::invalid_plan, kPisoSolve};
  }
  if (!epoch_collective_available)
    return reject({StatusCode::invalid_plan, kPisoSolve});
  if (coupler.implementation_ != nullptr &&
      (coupler.implementation_->communicator != epoch_communicator_ ||
       coupler.implementation_->rank != epoch_rank_ ||
       coupler.implementation_->size != epoch_size_)) {
    local = {StatusCode::invalid_plan, kPisoSolve};
  }
  int preflight_lowest = -1;
  Status status = collective_status(epoch_communicator_, local, epoch_rank_,
                                    epoch_size_, preflight_lowest);
  if (!status) return reject(status);
  PressureVelocityCoupler::Impl& impl = *coupler.implementation_;

  workspace.recycle_clear();
  status = coupler.refresh_pressure_linear_lifecycle(
      pressure, identity, coefficients, system, lifecycle_operator,
      preconditioner, mg_counters, true);
  if (!status) return reject(status);

  const LinearOperatorCertificate lifecycle_certificate =
      lifecycle_operator.certificate();
  const LinearPreconditionerCertificate preconditioner_certificate =
      preconditioner.certificate();
  local = {};
  if (!same_linear_identity(lifecycle_certificate.identity, identity) ||
      lifecycle_certificate.collective_fingerprint == 0U ||
      !same_cells(lifecycle_certificate.local_shape, system.rhs.interior) ||
      !same_linear_identity(preconditioner_certificate.identity, identity) ||
      preconditioner_certificate.collective_fingerprint == 0U) {
    local = {StatusCode::invalid_plan, kPisoSolve};
  }
  int certificate_lowest = -1;
  status = collective_status(impl.communicator, local, impl.rank, impl.size,
                             certificate_lowest);
  if (!status) return reject(status);

  prepared_.plan = &plan;
  prepared_.pressure = pressure;
  prepared_.identity = identity;
  prepared_.coupler = &coupler;
  prepared_.lifecycle_operator = &lifecycle_operator;
  prepared_.preconditioner = &preconditioner;
  prepared_.system = system;
  prepared_.correction = correction;
  prepared_.workspace = &workspace;
  prepared_.lifecycle_certificate = lifecycle_certificate;
  prepared_.preconditioner_certificate = preconditioner_certificate;
  prepared_.corrector = 2U;
  prepared_.refinement_iteration = refinement_iteration;
  prepared_.pressure_energy_refinement = true;
  prepared_.valid = true;
  return {};
}

Status PisoPressureSolveEpoch::solve_prepared(
    LinearOperator& exact_operator,
    PisoPressureSolveContract contract,
    ReductionEngine& reductions,
    ResourceCounters* resources,
    FgmresRecoveryObservation* recovery_observation) noexcept {
  const LinearSolveControl control =
      prepared_.plan == nullptr ? LinearSolveControl{}
                                : prepared_.plan->pressure_solve();
  return solve_prepared(exact_operator, contract, control, reductions,
                        resources, recovery_observation);
}

Status PisoPressureSolveEpoch::solve_prepared(
    LinearOperator& exact_operator,
    PisoPressureSolveContract contract,
    const LinearSolveControl& solve_control,
    ReductionEngine& reductions,
    ResourceCounters* resources,
    FgmresRecoveryObservation* recovery_observation,
    LinearPreconditioner* coupled_preconditioner) noexcept {
  // Also reset on early lifecycle rejection or a non-FGMRES solve. This
  // rank-local sink never changes collective control or accepted method state.
  if (recovery_observation != nullptr) *recovery_observation = {};
  // This narrow authority describes only the LinearSolveResult produced by
  // the current invocation.  Early lifecycle rejection deliberately leaves
  // it unavailable; a recorded solve with no specific failing rank publishes
  // available=true, rank=-1.
  latest_solve_outcome_available_ = false;
  latest_solve_lowest_failing_rank_ = -1;
  const bool valid_contract =
      contract == PisoPressureSolveContract::pressure_continuity ||
      contract == PisoPressureSolveContract::continuity_energy_coupled;
  if (!active_ || failed_ || !prepared_.valid || !valid_contract) {
    discard_workspace();
    active_ = false;
    failed_ = true;
    return {StatusCode::invalid_plan, kPisoSolve};
  }

  const PreparedLinearLifecycle prepared = prepared_;
  const bool pressure_energy_refinement =
      prepared.pressure_energy_refinement;
  const auto reject = [&](Status status) noexcept {
    if (prepared.coupler != nullptr &&
        prepared.coupler->implementation_ != nullptr)
      prepared.coupler->implementation_->sealed = {};
    discard_workspace();
    active_ = false;
    failed_ = true;
    return status;
  };
  const bool sequence_valid =
      pressure_energy_refinement
          ? (solve_calls_ == 2U &&
             prepared.corrector == 2U &&
             prepared.refinement_iteration ==
                 static_cast<std::uint8_t>(refinement_solve_calls_ + 1U) &&
             prepared.refinement_iteration <=
                 kPressureEnergyRefinementCapacity &&
             prepared.pressure.pressure_energy_refinement ==
                 prepared.refinement_iteration &&
             prepared.pressure.time == refinement_target_generation_ &&
             prepared.pressure
                     .pressure_energy_refinement_collective_lineage != 0U &&
             contract ==
                 PisoPressureSolveContract::continuity_energy_coupled)
          : (prepared.corrector ==
                 static_cast<std::uint8_t>(solve_calls_ + 1U) &&
             prepared.corrector <= 2U &&
             prepared.refinement_iteration == 0U &&
             prepared.pressure.pressure_energy_refinement == 0U &&
             prepared.pressure
                     .pressure_energy_refinement_collective_lineage == 0U);
  bool solve_control_valid = false;
  if (prepared.plan != nullptr) {
    const LinearSolveControl& base = prepared.plan->pressure_solve();
    const bool fixed_control_matches =
        solve_control.absolute_tolerance == base.absolute_tolerance &&
        solve_control.maximum_iterations == base.maximum_iterations &&
        solve_control.true_residual_interval ==
            base.true_residual_interval &&
        solve_control.restart == base.restart;
    const bool exact_control =
        solve_control.relative_tolerance == base.relative_tolerance;
    const double guarded_ceiling =
        contract == PisoPressureSolveContract::pressure_continuity &&
                prepared.plan->coupling() == CouplingKind::simple &&
                prepared.corrector == 1U && !pressure_energy_refinement
            ? kSimplePressureInexactForcingRelativeToleranceCeiling
            : kPressureInexactForcingRelativeToleranceCeiling;
    const bool guarded_inexact_control =
        (contract == PisoPressureSolveContract::continuity_energy_coupled ||
         (contract == PisoPressureSolveContract::pressure_continuity &&
          prepared.plan->coupling() == CouplingKind::simple &&
          prepared.corrector == 1U && !pressure_energy_refinement)) &&
        base.relative_tolerance <
            guarded_ceiling &&
        solve_control.relative_tolerance >= base.relative_tolerance &&
        solve_control.relative_tolerance <= guarded_ceiling;
    solve_control_valid =
        fixed_control_matches && (exact_control || guarded_inexact_control) &&
        valid_control(prepared.plan->pressure_algorithm(),
                      prepared.plan->pressure_correction_scaling(),
                      solve_control);
  }
  if (prepared.plan == nullptr || prepared.coupler == nullptr ||
      prepared.coupler->implementation_ == nullptr ||
      prepared.lifecycle_operator == nullptr ||
      prepared.preconditioner == nullptr || prepared.workspace == nullptr ||
      epoch_workspace_ != prepared.workspace || !sequence_valid ||
      !solve_control_valid ||
      !same_pressure_certificate(prepared.pressure,
                                 prepared_.pressure) ||
      !same_linear_identity(prepared.identity, prepared_.identity) ||
      !same_field_identity(as_const(prepared.system.diagonal),
                           as_const(prepared_.system.diagonal)) ||
      !same_field_identity(as_const(prepared.system.rhs),
                           as_const(prepared_.system.rhs)) ||
      !same_field_identity(as_const(prepared.correction),
                           as_const(prepared_.correction))) {
    return reject({StatusCode::invalid_plan, kPisoSolve});
  }

  const LinearOperatorCertificate lifecycle_now =
      prepared.lifecycle_operator->certificate();
  const LinearPreconditionerCertificate preconditioner_now =
      prepared.preconditioner->certificate();
  const LinearOperatorCertificate exact = exact_operator.certificate();
  if (!same_linear_operator_certificate(lifecycle_now,
                                        prepared.lifecycle_certificate) ||
      !same_linear_identity(preconditioner_now.identity,
                            prepared.preconditioner_certificate.identity) ||
      preconditioner_now.collective_fingerprint !=
          prepared.preconditioner_certificate.collective_fingerprint ||
      !same_linear_identity(exact.identity, prepared.identity) ||
      exact.collective_fingerprint == 0U ||
      !same_cells(exact.local_shape, prepared.system.rhs.interior)) {
    return reject({StatusCode::invalid_plan, kPisoSolve});
  }

  PisoPlan const& plan = *prepared.plan;
  PressureVelocityCoupler& coupler = *prepared.coupler;
  // The lifecycle matrix remains the certified continuity block. Coupled
  // energy solves may use a preconditioner for their actual Schur operator.
  // Agree the optional binding before any Krylov callback; Krylov also
  // compares the selected certificate/lifecycle across every rank.
  Status selected_preconditioner_status;
  if (coupled_preconditioner != nullptr &&
      (contract != PisoPressureSolveContract::continuity_energy_coupled ||
       !same_linear_identity(coupled_preconditioner->certificate().identity,
                             prepared.identity) ||
       coupled_preconditioner->certificate().collective_fingerprint == 0U))
    selected_preconditioner_status = {StatusCode::invalid_plan, kPisoSolve};
  selected_preconditioner_status =
      reductions.consensus(selected_preconditioner_status);
  if (!selected_preconditioner_status)
    return reject(selected_preconditioner_status);
  LinearPreconditioner& preconditioner = coupled_preconditioner != nullptr
      ? *coupled_preconditioner : *prepared.preconditioner;
  PressureCorrectionSystemView system = prepared.system;
  FieldView correction = prepared.correction;
  SolverWorkspace& workspace = *prepared.workspace;
  const std::uint8_t corrector = prepared.corrector;
  const LinearIdentity identity = prepared.identity;
  const PressureCorrectionCertificate pressure = prepared.pressure;
  const bool bicgstab = plan.pressure_algorithm() == LinearAlgorithm::bicgstab;
  const bool independent_simple_sweep =
      plan.coupling() == CouplingKind::simple && !pressure_energy_refinement;
  const bool pressure_continuity_contract =
      contract == PisoPressureSolveContract::pressure_continuity;
  if (!pressure_continuity_contract && coupler.implementation_ != nullptr)
    coupler.implementation_->sealed = {};

  Status status{};
  if (pressure_energy_refinement && !bicgstab) {
    // Refinements retain the C1 zero-seed fallback for a worse warm start,
    // but do not capture restart corrections that have no later consumer.
    status = workspace.recycle_begin_initial_guess_guard(
        system.rhs.interior, identity.fingerprint);
    if (!status) return reject(status);
  } else if (bicgstab || independent_simple_sweep) {
    // BiCGStab has no Arnoldi recycle span. SIMPLE also deliberately breaks
    // the fixed-momentum C1->C2 projection lineage because a fresh momentum
    // system is assembled between its pressure solves. Clear any stale span
    // while retaining the prepared workspace identity across both solves.
    if (corrector == 1U)
      workspace_ = &workspace;
    workspace.recycle_clear();
  } else {
    status = corrector == 1U
                 ? workspace.recycle_begin_capture(system.rhs.interior,
                                                   identity.fingerprint)
                 : workspace.recycle_begin_projection(system.rhs.interior,
                                                      identity.fingerprint);
    if (!status) return reject(status);
    if (corrector == 1U)
      workspace_ = &workspace;
  }
  PressureContinuityConvergenceAudit convergence_audit(
      coupler, pressure, as_const(system.rhs));
  LinearConvergenceAudit* const selected_audit =
      pressure_continuity_contract && corrector == 2U
          ? &convergence_audit
          : nullptr;
  const LinearSolveInvocation invocation{
      as_const(system.rhs), correction, identity, solve_control,
      selected_audit};
  LinearSolveResult result =
      bicgstab ? solve_bicgstab(exact_operator, preconditioner, invocation,
                                workspace, reductions, resources)
               : solve_fgmres(exact_operator, preconditioner, invocation,
                              workspace, reductions, resources,
                              recovery_observation);
  latest_solve_outcome_available_ = true;
  latest_solve_lowest_failing_rank_ = result.lowest_failing_rank;
  const auto record_refinement_result = [&](LinearSolveResult solve) noexcept {
    PisoPressureEnergyRefinementSolveReport recorded;
    recorded.solve = solve;
    recorded.target_generation = prepared.pressure.time;
    recorded.collective_lineage =
        prepared.pressure.pressure_energy_refinement_collective_lineage;
    recorded.pressure_state = prepared.pressure.state;
    recorded.linear_identity = prepared.identity;
    recorded.ordinal = prepared.refinement_iteration;
    assert(recorded.valid());
    refinement_results_[refinement_solve_calls_] = recorded;
    ++refinement_solve_calls_;
  };
  const bool accepted =
      static_cast<bool>(result.status) &&
      (result.termination == LinearTermination::converged ||
       result.termination == LinearTermination::zero_rhs);
  if (!accepted) {
    // Preserve the failed corrector's already-computed linear provenance.
    // The attempt remains rejected and no correction is applied, but observe()
    // can now distinguish iteration exhaustion, recurrence breakdown and a
    // convergence-audit rejection without another operator application.
    if (pressure_energy_refinement) {
      record_refinement_result(result);
    } else {
      results_[solve_calls_] = result;
      ++solve_calls_;
    }
    return reject(result.status.code == StatusCode::ok
                      ? Status{StatusCode::rejected_step, kPisoSolve}
                      : result.status);
  }
  if (corrector == 2U && pressure_continuity_contract) {
    PressureContinuityConvergenceAudit::Provisional provisional;
    const bool provisional_valid =
        convergence_audit.take_provisional(provisional);
    const LinearOperatorCertificate exact_after = exact_operator.certificate();
    const bool exact_complete =
        same_linear_operator_certificate(exact_after, exact) &&
        exact_after.identity.fingerprint != 0U &&
        exact_after.collective_fingerprint != 0U &&
        same_linear_identity(exact_after.identity, identity) &&
        same_cells(exact_after.local_shape, system.rhs.interior);
    const bool audited_workspace_valid =
        detail::valid_cell_view(provisional.audited_workspace,
                                system.rhs.interior, 0U, 1U, 0U) &&
        provisional.audited_workspace.base != nullptr;
    if (!provisional_valid ||
        !same_pressure_certificate(provisional.pressure, pressure) ||
        !std::isfinite(provisional.alpha) || provisional.alpha <= 0.0 ||
        provisional.alpha > 1.0 || !exact_complete ||
        !audited_workspace_valid ||
        !detail::valid_cell_view(as_const(correction), system.rhs.interior,
                                 0U, 1U, 0U)) {
      return reject({StatusCode::invalid_plan, kPisoSolve});
    }
    PressureVelocityCoupler::Impl& impl = *coupler.implementation_;
    impl.sealed.valid = true;
    impl.sealed.pressure = pressure;
    impl.sealed.exact_operator = exact_after;
    impl.sealed.correction = as_const(correction);
    impl.sealed.alpha = provisional.alpha;
  } else if (!pressure_continuity_contract) {
    const LinearOperatorCertificate exact_after = exact_operator.certificate();
    if (!same_linear_operator_certificate(exact_after, exact))
      return reject({StatusCode::invalid_plan, kPisoSolve});
    if (coupler.implementation_ != nullptr)
      coupler.implementation_->sealed = {};
  }
  if (pressure_energy_refinement) {
    result.recycle_cycle_corrections =
        workspace.recycle_capture_cycle_corrections();
    result.recycle_capture_vector_passes =
        workspace.recycle_capture_vector_passes();
    result.recycle_capture_cycle_attempts =
        workspace.recycle_capture_cycle_attempts();
    result.recycle_capture_reduction_calls =
        workspace.recycle_capture_reduction_calls();
    result.recycle_capture_blocking_operations =
        workspace.recycle_capture_blocking_operations();
    workspace.recycle_clear();
    workspace_ = nullptr;
  } else if (bicgstab || independent_simple_sweep) {
    result.recycle_cycle_corrections = 0U;
    result.recycle_capture_vector_passes = 0U;
    result.recycle_capture_cycle_attempts = 0U;
    result.recycle_capture_reduction_calls = 0U;
    result.recycle_capture_blocking_operations = 0U;
    workspace.recycle_clear();
    workspace_ = corrector == 2U ? nullptr : workspace_;
  } else if (corrector == 1U) {
    result.recycle_cycle_corrections =
        workspace.recycle_capture_cycle_corrections();
    result.recycle_capture_vector_passes =
        workspace.recycle_capture_vector_passes();
    result.recycle_capture_cycle_attempts =
        workspace.recycle_capture_cycle_attempts();
    result.recycle_capture_reduction_calls =
        workspace.recycle_capture_reduction_calls();
    result.recycle_capture_blocking_operations =
        workspace.recycle_capture_blocking_operations();
  } else {
    result.recycle_cycle_corrections = 0U;
    result.recycle_capture_vector_passes = 0U;
    result.recycle_capture_cycle_attempts = 0U;
    result.recycle_capture_reduction_calls = 0U;
    result.recycle_capture_blocking_operations = 0U;
    workspace.recycle_clear();
    workspace_ = nullptr;
  }
  if (pressure_energy_refinement) {
    record_refinement_result(result);
  } else {
    results_[solve_calls_] = result;
    ++solve_calls_;
  }
  prepared_ = {};
  return {};
}

Status PisoPressureSolveEpoch::record_stationary(
    const PisoPlan& plan,
    const PressureCorrectionCertificate& pressure,
    const PressureEnergyStationaryCertificate& stationary,
    PressureVelocityCoupler& coupler) noexcept {
  const auto reject = [&](Status status) noexcept {
    if (coupler.implementation_ != nullptr)
      coupler.implementation_->sealed = {};
    discard_workspace();
    active_ = false;
    failed_ = true;
    return status;
  };
  const bool current =
      active_ && !failed_ && !prepared_.valid &&
      plan.fingerprint() == plan_ &&
      plan.coupling() == CouplingKind::simple && solve_calls_ == 1U &&
      refinement_solve_calls_ == 0U && pressure.valid() &&
      pressure.corrector == 2U &&
      pressure.pressure_energy_refinement == 0U && stationary.valid() &&
      stationary.issuer_ == &coupler && stationary.corrector_ == 2U &&
      stationary.target_time_ == pressure.time &&
      coupler.implementation_ != nullptr && epoch_coupler_ == &coupler &&
      epoch_workspace_ != nullptr && workspace_ == epoch_workspace_ &&
      epoch_communicator_ == coupler.implementation_->communicator &&
      epoch_rank_ == coupler.implementation_->rank &&
      epoch_size_ == coupler.implementation_->size &&
      stationary.exact_lineage_ ==
          coupler.implementation_->current_fixed_exact_lineage &&
      same_pressure_certificate(
          pressure, coupler.implementation_->current_pressure_work);
  if (!current)
    return reject({StatusCode::invalid_plan, kPisoSolve});

  LinearSolveResult result;
  result.status = {};
  result.termination = LinearTermination::zero_rhs;
  result.lowest_failing_rank = -1;
  results_[solve_calls_] = result;
  ++solve_calls_;
  latest_solve_outcome_available_ = true;
  latest_solve_lowest_failing_rank_ = -1;
  workspace_->recycle_clear();
  workspace_ = nullptr;
  return {};
}

Status PisoPressureSolveEpoch::solve(
    const PisoPlan& plan, std::uint8_t corrector,
    const PressureCorrectionCertificate& pressure,
    LinearIdentity identity,
    MgCoefficientIdentity coefficients,
    PressureVelocityCoupler& coupler,
    PressureLinearOperator& linear_operator,
    NativeCartesianMgPlan& preconditioner,
    PressureCorrectionSystemView system,
    FieldView correction,
    SolverWorkspace& workspace,
    ReductionEngine& reductions,
    ResourceCounters* resources,
    MgPlanCounters* mg_counters) noexcept {
  return solve(plan, corrector, pressure, identity, coefficients, coupler,
               linear_operator, linear_operator, preconditioner, system,
               correction, workspace, reductions, resources, mg_counters);
}

Status PisoPressureSolveEpoch::solve(
    const PisoPlan& plan, std::uint8_t corrector,
    const PressureCorrectionCertificate& pressure,
    LinearIdentity identity,
    MgCoefficientIdentity coefficients,
    PressureVelocityCoupler& coupler,
    PressureLinearOperator& lifecycle_operator,
    LinearOperator& exact_operator,
    NativeCartesianMgPlan& preconditioner,
    PressureCorrectionSystemView system,
    FieldView correction,
    SolverWorkspace& workspace,
    ReductionEngine& reductions,
    ResourceCounters* resources,
    MgPlanCounters* mg_counters) noexcept {
  Status status = prepare_linear_lifecycle(
      plan, corrector, pressure, identity, coefficients, coupler,
      lifecycle_operator, preconditioner, system, correction, workspace,
      mg_counters);
  if (!status) return status;
  return solve_prepared(exact_operator,
                        PisoPressureSolveContract::pressure_continuity,
                        reductions, resources);
}

Status PisoPressureSolveEpoch::finalize(PisoAttemptReport& report) noexcept {
  const bool refinement_prefix_valid =
      valid_pressure_energy_refinement_prefix(refinement_results_,
                                              refinement_solve_calls_);
  const bool termination_valid = valid_pressure_energy_refinement_termination(
      report.pressure_energy_refinement_termination,
      refinement_solve_calls_);
  if (!active_ || failed_ || prepared_.valid || solve_calls_ != 2U ||
      !refinement_prefix_valid || !termination_valid ||
      report.pressure_energy_refinement_termination ==
          PressureEnergyRefinementTermination::iteration_capacity_exhausted ||
      report.pressure_energy_refinement_solve_calls !=
          refinement_solve_calls_) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  PisoAttemptReport candidate = report;
  candidate.pressure = results_;
  candidate.pressure_energy_refinement = refinement_results_;
  candidate.pressure_solve_calls = 2U;
  candidate.pressure_energy_refinement_solve_calls =
      refinement_solve_calls_;
  report = candidate;
  epoch_coupler_ = nullptr;
  epoch_workspace_ = nullptr;
  workspace_ = nullptr;
  epoch_communicator_ = MPI_COMM_NULL;
  epoch_rank_ = -1;
  epoch_size_ = 0;
  refinement_target_generation_ = 0U;
  latest_solve_outcome_available_ = false;
  latest_solve_lowest_failing_rank_ = -1;
  active_ = false;
  return {};
}

Status PisoPressureSolveEpoch::observe(PisoAttemptReport& report) const
    noexcept {
  if (plan_ == 0U || solve_calls_ == 0U || solve_calls_ > 2U ||
      refinement_solve_calls_ > kPressureEnergyRefinementCapacity ||
      !valid_pressure_energy_refinement_prefix(refinement_results_,
                                               refinement_solve_calls_)) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  PisoAttemptReport candidate = report;
  for (std::uint8_t index = 0U; index < solve_calls_; ++index)
    candidate.pressure[index] = results_[index];
  // A caller may reuse a failure report from an earlier, longer refinement
  // attempt.  Clear the entire typed array before publishing this epoch's
  // active prefix so no stale suffix can survive observation.
  candidate.pressure_energy_refinement = {};
  for (std::uint8_t index = 0U; index < refinement_solve_calls_; ++index)
    candidate.pressure_energy_refinement[index] =
        refinement_results_[index];
  candidate.pressure_solve_calls = solve_calls_;
  candidate.pressure_energy_refinement_solve_calls =
      refinement_solve_calls_;
  report = candidate;
  return {};
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
bool PisoPressureSolveEpoch::
    validate_pressure_energy_refinement_report_for_test(
        const PisoAttemptReport& report) noexcept {
  return valid_pressure_energy_refinement_prefix(
             report.pressure_energy_refinement,
             report.pressure_energy_refinement_solve_calls) &&
         valid_pressure_energy_refinement_termination(
             report.pressure_energy_refinement_termination,
             report.pressure_energy_refinement_solve_calls);
}
#endif

}  // namespace hundun
