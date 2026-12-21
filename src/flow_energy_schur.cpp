// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow.hpp"
#include "ibm.hpp"

#include "data_view_interval_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "flow_conservative_energy_detail.hpp"
#include "flow_ibm_scalar_transport_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>

#include "flow_energy_binding_detail.hpp"

namespace hundun {

using energy_detail::active_cell;
using energy_detail::cell_count;
using energy_detail::double_bits;
using energy_detail::for_each_cell;
using energy_detail::hash_mix;
using energy_detail::kFnvOffset;
using energy_detail::kPressureEnergySchurBinding;
using energy_detail::mix_collective_view;
using energy_detail::mix_identity;
using energy_detail::nonzero_hash;
using energy_detail::overlaps;
using energy_detail::retain_first_failure;
using energy_detail::same_certificate;
using energy_detail::same_identity;
using energy_detail::valid_activity;
using energy_detail::valid_component_certificate;
using energy_detail::valid_scalar_view;

namespace {

constexpr std::uint32_t kPressureEnergySchurPivot = 5783U;

constexpr std::uint32_t kPressureEnergySchurApply = 5784U;

constexpr std::uint64_t kPressureEnergySchurSchema =
    UINT64_C(0x7630347068657363);

PlanFingerprint schur_collective_fingerprint(
    const LinearOperatorCertificate& cp,
    const LinearOperatorCertificate& ep,
    const LinearOperatorCertificate& eh,
    const PressureEnergySchurBinding& binding) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kPressureEnergySchurSchema);
  hash = mix_identity(hash, cp.identity);
  hash = hash_mix(hash, cp.collective_fingerprint);
  hash = hash_mix(hash, ep.collective_fingerprint);
  hash = hash_mix(hash, eh.collective_fingerprint);
  hash = hash_mix(hash, static_cast<std::uint8_t>(cp.operator_class));
  hash = hash_mix(hash, static_cast<std::uint8_t>(ep.operator_class));
  hash = hash_mix(hash, static_cast<std::uint8_t>(eh.operator_class));
  hash = mix_collective_view(hash,
                             binding.continuity_enthalpy_diagonal);
  hash = mix_collective_view(hash,
                             binding.continuity_enthalpy_row_scale);
  hash = hash_mix(hash, binding.activity.collective_fingerprint);
  hash = hash_mix(hash, double_bits(binding.scaled_pivot_floor));
  return nonzero_hash(hash);
}

RevisionToken schur_block_revision(
    const LinearOperatorCertificate& cp,
    const LinearOperatorCertificate& ep,
    const LinearOperatorCertificate& eh,
    const PressureEnergySchurBinding& binding) noexcept {
  std::uint64_t hash = schur_collective_fingerprint(cp, ep, eh, binding);
  hash = hash_mix(hash, binding.activity.local_fingerprint);
  hash = hash_mix(hash,
                  binding.continuity_enthalpy_diagonal.storage_identity);
  hash = hash_mix(hash,
                  binding.continuity_enthalpy_diagonal.revision_domain);
  hash = hash_mix(hash, binding.continuity_enthalpy_diagonal.revision);
  hash = hash_mix(hash, binding.continuity_enthalpy_diagonal.replica);
  hash = hash_mix(hash,
                  binding.continuity_enthalpy_row_scale.storage_identity);
  hash = hash_mix(hash,
                  binding.continuity_enthalpy_row_scale.revision_domain);
  hash = hash_mix(hash, binding.continuity_enthalpy_row_scale.revision);
  hash = hash_mix(hash, binding.continuity_enthalpy_row_scale.replica);
  hash = hash_mix(
      hash, reinterpret_cast<std::uintptr_t>(
                binding.continuity_enthalpy_diagonal.base));
  hash = hash_mix(
      hash, reinterpret_cast<std::uintptr_t>(
                binding.continuity_enthalpy_row_scale.base));
  return nonzero_hash(hash);
}

bool components_current(
    const LinearOperator* continuity_pressure,
    LinearOperatorCertificate continuity_pressure_certificate,
    const LinearOperator* energy_pressure,
    LinearOperatorCertificate energy_pressure_certificate,
    const LinearOperator* energy_enthalpy,
    LinearOperatorCertificate energy_enthalpy_certificate) noexcept {
  return continuity_pressure != nullptr && energy_pressure != nullptr &&
         energy_enthalpy != nullptr &&
         same_certificate(continuity_pressure->certificate(),
                          continuity_pressure_certificate) &&
         same_certificate(energy_pressure->certificate(),
                          energy_pressure_certificate) &&
         same_certificate(energy_enthalpy->certificate(),
                          energy_enthalpy_certificate);
}

Status component_apply(const LinearOperator& component, FieldView input,
                       FieldView output,
                       LinearOperatorFailureProvenance& failure) noexcept {
  const Status status = component.apply(input, output);
  if (status) return status;
  const LinearOperatorFailureProvenance component_failure =
      component.failure_provenance();
  if (component_failure.status.code == status.code &&
      component_failure.status.detail == status.detail) {
    failure = component_failure;
  } else {
    failure = {status, LinearOperatorStatusScope::rank_local, -1};
  }
  return status;
}

Status capture_component_failure(
    const LinearOperator& component, Status status,
    LinearOperatorFailureProvenance& failure) noexcept {
  if (status) return status;
  const LinearOperatorFailureProvenance component_failure =
      component.failure_provenance();
  if (component_failure.status.code == status.code &&
      component_failure.status.detail == status.detail) {
    failure = component_failure;
  } else {
    failure = {status, LinearOperatorStatusScope::rank_local, -1};
  }
  return status;
}

bool runtime_views_valid(ConstFieldView first, ConstFieldView second,
                         FieldView output, Int3 shape,
                         const PressureEnergySchurWorkspace& workspace,
                         ConstFieldView diagonal,
                         ConstFieldView row_scale) noexcept {
  if (!valid_scalar_view(first, shape) ||
      !valid_scalar_view(second, shape) ||
      !valid_scalar_view(output, shape) || overlaps(first, second) ||
      overlaps(first, output) || overlaps(second, output)) {
    return false;
  }
  const ConstFieldView workspaces[]{as_const(workspace.continuity_response),
                                    as_const(workspace.eliminated_enthalpy),
                                    as_const(workspace.energy_response)};
  for (ConstFieldView value : workspaces) {
    if (overlaps(first, value) || overlaps(second, value) ||
        overlaps(as_const(output), value) || overlaps(diagonal, value) ||
        overlaps(row_scale, value)) {
      return false;
    }
  }
  return !overlaps(first, diagonal) && !overlaps(second, diagonal) &&
         !overlaps(as_const(output), diagonal) &&
         !overlaps(first, row_scale) && !overlaps(second, row_scale) &&
         !overlaps(as_const(output), row_scale);
}

}  // namespace

Status PressureEnergySchurOperator::bind(
    const PressureEnergySchurBinding& binding,
    PressureEnergySchurOperator& out,
    PressureEnergyJacobianCertificate& certificate) noexcept {
  certificate = {};
  const Int3 shape =
      binding.continuity_enthalpy_diagonal.interior;
  const PressureEnergySchurWorkspace& workspace = binding.workspace;
  const LinearOperatorCertificate cp_certificate =
      binding.continuity_pressure == nullptr
          ? LinearOperatorCertificate{}
          : binding.continuity_pressure->certificate();
  const LinearOperatorCertificate ep_certificate =
      binding.energy_pressure == nullptr
          ? LinearOperatorCertificate{}
          : binding.energy_pressure->certificate();
  const LinearOperatorCertificate eh_certificate =
      binding.energy_enthalpy == nullptr
          ? LinearOperatorCertificate{}
          : binding.energy_enthalpy->certificate();
  const PressureEnergySchurBlockAuthority& block_authority =
      binding.block_authority;
  const bool authority_matches_components =
      block_authority.matches_operators(binding.energy_pressure,
                                        binding.energy_enthalpy) &&
      block_authority.activity_local_fingerprint_ ==
          binding.activity.local_fingerprint &&
      block_authority.activity_collective_fingerprint_ ==
          binding.activity.collective_fingerprint;
  const bool valid_header =
      shape.x > 0 && shape.y > 0 && shape.z > 0 &&
      std::isfinite(binding.scaled_pivot_floor) &&
      binding.scaled_pivot_floor > 0.0 &&
      binding.scaled_pivot_floor < 1.0 &&
      binding.continuity_pressure != nullptr &&
      binding.energy_pressure != nullptr &&
      binding.energy_enthalpy != nullptr &&
      valid_component_certificate(cp_certificate, shape) &&
      valid_component_certificate(ep_certificate, shape) &&
      valid_component_certificate(eh_certificate, shape) &&
      same_identity(cp_certificate.identity, ep_certificate.identity) &&
      same_identity(cp_certificate.identity, eh_certificate.identity) &&
      valid_scalar_view(binding.continuity_enthalpy_diagonal, shape) &&
      valid_scalar_view(binding.continuity_enthalpy_row_scale, shape) &&
      valid_scalar_view(workspace.continuity_response, shape) &&
      valid_scalar_view(workspace.eliminated_enthalpy, shape) &&
      valid_scalar_view(workspace.energy_response, shape) &&
      valid_activity(binding.activity, shape) &&
      authority_matches_components;
  if (!valid_header) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }

  const ConstFieldView diagonal = binding.continuity_enthalpy_diagonal;
  const ConstFieldView scale = binding.continuity_enthalpy_row_scale;
  const ConstFieldView continuity_workspace =
      as_const(workspace.continuity_response);
  const ConstFieldView eliminated_workspace =
      as_const(workspace.eliminated_enthalpy);
  const ConstFieldView energy_workspace = as_const(workspace.energy_response);
  const bool aliases =
      overlaps(diagonal, scale) || overlaps(diagonal, continuity_workspace) ||
      overlaps(diagonal, eliminated_workspace) ||
      overlaps(diagonal, energy_workspace) ||
      overlaps(scale, continuity_workspace) ||
      overlaps(scale, eliminated_workspace) ||
      overlaps(scale, energy_workspace) ||
      overlaps(continuity_workspace, eliminated_workspace) ||
      overlaps(continuity_workspace, energy_workspace) ||
      overlaps(eliminated_workspace, energy_workspace);
  if (aliases) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }

  double minimum_scaled = std::numeric_limits<double>::infinity();
  double maximum_scaled = 0.0;
  std::size_t active_cells = 0U;
  bool admissible = true;
  for_each_cell(shape, [&](Int3 cell) {
    if (!active_cell(binding.activity, shape, cell)) return;
    ++active_cells;
    const double pivot = diagonal.unchecked(cell, 0U);
    const double row_scale = scale.unchecked(cell, 0U);
    const double scaled = std::abs(pivot) / row_scale;
    if (!std::isfinite(pivot) || !std::isfinite(row_scale) ||
        !(row_scale > 0.0) || !std::isfinite(scaled) ||
        scaled < binding.scaled_pivot_floor) {
      admissible = false;
      return;
    }
    minimum_scaled = std::min(minimum_scaled, scaled);
    maximum_scaled = std::max(maximum_scaled, scaled);
  });
  if (!admissible ||
      (active_cells > 0U &&
       (!std::isfinite(minimum_scaled) || !(minimum_scaled > 0.0)))) {
    return {StatusCode::rejected_step, kPressureEnergySchurPivot};
  }
  if (active_cells == 0U) {
    minimum_scaled = 0.0;
    maximum_scaled = 0.0;
  }

  PressureEnergySchurOperator candidate;
  candidate.continuity_pressure_ = binding.continuity_pressure;
  candidate.energy_pressure_ = binding.energy_pressure;
  candidate.energy_enthalpy_ = binding.energy_enthalpy;
  const auto* typed_enthalpy =
      dynamic_cast<const PressureEnergyEnthalpyOperator*>(
          binding.energy_enthalpy);
  if (typed_enthalpy != nullptr &&
      typed_enthalpy->enthalpy_certificate().compiled_factored_apply) {
    candidate.compiled_energy_enthalpy_ = typed_enthalpy;
  }
  candidate.continuity_pressure_certificate_ = cp_certificate;
  candidate.energy_pressure_certificate_ = ep_certificate;
  candidate.energy_enthalpy_certificate_ = eh_certificate;
  candidate.continuity_enthalpy_diagonal_ = diagonal;
  candidate.continuity_enthalpy_row_scale_ = scale;
  candidate.workspace_ = workspace;
  candidate.activity_ = binding.activity;
  candidate.certificate_.schur = {
      cp_certificate.identity,
      nonzero_hash(hash_mix(
          schur_collective_fingerprint(cp_certificate, ep_certificate,
                                       eh_certificate, binding),
          block_authority.collective_fingerprint_)),
      shape,
      LinearOperatorClass::nonsymmetric};
  candidate.certificate_.block_jacobian = nonzero_hash(hash_mix(
      schur_block_revision(cp_certificate, ep_certificate, eh_certificate,
                           binding),
      block_authority.rank_local_revision_));
  candidate.certificate_.block_scope_authority =
      block_authority.rank_local_revision_;
  candidate.certificate_.continuity_enthalpy = diagonal.revision;
  candidate.certificate_.minimum_scaled_abs_c_h = minimum_scaled;
  candidate.certificate_.maximum_scaled_abs_c_h = maximum_scaled;
  candidate.certificate_.active_cells = active_cells;
  candidate.certificate_.inactive_cells = cell_count(shape) - active_cells;
  candidate.certificate_.activity_local_fingerprint =
      binding.activity.local_fingerprint;
  candidate.certificate_.activity_collective_fingerprint =
      binding.activity.collective_fingerprint;
  const auto* typed_energy_pressure =
      dynamic_cast<const PressureEnergyPressureFluxOperator*>(
          binding.energy_pressure);
  if (typed_energy_pressure != nullptr &&
      (block_authority.scope_ ==
           PressureEnergySchurBlockScope::exact_cartesian_fixed_spatial ||
       block_authority.scope_ ==
           PressureEnergySchurBlockScope::total_energy_spatial_quasi_newton)) {
    const auto* typed_continuity =
        dynamic_cast<const PressureLinearOperator*>(
            binding.continuity_pressure);
    PressureEnergySharedPressureCertificate shared;
    if (typed_continuity != nullptr &&
        typed_continuity->certify_pressure_energy_shared_halo(
            *typed_continuity,
            PressureEnergySharedPressureScope::cartesian,
            *typed_energy_pressure, shared)) {
      candidate.shared_cartesian_pressure_ = typed_continuity;
      candidate.shared_energy_pressure_ = typed_energy_pressure;
      candidate.certificate_.shared_pressure = shared;
    }
  }
  if (!candidate.certificate_.shared_pressure.available() &&
      typed_energy_pressure != nullptr &&
      (block_authority.scope_ == PressureEnergySchurBlockScope::
                                      ibm_cartesian_spatial_quasi_newton ||
       block_authority.scope_ == PressureEnergySchurBlockScope::
                                      total_energy_spatial_quasi_newton)) {
    const auto* typed_continuity =
        dynamic_cast<const IbmPressureOperator*>(binding.continuity_pressure);
    PressureEnergySharedPressureCertificate shared;
    if (typed_continuity != nullptr &&
        typed_continuity->certify_pressure_energy_shared_halo(
            *typed_energy_pressure, shared)) {
      candidate.shared_cartesian_pressure_ = shared.regular_issuer_;
      candidate.shared_ibm_pressure_ = typed_continuity;
      candidate.shared_energy_pressure_ = typed_energy_pressure;
      candidate.certificate_.shared_pressure = shared;
    }
  }
  // The shared-halo policy changes the executable Schur route even though it
  // preserves the algebraic block identity.  Bind that policy into both the
  // collective and rank-local certificates so a generic three-halo operator
  // cannot be mistaken for the typed two-halo implementation.
  if (candidate.certificate_.shared_pressure.valid()) {
    candidate.certificate_.schur.collective_fingerprint = nonzero_hash(
        hash_mix(candidate.certificate_.schur.collective_fingerprint,
                 candidate.certificate_.shared_pressure
                     .collective_contract_));
    candidate.certificate_.block_jacobian = nonzero_hash(
        hash_mix(candidate.certificate_.block_jacobian,
                 candidate.certificate_.shared_pressure
                     .rank_local_contract_));
  }
  candidate.certificate_.sign_class = PressureEnergySchurSignClass::general;
  if (block_authority.scope_ ==
      PressureEnergySchurBlockScope::exact_cartesian_fixed_spatial) {
    candidate.certificate_.jacobian_scope =
        PressureEnergyJacobianScope::exact_cartesian_fixed_spatial;
  } else if (block_authority.scope_ ==
             PressureEnergySchurBlockScope::
                 ibm_cartesian_spatial_quasi_newton) {
    candidate.certificate_.jacobian_scope =
        PressureEnergyJacobianScope::ibm_cartesian_spatial_quasi_newton;
  } else if (block_authority.scope_ ==
             PressureEnergySchurBlockScope::
                 total_energy_spatial_quasi_newton) {
    candidate.certificate_.jacobian_scope =
        PressureEnergyJacobianScope::total_energy_spatial_quasi_newton;
  } else if (block_authority.scope_ ==
             PressureEnergySchurBlockScope::
                 ibm_double_diagonal_quasi_newton) {
    candidate.certificate_.jacobian_scope =
        PressureEnergyJacobianScope::ibm_double_diagonal_quasi_newton;
  } else {
    candidate.certificate_.jacobian_scope =
        PressureEnergyJacobianScope::generic_algebraic_quasi_newton;
  }
  candidate.certificate_.exact_algebraic_schur = true;
  candidate.certificate_.full_nonlinear_jacobian = false;
  candidate.certificate_.exact_block_equivalent = true;
  candidate.certificate_.cell_local_continuity_enthalpy = true;
  candidate.certificate_.native_mg_preconditioner_only = true;
  if (!candidate.certificate_.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergySchurBinding};
  }
  out = std::move(candidate);
  certificate = out.certificate_;
  return {};
}

Status PressureEnergySchurOperator::prepare_repeated_apply(
    PressureEnergySchurPreparedApplyEpoch& epoch) const noexcept {
  failure_ = {};
  epoch = {};
  if (repeated_apply_active_ || compiled_energy_enthalpy_ == nullptr ||
      shared_cartesian_pressure_ == nullptr ||
      shared_energy_pressure_ == nullptr ||
      !certificate_.shared_pressure.valid() ||
      !certificate_.valid() ||
      !components_current(continuity_pressure_,
                          continuity_pressure_certificate_, energy_pressure_,
                          energy_pressure_certificate_, energy_enthalpy_,
                          energy_enthalpy_certificate_)) {
    const Status status{StatusCode::invalid_plan,
                        kPressureEnergySchurApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  Status status =
      compiled_energy_enthalpy_->prepare_repeated_apply(enthalpy_epoch_);
  if (status) {
    status = shared_cartesian_pressure_
                 ->enter_pressure_energy_shared_prepared_halo(
                     certificate_.shared_pressure);
    pressure_halo_epoch_active_ = static_cast<bool>(status);
  }
  if (status) {
    status = compiled_energy_enthalpy_->enter_schur_prepared_halo();
    enthalpy_halo_epoch_active_ = static_cast<bool>(status);
  }
  if (!status) {
    if (enthalpy_halo_epoch_active_)
      compiled_energy_enthalpy_->close_schur_prepared_halo(false, -1);
    if (pressure_halo_epoch_active_)
      shared_cartesian_pressure_
          ->close_pressure_energy_shared_prepared_halo(false, -1);
    if (enthalpy_epoch_.valid()) {
      (void)compiled_energy_enthalpy_->close_repeated_apply(enthalpy_epoch_);
    }
    pressure_halo_epoch_active_ = false;
    enthalpy_halo_epoch_active_ = false;
    prepared_halo_epoch_ = 0U;
    prepared_pressure_exchange_ = 0U;
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  ++prepared_pressure_exchange_ordinal_;
  if (prepared_pressure_exchange_ordinal_ == 0U)
    ++prepared_pressure_exchange_ordinal_;
  prepared_halo_epoch_ = nonzero_hash(hash_mix(
      certificate_.block_jacobian, prepared_pressure_exchange_ordinal_));
  repeated_apply_active_ = true;
  epoch.issuer_ = this;
  epoch.block_jacobian_ = certificate_.block_jacobian;
  epoch.halo_epoch_ = prepared_halo_epoch_;
  return {};
}

Status PressureEnergySchurOperator::close_repeated_apply(
    PressureEnergySchurPreparedApplyEpoch& epoch) const noexcept {
  return close_repeated_apply(epoch, {}, -1);
}

Status PressureEnergySchurOperator::close_repeated_apply(
    PressureEnergySchurPreparedApplyEpoch& epoch,
    Status globally_consistent_solve_status,
    int lowest_failing_rank) const noexcept {
  const bool valid =
      repeated_apply_active_ && epoch.valid() && epoch.issuer_ == this &&
      epoch.block_jacobian_ == certificate_.block_jacobian &&
      epoch.halo_epoch_ == prepared_halo_epoch_ &&
      compiled_energy_enthalpy_ != nullptr &&
      shared_cartesian_pressure_ != nullptr &&
      pressure_halo_epoch_active_ && enthalpy_halo_epoch_active_ &&
      enthalpy_epoch_.valid();
  if (!valid) {
    if (enthalpy_halo_epoch_active_ && compiled_energy_enthalpy_ != nullptr)
      compiled_energy_enthalpy_->close_schur_prepared_halo(false, -1);
    if (pressure_halo_epoch_active_ && shared_cartesian_pressure_ != nullptr)
      shared_cartesian_pressure_
          ->close_pressure_energy_shared_prepared_halo(false, -1);
    if (enthalpy_epoch_.valid() && compiled_energy_enthalpy_ != nullptr)
      (void)compiled_energy_enthalpy_->close_repeated_apply(enthalpy_epoch_);
    repeated_apply_active_ = false;
    pressure_halo_epoch_active_ = false;
    enthalpy_halo_epoch_active_ = false;
    prepared_halo_epoch_ = 0U;
    prepared_pressure_exchange_ = 0U;
    epoch = {};
    return {StatusCode::invalid_plan, kPressureEnergySchurApply};
  }

  const Status enthalpy_close =
      compiled_energy_enthalpy_->close_repeated_apply(enthalpy_epoch_);
  const bool publish = static_cast<bool>(globally_consistent_solve_status) &&
                       static_cast<bool>(enthalpy_close);
  compiled_energy_enthalpy_->close_schur_prepared_halo(
      publish, publish ? -1 : lowest_failing_rank);
  shared_cartesian_pressure_->close_pressure_energy_shared_prepared_halo(
      publish, publish ? -1 : lowest_failing_rank);
  repeated_apply_active_ = false;
  pressure_halo_epoch_active_ = false;
  enthalpy_halo_epoch_active_ = false;
  prepared_halo_epoch_ = 0U;
  prepared_pressure_exchange_ = 0U;
  epoch = {};
  if (!enthalpy_close)
    return capture_component_failure(*energy_enthalpy_, enthalpy_close,
                                     failure_);
  return {};
}

Status PressureEnergySchurOperator::apply_energy_enthalpy(
    FieldView input, FieldView output) const noexcept {
  if (energy_enthalpy_ == nullptr) {
    const Status status{StatusCode::invalid_plan,
                        kPressureEnergySchurApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  if (!repeated_apply_active_)
    return component_apply(*energy_enthalpy_, input, output, failure_);
  if (compiled_energy_enthalpy_ == nullptr || !enthalpy_epoch_.valid()) {
    const Status status{StatusCode::invalid_plan,
                        kPressureEnergySchurApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  const Status status = compiled_energy_enthalpy_->apply_prepared(
      input, output, enthalpy_epoch_);
  if (!status)
    return capture_component_failure(*energy_enthalpy_, status, failure_);
  return {};
}

// Reuse the certified C_p/E_p exchange in the density-coupled operator.
// Ordinary Halo checks remain here; collective entry/exit protects the next
// density/enthalpy payload schedule from a rank-local component failure.
Status PressureEnergySchurOperator::apply_pressure_pair(
    FieldView pressure, FieldView continuity, FieldView energy,
    ReductionEngine &reductions) const noexcept {
  failure_ = {};
  const bool current =
      certificate_.valid() && certificate_.shared_pressure.valid() &&
      !repeated_apply_active_ && shared_cartesian_pressure_ &&
      shared_energy_pressure_ &&
      components_current(continuity_pressure_, continuity_pressure_certificate_,
                         energy_pressure_, energy_pressure_certificate_,
                         energy_enthalpy_, energy_enthalpy_certificate_) &&
      !overlaps(as_const(continuity), as_const(energy));
  Status status =
      current ? Status{}
              : Status{StatusCode::invalid_plan, kPressureEnergySchurApply};
  if (status)
    status =
        shared_cartesian_pressure_->validate_apply_views(pressure, continuity);
  if (status)
    status = shared_energy_pressure_->validate_apply_views(pressure, energy);
  status = reductions.consensus(status);
  if (!status) {
    failure_ = {status, LinearOperatorStatusScope::collective,
                reductions.lowest_failing_rank()};
    return status;
  }
  PressureEnergySharedPressureInputCertificate shared_input;
  if (shared_ibm_pressure_) {
    status = shared_ibm_pressure_->exchange_pressure_energy_shared_input(
        pressure, certificate_.shared_pressure, shared_input);
    if (status)
      status = shared_ibm_pressure_->apply_pressure_energy_shared_input(
          pressure, continuity, certificate_.shared_pressure, shared_input);
  } else {
    status = shared_cartesian_pressure_->exchange_pressure_energy_shared_input(
        pressure, certificate_.shared_pressure, shared_input);
    if (status)
      status = shared_cartesian_pressure_->apply_pressure_energy_shared_input(
          pressure, continuity, certificate_.shared_pressure, shared_input);
  }
  if (!status)
    capture_component_failure(*continuity_pressure_, status, failure_);
  if (status) {
    status = shared_energy_pressure_->apply_pressure_energy_shared_input(
        pressure, energy, certificate_.shared_pressure, shared_input);
    if (!status)
      capture_component_failure(*energy_pressure_, status, failure_);
  }
  const auto prior = failure_;
  status = reductions.consensus(status);
  if (!status) {
    const bool collective_origin =
        prior.status.code == status.code &&
        prior.status.detail == status.detail &&
        prior.status_scope == LinearOperatorStatusScope::collective;
    failure_ = {status, LinearOperatorStatusScope::collective,
                collective_origin ? prior.lowest_failing_rank
                                  : reductions.lowest_failing_rank()};
  }
  return status;
}

Status PressureEnergySchurOperator::apply(FieldView pressure,
                                          FieldView output) const noexcept {
  failure_ = {};
  const Int3 shape = certificate_.schur.local_shape;
  const bool components_valid =
      certificate_.valid() && continuity_pressure_ != nullptr &&
      energy_pressure_ != nullptr && energy_enthalpy_ != nullptr &&
      components_current(continuity_pressure_,
                         continuity_pressure_certificate_, energy_pressure_,
                         energy_pressure_certificate_, energy_enthalpy_,
                         energy_enthalpy_certificate_);
  const bool views_valid =
      valid_scalar_view(pressure, shape) &&
      valid_scalar_view(output, shape) &&
      !overlaps(as_const(pressure), as_const(output)) &&
      !overlaps(as_const(pressure), continuity_enthalpy_diagonal_) &&
      !overlaps(as_const(output), continuity_enthalpy_diagonal_) &&
      !overlaps(as_const(pressure), continuity_enthalpy_row_scale_) &&
      !overlaps(as_const(output), continuity_enthalpy_row_scale_) &&
      !overlaps(as_const(pressure),
                as_const(workspace_.continuity_response)) &&
      !overlaps(as_const(pressure),
                as_const(workspace_.eliminated_enthalpy)) &&
      !overlaps(as_const(pressure), as_const(workspace_.energy_response)) &&
      !overlaps(as_const(output),
                as_const(workspace_.continuity_response)) &&
      !overlaps(as_const(output),
                as_const(workspace_.eliminated_enthalpy)) &&
      !overlaps(as_const(output), as_const(workspace_.energy_response));
  Status validation =
      components_valid && views_valid
          ? Status{}
          : Status{StatusCode::invalid_plan, kPressureEnergySchurApply};

  if (repeated_apply_active_) {
    const bool prepared_current =
        prepared_halo_epoch_ != 0U && pressure_halo_epoch_active_ &&
        enthalpy_halo_epoch_active_ && enthalpy_epoch_.valid() &&
        shared_cartesian_pressure_ != nullptr &&
        shared_energy_pressure_ != nullptr &&
        compiled_energy_enthalpy_ != nullptr &&
        certificate_.shared_pressure.valid();
    if (validation && !prepared_current) {
      validation = {StatusCode::invalid_plan, kPressureEnergySchurApply};
    }
    Status deferred = validation;

    ++prepared_pressure_exchange_ordinal_;
    if (prepared_pressure_exchange_ordinal_ == 0U)
      ++prepared_pressure_exchange_ordinal_;
    const RevisionToken exchange_token = nonzero_hash(hash_mix(
        prepared_halo_epoch_, prepared_pressure_exchange_ordinal_));
    FieldView pressure_payload = pressure;
    const bool pressure_exchange_view_valid =
        certificate_.shared_pressure.valid() &&
        pressure.field == certificate_.shared_pressure.pressure_field_ &&
        detail::valid_cell_view(
            as_const(pressure), shape, 0U, 1U,
            certificate_.shared_pressure.halo_width_);
    if (deferred && !pressure_exchange_view_valid) {
      deferred = {StatusCode::invalid_plan, kPressureEnergySchurApply};
    }
    if (!pressure_exchange_view_valid) {
      // Keep the fixed pressure-Halo schedule even for a rank-local invalid
      // Krylov view.  The Schur-owned reach-two eliminated field is a valid,
      // disjoint benign payload after relabelling; deferred prevents either
      // pressure block from consuming it.
      pressure_payload = workspace_.eliminated_enthalpy;
      pressure_payload.field = certificate_.shared_pressure.pressure_field_;
      if (valid_scalar_view(workspace_.eliminated_enthalpy, shape)) {
        for_each_cell(shape, [&](Int3 cell) {
          pressure_payload.unchecked(cell, 0U) = 0.0;
        });
      }
    }
    Status immediate{StatusCode::invalid_plan, kPressureEnergySchurApply};
    if (shared_cartesian_pressure_ != nullptr) {
      immediate = shared_cartesian_pressure_
                      ->exchange_pressure_energy_shared_input_prepared(
                          pressure_payload, certificate_.shared_pressure,
                          deferred);
    }
    retain_first_failure(immediate, deferred);
    if (immediate && deferred)
      prepared_pressure_exchange_ = exchange_token;

    if (deferred && prepared_pressure_exchange_ == exchange_token) {
      Status local = shared_cartesian_pressure_->apply_after_exchange(
          pressure_payload, workspace_.continuity_response);
      if (local && shared_ibm_pressure_ != nullptr) {
        local = shared_ibm_pressure_->decorate_pressure_action(
            pressure_payload, workspace_.continuity_response);
      }
      retain_first_failure(local, deferred);
    }

    if (deferred) {
      for_each_cell(shape, [&](Int3 cell) {
        workspace_.eliminated_enthalpy.unchecked(cell, 0U) =
            active_cell(activity_, shape, cell)
                ? workspace_.continuity_response.unchecked(cell, 0U) /
                      continuity_enthalpy_diagonal_.unchecked(cell, 0U)
                : 0.0;
      });
    } else if (valid_scalar_view(workspace_.eliminated_enthalpy, shape)) {
      for_each_cell(shape, [&](Int3 cell) {
        workspace_.eliminated_enthalpy.unchecked(cell, 0U) = 0.0;
      });
    }

    if (compiled_energy_enthalpy_ != nullptr) {
      immediate = compiled_energy_enthalpy_->apply_schur_prepared(
          workspace_.eliminated_enthalpy, workspace_.energy_response,
          deferred);
    } else {
      immediate = {StatusCode::invalid_plan, kPressureEnergySchurApply};
    }
    retain_first_failure(immediate, deferred);
    if (deferred && prepared_pressure_exchange_ == exchange_token) {
      // E_h uses a disjoint HaloEngine, so the completed pressure exchange is
      // still the exact shared C_p/E_p input.  Stage E_p over the now-dead C_p
      // response and commit the caller output only after both blocks succeed.
      const Status local = shared_energy_pressure_->apply_after_exchange(
          pressure_payload, workspace_.continuity_response);
      retain_first_failure(local, deferred);
    }
    prepared_pressure_exchange_ = 0U;
    if (!deferred) {
      failure_ = {deferred, LinearOperatorStatusScope::rank_local, -1};
      return deferred;
    }

    for_each_cell(shape, [&](Int3 cell) {
      if (active_cell(activity_, shape, cell)) {
        output.unchecked(cell, 0U) =
            workspace_.continuity_response.unchecked(cell, 0U) -
            workspace_.energy_response.unchecked(cell, 0U);
      } else {
        output.unchecked(cell, 0U) = pressure.unchecked(cell, 0U);
      }
    });
    return {};
  }

  if (!validation) {
    failure_ = {validation, LinearOperatorStatusScope::rank_local, -1};
    return validation;
  }

  Status status;
  const bool shared_pressure = certificate_.shared_pressure.valid();
  if (shared_pressure) {
    // Consume E_p immediately after the shared C_p exchange.  Besides saving
    // the second payload halo, this keeps the per-input certificate fail-closed:
    // no intervening exchange can advance the certified pressure ghost view.
    PressureEnergySharedPressureInputCertificate shared_input;
    // An IBM shared certificate also carries its regular Cartesian issuer.
    // Preserve the owning wrapper so solid rows and interface cuts are applied.
    if (shared_cartesian_pressure_ != nullptr && shared_ibm_pressure_ == nullptr) {
      status = shared_cartesian_pressure_
                   ->exchange_pressure_energy_shared_input(
                       pressure, certificate_.shared_pressure, shared_input);
      if (!status)
        return capture_component_failure(*continuity_pressure_, status,
                                         failure_);
      status = shared_cartesian_pressure_
                   ->apply_pressure_energy_shared_input(
                       pressure, workspace_.continuity_response,
                       certificate_.shared_pressure, shared_input);
    } else if (shared_ibm_pressure_ != nullptr) {
      status = shared_ibm_pressure_->exchange_pressure_energy_shared_input(
          pressure, certificate_.shared_pressure, shared_input);
      if (!status)
        return capture_component_failure(*continuity_pressure_, status,
                                         failure_);
      status = shared_ibm_pressure_->apply_pressure_energy_shared_input(
          pressure, workspace_.continuity_response,
          certificate_.shared_pressure, shared_input);
    } else {
      status = {StatusCode::invalid_plan, kPressureEnergySchurApply};
    }
    if (!status)
      return capture_component_failure(*continuity_pressure_, status,
                                       failure_);
    status = shared_energy_pressure_->apply_pressure_energy_shared_input(
        pressure, output, certificate_.shared_pressure, shared_input);
    if (!status)
      return capture_component_failure(*energy_pressure_, status, failure_);
  } else {
    status = component_apply(*continuity_pressure_, pressure,
                             workspace_.continuity_response, failure_);
    if (!status) return status;
  }
  for_each_cell(shape, [&](Int3 cell) {
    workspace_.eliminated_enthalpy.unchecked(cell, 0U) =
        active_cell(activity_, shape, cell)
            ? workspace_.continuity_response.unchecked(cell, 0U) /
                  continuity_enthalpy_diagonal_.unchecked(cell, 0U)
            : 0.0;
  });
  status = apply_energy_enthalpy(workspace_.eliminated_enthalpy,
                                 workspace_.energy_response);
  if (!status) return status;
  if (!shared_pressure) {
    status = component_apply(*energy_pressure_, pressure, output, failure_);
    if (!status) return status;
  }
  for_each_cell(shape, [&](Int3 cell) {
    if (active_cell(activity_, shape, cell)) {
      output.unchecked(cell, 0U) -=
          workspace_.energy_response.unchecked(cell, 0U);
    } else {
      output.unchecked(cell, 0U) = pressure.unchecked(cell, 0U);
    }
  });
  return {};
}

Status PressureEnergySchurOperator::form_pressure_rhs(
    ConstFieldView continuity_residual, ConstFieldView energy_residual,
    FieldView output) const noexcept {
  failure_ = {};
  const Int3 shape = certificate_.schur.local_shape;
  if (!certificate_.valid() || energy_enthalpy_ == nullptr ||
      !components_current(continuity_pressure_,
                          continuity_pressure_certificate_,
                          energy_pressure_, energy_pressure_certificate_,
                          energy_enthalpy_,
                          energy_enthalpy_certificate_) ||
      !runtime_views_valid(continuity_residual, energy_residual, output,
                           shape, workspace_,
                           continuity_enthalpy_diagonal_,
                           continuity_enthalpy_row_scale_)) {
    return {StatusCode::invalid_plan, kPressureEnergySchurApply};
  }
  for_each_cell(shape, [&](Int3 cell) {
    workspace_.eliminated_enthalpy.unchecked(cell, 0U) =
        active_cell(activity_, shape, cell)
            ? continuity_residual.unchecked(cell, 0U) /
                  continuity_enthalpy_diagonal_.unchecked(cell, 0U)
            : 0.0;
  });
  Status status = apply_energy_enthalpy(workspace_.eliminated_enthalpy,
                                        workspace_.energy_response);
  if (!status) return status;
  for_each_cell(shape, [&](Int3 cell) {
    output.unchecked(cell, 0U) = active_cell(activity_, shape, cell)
                                    ? -energy_residual.unchecked(cell, 0U) +
                                          workspace_.energy_response.unchecked(
                                              cell, 0U)
                                    : 0.0;
  });
  return {};
}

Status PressureEnergySchurOperator::recover_enthalpy(
    ConstFieldView continuity_residual, FieldView pressure_correction,
    FieldView enthalpy_correction) const noexcept {
  failure_ = {};
  const Int3 shape = certificate_.schur.local_shape;
  if (!certificate_.valid() || continuity_pressure_ == nullptr ||
      !components_current(continuity_pressure_,
                          continuity_pressure_certificate_,
                          energy_pressure_, energy_pressure_certificate_,
                          energy_enthalpy_,
                          energy_enthalpy_certificate_) ||
      !runtime_views_valid(continuity_residual,
                           as_const(pressure_correction),
                           enthalpy_correction, shape, workspace_,
                           continuity_enthalpy_diagonal_,
                           continuity_enthalpy_row_scale_)) {
    return {StatusCode::invalid_plan, kPressureEnergySchurApply};
  }
  Status status = component_apply(*continuity_pressure_, pressure_correction,
                                  workspace_.continuity_response, failure_);
  if (!status) return status;
  for_each_cell(shape, [&](Int3 cell) {
    enthalpy_correction.unchecked(cell, 0U) =
        active_cell(activity_, shape, cell)
            ? -(continuity_residual.unchecked(cell, 0U) +
                workspace_.continuity_response.unchecked(cell, 0U)) /
                  continuity_enthalpy_diagonal_.unchecked(cell, 0U)
            : 0.0;
  });
  return {};
}

Status PressureEnergySchurOperator::
    form_pressure_rhs_from_continuity_system_rhs(
        ConstFieldView continuity_system_rhs,
        ConstFieldView energy_residual, FieldView output) const noexcept {
  failure_ = {};
  const Int3 shape = certificate_.schur.local_shape;
  if (!certificate_.valid() || energy_enthalpy_ == nullptr ||
      !components_current(continuity_pressure_,
                          continuity_pressure_certificate_,
                          energy_pressure_, energy_pressure_certificate_,
                          energy_enthalpy_,
                          energy_enthalpy_certificate_) ||
      !runtime_views_valid(continuity_system_rhs, energy_residual, output,
                           shape, workspace_,
                           continuity_enthalpy_diagonal_,
                           continuity_enthalpy_row_scale_)) {
    return {StatusCode::invalid_plan, kPressureEnergySchurApply};
  }
  for_each_cell(shape, [&](Int3 cell) {
    workspace_.eliminated_enthalpy.unchecked(cell, 0U) =
        active_cell(activity_, shape, cell)
            ? continuity_system_rhs.unchecked(cell, 0U) /
                  continuity_enthalpy_diagonal_.unchecked(cell, 0U)
            : 0.0;
  });
  Status status = apply_energy_enthalpy(workspace_.eliminated_enthalpy,
                                        workspace_.energy_response);
  if (!status) return status;
  for_each_cell(shape, [&](Int3 cell) {
    output.unchecked(cell, 0U) =
        active_cell(activity_, shape, cell)
            ? -energy_residual.unchecked(cell, 0U) -
                  workspace_.energy_response.unchecked(cell, 0U)
            : 0.0;
  });
  return {};
}

Status PressureEnergySchurOperator::
    recover_enthalpy_from_continuity_system_rhs(
        ConstFieldView continuity_system_rhs,
        FieldView pressure_correction,
        FieldView enthalpy_correction) const noexcept {
  failure_ = {};
  const Int3 shape = certificate_.schur.local_shape;
  if (!certificate_.valid() || continuity_pressure_ == nullptr ||
      !components_current(continuity_pressure_,
                          continuity_pressure_certificate_,
                          energy_pressure_, energy_pressure_certificate_,
                          energy_enthalpy_,
                          energy_enthalpy_certificate_) ||
      !runtime_views_valid(continuity_system_rhs,
                           as_const(pressure_correction),
                           enthalpy_correction, shape, workspace_,
                           continuity_enthalpy_diagonal_,
                           continuity_enthalpy_row_scale_)) {
    return {StatusCode::invalid_plan, kPressureEnergySchurApply};
  }
  Status status = component_apply(*continuity_pressure_, pressure_correction,
                                  workspace_.continuity_response, failure_);
  if (!status) return status;
  for_each_cell(shape, [&](Int3 cell) {
    enthalpy_correction.unchecked(cell, 0U) =
        active_cell(activity_, shape, cell)
            ? (continuity_system_rhs.unchecked(cell, 0U) -
               workspace_.continuity_response.unchecked(cell, 0U)) /
                  continuity_enthalpy_diagonal_.unchecked(cell, 0U)
            : 0.0;
  });
  return {};
}

}  // namespace hundun
