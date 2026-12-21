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

using piso_detail::finite_positive;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::kPressureCorrectionSafetyFraction;
using piso_detail::mix_face;
using piso_detail::mix_view;
using piso_detail::same_field_identity;
using piso_detail::same_pressure_certificate;

Status PressureVelocityCoupler::correct_state_impl(
    const PressureCorrectionCertificate& pressure,
    FieldView correction,
    PisoTrialStateView state,
    FaceFluxView trial_flux,
    std::uint8_t corrector,
    StateCorrectionContract contract,
    double sealed_alpha,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  impl.current_pressure_work = {};
  if (corrector == 2U) {
    impl.terminal = {};
    impl.corrected_pending = {};
  }
  const Int3 cells = impl.cells;
  const ConstFieldView correction_read = as_const(correction);
  const ConstFieldView velocity = as_const(state.velocity);
  const ConstFieldView perturbation = as_const(state.pressure_perturbation);
  const ConstFieldView density = as_const(state.density);
  const ConstFaceFluxView phi_h_by_a = as_const(impl.workspace.phi_h_by_a);
  const ConstFaceFluxView output_flux = as_const(trial_flux);
  const bool valid =
      impl.pressure_boundary.current() && pressure.valid() &&
      impl.pressure_reference_kind ==
          PressureReferenceKind::boundary_absolute &&
      pressure.plan == impl.fingerprint &&
      (corrector == 1U || corrector == 2U) &&
      pressure.corrector == corrector && impl.current.valid() &&
      impl.current.corrector == corrector &&
      pressure.intermediate == impl.current.dependency &&
      pressure.thermophysical_boundary_semantics ==
          impl.current.thermophysical_boundary_semantics &&
      pressure.thermophysical_boundary_target ==
          impl.current.thermophysical_boundary_target &&
      pressure.thermophysical_boundary_rank_local_binding ==
          impl.current.thermophysical_boundary_rank_local_binding &&
      pressure.thermophysical_boundary_collective_lineage ==
          impl.current.thermophysical_boundary_collective_lineage &&
      pressure.thermophysical_boundary_rank_local_lineage ==
          impl.current.thermophysical_boundary_rank_local_lineage &&
      correction.field == impl.correction_field &&
      detail::valid_cell_view(correction_read, cells, 0U, 1U, 1U) &&
      detail::valid_cell_view(state.velocity, cells, 0U, 3U) &&
      detail::valid_cell_view(state.pressure_perturbation, cells, 0U, 1U) &&
      detail::valid_cell_view(state.density, cells, 0U, 1U) &&
      detail::valid_cell_view(state.drho_dp_h_y, cells, 0U, 1U, 0U) &&
      detail::valid_flux_view(trial_flux, cells) &&
      !trial_flux.certificate.valid() &&
      !detail::field_views_overlap(velocity, perturbation) &&
      !detail::field_views_overlap(velocity, density) &&
      !detail::field_views_overlap(perturbation, density) &&
      !detail::field_views_overlap(correction_read, velocity) &&
      !detail::field_views_overlap(correction_read, perturbation) &&
      !detail::field_views_overlap(correction_read, density) &&
      !detail::field_views_overlap(state.drho_dp_h_y, velocity) &&
      !detail::field_views_overlap(state.drho_dp_h_y, perturbation) &&
      !detail::field_views_overlap(state.drho_dp_h_y, density) &&
      !detail::field_views_overlap(
          correction_read, as_const(impl.workspace.pressure_gradient));
  if (!valid) {
    impl.current = {};
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const ConstFieldView cell_views[]{correction_read, velocity, perturbation,
                                    density, state.drho_dp_h_y};
  const ConstFaceFieldView output_faces[]{output_flux.x, output_flux.y,
                                          output_flux.z};
  for (ConstFieldView cell : cell_views) {
    for (ConstFaceFieldView face : output_faces) {
      if (detail::cell_face_views_overlap(cell, face)) {
        impl.current = {};
        return {StatusCode::invalid_plan, kPisoCoupler};
      }
    }
  }
  const ConstFaceFieldView internal_faces[]{
      phi_h_by_a.x, phi_h_by_a.y, phi_h_by_a.z,
      as_const(impl.workspace.x_pressure_coefficient),
      as_const(impl.workspace.y_pressure_coefficient),
      as_const(impl.workspace.z_pressure_coefficient)};
  for (ConstFaceFieldView output : output_faces) {
    for (ConstFaceFieldView internal : internal_faces) {
      if (detail::face_views_overlap(output, internal)) {
        impl.current = {};
        return {StatusCode::invalid_plan, kPisoCoupler};
      }
    }
  }

  double alpha = 1.0;
  double maximum_depletion = 0.0;
  Status status{};
  if (contract == StateCorrectionContract::pressure_sealed) {
    alpha = sealed_alpha;
  } else {
    double local_max_depletion = 0.0;
    Status local_status{};
    for (std::int32_t iz = 0; iz < cells.z && local_status; ++iz) {
      for (std::int32_t iy = 0; iy < cells.y && local_status; ++iy) {
        for (std::int32_t ix = 0; ix < cells.x; ++ix) {
          const Int3 cell{ix, iy, iz};
          const double rho = density.unchecked(cell, 0U);
          const double psi = state.drho_dp_h_y.unchecked(cell, 0U);
          const double delta = correction_read.unchecked(cell, 0U);
          if (!finite_positive(rho) || !std::isfinite(psi) || psi < 0.0 ||
              !std::isfinite(delta)) {
            local_status = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          const double psi_delta = psi * delta;
          if (!std::isfinite(psi_delta)) {
            local_status = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          const double depletion = std::max(0.0, -psi_delta / rho);
          if (!std::isfinite(depletion)) {
            local_status = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          local_max_depletion = std::max(local_max_depletion, depletion);
        }
      }
    }
    status = reductions.checked_max(
        {&local_max_depletion, 1U}, {&maximum_depletion, 1U},
        local_status);
    if (!status) {
      impl.current = {};
      return status;
    }
    if (contract == StateCorrectionContract::pressure_unsealed &&
        maximum_depletion > kPressureCorrectionSafetyFraction) {
      alpha = std::nextafter(
          kPressureCorrectionSafetyFraction / maximum_depletion, 0.0);
    }
  }
  if (!std::isfinite(alpha) || !(alpha > 0.0) || alpha > 1.0) {
    impl.current = {};
    return {StatusCode::numerical_failure, kPisoNumerical};
  }
  if (alpha < 1.0) {
    for (std::int32_t iz = 0; iz < cells.z; ++iz) {
      for (std::int32_t iy = 0; iy < cells.y; ++iy) {
        for (std::int32_t ix = 0; ix < cells.x; ++ix) {
          const Int3 cell{ix, iy, iz};
          const double scaled = alpha * correction.unchecked(cell, 0U);
          if (!std::isfinite(scaled)) {
            impl.current = {};
            return {StatusCode::numerical_failure, kPisoNumerical};
          }
          correction.unchecked(cell, 0U) = scaled;
        }
      }
    }
  }

  std::array<FieldView, 1U> correction_views{correction};
  HaloTicket ticket;
  status = impl.correction_halo->begin(
      impl.correction_halo_stage,
      {correction_views.data(), correction_views.size()}, ticket);
  if (status) {
    status = impl.correction_halo->finish(
        ticket, {correction_views.data(), correction_views.size()});
  }
  if (!status) {
    impl.current = {};
    return status;
  }
  correction = correction_views[0U];
  status = impl.pressure_boundary.fill_ghosts(correction);
  status = reductions.consensus(status);
  if (!status) {
    impl.current = {};
    return status;
  }
  // Quadratic IBM reconstruction is a post-solve correction only. Its
  // compact donor gather must never enter a Krylov/MG operator application.
  if (impl.immersed_interface != nullptr &&
      impl.pressure_correction_donors != nullptr) {
    std::array<FieldView, 1U> donor_views{correction};
    status = impl.pressure_correction_donors->preflight_exchange(
        impl.pressure_correction_donor_stage,
        {donor_views.data(), donor_views.size()});
    status = reductions.consensus(status);
    if (status) {
      status = impl.pressure_correction_donors->exchange(
        impl.pressure_correction_donor_stage,
        {donor_views.data(), donor_views.size()});
    }
    status = reductions.consensus(status);
    if (!status) {
      impl.current = {};
      return status;
    }
    correction = donor_views[0U];
  }
  const ConstFieldView corrected_read = as_const(correction);
  const std::array<ConstFieldView, 1U> gradient_reads{corrected_read};
  const std::array<FieldView, 1U> gradient_writes{
      impl.workspace.pressure_gradient};
  const KernelBox box{{0, 0, 0}, cells};
  const KernelInvocation gradient_invocation{
      {gradient_reads.data(), gradient_reads.size()},
      {gradient_writes.data(), gradient_writes.size()}, box, 0U, 0U, 1U,
      0U, nullptr};
  status = cartesian_gradient(*impl.kernels, gradient_invocation);
  if (status && impl.immersed_interface != nullptr) {
    status = impl.immersed_interface->correct_pressure_gradient(
        corrected_read, impl.workspace.pressure_gradient);
  }
  status = reductions.consensus(status);
  if (!status) {
    impl.current = {};
    return status;
  }

  for (std::int32_t iz = 0; iz < cells.z; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        const double delta = corrected_read.unchecked(cell, 0U);
        const double next_pressure =
            perturbation.unchecked(cell, 0U) + delta;
        const double next_density =
            density.unchecked(cell, 0U) +
            state.drho_dp_h_y.unchecked(cell, 0U) * delta;
        if (!std::isfinite(delta) || !std::isfinite(next_pressure) ||
            !(next_density > 0.0) || !std::isfinite(next_density)) {
          impl.current = {};
          return {StatusCode::numerical_failure, kPisoNumerical};
        }
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          const double next_velocity =
              impl.workspace.h_by_a.unchecked(cell, component) -
              impl.workspace.r_au.unchecked(cell, component) *
                  impl.workspace.pressure_gradient.unchecked(cell, component);
          if (!std::isfinite(next_velocity)) {
            impl.current = {};
            return {StatusCode::numerical_failure, kPisoNumerical};
          }
        }
      }
    }
  }
  const CartesianAxis axes[]{CartesianAxis::x, CartesianAxis::y,
                             CartesianAxis::z};
  for (CartesianAxis axis : axes) {
    const ConstFaceFieldView source = detail::select(phi_h_by_a, axis);
    const ConstFaceFieldView coefficient =
        axis == CartesianAxis::x
            ? as_const(impl.workspace.x_pressure_coefficient)
            : (axis == CartesianAxis::y
                   ? as_const(impl.workspace.y_pressure_coefficient)
                   : as_const(impl.workspace.z_pressure_coefficient));
    const FaceFieldView output = detail::select(trial_flux, axis);
    for (std::int32_t iz = 0; iz < output.extents.z; ++iz) {
      for (std::int32_t iy = 0; iy < output.extents.y; ++iy) {
        for (std::int32_t ix = 0; ix < output.extents.x; ++ix) {
          const Int3 face{ix, iy, iz};
          const double next =
              source.unchecked(face) +
              impl.pressure_boundary.mass_flux_response_unchecked(
                  corrected_read, axis, face, coefficient.unchecked(face));
          if (!std::isfinite(next)) {
            impl.current = {};
            return {StatusCode::numerical_failure, kPisoNumerical};
          }
        }
      }
    }
  }

  for (std::int32_t iz = 0; iz < cells.z; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        const double delta = corrected_read.unchecked(cell, 0U);
        state.pressure_perturbation.unchecked(cell, 0U) += delta;
        state.density.unchecked(cell, 0U) +=
            state.drho_dp_h_y.unchecked(cell, 0U) * delta;
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          state.velocity.unchecked(cell, component) =
              impl.workspace.h_by_a.unchecked(cell, component) -
              impl.workspace.r_au.unchecked(cell, component) *
                  impl.workspace.pressure_gradient.unchecked(cell, component);
        }
      }
    }
  }
  for (CartesianAxis axis : axes) {
    const ConstFaceFieldView source = detail::select(phi_h_by_a, axis);
    const ConstFaceFieldView coefficient =
        axis == CartesianAxis::x
            ? as_const(impl.workspace.x_pressure_coefficient)
            : (axis == CartesianAxis::y
                   ? as_const(impl.workspace.y_pressure_coefficient)
                   : as_const(impl.workspace.z_pressure_coefficient));
    const FaceFieldView output = detail::select(trial_flux, axis);
    for (std::int32_t iz = 0; iz < output.extents.z; ++iz) {
      for (std::int32_t iy = 0; iy < output.extents.y; ++iy) {
        for (std::int32_t ix = 0; ix < output.extents.x; ++ix) {
          const Int3 face{ix, iy, iz};
          output.unchecked(face) =
              source.unchecked(face) +
              impl.pressure_boundary.mass_flux_response_unchecked(
                  corrected_read, axis, face, coefficient.unchecked(face));
        }
      }
    }
  }

  if (impl.immersed_interface != nullptr) {
    status = impl.immersed_interface->constrain_corrected_state(
        state.velocity, trial_flux);
    if (!status) {
      impl.current = {};
      return status;
    }
  }

  std::uint64_t state_hash = kFnvOffset;
  state_hash = hash_mix(state_hash, pressure.state);
  state_hash = mix_view(state_hash, corrected_read);
  state_hash = mix_view(state_hash, as_const(state.velocity));
  state_hash = mix_view(state_hash, as_const(state.pressure_perturbation));
  state_hash = mix_view(state_hash, as_const(state.density));
  state_hash = mix_face(state_hash, output_flux.x);
  state_hash = mix_face(state_hash, output_flux.y);
  state_hash = mix_face(state_hash, output_flux.z);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_semantics);
  state_hash =
      hash_mix(state_hash, pressure.thermophysical_boundary_target);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_rank_local_binding);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_collective_lineage);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_rank_local_lineage);
  state_hash = hash_mix(
      state_hash, impl.current_pressure_reference.pressure_reference);
  PisoStateCorrectionCertificate candidate;
  candidate.plan = impl.fingerprint;
  candidate.pressure_system = pressure.state;
  candidate.correction = corrected_read.revision;
  candidate.velocity = state.velocity.revision;
  candidate.pressure = state.pressure_perturbation.revision;
  candidate.density = state.density.revision;
  candidate.face_flux = trial_flux.revision;
  candidate.state = state_hash == 0U ? 1U : state_hash;
  candidate.corrector = corrector;
  candidate.closure = PisoStateClosure::pressure_affine;
  candidate.thermophysical_boundary_semantics =
      pressure.thermophysical_boundary_semantics;
  candidate.thermophysical_boundary_target =
      pressure.thermophysical_boundary_target;
  candidate.thermophysical_boundary_rank_local_binding =
      pressure.thermophysical_boundary_rank_local_binding;
  candidate.thermophysical_boundary_collective_lineage =
      pressure.thermophysical_boundary_collective_lineage;
  candidate.thermophysical_boundary_rank_local_lineage =
      pressure.thermophysical_boundary_rank_local_lineage;
  candidate.input_pressure_reference = impl.current_pressure_reference;
  candidate.output_pressure_reference = impl.current_pressure_reference;
  if (corrector == 1U) {
    impl.predecessor_c1.valid = true;
    impl.predecessor_c1.alpha = alpha;
    impl.predecessor_c1.maximum_depletion = maximum_depletion;
    impl.corrected_c1 = candidate;
  }
  impl.current = {};
  impl.current_pressure_reference = {};
  impl.current_absolute_pressure_reference = 0.0;
  certificate = candidate;
  return {};
}

Status PressureVelocityCoupler::correct_trial_state(
    const PressureCorrectionCertificate& pressure,
    FieldView correction,
    PisoTrialStateView state,
    FaceFluxView trial_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  if (pressure.corrector != 1U) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  return correct_state_impl(pressure, correction, state, trial_flux, 1U,
                            StateCorrectionContract::pressure_unsealed, 1.0,
                            reductions, certificate);
}

Status PressureVelocityCoupler::correct_coupled_trial_state(
    const PressureCorrectionCertificate& pressure,
    FieldView pressure_correction,
    ConstFieldView enthalpy_correction,
    PisoCoupledStateView state,
    PisoExactThermodynamicCandidateView candidate,
    FaceFluxView trial_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  if (implementation_ == nullptr || pressure.corrector != 1U) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  implementation_->sealed = {};
  return correct_exact_coupled_state_impl(
      pressure, pressure_correction, enthalpy_correction, state, candidate,
      trial_flux, 1U, reductions, certificate);
}

Status PressureVelocityCoupler::correct_pending_state(
    const PressureCorrectionCertificate& pressure,
    FieldView correction,
    PisoTrialStateView state,
    PendingFaceFluxView& pending_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  impl.corrected_pending = {};
  if (pressure.corrector != 2U || !pending_flux.valid() ||
      pending_flux.writer_ == nullptr || pending_flux.storage_ == nullptr) {
    impl.sealed = {};
    impl.current = {};
    impl.current_corrected_c1 = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  bool has_sealed_alpha = false;
  double sealed_alpha = 1.0;
  if (impl.sealed.valid) {
    const LinearOperatorCertificate& exact = impl.sealed.exact_operator;
    const bool complete_exact =
        exact.identity.fingerprint != 0U &&
        exact.collective_fingerprint != 0U &&
        exact.local_shape.x > 0 && exact.local_shape.y > 0 &&
        exact.local_shape.z > 0;
    const bool matching =
        complete_exact &&
        same_pressure_certificate(impl.sealed.pressure, pressure) &&
        same_field_identity(impl.sealed.correction, as_const(correction)) &&
        std::isfinite(impl.sealed.alpha) && impl.sealed.alpha > 0.0 &&
        impl.sealed.alpha <= 1.0;
    if (!matching) {
      impl.sealed = {};
      impl.current = {};
      return {StatusCode::invalid_plan, kPisoCoupler};
    }
    has_sealed_alpha = true;
    sealed_alpha = impl.sealed.alpha;
    impl.sealed = {};
  }
  FaceFluxView output;
  output.x = pending_flux.x_;
  output.y = pending_flux.y_;
  output.z = pending_flux.z_;
  output.revision = pending_flux.revision_;
  const Status status = correct_state_impl(
      pressure, correction, state, output, 2U,
      has_sealed_alpha ? StateCorrectionContract::pressure_sealed
                       : StateCorrectionContract::pressure_unsealed,
      sealed_alpha, reductions, certificate);
  if (status) {
    impl.corrected_pending = {certificate,
                              &pending_flux,
                              pending_flux.writer_,
                              pending_flux.storage_,
                              pending_flux.revision_,
                              pending_flux.writer_identity_,
                              pending_flux.attempt_identity_};
    impl.corrected_pending.active_cells = impl.continuity_activity.cells;
    impl.corrected_pending.activity_local_fingerprint =
        impl.continuity_activity.local_fingerprint;
    impl.corrected_pending.activity_collective_fingerprint =
        impl.continuity_activity.collective_fingerprint;
  }
  return status;
}

Status PressureVelocityCoupler::correct_coupled_pending_state(
    const PressureCorrectionCertificate& pressure,
    FieldView pressure_correction,
    ConstFieldView enthalpy_correction,
    PisoCoupledStateView state,
    PisoExactThermodynamicCandidateView candidate,
    PendingFaceFluxView& pending_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  impl.sealed = {};
  impl.corrected_pending = {};
  if (pressure.corrector != 2U || !pending_flux.valid() ||
      pending_flux.writer_ == nullptr || pending_flux.storage_ == nullptr) {
    impl.current = {};
    impl.current_corrected_c1 = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  FaceFluxView output;
  output.x = pending_flux.x_;
  output.y = pending_flux.y_;
  output.z = pending_flux.z_;
  output.revision = pending_flux.revision_;
  const Status status = correct_exact_coupled_state_impl(
      pressure, pressure_correction, enthalpy_correction, state, candidate,
      output, 2U, reductions, certificate);
  if (status) {
    impl.corrected_pending = {certificate,
                              &pending_flux,
                              pending_flux.writer_,
                              pending_flux.storage_,
                              pending_flux.revision_,
                              pending_flux.writer_identity_,
                              pending_flux.attempt_identity_};
    impl.corrected_pending.pressure_compressibility =
        make_piso_field_revision_identity(
            candidate.pressure_compressibility);
    impl.corrected_pending.active_cells = impl.continuity_activity.cells;
    impl.corrected_pending.activity_local_fingerprint =
        impl.continuity_activity.local_fingerprint;
    impl.corrected_pending.activity_collective_fingerprint =
        impl.continuity_activity.collective_fingerprint;
  }
  return status;
}

}  // namespace hundun
