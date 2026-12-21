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
using piso_detail::double_bits;
using piso_detail::finite_positive;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoPressureBoundary;
using piso_detail::kPisoSolve;
using piso_detail::mix_complete_view_identity;
using piso_detail::same_cells;
using piso_detail::same_field_identity;
using piso_detail::same_intermediate_certificate;
using piso_detail::same_pressure_certificate;
using piso_detail::scalar_reach_one_numeric_fingerprint;

namespace {

bool same_boundaries(MgBoundarySet left, MgBoundarySet right) noexcept {
  return left.x_min == right.x_min && left.x_max == right.x_max &&
         left.y_min == right.y_min && left.y_max == right.y_max &&
         left.z_min == right.z_min && left.z_max == right.z_max;
}

bool same_patch(MeshPatch left, MeshPatch right) noexcept {
  return left.begin.x == right.begin.x && left.begin.y == right.begin.y &&
         left.begin.z == right.begin.z && left.cells.x == right.cells.x &&
         left.cells.y == right.cells.y && left.cells.z == right.cells.z &&
         left.process_grid.x == right.process_grid.x &&
         left.process_grid.y == right.process_grid.y &&
         left.process_grid.z == right.process_grid.z &&
         left.process_coord.x == right.process_coord.x &&
         left.process_coord.y == right.process_coord.y &&
         left.process_coord.z == right.process_coord.z;
}

PlanFingerprint cartesian_pressure_work_numeric_fingerprint(
    ConstFieldView pressure, ConstFieldView velocity,
    ConstFieldView h_by_a, ConstFieldView r_au, Int3 cells,
    const PisoIntermediateCertificate& intermediate,
    const PressureCorrectionCertificate& pressure_system,
    PlanFingerprint kernels) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, UINT64_C(0x65707870776f726b));
  hash = hash_mix(hash,
                  scalar_reach_one_numeric_fingerprint(pressure, cells));
  hash = mix_complete_view_identity(hash, velocity);
  hash = mix_complete_view_identity(hash, h_by_a);
  hash = mix_complete_view_identity(hash, r_au);
  hash = hash_mix(hash, intermediate.dependency);
  hash = hash_mix(hash, intermediate.h_by_a);
  hash = hash_mix(hash, intermediate.r_au);
  hash = hash_mix(hash, pressure_system.state);
  hash = hash_mix(hash, kernels);
  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          hash = hash_mix(
              hash, double_bits(velocity.unchecked(cell, component)));
          hash = hash_mix(
              hash, double_bits(h_by_a.unchecked(cell, component)));
          hash = hash_mix(hash,
                          double_bits(r_au.unchecked(cell, component)));
        }
      }
    }
  }
  return hash == 0U ? PlanFingerprint{1U} : hash;
}

}  // namespace

bool PisoCartesianPressureWorkLinearization::valid() const noexcept {
  return issuer_ != nullptr && kernels_ != nullptr && geometry_ != nullptr &&
         patch_.cells.x > 0 && patch_.cells.y > 0 && patch_.cells.z > 0 &&
         intermediate_.valid() && pressure_.valid() &&
         target_pressure_perturbation_.base != nullptr &&
         target_velocity_.base != nullptr && h_by_a_.base != nullptr &&
         r_au_.base != nullptr && authority_ != 0U &&
         numeric_fingerprint_ != 0U;
}

Status PressureVelocityCoupler::inspect_intermediate_flux(
    const PisoIntermediateCertificate& intermediate,
    ConstFaceFluxView& flux) const noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const PisoIntermediateCertificate& current = impl.current;
  const bool same_current =
      intermediate.valid() && current.valid() &&
      intermediate.plan == current.plan &&
      intermediate.r_au == current.r_au &&
      intermediate.h_by_a == current.h_by_a &&
      intermediate.pressure_face_coefficient ==
          current.pressure_face_coefficient &&
      intermediate.phi_h_by_a == current.phi_h_by_a &&
      intermediate.trial_face_flux == current.trial_face_flux &&
      intermediate.temporal_face_flux == current.temporal_face_flux &&
      intermediate.committed_face_history ==
          current.committed_face_history &&
      intermediate.dependency == current.dependency &&
      intermediate.corrector == current.corrector &&
      intermediate.thermophysical_boundary_semantics ==
          current.thermophysical_boundary_semantics &&
      intermediate.thermophysical_boundary_target ==
          current.thermophysical_boundary_target &&
      intermediate.thermophysical_boundary_rank_local_binding ==
          current.thermophysical_boundary_rank_local_binding &&
      intermediate.thermophysical_boundary_collective_lineage ==
          current.thermophysical_boundary_collective_lineage &&
      intermediate.thermophysical_boundary_rank_local_lineage ==
          current.thermophysical_boundary_rank_local_lineage;
  ConstFaceFluxView candidate = as_const(impl.workspace.phi_h_by_a);
  if (!same_current ||
      !detail::valid_flux_view(candidate, impl.cells, candidate.revision) ||
      candidate.certificate.valid()) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  candidate.certificate = {};
  flux = candidate;
  return {};
}

Status PressureVelocityCoupler::inspect_cartesian_pressure_work_linearization(
    const PisoIntermediateCertificate& intermediate,
    const PressureCorrectionCertificate& pressure,
    ConstFieldView target_pressure_perturbation,
    ConstFieldView target_velocity,
    PisoCartesianPressureWorkLinearization& linearization) const noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const bool empty_activity =
      impl.continuity_activity.cells.data == nullptr &&
      impl.continuity_activity.cells.size == 0U &&
      impl.continuity_activity.x_faces.data == nullptr &&
      impl.continuity_activity.x_faces.size == 0U &&
      impl.continuity_activity.y_faces.data == nullptr &&
      impl.continuity_activity.y_faces.size == 0U &&
      impl.continuity_activity.z_faces.data == nullptr &&
      impl.continuity_activity.z_faces.size == 0U &&
      impl.continuity_activity.local_fingerprint == 0U &&
      impl.continuity_activity.collective_fingerprint == 0U;
  const bool identities =
      impl.immersed_interface == nullptr &&
      impl.pressure_correction_donors == nullptr && empty_activity &&
      impl.current.valid() && impl.current_pressure_work.valid() &&
      same_intermediate_certificate(intermediate, impl.current) &&
      same_pressure_certificate(pressure, impl.current_pressure_work) &&
      pressure.intermediate == intermediate.dependency &&
      same_field_identity(target_pressure_perturbation,
                          impl.current_pressure_perturbation) &&
      same_field_identity(target_velocity, impl.current_trial_velocity) &&
      same_cells(target_pressure_perturbation.interior, impl.cells) &&
      target_pressure_perturbation.field == impl.boundary->pressure_field() &&
      target_velocity.field == impl.boundary->velocity_field() &&
      detail::valid_cell_view(target_pressure_perturbation, impl.cells, 0U,
                              1U, 1U) &&
      detail::valid_cell_view(target_velocity, impl.cells, 0U, 3U, 0U) &&
      detail::valid_cell_view(as_const(impl.workspace.h_by_a), impl.cells, 0U,
                              3U, 1U) &&
      detail::valid_cell_view(as_const(impl.workspace.r_au), impl.cells, 0U,
                              3U, 1U) &&
      impl.current_pressure_perturbation_numeric_fingerprint != 0U &&
      scalar_reach_one_numeric_fingerprint(target_pressure_perturbation,
                                           impl.cells) ==
          impl.current_pressure_perturbation_numeric_fingerprint;
  bool admissible = identities;
  if (admissible) {
    const ConstFieldView h_by_a = as_const(impl.workspace.h_by_a);
    const ConstFieldView r_au = as_const(impl.workspace.r_au);
    admissible =
        !detail::field_views_overlap(target_pressure_perturbation,
                                     target_velocity) &&
        !detail::field_views_overlap(target_pressure_perturbation, h_by_a) &&
        !detail::field_views_overlap(target_pressure_perturbation, r_au) &&
        !detail::field_views_overlap(target_velocity, h_by_a) &&
        !detail::field_views_overlap(target_velocity, r_au) &&
        !detail::field_views_overlap(h_by_a, r_au);
    for (std::int32_t z = -1; z <= impl.cells.z && admissible; ++z) {
      for (std::int32_t y = -1; y <= impl.cells.y && admissible; ++y) {
        for (std::int32_t x = -1; x <= impl.cells.x; ++x) {
          if (!std::isfinite(
                  target_pressure_perturbation.unchecked({x, y, z}, 0U))) {
            admissible = false;
            break;
          }
        }
      }
    }
    for (std::int32_t z = 0; z < impl.cells.z && admissible; ++z) {
      for (std::int32_t y = 0; y < impl.cells.y && admissible; ++y) {
        for (std::int32_t x = 0; x < impl.cells.x; ++x) {
          const Int3 cell{x, y, z};
          for (std::uint8_t component = 0U; component < 3U; ++component) {
            const double velocity =
                target_velocity.unchecked(cell, component);
            const double predictor = h_by_a.unchecked(cell, component);
            const double reciprocal = r_au.unchecked(cell, component);
            if (!std::isfinite(velocity) || !std::isfinite(predictor) ||
                !finite_positive(reciprocal) ||
                double_bits(velocity) != double_bits(predictor)) {
              admissible = false;
              break;
            }
          }
          if (!admissible) break;
        }
      }
    }
  }
  if (!admissible) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }

  PisoCartesianPressureWorkLinearization candidate;
  candidate.issuer_ = this;
  candidate.kernels_ = impl.kernels;
  candidate.geometry_ = impl.geometry;
  candidate.patch_ = impl.patch;
  candidate.intermediate_ = intermediate;
  candidate.pressure_ = pressure;
  candidate.target_pressure_perturbation_ = target_pressure_perturbation;
  candidate.target_velocity_ = target_velocity;
  candidate.h_by_a_ = as_const(impl.workspace.h_by_a);
  candidate.r_au_ = as_const(impl.workspace.r_au);
  candidate.numeric_fingerprint_ =
      cartesian_pressure_work_numeric_fingerprint(
          candidate.target_pressure_perturbation_, candidate.target_velocity_,
          candidate.h_by_a_, candidate.r_au_, impl.cells, intermediate,
          pressure, impl.kernels->fingerprint());
  std::uint64_t authority = hash_mix(
      kFnvOffset, UINT64_C(0x7069736f6570776c));
  authority = hash_mix(authority, impl.fingerprint);
  authority = hash_mix(authority, intermediate.dependency);
  authority = hash_mix(authority, pressure.state);
  authority = hash_mix(authority, candidate.numeric_fingerprint_);
  authority = hash_mix(authority,
                       reinterpret_cast<std::uintptr_t>(this));
  candidate.authority_ = authority == 0U ? RevisionToken{1U} : authority;
  if (!candidate.valid() ||
      !matches_cartesian_pressure_work_linearization(candidate, true)) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  linearization = candidate;
  return {};
}

bool PressureVelocityCoupler::matches_cartesian_pressure_work_linearization(
    const PisoCartesianPressureWorkLinearization& linearization,
    bool verify_numeric_fingerprint) const noexcept {
  if (implementation_ == nullptr || !linearization.valid() ||
      linearization.issuer_ != this) {
    return false;
  }
  const Impl& impl = *implementation_;
  const bool current =
      linearization.kernels_ == impl.kernels &&
      linearization.geometry_ == impl.geometry &&
      same_patch(linearization.patch_, impl.patch) &&
      impl.current.valid() && impl.current_pressure_work.valid() &&
      same_intermediate_certificate(linearization.intermediate_,
                                    impl.current) &&
      same_pressure_certificate(linearization.pressure_,
                                impl.current_pressure_work) &&
      same_field_identity(linearization.target_pressure_perturbation_,
                          impl.current_pressure_perturbation) &&
      same_field_identity(linearization.target_velocity_,
                          impl.current_trial_velocity) &&
      same_field_identity(linearization.h_by_a_,
                          as_const(impl.workspace.h_by_a)) &&
      same_field_identity(linearization.r_au_,
                          as_const(impl.workspace.r_au)) &&
      linearization.numeric_fingerprint_ != 0U &&
      linearization.authority_ != 0U;
  return current &&
         (!verify_numeric_fingerprint ||
          cartesian_pressure_work_numeric_fingerprint(
              linearization.target_pressure_perturbation_,
              linearization.target_velocity_, linearization.h_by_a_,
              linearization.r_au_, impl.cells, linearization.intermediate_,
              linearization.pressure_, impl.kernels->fingerprint()) ==
              linearization.numeric_fingerprint_);
}

bool PressureVelocityCoupler::matches_candidate_boundary_finalizer_binding(
    const CartesianGeometryPlan* geometry, MeshPatch patch,
    const BoundaryPlan* boundary, const CartesianKernelPlan* kernels,
    const ThermodynamicsPlan* thermodynamics,
    const TransportPlan* transport,
    const IbmEquationInterfacePlan* immersed_interface,
    const RemoteDonorExchangePlan* candidate_donors,
    StageId candidate_donor_stage, FieldId candidate_field,
    std::uint8_t candidate_reach) const noexcept {
  if (implementation_ == nullptr || geometry == nullptr ||
      boundary == nullptr || kernels == nullptr || thermodynamics == nullptr ||
      transport == nullptr) {
    return false;
  }
  const Impl& impl = *implementation_;
  return geometry == impl.geometry && boundary == impl.boundary &&
         kernels == impl.kernels && same_patch(patch, impl.patch) &&
         thermodynamics->fingerprint() == impl.thermodynamics &&
         transport->fingerprint() == impl.transport &&
         immersed_interface == impl.immersed_interface &&
         candidate_donors ==
             impl.candidate_pressure_correction_donors &&
         candidate_donor_stage ==
             impl.candidate_pressure_correction_donor_stage &&
         candidate_field == impl.candidate_pressure_correction_field &&
         candidate_reach ==
             impl.candidate_pressure_correction_donor_reach &&
         impl.pressure_reference_kind ==
             PressureReferenceKind::boundary_absolute;
}

Status PressureVelocityCoupler::assemble_pressure_system(
    const PressureCorrectionInput& input,
    PressureCorrectionSystemView system,
    PressureCorrectionCertificate& certificate) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  impl.sealed = {};
  impl.current_pressure_work = {};
  impl.candidate_mass_input = {};
  const PressureCorrectionBoundaryCertificate& boundary =
      impl.pressure_boundary.certificate();
  if (!impl.pressure_boundary.current() ||
      input.geometry != boundary.geometry ||
      input.numeric_boundary != boundary.source_revision) {
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    impl.pressure_input = {};
    impl.pressure_correction = {};
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  if (impl.mass_source_identity != 0U && input.intermediate.corrector == 2U &&
      !detail::same_mass_source(input.mass_source, impl.current_mass_source)) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const detail::PressureAssemblyBinding binding{
      impl.kernels, impl.workspace, impl.cells, impl.fingerprint,
      impl.pressure_reference_plan, impl.current,
      impl.current_thermophysical_context,
      impl.pressure_boundary.certificate().geometry_fingerprint,
      impl.mass_source_identity};
  PressureCorrectionCertificate candidate;
  const Status status = detail::assemble_pressure_system_impl(
      binding, input, system, candidate);
  if (!status) {
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    impl.pressure_input = {};
    impl.pressure_correction = {};
    return status;
  }
  impl.current_mass_source = input.mass_source;
  impl.current_pressure_reference = input.pressure_reference;
  impl.current_pressure_work = candidate;
  impl.candidate_mass_input = input;
  if (candidate.corrector == 2U) {
    impl.pressure_input = input;
    impl.pressure_correction = candidate;
  } else {
    impl.pressure_input = {};
    impl.pressure_correction = {};
  }
  certificate = candidate;
  return {};
}

Status PressureVelocityCoupler::bind_pressure_operator(
    PressureOperatorServices services,
    PressureCorrectionSystemView system,
    PressureLinearOperator& out) const noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  return PressureLinearOperator::bind_internal(
      *impl.geometry, impl.patch, *impl.boundary, impl.fingerprint,
      as_const(impl.workspace.x_pressure_coefficient),
      as_const(impl.workspace.y_pressure_coefficient),
      as_const(impl.workspace.z_pressure_coefficient), services, system, out);
}

Status PressureVelocityCoupler::make_native_pressure_mg_spec(
    MPI_Comm communicator, LinearIdentity identity,
    MgCoefficientIdentity coefficients,
    NativeCartesianMgSpec& out) const noexcept {
  if (implementation_ == nullptr || communicator == MPI_COMM_NULL ||
      identity.fingerprint == 0U || coefficients.revision == 0U ||
      coefficients.fingerprint == 0U) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  const Impl& impl = *implementation_;
  MgBoundarySet boundaries;
  const Status boundary_status =
      impl.pressure_boundary.mg_boundaries(boundaries);
  if (!boundary_status) return boundary_status;
  NativeCartesianMgSpec candidate;
  candidate.communicator = communicator;
  candidate.geometry = impl.geometry;
  candidate.patch = impl.patch;
  candidate.boundaries = boundaries;
  // The low-Mach pressure increment has positive local EOS storage
  // a0*V*(drho/dp) even in a closed domain. The p_ref/pi representation still
  // needs a gauge normalization, but the increment operator itself has no
  // constant null space.
  candidate.null_space = MgNullSpace::none;
  candidate.operator_class =
      MgOperatorClass::symmetric_diagonally_dominant_m_matrix;
  candidate.policy = detail::production_pressure_mg_policy();
  candidate.correction_scaling = impl.mg_correction_scaling;
  candidate.identity = identity;
  candidate.coefficients = coefficients;
  out = candidate;
  return {};
}

Status PressureVelocityCoupler::compile_native_pressure_mg(
    const PressureCorrectionCertificate& pressure,
    const NativeCartesianMgSpec& spec,
    MgRuntimeServices services,
    PressureCorrectionSystemView system,
    NativeCartesianMgPlan& out,
    MgPlanCounters* counters) const noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  const Impl& impl = *implementation_;
  MgBoundarySet expected_boundaries;
  const Status boundary_status =
      impl.pressure_boundary.mg_boundaries(expected_boundaries);
  if (!pressure.valid() || pressure.plan != impl.fingerprint ||
      pressure.intermediate != impl.current.dependency ||
      pressure.thermophysical_boundary_semantics !=
          impl.current.thermophysical_boundary_semantics ||
      pressure.thermophysical_boundary_target !=
          impl.current.thermophysical_boundary_target ||
      pressure.thermophysical_boundary_rank_local_binding !=
          impl.current.thermophysical_boundary_rank_local_binding ||
      pressure.thermophysical_boundary_collective_lineage !=
          impl.current.thermophysical_boundary_collective_lineage ||
      pressure.thermophysical_boundary_rank_local_lineage !=
          impl.current.thermophysical_boundary_rank_local_lineage ||
      spec.geometry != impl.geometry || !same_patch(spec.patch, impl.patch) ||
      !boundary_status ||
      !same_boundaries(spec.boundaries, expected_boundaries) ||
      spec.correction_scaling != impl.mg_correction_scaling ||
      spec.identity.fingerprint == 0U || spec.coefficients.revision == 0U ||
      spec.coefficients.fingerprint != pressure.state ||
      !detail::valid_cell_view(system.diagonal, impl.cells, 0U, 1U) ||
      !detail::valid_cell_view(system.rhs, impl.cells, 0U, 1U)) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  return NativeCartesianMgPlan::compile(
      spec, services,
      {as_const(system.diagonal),
       as_const(impl.workspace.x_pressure_coefficient),
       as_const(impl.workspace.y_pressure_coefficient),
       as_const(impl.workspace.z_pressure_coefficient)},
      out, counters);
}

Status PressureVelocityCoupler::refresh_pressure_linear_lifecycle(
    const PressureCorrectionCertificate& pressure,
    LinearIdentity identity,
    MgCoefficientIdentity coefficients,
    PressureCorrectionSystemView system,
    PressureLinearOperator& linear_operator,
    NativeCartesianMgPlan& preconditioner,
    MgPlanCounters* counters, bool collective_fail_close) const noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoSolve};
  }
  Impl& impl = *implementation_;
  impl.sealed = {};
  Status local;
  if (!impl.pressure_boundary.current() || !pressure.valid() ||
      pressure.plan != impl.fingerprint ||
      pressure.intermediate != impl.current.dependency ||
      pressure.thermophysical_boundary_semantics !=
          impl.current.thermophysical_boundary_semantics ||
      pressure.thermophysical_boundary_target !=
          impl.current.thermophysical_boundary_target ||
      pressure.thermophysical_boundary_rank_local_binding !=
          impl.current.thermophysical_boundary_rank_local_binding ||
      pressure.thermophysical_boundary_collective_lineage !=
          impl.current.thermophysical_boundary_collective_lineage ||
      pressure.thermophysical_boundary_rank_local_lineage !=
          impl.current.thermophysical_boundary_rank_local_lineage ||
      identity.fingerprint == 0U || coefficients.revision == 0U ||
      coefficients.fingerprint != pressure.state ||
      !detail::valid_cell_view(system.diagonal, impl.cells, 0U, 1U) ||
      !detail::valid_cell_view(system.rhs, impl.cells, 0U, 1U) ||
      linear_operator.fingerprint() == 0U ||
      preconditioner.certificate().identity.fingerprint == 0U) {
    local = {StatusCode::invalid_plan, kPisoSolve};
  }
  Status status = local;
  if (collective_fail_close) {
    int validation_lowest = -1;
    status = collective_status(impl.communicator, local, impl.rank,
                               impl.size, validation_lowest);
  }
  if (!status) return status;
  const MgCoefficientViews views{
      as_const(system.diagonal),
      as_const(impl.workspace.x_pressure_coefficient),
      as_const(impl.workspace.y_pressure_coefficient),
      as_const(impl.workspace.z_pressure_coefficient)};
  status = preconditioner.update_coefficients(
      identity, coefficients, views, counters);
  if (!status) {
    return status;
  }
  const LinearPreconditionerCertificate preconditioner_certificate =
      preconditioner.certificate();
  const LinearPreconditionerClass expected_class =
      impl.pressure_algorithm == LinearAlgorithm::bicgstab
          ? LinearPreconditionerClass::fixed_general
          : LinearPreconditionerClass::flexible;
  local = {};
  if (preconditioner_certificate.identity.fingerprint != identity.fingerprint ||
      preconditioner_certificate.collective_fingerprint == 0U ||
      preconditioner_certificate.preconditioner_class != expected_class) {
    local = {StatusCode::invalid_plan, kPisoSolve};
  }
  status = local;
  if (collective_fail_close) {
    int certificate_lowest = -1;
    status = collective_status(impl.communicator, local, impl.rank, impl.size,
                               certificate_lowest);
  }
  if (!status) return status;
  local = linear_operator.refresh(
      {pressure, identity,
       preconditioner_certificate.collective_fingerprint});
  if (!collective_fail_close) return local;
  int refresh_lowest = -1;
  return collective_status(impl.communicator, local, impl.rank, impl.size,
                           refresh_lowest);
}

}  // namespace hundun
