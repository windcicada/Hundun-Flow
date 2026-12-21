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

using energy_detail::active_face;
using energy_detail::cell_count;
using energy_detail::cell_offset;
using energy_detail::for_each_cell;
using energy_detail::hash_mix;
using energy_detail::kFnvOffset;
using energy_detail::kPressureEnergyPressureFluxSchema;
using energy_detail::mix_collective_view;
using energy_detail::mix_identity;
using energy_detail::mix_local_face;
using energy_detail::nonzero_hash;
using energy_detail::overlaps;
using energy_detail::same_certificate;
using energy_detail::same_shape;
using energy_detail::select_face;
using energy_detail::valid_face_view;
using energy_detail::valid_identity;
using energy_detail::valid_pressure_flux_activity;
using energy_detail::valid_scalar_view;

namespace {

constexpr std::uint32_t kPressureEnergyPressureFluxBinding = 5788U;

constexpr std::uint32_t kPressureEnergyPressureFluxApply = 5789U;

PlanFingerprint pressure_flux_collective_fingerprint(
    const PressureEnergyPressureFluxBinding& binding,
    const PressureCorrectionBoundaryCertificate& boundary) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kPressureEnergyPressureFluxSchema);
  hash = mix_identity(hash, binding.identity);
  hash = hash_mix(hash, boundary.semantic);
  hash = hash_mix(hash, binding.pressure.plan != 0U);
  hash = hash_mix(hash, binding.intermediate.corrector);
  // These authorities may contain rank-local storage in their value.  Their
  // exact values enter binding_revision below; only their collective presence
  // enters the Krylov certificate.
  hash = hash_mix(hash, binding.intermediate.pressure_face_coefficient != 0U);
  hash = hash_mix(hash, binding.intermediate.phi_h_by_a != 0U);
  hash = hash_mix(hash, binding.intermediate.dependency != 0U);
  hash = mix_collective_view(hash, binding.temporal_diagonal);
  hash = hash_mix(hash, binding.target_flux.revision != 0U);
  hash = hash_mix(hash, binding.fixed_face_enthalpy.revision != 0U);
  hash = hash_mix(hash, binding.fixed_face_enthalpy.reconstruction);
  hash = hash_mix(hash, binding.pressure.geometry);
  hash = hash_mix(hash, binding.pressure.numeric_boundary);
  hash = hash_mix(
      hash, binding.pressure.thermophysical_boundary_semantics);
  hash = hash_mix(
      hash, binding.pressure.thermophysical_boundary_collective_lineage);
  hash =
      hash_mix(hash, binding.pressure.thermophysical_boundary_target);
  hash = hash_mix(hash, binding.activity.collective_fingerprint);
  hash = hash_mix(hash, binding.pressure_work.valid());
  return nonzero_hash(hash);
}

RevisionToken pressure_flux_binding_revision(
    const PressureEnergyPressureFluxBinding& binding,
    const PressureCorrectionBoundaryCertificate& boundary) noexcept {
  std::uint64_t hash =
      pressure_flux_collective_fingerprint(binding, boundary);
  hash = hash_mix(hash, boundary.rank_local_layout);
  hash = hash_mix(hash, binding.pressure.plan);
  hash = hash_mix(hash, binding.intermediate.plan);
  hash = hash_mix(hash, binding.pressure.state);
  hash = hash_mix(hash, binding.intermediate.dependency);
  hash = hash_mix(hash, binding.intermediate.pressure_face_coefficient);
  hash = hash_mix(hash, binding.intermediate.phi_h_by_a);
  hash = hash_mix(
      hash,
      binding.pressure.thermophysical_boundary_rank_local_binding);
  hash = hash_mix(
      hash, binding.pressure.thermophysical_boundary_rank_local_lineage);
  hash = hash_mix(hash, binding.activity.local_fingerprint);
  hash = hash_mix(hash, binding.temporal_diagonal.storage_identity);
  hash = hash_mix(hash, binding.temporal_diagonal.revision_domain);
  hash = hash_mix(hash, binding.temporal_diagonal.revision);
  hash = hash_mix(hash, binding.temporal_diagonal.replica);
  hash = hash_mix(
      hash, reinterpret_cast<std::uintptr_t>(binding.temporal_diagonal.base));
  hash = hash_mix(hash, binding.target_flux.revision);
  hash = hash_mix(hash, binding.fixed_face_enthalpy.revision);
  hash = hash_mix(hash, binding.fixed_face_enthalpy.local_binding);
  const ConstFaceFieldView faces[]{
      binding.x_pressure_coefficient, binding.y_pressure_coefficient,
      binding.z_pressure_coefficient, binding.target_flux.x,
      binding.target_flux.y,          binding.target_flux.z,
      binding.fixed_face_enthalpy.x, binding.fixed_face_enthalpy.y,
      binding.fixed_face_enthalpy.z};
  for (ConstFaceFieldView face : faces) hash = mix_local_face(hash, face);
  return nonzero_hash(hash);
}

double pressure_gradient_component(const CartesianKernelPlan& kernels,
                                   ConstFieldView pressure, Int3 cell,
                                   std::size_t axis) noexcept {
  const std::int32_t normal =
      axis == 0U ? cell.x : (axis == 1U ? cell.y : cell.z);
  const detail::DerivativeWeights weights =
      kernels.geometry_kind() == GeometryKind::uniform
          ? detail::metric_derivative_weights<true>(kernels, axis, normal)
          : detail::metric_derivative_weights<false>(kernels, axis, normal);
  Int3 minus = cell;
  Int3 plus = cell;
  if (axis == 0U) {
    --minus.x;
    ++plus.x;
  } else if (axis == 1U) {
    --minus.y;
    ++plus.y;
  } else {
    --minus.z;
    ++plus.z;
  }
  return weights.minus * pressure.unchecked(minus, 0U) +
         weights.centre * pressure.unchecked(cell, 0U) +
         weights.plus * pressure.unchecked(plus, 0U);
}

}  // namespace

bool PressureEnergyPressureFluxOperator::exact_pressure_work_current()
    const noexcept {
  return certificate_.valid() &&
         certificate_.pressure_work_scope ==
             PressureEnergyPressureWorkScope::exact_cartesian &&
         pressure_work_.valid() && pressure_work_.issuer_ != nullptr &&
         pressure_work_.issuer_->matches_cartesian_pressure_work_linearization(
             pressure_work_, false);
}

double pressure_correction_jump(ConstFieldView correction,
                                const CartesianGeometryPlan& geometry,
                                MeshPatch patch, const BoundaryPlan& boundary,
                                CartesianAxis axis, Int3 face) noexcept {
  PressureCorrectionBoundaryPlan plan;
  if (!PressureCorrectionBoundaryPlan::compile(geometry, patch, boundary,
                                               plan)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return plan.jump(correction, axis, face);
}

double pressure_correction_mass_flux_response(
    ConstFieldView correction, const CartesianGeometryPlan& geometry,
    MeshPatch patch, const BoundaryPlan& boundary, CartesianAxis axis,
    Int3 face, double pressure_face_coefficient,
    double correction_scale) noexcept {
  PressureCorrectionBoundaryPlan plan;
  if (!PressureCorrectionBoundaryPlan::compile(geometry, patch, boundary,
                                               plan)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return plan.mass_flux_response(correction, axis, face,
                                 pressure_face_coefficient,
                                 correction_scale);
}

Status PressureEnergyPressureFluxOperator::bind(
    const PressureEnergyPressureFluxBinding& binding,
    PressureEnergyPressureFluxOperator& out,
    PressureEnergyPressureFluxCertificate& certificate) noexcept {
  certificate = {};
  const Int3 cells = binding.patch.cells;
  const PisoCartesianPressureWorkLinearization& pressure_work =
      binding.pressure_work;
  const bool empty_pressure_work =
      pressure_work.issuer_ == nullptr && pressure_work.kernels_ == nullptr &&
      pressure_work.geometry_ == nullptr &&
      pressure_work.patch_.cells.x == 0 &&
      pressure_work.patch_.cells.y == 0 &&
      pressure_work.patch_.cells.z == 0 &&
      !pressure_work.intermediate_.valid() &&
      !pressure_work.pressure_.valid() &&
      pressure_work.target_pressure_perturbation_.base == nullptr &&
      pressure_work.target_velocity_.base == nullptr &&
      pressure_work.h_by_a_.base == nullptr &&
      pressure_work.r_au_.base == nullptr &&
      pressure_work.authority_ == 0U &&
      pressure_work.numeric_fingerprint_ == 0U;
  const bool exact_pressure_work = pressure_work.valid();
  PressureCorrectionBoundaryPlan pressure_boundary;
  const Status pressure_boundary_status =
      binding.geometry != nullptr && binding.boundary != nullptr
          ? PressureCorrectionBoundaryPlan::compile(
                *binding.geometry, binding.patch, *binding.boundary,
                pressure_boundary)
          : Status{StatusCode::invalid_plan,
                   kPressureEnergyPressureFluxBinding};
  const bool plans_match =
      static_cast<bool>(pressure_boundary_status) &&
      binding.geometry != nullptr && binding.boundary != nullptr &&
      binding.geometry->fingerprint() != 0U &&
      binding.boundary->semantic_fingerprint() != 0U &&
      same_shape(binding.boundary->local_cells(), cells) &&
      binding.pressure.valid() && binding.intermediate.valid() &&
      binding.pressure.plan == binding.intermediate.plan &&
      binding.pressure.intermediate == binding.intermediate.dependency &&
      binding.pressure.corrector == binding.intermediate.corrector &&
      binding.pressure.geometry == binding.geometry->topology_revision() &&
      binding.pressure.numeric_boundary ==
          pressure_boundary.certificate().source_revision &&
      binding.pressure.thermophysical_boundary_semantics ==
          binding.intermediate.thermophysical_boundary_semantics &&
      binding.pressure.thermophysical_boundary_target ==
          binding.intermediate.thermophysical_boundary_target &&
      binding.pressure.thermophysical_boundary_rank_local_binding ==
          binding.intermediate
              .thermophysical_boundary_rank_local_binding &&
      binding.pressure.thermophysical_boundary_collective_lineage ==
          binding.intermediate
              .thermophysical_boundary_collective_lineage &&
      binding.pressure.thermophysical_boundary_rank_local_lineage ==
          binding.intermediate
              .thermophysical_boundary_rank_local_lineage &&
      (empty_pressure_work ||
       (exact_pressure_work && pressure_work.geometry_ == binding.geometry &&
        same_shape(pressure_work.patch_.cells, binding.patch.cells) &&
        pressure_work.patch_.begin.x == binding.patch.begin.x &&
        pressure_work.patch_.begin.y == binding.patch.begin.y &&
        pressure_work.patch_.begin.z == binding.patch.begin.z &&
        pressure_work.intermediate_.dependency ==
            binding.intermediate.dependency &&
        pressure_work.pressure_.state == binding.pressure.state &&
        pressure_work.issuer_ != nullptr &&
        pressure_work.issuer_->matches_cartesian_pressure_work_linearization(
            pressure_work, true)));
  const std::array<HaloFieldSpec, 1U> halo_fields{
      {{binding.services.solution_field, binding.services.halo_width, 1U}}};
  const bool services_valid =
      binding.services.communicator != MPI_COMM_NULL &&
      binding.services.halo != nullptr && binding.services.halo->ready() &&
      binding.services.halo_stage != 0U && binding.services.halo_width >= 1U &&
      static_cast<bool>(binding.services.halo->validate_contract(
          binding.services.communicator, binding.patch,
          {halo_fields.data(), halo_fields.size()},
          binding.boundary == nullptr ? HaloTopology{}
                                      : binding.boundary->halo_topology()));
  const PressureEnergyFixedFaceEnthalpy bound_state = binding.fixed_face_enthalpy;
  const bool views_valid =
      valid_identity(binding.identity) &&
      valid_scalar_view(binding.temporal_diagonal, cells) &&
      valid_face_view(binding.x_pressure_coefficient, CartesianAxis::x,
                      cells) &&
      valid_face_view(binding.y_pressure_coefficient, CartesianAxis::y,
                      cells) &&
      valid_face_view(binding.z_pressure_coefficient, CartesianAxis::z,
                      cells) &&
      detail::valid_flux_view(binding.target_flux, cells,
                              binding.target_flux.revision) &&
      !binding.target_flux.certificate.valid() &&
      valid_face_view(bound_state.x, CartesianAxis::x, cells) &&
      valid_face_view(bound_state.y, CartesianAxis::y, cells) &&
      valid_face_view(bound_state.z, CartesianAxis::z, cells) &&
      bound_state.revision != 0U && bound_state.reconstruction != 0U &&
      bound_state.local_binding != 0U &&
      bound_state.local_binding ==
          pressure_energy_fixed_face_enthalpy_local_binding(bound_state) &&
      valid_pressure_flux_activity(binding.activity, cells) &&
      (!exact_pressure_work ||
       (binding.activity.cells.size == 0U &&
        binding.activity.x_faces.size == 0U &&
        binding.activity.y_faces.size == 0U &&
        binding.activity.z_faces.size == 0U &&
        binding.activity.local_fingerprint == 0U &&
        binding.activity.collective_fingerprint == 0U));
  if (!plans_match || !services_valid || !views_valid) {
    return {StatusCode::invalid_plan, kPressureEnergyPressureFluxBinding};
  }

  const ConstFaceFieldView faces[]{binding.x_pressure_coefficient,
                                   binding.y_pressure_coefficient,
                                   binding.z_pressure_coefficient,
                                   binding.target_flux.x,
                                   binding.target_flux.y,
                                   binding.target_flux.z,
                                   bound_state.x,
                                   bound_state.y,
                                   bound_state.z};
  bool aliases = false;
  for (ConstFaceFieldView face : faces) {
    aliases = aliases ||
              detail::cell_face_views_overlap(binding.temporal_diagonal, face);
  }
  for (std::size_t left = 0U; left < std::size(faces); ++left) {
    for (std::size_t right = left + 1U; right < std::size(faces); ++right) {
      aliases =
          aliases || detail::face_views_overlap(faces[left], faces[right]);
    }
  }
  if (exact_pressure_work) {
    const ConstFieldView pressure_work_fields[]{
        pressure_work.target_pressure_perturbation_,
        pressure_work.target_velocity_, pressure_work.h_by_a_,
        pressure_work.r_au_};
    for (ConstFieldView field : pressure_work_fields) {
      aliases = aliases || overlaps(binding.temporal_diagonal, field);
      for (ConstFaceFieldView face : faces) {
        aliases = aliases || detail::cell_face_views_overlap(field, face);
      }
    }
    for (std::size_t left = 0U; left < std::size(pressure_work_fields);
         ++left) {
      for (std::size_t right = left + 1U;
           right < std::size(pressure_work_fields); ++right) {
        aliases = aliases ||
                  overlaps(pressure_work_fields[left],
                           pressure_work_fields[right]);
      }
    }
  }
  if (aliases) {
    return {StatusCode::invalid_plan, kPressureEnergyPressureFluxBinding};
  }

  std::size_t active_cells = 0U;
  bool admissible = true;
  for_each_cell(cells, [&](Int3 cell) {
    const bool active =
        binding.activity.cells.size == 0U ||
        binding.activity.cells.data[cell_offset(cells, cell)] == 1U;
    if (!active) return;
    ++active_cells;
    if (!std::isfinite(binding.temporal_diagonal.unchecked(cell, 0U))) {
      admissible = false;
    }
  });
  const CartesianAxis axes[]{CartesianAxis::x, CartesianAxis::y,
                             CartesianAxis::z};
  for (CartesianAxis axis : axes) {
    const ConstFaceFieldView coefficient = select_face(
        binding.x_pressure_coefficient, binding.y_pressure_coefficient,
        binding.z_pressure_coefficient, axis);
    const ConstFaceFieldView target =
        select_face(binding.target_flux.x, binding.target_flux.y,
                    binding.target_flux.z, axis);
    const ConstFaceFieldView enthalpy =
        select_face(bound_state.x, bound_state.y, bound_state.z, axis);
    for (std::int32_t z = 0; z < coefficient.extents.z; ++z) {
      for (std::int32_t y = 0; y < coefficient.extents.y; ++y) {
        for (std::int32_t x = 0; x < coefficient.extents.x; ++x) {
          const Int3 face{x, y, z};
          if (!active_face(binding.activity, axis, cells, face)) continue;
          const double a = coefficient.unchecked(face);
          const double phi = target.unchecked(face);
          const double h = enthalpy.unchecked(face);
          if (!std::isfinite(a) || a < 0.0 || !std::isfinite(phi) ||
              !std::isfinite(h)) {
            admissible = false;
          }
        }
      }
    }
  }
  if (!admissible) {
    return {StatusCode::rejected_step, kPressureEnergyPressureFluxBinding};
  }

  PressureEnergyPressureFluxOperator candidate;
  candidate.pressure_boundary_ = std::move(pressure_boundary);
  candidate.patch_ = binding.patch;
  candidate.services_ = binding.services;
  candidate.temporal_diagonal_ = binding.temporal_diagonal;
  candidate.x_pressure_coefficient_ = binding.x_pressure_coefficient;
  candidate.y_pressure_coefficient_ = binding.y_pressure_coefficient;
  candidate.z_pressure_coefficient_ = binding.z_pressure_coefficient;
  candidate.target_flux_ = binding.target_flux;
  candidate.fixed_face_enthalpy_ = bound_state;
  candidate.activity_ = binding.activity;
  candidate.pressure_work_ = pressure_work;
  candidate.certificate_.linear = {
      binding.identity,
      pressure_flux_collective_fingerprint(
          binding, candidate.pressure_boundary_.certificate()),
      cells,
      LinearOperatorClass::nonsymmetric};
  candidate.certificate_.binding_revision = pressure_flux_binding_revision(
      binding, candidate.pressure_boundary_.certificate());
  if (exact_pressure_work) {
    candidate.certificate_.binding_revision = nonzero_hash(hash_mix(
        candidate.certificate_.binding_revision, pressure_work.authority_));
  }
  candidate.certificate_.pressure_system = binding.pressure.state;
  candidate.certificate_.intermediate_dependency =
      binding.intermediate.dependency;
  candidate.certificate_.pressure_face_coefficients =
      binding.intermediate.pressure_face_coefficient;
  candidate.certificate_.target_flux_identity = binding.intermediate.phi_h_by_a;
  candidate.certificate_.target_flux_revision = binding.target_flux.revision;
  candidate.certificate_.temporal_diagonal = binding.temporal_diagonal.revision;
  candidate.certificate_.fixed_face_enthalpy = bound_state.revision;
  candidate.certificate_.fixed_face_enthalpy_local_binding =
      bound_state.local_binding;
  candidate.certificate_.geometry = binding.pressure.geometry;
  candidate.certificate_.numeric_boundary = binding.pressure.numeric_boundary;
  candidate.certificate_.pressure_boundary_semantic =
      candidate.pressure_boundary_.certificate().semantic;
  candidate.certificate_.pressure_boundary_rank_local_layout =
      candidate.pressure_boundary_.certificate().rank_local_layout;
  candidate.certificate_.fixed_reconstruction = bound_state.reconstruction;
  candidate.certificate_.activity_local_fingerprint =
      binding.activity.local_fingerprint;
  candidate.certificate_.activity_collective_fingerprint =
      binding.activity.collective_fingerprint;
  candidate.certificate_.active_cells = active_cells;
  candidate.certificate_.inactive_cells = cell_count(cells) - active_cells;
  candidate.certificate_.pressure_work_scope =
      exact_pressure_work
          ? PressureEnergyPressureWorkScope::exact_cartesian
          : PressureEnergyPressureWorkScope::flux_only_quasi_newton;
  candidate.certificate_.pressure_work_linearization =
      exact_pressure_work ? pressure_work.authority_ : 0U;
  candidate.certificate_.conservative_face_response = true;
  candidate.certificate_.exact_piso_flux_jump = true;
  candidate.certificate_.fixed_target_enthalpy = true;
  candidate.certificate_.full_cartesian_pressure_work = exact_pressure_work;
  candidate.certificate_.flux_only_quasi_newton = !exact_pressure_work;
  candidate.certificate_.allocation_free_apply = true;
  candidate.certificate_.thermophysical_boundary_semantics =
      binding.pressure.thermophysical_boundary_semantics;
  candidate.certificate_.thermophysical_boundary_target =
      binding.pressure.thermophysical_boundary_target;
  candidate.certificate_.thermophysical_boundary_rank_local_binding =
      binding.pressure.thermophysical_boundary_rank_local_binding;
  candidate.certificate_.thermophysical_boundary_collective_lineage =
      binding.pressure.thermophysical_boundary_collective_lineage;
  candidate.certificate_.thermophysical_boundary_rank_local_lineage =
      binding.pressure.thermophysical_boundary_rank_local_lineage;
  if (!candidate.certificate_.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergyPressureFluxBinding};
  }
  out = std::move(candidate);
  certificate = out.certificate_;
  return {};
}

Status PressureEnergyPressureFluxOperator::validate_apply_views(
    FieldView input, FieldView output) const noexcept {
  const Int3 cells = certificate_.linear.local_shape;
  bool aliases =
      detail::field_views_overlap(as_const(input), as_const(output)) ||
      detail::field_views_overlap(as_const(input), temporal_diagonal_) ||
      detail::field_views_overlap(as_const(output), temporal_diagonal_);
  const ConstFaceFieldView faces[]{
      x_pressure_coefficient_, y_pressure_coefficient_,
      z_pressure_coefficient_, target_flux_.x,
      target_flux_.y,          target_flux_.z,
      fixed_face_enthalpy_.x, fixed_face_enthalpy_.y,
      fixed_face_enthalpy_.z};
  for (ConstFaceFieldView face : faces) {
    aliases = aliases ||
              detail::cell_face_views_overlap(as_const(input), face) ||
              detail::cell_face_views_overlap(as_const(output), face);
  }
  const bool exact_pressure_work =
      certificate_.pressure_work_scope ==
      PressureEnergyPressureWorkScope::exact_cartesian;
  if (exact_pressure_work) {
    const ConstFieldView pressure_work_fields[]{
        pressure_work_.target_pressure_perturbation_,
        pressure_work_.target_velocity_, pressure_work_.h_by_a_,
        pressure_work_.r_au_};
    for (ConstFieldView field : pressure_work_fields) {
      aliases = aliases ||
                detail::field_views_overlap(as_const(input), field) ||
                detail::field_views_overlap(as_const(output), field);
    }
  }
  const bool current =
      certificate_.valid() && pressure_boundary_.current() &&
      services_.halo != nullptr && services_.halo->ready() &&
      pressure_boundary_.certificate().geometry == certificate_.geometry &&
      (!exact_pressure_work ||
       (pressure_work_.issuer_ != nullptr &&
        pressure_work_.issuer_
            ->matches_cartesian_pressure_work_linearization(pressure_work_,
                                                             false)));
  const bool valid = current && input.field == services_.solution_field &&
                     detail::valid_cell_view(as_const(input), cells, 0U, 1U,
                                             services_.halo_width) &&
                     detail::valid_cell_view(output, cells, 0U, 1U) && !aliases;
  if (!valid) {
    const Status status{StatusCode::invalid_plan,
                        kPressureEnergyPressureFluxApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  return {};
}

Status PressureEnergyPressureFluxOperator::apply(
    FieldView input, FieldView output) const noexcept {
  failure_ = {};
  Status status = validate_apply_views(input, output);
  if (!status) return status;

  std::array<FieldView, 1U> fields{input};
  HaloTicket ticket;
  status = services_.halo->begin(services_.halo_stage,
                                 {fields.data(), fields.size()}, ticket);
  if (status) {
    status = services_.halo->finish(ticket, {fields.data(), fields.size()});
  }
  if (!status) {
    failure_ = {status, LinearOperatorStatusScope::collective,
                services_.halo->lowest_failing_rank()};
    return status;
  }
  input = fields[0U];
  return apply_after_exchange(input, output);
}

Status PressureEnergyPressureFluxOperator::apply_pressure_energy_shared_input(
    FieldView input, FieldView output,
    const PressureEnergySharedPressureCertificate& certificate,
    const PressureEnergySharedPressureInputCertificate& input_certificate)
    const noexcept {
  failure_ = {};
  Status status = validate_apply_views(input, output);
  if (!status) return status;
  const bool current =
      certificate.valid() && input_certificate.valid() &&
      certificate.energy_consumer_ == this &&
      same_certificate(certificate.energy_pressure_, this->certificate()) &&
      certificate.halo_instance_ == services_.halo->instance_identity() &&
      certificate.halo_stage_ == services_.halo_stage &&
      certificate.pressure_field_ == services_.solution_field &&
      certificate.halo_width_ == services_.halo_width &&
      input_certificate.issuer_ == certificate.regular_issuer_ &&
      input_certificate.shared_contract_ == certificate.collective_contract_ &&
      input_certificate.shared_rank_local_contract_ ==
          certificate.rank_local_contract_ &&
      input_certificate.halo_ghost_revision_ ==
          services_.halo->ghost_revision(input.field) &&
      input_certificate.input_rank_local_binding_ ==
          PressureEnergySharedPressureInputCertificate::local_binding(input) &&
      input_certificate.input_storage_ == input.storage_identity &&
      input_certificate.input_revision_domain_ == input.revision_domain &&
      input_certificate.input_revision_ == input.revision &&
      input_certificate.input_field_ == input.field;
  if (!current) {
    status = {StatusCode::invalid_plan,
              kPressureEnergyPressureFluxApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  return apply_after_exchange(input, output);
}

Status PressureEnergyPressureFluxOperator::apply_after_exchange(
    FieldView input, FieldView output) const noexcept {
  Status status = pressure_boundary_.fill_ghosts(input);
  if (!status) {
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  const Int3 cells = certificate_.linear.local_shape;
  const ConstFieldView pressure = as_const(input);
  const bool exact_pressure_work =
      certificate_.pressure_work_scope ==
      PressureEnergyPressureWorkScope::exact_cartesian;

  Status arithmetic;
  for_each_cell(cells, [&](Int3 cell) {
    const bool active = activity_.cells.size == 0U ||
                        activity_.cells.data[cell_offset(cells, cell)] == 1U;
    if (!active) {
      output.unchecked(cell, 0U) = 0.0;
      return;
    }
    double value =
        temporal_diagonal_.unchecked(cell, 0U) * pressure.unchecked(cell, 0U);
    for (CartesianAxis axis :
         {CartesianAxis::x, CartesianAxis::y, CartesianAxis::z}) {
      const ConstFaceFieldView coefficient =
          select_face(x_pressure_coefficient_, y_pressure_coefficient_,
                      z_pressure_coefficient_, axis);
      const ConstFaceFieldView enthalpy =
          select_face(fixed_face_enthalpy_.x, fixed_face_enthalpy_.y,
                      fixed_face_enthalpy_.z, axis);
      Int3 plus = cell;
      Int3 minus_left = cell;
      bool minus_is_local_interior = false;
      bool plus_is_local_interior = false;
      if (axis == CartesianAxis::x) {
        ++plus.x;
        --minus_left.x;
        minus_is_local_interior = cell.x > 0;
        plus_is_local_interior = plus.x < cells.x;
      } else if (axis == CartesianAxis::y) {
        ++plus.y;
        --minus_left.y;
        minus_is_local_interior = cell.y > 0;
        plus_is_local_interior = plus.y < cells.y;
      } else {
        ++plus.z;
        --minus_left.z;
        minus_is_local_interior = cell.z > 0;
        plus_is_local_interior = plus.z < cells.z;
      }
      // This is the pressure/Jv graph, not the nonlinear energy residual.
      // A prescribed IBM source contributes its fixed phi*h_in to the latter,
      // but remains cut here because d(phi_source)/d(p) is exactly zero.
      const bool minus_active = active_face(activity_, axis, cells, cell);
      const bool plus_active = active_face(activity_, axis, cells, plus);
      const double minus_response =
          minus_active
              ? (minus_is_local_interior
                     ? -coefficient.unchecked(cell) *
                           (pressure.unchecked(cell, 0U) -
                            pressure.unchecked(minus_left, 0U))
                     : pressure_boundary_.mass_flux_response_unchecked(
                           pressure, axis, cell,
                           coefficient.unchecked(cell)))
              : 0.0;
      const double plus_response =
          plus_active
              ? (plus_is_local_interior
                     ? -coefficient.unchecked(plus) *
                           (pressure.unchecked(plus, 0U) -
                            pressure.unchecked(cell, 0U))
                     : pressure_boundary_.mass_flux_response_unchecked(
                           pressure, axis, plus,
                           coefficient.unchecked(plus)))
              : 0.0;
      if (plus_active) {
        value += enthalpy.unchecked(plus) * plus_response;
      }
      if (minus_active) {
        value -= enthalpy.unchecked(cell) * minus_response;
      }
    }
    if (exact_pressure_work) {
      const double volume =
          detail::cell_volume(*pressure_work_.kernels_, cell);
      for (std::size_t component = 0U; component < 3U; ++component) {
        const double correction_gradient = pressure_gradient_component(
            *pressure_work_.kernels_, pressure, cell, component);
        const double target_gradient = pressure_gradient_component(
            *pressure_work_.kernels_,
            pressure_work_.target_pressure_perturbation_, cell, component);
        const double velocity =
            pressure_work_.h_by_a_.unchecked(
                cell, static_cast<std::uint8_t>(component));
        const double reciprocal =
            pressure_work_.r_au_.unchecked(
                cell, static_cast<std::uint8_t>(component));
        value += volume *
                 (-velocity * correction_gradient +
                  reciprocal * correction_gradient * target_gradient);
      }
    }
    output.unchecked(cell, 0U) = value;
    if (!std::isfinite(value)) {
      arithmetic = {StatusCode::numerical_failure,
                    kPressureEnergyPressureFluxApply};
    }
  });
  if (!arithmetic) {
    failure_ = {arithmetic, LinearOperatorStatusScope::rank_local, -1};
  }
  return arithmetic;
}

}  // namespace hundun
