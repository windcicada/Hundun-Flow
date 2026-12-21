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
using energy_detail::cell_offset;
using energy_detail::compiled_enthalpy_local_binding;
using energy_detail::compiled_enthalpy_numeric_revision;
using energy_detail::enthalpy_binding_revision;
using energy_detail::enthalpy_collective_fingerprint;
using energy_detail::for_each_cell;
using energy_detail::inlet_source_fingerprint;
using energy_detail::retain_first_failure;
using energy_detail::same_bits;
using energy_detail::select_face;
using energy_detail::valid_scalar_view;

namespace {

constexpr std::uint32_t kPressureEnergyEnthalpyApply = 5791U;

}  // namespace

Status PressureEnergyEnthalpyOperator::validate_compiled_snapshot()
    const noexcept {
  if (!certificate_.valid() || !certificate_.compiled_factored_apply ||
      geometry_ == nullptr || kernels_ == nullptr || boundary_ == nullptr ||
      !compiled_directional_branches_.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergyEnthalpyApply};
  }
  PressureEnergyEnthalpyBinding current_binding;
  current_binding.geometry = geometry_;
  current_binding.kernels = kernels_;
  current_binding.boundary = boundary_;
  current_binding.immersed_interface = immersed_interface_;
  current_binding.patch = patch_;
  current_binding.convection = convection_;
  current_binding.services = services_;
  current_binding.authority = certificate_.authority;
  current_binding.assembled_diagonal = assembled_diagonal_;
  current_binding.target_enthalpy = target_enthalpy_;
  current_binding.boundary_velocity = boundary_velocity_;
  current_binding.conservative_total_energy =
      certificate_.conservative_total_energy;
  current_binding.density_enthalpy_derivative = density_enthalpy_derivative_;
  current_binding.unity_lewis_total_enthalpy = unity_lewis_total_enthalpy_;
  current_binding.heat_capacity = heat_capacity_;
  current_binding.thermal_conductivity = thermal_conductivity_;
  current_binding.enthalpy_diffusivity = enthalpy_diffusivity_;
  current_binding.target_flux = target_flux_;
  current_binding.convection_context = convection_context_;
  current_binding.fixed_face_enthalpy = fixed_face_enthalpy_;
  current_binding.workspace = workspace_;
  current_binding.activity = activity_;
  current_binding.identity = certificate_.linear.identity;
  current_binding.linearization_policy = certificate_.linearization_policy;
  if (compiled_enthalpy_local_binding(current_binding,
                                       compiled_directional_branches_) !=
          certificate_.compiled_local_binding ||
      compiled_enthalpy_numeric_revision(current_binding,
                                          compiled_directional_branches_) !=
          certificate_.compiled_numeric_revision) {
    return {StatusCode::invalid_plan, kPressureEnergyEnthalpyApply};
  }

  Status status = validate_fixed_limited_convection_branches(
      *kernels_, target_flux_, target_enthalpy_, 0U, convection_context_,
      fixed_face_enthalpy_, compiled_directional_branches_);
  if (!status) return status;

  const Int3 cells = certificate_.linear.local_shape;
  bool finite = true;
  bool exact = true;
  for_each_cell(cells, [&](Int3 cell) {
    double expected = 1.0;
    if (activity_.cells.size == 0U ||
        activity_.cells.data[cell_offset(cells, cell)] != 0U) {
      const double diagonal = assembled_diagonal_.unchecked(cell, 0U);
      const double enthalpy = target_enthalpy_.unchecked(cell, 0U) +
          (certificate_.conservative_total_energy
               ? detail::kinetic_energy(boundary_velocity_, cell) : 0.0);
      const double rho_h =
          density_enthalpy_derivative_.unchecked(cell, 0U);
      const double volume = detail::cell_volume(*kernels_, cell);
      const double proxy_diagonal = immersed_interface_ != nullptr
          ? detail::IbmScalarTransport::diffusion_diagonal(*immersed_interface_, enthalpy_diffusivity_, cell)
          : detail::diffusion_diagonal(*kernels_, enthalpy_diffusivity_, cell);
      expected = diagonal - proxy_diagonal +
                 certificate_.authority.bdf.a0 * volume * enthalpy * rho_h;
    }
    const double compiled = compiled_local_diagonal_.unchecked(cell, 0U);
    finite = finite && std::isfinite(expected) && std::isfinite(compiled);
    exact = exact && same_bits(expected, compiled);
  });
  for (CartesianAxis axis :
       {CartesianAxis::x, CartesianAxis::y, CartesianAxis::z}) {
    const ConstFaceFieldView compiled =
        select_face(thermal_conductance_x_, thermal_conductance_y_,
                    thermal_conductance_z_, axis);
    for (std::int32_t z = 0; z < compiled.extents.z; ++z) {
      for (std::int32_t y = 0; y < compiled.extents.y; ++y) {
        for (std::int32_t x = 0; x < compiled.extents.x; ++x) {
          const Int3 face{x, y, z};
          const double expected = detail::positive_transmissibility(
              *kernels_,
              unity_lewis_total_enthalpy_ ? enthalpy_diffusivity_
                                          : thermal_conductivity_,
              axis, face);
          const double observed = compiled.unchecked(face);
          finite =
              finite && std::isfinite(expected) && std::isfinite(observed);
          exact = exact && same_bits(expected, observed);
        }
      }
    }
  }
  if (!finite)
    return {StatusCode::numerical_failure, kPressureEnergyEnthalpyApply};
  return exact ? Status{}
               : Status{StatusCode::invalid_plan,
                        kPressureEnergyEnthalpyApply};
}

Status PressureEnergyEnthalpyOperator::prepare_repeated_apply(
    PressureEnergyEnthalpyPreparedEpoch& epoch) const noexcept {
  failure_ = {};
  epoch = {};
  const Status status = validate_compiled_snapshot();
  if (!status) {
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  epoch.issuer_ = this;
  epoch.binding_revision_ = certificate_.binding_revision;
  epoch.compiled_numeric_revision_ = certificate_.compiled_numeric_revision;
  return {};
}

Status PressureEnergyEnthalpyOperator::close_repeated_apply(
    PressureEnergyEnthalpyPreparedEpoch& epoch) const noexcept {
  if (!epoch.valid() || epoch.issuer_ != this ||
      epoch.binding_revision_ != certificate_.binding_revision ||
      epoch.compiled_numeric_revision_ !=
          certificate_.compiled_numeric_revision) {
    return {StatusCode::invalid_plan, kPressureEnergyEnthalpyApply};
  }
  epoch = {};
  return {};
}

Status PressureEnergyEnthalpyOperator::apply_prepared(
    FieldView input, FieldView output,
    const PressureEnergyEnthalpyPreparedEpoch& epoch) const noexcept {
  if (!epoch.valid() || epoch.issuer_ != this ||
      epoch.binding_revision_ != certificate_.binding_revision ||
      epoch.compiled_numeric_revision_ !=
          certificate_.compiled_numeric_revision) {
    const Status status{StatusCode::invalid_plan,
                        kPressureEnergyEnthalpyApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  return apply_impl(input, output, true, nullptr);
}

Status PressureEnergyEnthalpyOperator::apply(FieldView input,
                                             FieldView output) const noexcept {
  return apply_impl(input, output, false, nullptr);
}

Status PressureEnergyEnthalpyOperator::enter_schur_prepared_halo()
    const noexcept {
  const bool current =
      certificate_.valid() && certificate_.compiled_factored_apply &&
      services_.halo != nullptr && services_.halo->ready() &&
      services_.halo->instance_identity() == certificate_.halo_instance;
  if (!current) {
    const Status status{StatusCode::invalid_plan,
                        kPressureEnergyEnthalpyApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  const Status status = services_.halo->enter_prepared_epoch();
  if (!status)
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
  return status;
}

Status PressureEnergyEnthalpyOperator::apply_schur_prepared(
    FieldView input, FieldView output, Status& deferred) const noexcept {
  return apply_impl(input, output, true, &deferred);
}

void PressureEnergyEnthalpyOperator::close_schur_prepared_halo(
    bool publish, int lowest_failing_rank) const noexcept {
  if (services_.halo == nullptr) return;
  services_.halo->close_prepared_epoch(publish, lowest_failing_rank);
}

Status PressureEnergyEnthalpyOperator::apply_impl(
    FieldView input, FieldView output, bool snapshot_validated,
    Status* prepared_deferred) const noexcept {
  failure_ = {};
  if (services_.halo == nullptr) {
    const Status status{StatusCode::invalid_plan, kPressureEnergyEnthalpyApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  const Int3 cells = certificate_.linear.local_shape;
  const ConstFieldView bound_fields[]{assembled_diagonal_,
                                      boundary_velocity_,
                                      target_enthalpy_,
                                      density_enthalpy_derivative_,
                                      heat_capacity_,
                                      thermal_conductivity_,
                                      enthalpy_diffusivity_,
                                      as_const(workspace_.delta_temperature)};
  const ConstFaceFieldView bound_faces[]{
      target_flux_.x,
      target_flux_.y,
      target_flux_.z,
      fixed_face_enthalpy_.x,
      fixed_face_enthalpy_.y,
      fixed_face_enthalpy_.z,
      as_const(workspace_.directional_enthalpy.x),
      as_const(workspace_.directional_enthalpy.y),
      as_const(workspace_.directional_enthalpy.z)};
  bool aliases = detail::field_views_overlap(as_const(input), as_const(output));
  for (ConstFieldView field : bound_fields) {
    if (field.base == nullptr) continue; // Optional branch velocity.
    aliases = aliases || detail::field_views_overlap(as_const(input), field) ||
              detail::field_views_overlap(as_const(output), field);
  }
  for (ConstFaceFieldView face : bound_faces) {
    aliases = aliases ||
              detail::cell_face_views_overlap(as_const(input), face) ||
              detail::cell_face_views_overlap(as_const(output), face);
  }
  if (certificate_.compiled_factored_apply) {
    const ConstFieldView compiled_fields[]{compiled_local_diagonal_,
                                           as_const(response_stage_)};
    const ConstFaceFieldView compiled_faces[]{thermal_conductance_x_,
                                              thermal_conductance_y_,
                                              thermal_conductance_z_};
    for (ConstFieldView field : compiled_fields) {
      aliases =
          aliases || detail::field_views_overlap(as_const(input), field) ||
          detail::field_views_overlap(as_const(output), field);
    }
    for (ConstFaceFieldView face : compiled_faces) {
      aliases = aliases ||
                detail::cell_face_views_overlap(as_const(input), face) ||
                detail::cell_face_views_overlap(as_const(output), face);
    }
  }

  PressureEnergyEnthalpyBinding current_binding;
  current_binding.geometry = geometry_;
  current_binding.kernels = kernels_;
  current_binding.boundary = boundary_;
  current_binding.immersed_interface = immersed_interface_;
  current_binding.patch = patch_;
  current_binding.convection = convection_;
  current_binding.services = services_;
  current_binding.authority = certificate_.authority;
  current_binding.assembled_diagonal = assembled_diagonal_;
  current_binding.target_enthalpy = target_enthalpy_;
  current_binding.boundary_velocity = boundary_velocity_;
  current_binding.conservative_total_energy =
      certificate_.conservative_total_energy;
  current_binding.density_enthalpy_derivative = density_enthalpy_derivative_;
  current_binding.unity_lewis_total_enthalpy = unity_lewis_total_enthalpy_;
  current_binding.heat_capacity = heat_capacity_;
  current_binding.thermal_conductivity = thermal_conductivity_;
  current_binding.enthalpy_diffusivity = enthalpy_diffusivity_;
  current_binding.target_flux = target_flux_;
  current_binding.convection_context = convection_context_;
  current_binding.fixed_face_enthalpy = fixed_face_enthalpy_;
  current_binding.workspace = workspace_;
  current_binding.activity = activity_;
  current_binding.identity = certificate_.linear.identity;
  current_binding.linearization_policy = certificate_.linearization_policy;
  const bool compiled_current =
      !certificate_.compiled_factored_apply ||
      (compiled_directional_branches_.valid() &&
       compiled_directional_branches_.reconstruction ==
           certificate_.directional_reconstruction &&
       compiled_directional_branches_.branch_authority ==
           certificate_.directional_branch_authority &&
       compiled_directional_branches_.generalized_face_count ==
           certificate_.generalized_face_count &&
       compiled_directional_branches_.policy ==
           certificate_.linearization_policy &&
       compiled_enthalpy_local_binding(current_binding,
                                        compiled_directional_branches_) ==
           certificate_.compiled_local_binding &&
       compiled_enthalpy_numeric_revision(current_binding,
                                           compiled_directional_branches_) ==
           certificate_.compiled_numeric_revision);
  const bool current =
      certificate_.valid() && geometry_ != nullptr && kernels_ != nullptr &&
      boundary_ != nullptr && services_.halo->ready() &&
      geometry_->fingerprint() == certificate_.geometry_fingerprint &&
      geometry_->topology_revision() == certificate_.authority.geometry &&
      kernels_->fingerprint() == certificate_.kernels &&
      boundary_->revision() == certificate_.authority.numeric_boundary &&
      boundary_->semantic_fingerprint() == certificate_.boundary_semantics &&
      boundary_->local_layout_fingerprint() ==
          certificate_.boundary_rank_local_layout &&
      services_.halo->instance_identity() == certificate_.halo_instance &&
      services_.halo_stage == certificate_.halo_stage &&
      services_.enthalpy_variation_field ==
          certificate_.enthalpy_variation_field &&
      services_.temperature_variation_field ==
          certificate_.temperature_variation_field &&
      assembled_diagonal_.revision == certificate_.assembled_diagonal &&
      target_enthalpy_.revision == certificate_.target_enthalpy &&
      density_enthalpy_derivative_.revision ==
          certificate_.density_enthalpy_derivative &&
      heat_capacity_.revision == certificate_.heat_capacity &&
      thermal_conductivity_.revision == certificate_.thermal_conductivity &&
      enthalpy_diffusivity_.revision == certificate_.enthalpy_diffusivity &&
      target_flux_.revision == certificate_.target_flux &&
      fixed_face_enthalpy_.revision == certificate_.fixed_face_enthalpy &&
      fixed_face_enthalpy_.reconstruction ==
          certificate_.fixed_reconstruction &&
      fixed_face_enthalpy_.local_binding ==
          certificate_.fixed_local_binding &&
      workspace_.delta_temperature.field ==
          certificate_.temperature_variation_field &&
      workspace_.delta_temperature.revision ==
          certificate_.delta_temperature_revision &&
      workspace_.delta_temperature.storage_identity ==
          certificate_.delta_temperature_storage &&
      workspace_.delta_temperature.revision_domain ==
          certificate_.delta_temperature_revision_domain &&
      workspace_.directional_enthalpy.x.storage_identity ==
          certificate_.directional_enthalpy_storage &&
      workspace_.directional_enthalpy.y.storage_identity ==
          certificate_.directional_enthalpy_storage &&
      workspace_.directional_enthalpy.z.storage_identity ==
          certificate_.directional_enthalpy_storage &&
      workspace_.directional_enthalpy.x.revision_domain ==
          certificate_.directional_enthalpy_revision_domain &&
      workspace_.directional_enthalpy.y.revision_domain ==
          certificate_.directional_enthalpy_revision_domain &&
      workspace_.directional_enthalpy.z.revision_domain ==
          certificate_.directional_enthalpy_revision_domain &&
      activity_.local_fingerprint == certificate_.activity_local_fingerprint &&
      activity_.collective_fingerprint ==
          certificate_.activity_collective_fingerprint &&
      inlet_source_fingerprint(current_binding) ==
          certificate_.inlet_sources &&
      enthalpy_collective_fingerprint(current_binding) ==
          certificate_.linear.collective_fingerprint &&
      enthalpy_binding_revision(current_binding,
                                certificate_.directional_branch_authority) ==
          certificate_.binding_revision &&
      compiled_current;
  const bool views_valid =
      current && input.field == services_.enthalpy_variation_field &&
      detail::valid_cell_view(as_const(input), cells, 0U, 1U, 2U) &&
      valid_scalar_view(output, cells) && !aliases;
  Status prerequisite = views_valid ? Status{}
                                    : Status{StatusCode::invalid_plan,
                                             kPressureEnergyEnthalpyApply};
  if (prerequisite && certificate_.compiled_factored_apply &&
      !snapshot_validated) {
    prerequisite = validate_compiled_snapshot();
  }

  FieldView delta_temperature = workspace_.delta_temperature;
  if (prerequisite) {
    for_each_cell(cells, [&](Int3 cell) {
      const double direction = input.unchecked(cell, 0U);
      const double cp = heat_capacity_.unchecked(cell, 0U);
      const double delta_t =
          unity_lewis_total_enthalpy_ ? direction : direction / cp;
      if (!std::isfinite(direction) || !std::isfinite(cp) || !(cp > 0.0) ||
          !std::isfinite(delta_t)) {
        prerequisite = {StatusCode::numerical_failure,
                        kPressureEnergyEnthalpyApply};
        return;
      }
      delta_temperature.unchecked(cell, 0U) = delta_t;
    });
  } else if (prepared_deferred != nullptr) {
    // The prepared epoch must still execute the certified payload schedule on
    // every rank.  Publish a deterministic benign payload when the local
    // arithmetic preflight has already failed; the deferred failure prevents
    // any response from being consumed.
    for_each_cell(cells, [&](Int3 cell) {
      delta_temperature.unchecked(cell, 0U) = 0.0;
    });
  }

  std::array<FieldView, 2U> fields{input, delta_temperature};
  HaloTicket ticket;
  Status status;
  if (prepared_deferred != nullptr) {
    retain_first_failure(prerequisite, *prepared_deferred);
    status = services_.halo->begin_prepared(
        services_.halo_stage, {fields.data(), fields.size()},
        *prepared_deferred, ticket);
    if (status) {
      status = services_.halo->finish_prepared(
          ticket, {fields.data(), fields.size()}, *prepared_deferred);
    }
    retain_first_failure(status, *prepared_deferred);
    if (!status || !*prepared_deferred) {
      const Status failure = !status ? status : *prepared_deferred;
      failure_ = {failure, LinearOperatorStatusScope::rank_local, -1};
      return failure;
    }
  } else {
    status = services_.halo->begin(services_.halo_stage,
                                   {fields.data(), fields.size()},
                                   prerequisite, ticket);
    if (status) {
      status = services_.halo->finish(ticket, {fields.data(), fields.size()});
    }
    if (!status) {
      failure_ = {status, LinearOperatorStatusScope::collective,
                  services_.halo->lowest_failing_rank()};
      return status;
    }
  }
  input = fields[0U];
  delta_temperature = fields[1U];

  status = apply_homogeneous_scalar_boundary_ghosts(
      BoundaryStage::enthalpy, *boundary_, target_enthalpy_.field, input,
      kernels_->reach(), boundary_velocity_);
  if (status) {
    status = apply_homogeneous_scalar_boundary_ghosts(
        BoundaryStage::enthalpy, *boundary_, target_enthalpy_.field,
        delta_temperature, 1U, boundary_velocity_);
  }
  if (!status) {
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }

  ConvectionJacobianFaceDirectionalDerivative directional;
  if (certificate_.compiled_factored_apply) {
    status = apply_fixed_limited_convection_branches(
        *kernels_, compiled_directional_branches_, as_const(input), 0U,
        workspace_.directional_enthalpy);
  } else {
    status = differentiate_fixed_cartesian_target_convection_faces(
        *kernels_, convection_, target_flux_, target_enthalpy_, 0U,
        convection_context_, certificate_.linearization_policy,
        fixed_face_enthalpy_, as_const(input), 0U,
        workspace_.directional_enthalpy, directional);
  }
  if (!status) {
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  if (!certificate_.compiled_factored_apply &&
      (!directional.valid() ||
       directional.reconstruction != certificate_.directional_reconstruction ||
       directional.branch_authority !=
           certificate_.directional_branch_authority ||
       directional.generalized_face_count !=
           certificate_.generalized_face_count ||
       directional.policy != certificate_.linearization_policy)) {
    status = {StatusCode::invalid_plan, kPressureEnergyEnthalpyApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }

  const ConstFieldView direction = as_const(input);
  const ConstFieldView delta_t = as_const(delta_temperature);
  const std::array<ConstFaceFieldView, 3U> directional_faces{
      as_const(workspace_.directional_enthalpy.x),
      as_const(workspace_.directional_enthalpy.y),
      as_const(workspace_.directional_enthalpy.z)};
  const auto evaluate = [&](Int3 cell) noexcept {
    if (activity_.cells.size != 0U &&
        activity_.cells.data[cell_offset(cells, cell)] == 0U) {
      return direction.unchecked(cell, 0U);
    }
    const double local =
        certificate_.compiled_factored_apply
            ? compiled_local_diagonal_.unchecked(cell, 0U)
            : assembled_diagonal_.unchecked(cell, 0U) -
                  (immersed_interface_ != nullptr
                      ? detail::IbmScalarTransport::diffusion_diagonal(*immersed_interface_, enthalpy_diffusivity_, cell)
                      : detail::diffusion_diagonal(*kernels_, enthalpy_diffusivity_, cell)) +
                  certificate_.authority.bdf.a0 *
                      detail::cell_volume(*kernels_, cell) *
                      (target_enthalpy_.unchecked(cell, 0U) +
                       (certificate_.conservative_total_energy
                            ? detail::kinetic_energy(boundary_velocity_, cell)
                            : 0.0)) *
                      density_enthalpy_derivative_.unchecked(cell, 0U);
    double value = local * direction.unchecked(cell, 0U);
    const double centre_temperature = delta_t.unchecked(cell, 0U);
    for (CartesianAxis axis :
         {CartesianAxis::x, CartesianAxis::y, CartesianAxis::z}) {
      Int3 plus = cell;
      if (axis == CartesianAxis::x)
        ++plus.x;
      else if (axis == CartesianAxis::y)
        ++plus.y;
      else
        ++plus.z;
      const ConstFaceFieldView flux =
          select_face(target_flux_.x, target_flux_.y, target_flux_.z, axis);
      const ConstFaceFieldView face_direction =
          directional_faces[static_cast<std::size_t>(axis)];
      if (active_face(activity_, axis, cells, plus))
        value += flux.unchecked(plus) * face_direction.unchecked(plus);
      if (active_face(activity_, axis, cells, cell))
        value -= flux.unchecked(cell) * face_direction.unchecked(cell);
      for (int side : {-1, 1}) {
        const Int3 face = side < 0 ? cell : plus;
        if (!active_face(activity_, axis, cells, face)) continue;
        Int3 neighbour = cell;
        if (axis == CartesianAxis::x)
          neighbour.x += side;
        else if (axis == CartesianAxis::y)
          neighbour.y += side;
        else
          neighbour.z += side;
        const double conductance =
            certificate_.compiled_factored_apply
                ? select_face(thermal_conductance_x_, thermal_conductance_y_,
                              thermal_conductance_z_, axis)
                      .unchecked(face)
                : detail::positive_transmissibility(*kernels_,
                                                    unity_lewis_total_enthalpy_
                                                        ? enthalpy_diffusivity_
                                                        : thermal_conductivity_,
                                                    axis, face);
        value += conductance *
                 (centre_temperature - delta_t.unchecked(neighbour, 0U));
      }
    }
    return value;
  };

  bool finite = true;
  if (certificate_.compiled_factored_apply) {
    for_each_cell(cells, [&](Int3 cell) {
      const double value = evaluate(cell);
      if (!std::isfinite(value)) finite = false;
      response_stage_.unchecked(cell, 0U) = value;
    });
  } else {
    for_each_cell(cells, [&](Int3 cell) {
      if (!std::isfinite(evaluate(cell))) finite = false;
    });
  }
  if (!finite) {
    status = {StatusCode::numerical_failure, kPressureEnergyEnthalpyApply};
    failure_ = {status, LinearOperatorStatusScope::rank_local, -1};
    return status;
  }
  if (certificate_.compiled_factored_apply) {
    for_each_cell(cells, [&](Int3 cell) {
      output.unchecked(cell, 0U) = response_stage_.unchecked(cell, 0U);
    });
  } else {
    for_each_cell(cells, [&](Int3 cell) {
      output.unchecked(cell, 0U) = evaluate(cell);
    });
  }
  return {};
}

}  // namespace hundun
