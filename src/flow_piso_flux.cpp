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

namespace piso_detail {

double face_pressure_coefficient(
    const CartesianKernelPlan& kernels, ConstFieldView density,
    ConstFieldView r_au, const CartesianGeometryPlan& geometry,
    const MeshPatch& patch,
    const PressureCorrectionBoundaryPlan& pressure_boundary,
    CartesianAxis axis, Int3 face) noexcept {
  const Int3 cells = kernels.cells();
  const std::int32_t normal = axis == CartesianAxis::x
                                  ? face.x
                                  : (axis == CartesianAxis::y ? face.y
                                                              : face.z);
  const std::int32_t extent = axis == CartesianAxis::x
                                  ? cells.x
                                  : (axis == CartesianAxis::y ? cells.y
                                                              : cells.z);
  const std::uint8_t component =
      axis == CartesianAxis::x ? 0U : (axis == CartesianAxis::y ? 1U : 2U);
  (void)patch;
  PressureCorrectionFaceRule rule;
  if (!pressure_boundary.face_rule(axis, face, rule)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const bool physical = rule.physical;
  const bool periodic =
      rule.kind == PressureCorrectionFaceKind::periodic;
  if (rule.kind == PressureCorrectionFaceKind::homogeneous_neumann) {
    return 0.0;
  }
  Int3 left = face;
  if (axis == CartesianAxis::x) {
    --left.x;
  } else if (axis == CartesianAxis::y) {
    --left.y;
  } else {
    --left.z;
  }
  if (physical && !periodic) {
    const Int3 owner = normal == 0 ? face : left;
    const Int3 ghost = normal == 0 ? left : face;
    const double owner_coefficient =
        density.unchecked(owner, 0U) * r_au.unchecked(owner, component);
    const double ghost_coefficient =
        density.unchecked(ghost, 0U) * r_au.unchecked(ghost, component);
    const double distance =
        normal == 0
            ? detail::centre_coordinate(kernels, axis, 0) -
                  detail::face_coordinate(kernels, axis, 0)
            : detail::face_coordinate(kernels, axis, extent) -
                  detail::centre_coordinate(kernels, axis, extent - 1);
    // p'=0 is imposed at the boundary face, so the correction gradient spans
    // one owner-to-face distance.  The thermodynamic mobility at that face is
    // the harmonic interpolation of the owner and EOS-closed ghost states.
    return 2.0 * detail::face_area(kernels, axis, face) /
           (distance / owner_coefficient + distance / ghost_coefficient);
  }
  const double left_coefficient =
      density.unchecked(left, 0U) * r_au.unchecked(left, component);
  const double right_coefficient =
      density.unchecked(face, 0U) * r_au.unchecked(face, component);
  double left_distance = 0.0;
  double right_distance = 0.0;
  if (physical && periodic) {
    const Span<const double> widths = geometry.axis(axis).widths();
    left_distance = 0.5 * widths.data[widths.size - 1U];
    right_distance = 0.5 * widths.data[0U];
  } else {
    const double location = detail::face_coordinate(kernels, axis, normal);
    left_distance =
        location - detail::centre_coordinate(kernels, axis, normal - 1);
    right_distance =
        detail::centre_coordinate(kernels, axis, normal) - location;
  }
  return detail::face_area(kernels, axis, face) /
         (left_distance / left_coefficient +
          right_distance / right_coefficient);
}

}  // namespace piso_detail

using piso_detail::axis_value;
using piso_detail::cartesian_face;
using piso_detail::collective_status;
using piso_detail::double_bits;
using piso_detail::face_pressure_coefficient;
using piso_detail::finite_positive;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::mix_candidate_field_values;
using piso_detail::mix_candidate_flux_binding;
using piso_detail::mix_candidate_flux_values;
using piso_detail::mix_complete_view_identity;
using piso_detail::same_bdf_coefficients;
using piso_detail::same_intermediate_certificate;
using piso_detail::same_pressure_certificate;

Status PressureVelocityCoupler::candidate_local_mass_storage(
    const PisoFixedMomentumStageAuthority& authority,
    ConstFieldView density, double& local_rate) const noexcept {
  local_rate = 0.0;
  if (implementation_ == nullptr)
    return {StatusCode::invalid_plan, kPisoCoupler};
  const Impl& impl = *implementation_;
  const auto& input = impl.candidate_mass_input;
  if (!authority.valid() || authority.issuer_ != this ||
      !same_intermediate_certificate(authority.intermediate_, impl.current) ||
      !same_pressure_certificate(authority.pressure_, impl.current_pressure_work) ||
      authority.baseline_ != impl.fixed_candidate_baseline ||
      !same_bdf_coefficients(input.bdf, impl.fixed_candidate_bdf) ||
      !detail::valid_cell_view(density, impl.cells, 0U, 1U, 0U) ||
      !detail::valid_cell_view(input.density_accepted, impl.cells, 0U, 1U, 0U) ||
      (input.bdf.order == 2U &&
       !detail::valid_cell_view(input.density_previous, impl.cells, 0U, 1U, 0U)))
    return {StatusCode::invalid_plan, kPisoCoupler};
  long double total = 0.0L;
  std::size_t index = 0U;
  for (int z = 0; z < impl.cells.z; ++z)
    for (int y = 0; y < impl.cells.y; ++y)
      for (int x = 0; x < impl.cells.x; ++x, ++index) {
        if (impl.continuity_activity.cells.size != 0U &&
            impl.continuity_activity.cells.data[index] == 0U) continue;
        const Int3 cell{x, y, z};
        const double previous = input.bdf.order == 2U
            ? input.density_previous.unchecked(cell, 0U) : 0.0;
        const double rate = detail::cell_volume(*impl.kernels, cell) *
            (input.bdf.a0 * density.unchecked(cell, 0U) +
             input.bdf.a1 * input.density_accepted.unchecked(cell, 0U) +
             input.bdf.a2 * previous);
        if (!std::isfinite(rate))
          return {StatusCode::numerical_failure, kPisoNumerical};
        total += rate;
      }
  local_rate = static_cast<double>(total);
  return std::isfinite(local_rate) ? Status{}
      : Status{StatusCode::numerical_failure, kPisoNumerical};
}

Status PressureVelocityCoupler::stage_fixed_momentum_flux(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumVelocityStageCertificate& velocity,
    ConstFieldView candidate_density, FaceFluxView candidate_flux,
    PisoFixedMomentumFluxStageCertificate& certificate) const noexcept {
  certificate = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const Int3 cells = impl.cells;
  const bool current_authority =
      authority.valid() && authority.issuer_ == this && impl.current.valid() &&
      impl.current_pressure_work.valid() &&
      same_intermediate_certificate(authority.intermediate_, impl.current) &&
      same_pressure_certificate(authority.pressure_,
                                impl.current_pressure_work) &&
      authority.baseline_ == impl.fixed_candidate_baseline &&
      authority.canonical_lineage_ == velocity.stage_lineage_ &&
      velocity.valid() && velocity.issuer_ == this &&
      velocity.corrector_ == authority.corrector_ &&
      impl.fixed_candidate_cartesian &&
      impl.fixed_candidate_numeric_fingerprint() ==
          impl.fixed_candidate_numeric;
  const ConstFaceFluxView flux_read = as_const(candidate_flux);
  const std::array<HaloFieldSpec, 1U> candidate_halo_contract{{
      {velocity.scaled_pressure_correction_view_.field, 1U, 1U}}};
  const HaloEngine* const candidate_halo = velocity.correction_halo_;
  const bool matching_halo_authority =
      candidate_halo != nullptr && candidate_halo->ready() &&
      candidate_halo->instance_identity() == velocity.halo_instance_ &&
      candidate_halo->ghost_revision(
          velocity.scaled_pressure_correction_view_.field) ==
          velocity.halo_ghost_revision_ &&
      velocity.halo_ghost_revision_ ==
          velocity.scaled_pressure_correction_view_.revision &&
      static_cast<bool>(candidate_halo->validate_contract(
          impl.communicator, impl.patch,
          {candidate_halo_contract.data(), candidate_halo_contract.size()},
          impl.boundary->halo_topology()));
  bool valid_views =
      detail::valid_cell_view(candidate_density, cells, 0U, 1U, 1U) &&
      candidate_density.field != impl.density_field &&
      detail::valid_flux_view(flux_read, cells, candidate_flux.revision) &&
      !candidate_flux.certificate.valid() && candidate_density.revision != 0U &&
      matching_halo_authority;
  if (valid_views) {
    const std::array<ConstFaceFieldView, 3U> output_faces{
        flux_read.x, flux_read.y, flux_read.z};
    for (ConstFaceFieldView face : output_faces) {
      valid_views =
          valid_views &&
          !detail::cell_face_views_overlap(candidate_density, face) &&
          !detail::cell_face_views_overlap(
              velocity.scaled_pressure_correction_view_, face) &&
          !detail::cell_face_views_overlap(velocity.candidate_velocity_view_,
                                           face) &&
          !detail::face_views_overlap(face,
                                      as_const(impl.workspace.phi_h_by_a.x)) &&
          !detail::face_views_overlap(face,
                                      as_const(impl.workspace.phi_h_by_a.y)) &&
          !detail::face_views_overlap(face,
                                      as_const(impl.workspace.phi_h_by_a.z));
    }
  }

  std::uint64_t replay = hash_mix(
      velocity.pressure_stage_lineage_, UINT64_C(0x76656c6f63697479));
  if (authority.scope_ ==
          PisoFixedMomentumStageScope::cartesian_open_boundary_ibm ||
      impl.immersed_interface != nullptr) {
    replay = hash_mix(
        replay, impl.candidate_pressure_correction_donor_fingerprint);
    replay = hash_mix(
        replay, impl.candidate_pressure_correction_donor_stage);
    replay = hash_mix(
        replay, impl.candidate_pressure_correction_donor_reach);
    replay = hash_mix(
        replay, impl.immersed_interface == nullptr
                    ? PlanFingerprint{0U}
                    : impl.immersed_interface->fingerprint());
    replay = hash_mix(
        replay, impl.continuity_activity.collective_fingerprint);
  }
  replay = mix_candidate_field_values(
      replay, velocity.scaled_pressure_correction_view_, cells, 1U, 1);
  replay = mix_candidate_field_values(
      replay, velocity.candidate_velocity_view_, cells, 3U, 0);
  Status local;
  if (!current_authority || !valid_views ||
      (replay == 0U ? PlanFingerprint{1U} : replay) !=
          velocity.canonical_lineage_) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }
  if (local) {
    for (std::int32_t z = -1; z <= cells.z && local; ++z)
      for (std::int32_t y = -1; y <= cells.y && local; ++y)
        for (std::int32_t x = -1; x <= cells.x; ++x) {
          const unsigned outside =
              static_cast<unsigned>(x < 0 || x >= cells.x) +
              static_cast<unsigned>(y < 0 || y >= cells.y) +
              static_cast<unsigned>(z < 0 || z >= cells.z);
          if (outside > 1U) continue;
          const double value = candidate_density.unchecked({x, y, z}, 0U);
          if (!finite_positive(value)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          if (velocity.alpha_ == 0.0 &&
              double_bits(value) !=
                  double_bits(impl.fixed_candidate_density.unchecked(
                      {x, y, z}, 0U))) {
            local = {StatusCode::invalid_plan, kPisoCoupler};
            break;
          }
        }
  }
  int lowest = -1;
  Status consensus = collective_status(
      impl.communicator, local, impl.rank, impl.size, lowest);
  if (!consensus) return consensus;

  const std::array<CartesianAxis, 3U> axes{
      CartesianAxis::x, CartesianAxis::y, CartesianAxis::z};
  const std::array<FaceFieldView, 3U> outputs{
      candidate_flux.x, candidate_flux.y, candidate_flux.z};
  const std::array<ConstFaceFieldView, 3U> bases{
      as_const(impl.workspace.phi_h_by_a.x),
      as_const(impl.workspace.phi_h_by_a.y),
      as_const(impl.workspace.phi_h_by_a.z)};
  const std::array<ConstFaceFieldView, 3U> auxiliaries{
      as_const(impl.fixed_candidate_face_aux.x),
      as_const(impl.fixed_candidate_face_aux.y),
      as_const(impl.fixed_candidate_face_aux.z)};
  const bool open_scope =
      authority.scope_ ==
      PisoFixedMomentumStageScope::cartesian_open_boundary_ibm;
  for (std::uint8_t axis_index = 0U; axis_index < 3U && local;
       ++axis_index) {
    const CartesianAxis axis = axes[axis_index];
    const FaceFieldView output = outputs[axis_index];
    for (std::int32_t z = 0; z < output.extents.z && local; ++z) {
      for (std::int32_t y = 0; y < output.extents.y && local; ++y) {
        for (std::int32_t x = 0; x < output.extents.x; ++x) {
          const Int3 face{x, y, z};
          PressureCorrectionFaceRule face_rule;
          local = impl.pressure_boundary.face_rule_unchecked(
              axis, face, face_rule);
          bool pressure_outlet = false;
          if (local && face_rule.is_nonperiodic_boundary()) {
            const BoundaryFacePlan* boundary_face = nullptr;
            local = impl.boundary->face(
                cartesian_face(axis, face_rule.high), boundary_face);
            if (local && boundary_face == nullptr)
              local = {StatusCode::invalid_plan, kPisoCoupler};
            pressure_outlet =
                local && is_candidate_transport_outlet(boundary_face->flow_kind);
          }
          if (!local) break;
          if (pressure_outlet) {
            const bool high = face_rule.high;
            const BoundaryFacePlan* plan = nullptr;
            local = impl.boundary->face(cartesian_face(axis, high), plan);
            Int3 owner = face;
            if (high) (axis_index == 0U ? owner.x : axis_index == 1U ? owner.y : owner.z)--;
            if (local && !impl.boundary->pressure_driven_backflow() &&
                impl.boundary->allow_backflow().data[plan->flow_parameter] != 0U &&
                (high ? 1.0 : -1.0) * impl.current_trial_velocity.unchecked(owner, axis_index) < 0.0) {
              output.unchecked(face) = bases[axis_index].unchecked(face);
              continue;
            }
          }
          if (open_scope && face_rule.is_nonperiodic_boundary() &&
              !pressure_outlet) {
            // Velocity/mass-flow inlets, walls and symmetry faces are owned
            // exclusively by the boundary finalizer. A periodic domain edge
            // remains a transport face, including in an otherwise open case.
            // Zero is a scratch placeholder, never publication authority.
            output.unchecked(face) = 0.0;
            continue;
          }
          Int3 left = face;
          if (axis == CartesianAxis::x)
            --left.x;
          else if (axis == CartesianAxis::y)
            --left.y;
          else
            --left.z;
          const std::uint8_t component = axis_index;
          const double coefficient = face_pressure_coefficient(
              *impl.kernels, candidate_density,
              as_const(impl.workspace.r_au), *impl.geometry, impl.patch,
              impl.pressure_boundary, axis, face);
          const double current =
              detail::interpolate_face(
                  *impl.kernels, axis, axis_value(face, axis),
                  candidate_density.unchecked(left, 0U) *
                      impl.workspace.h_by_a.unchecked(left, component),
                  candidate_density.unchecked(face, 0U) *
                      impl.workspace.h_by_a.unchecked(face, component)) *
              detail::face_area(*impl.kernels, axis, face);
          double q = current;
          if (authority.corrector_ == 1U) {
            const double rho_r_au = detail::interpolate_face(
                *impl.kernels, axis, axis_value(face, axis),
                candidate_density.unchecked(left, 0U) *
                    impl.workspace.r_au.unchecked(left, component),
                candidate_density.unchecked(face, 0U) *
                    impl.workspace.r_au.unchecked(face, component));
            q += impl.fixed_candidate_bdf.a0 * rho_r_au *
                 auxiliaries[axis_index].unchecked(face);
            const ConstFieldView predictor_density =
                as_const(impl.fixed_candidate_density);
            const double predictor_coefficient = face_pressure_coefficient(
                *impl.kernels, predictor_density,
                as_const(impl.workspace.r_au), *impl.geometry, impl.patch,
                impl.pressure_boundary, axis, face);
            const double pressure_gradient_flux =
                detail::interpolate_face(
                    *impl.kernels, axis, axis_value(face, axis),
                    predictor_density.unchecked(left, 0U) *
                        impl.workspace.r_au.unchecked(left, component) *
                        impl.workspace.pressure_gradient.unchecked(
                            left, component),
                    predictor_density.unchecked(face, 0U) *
                        impl.workspace.r_au.unchecked(face, component) *
                        impl.workspace.pressure_gradient.unchecked(
                            face, component)) *
                detail::face_area(*impl.kernels, axis, face);
            const double pressure_jump_flux =
                impl.pressure_boundary.mass_flux_response_unchecked(
                    impl.current_pressure_perturbation, axis, face,
                    predictor_coefficient);
            q += pressure_gradient_flux + pressure_jump_flux;
            if (!std::isfinite(predictor_coefficient) ||
                predictor_coefficient < 0.0 ||
                !std::isfinite(pressure_gradient_flux) ||
                !std::isfinite(pressure_jump_flux)) {
              local = {StatusCode::numerical_failure, kPisoNumerical};
              break;
            }
          } else {
            q += auxiliaries[axis_index].unchecked(face);
          }
          const double response =
              impl.pressure_boundary.mass_flux_response_unchecked(
                  velocity.scaled_pressure_correction_view_, axis, face,
                  coefficient);
          const double value = velocity.alpha_ == 0.0
                                   ? bases[axis_index].unchecked(face)
                                   : q + response;
          if (!std::isfinite(coefficient) || coefficient < 0.0 ||
              !std::isfinite(current) || !std::isfinite(q) ||
              !std::isfinite(response) || !std::isfinite(value)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          output.unchecked(face) = value;
        }
      }
    }
  }
  if (local && impl.immersed_interface != nullptr) {
    local = impl.immersed_interface->zero_interface_flux(candidate_flux);
    if (local)
      local = impl.immersed_interface->validate_interface_flux(
          as_const(candidate_flux), 0.0);
  }
  consensus = collective_status(
      impl.communicator, local, impl.rank, impl.size, lowest);
  if (!consensus) return consensus;

  std::uint64_t canonical = hash_mix(
      velocity.canonical_lineage_, UINT64_C(0x6d617373666c7578));
  PlanFingerprint nonphysical_flux_provenance = 0U;
  PlanFingerprint pressure_outlet_provisional_provenance = 0U;
  PlanFingerprint ibm_interface_provenance = 0U;
  if (!open_scope) {
    canonical = mix_candidate_field_values(canonical, candidate_density,
                                           cells, 1U, 1);
    canonical = mix_candidate_flux_values(canonical,
                                          as_const(candidate_flux));
  } else {
    std::uint64_t local_nonphysical =
        hash_mix(kFnvOffset, UINT64_C(0x6e6f6e7068797366));
    std::uint64_t local_pressure_outlet =
        hash_mix(kFnvOffset, UINT64_C(0x70726f766f757466));
    for (std::uint8_t axis_index = 0U; axis_index < 3U && local;
         ++axis_index) {
      const CartesianAxis axis = axes[axis_index];
      const ConstFaceFieldView output = as_const(outputs[axis_index]);
      local_nonphysical = hash_mix(local_nonphysical, axis_index);
      local_pressure_outlet = hash_mix(local_pressure_outlet, axis_index);
      for (std::int32_t z = 0; z < output.extents.z && local; ++z)
        for (std::int32_t y = 0; y < output.extents.y && local; ++y)
          for (std::int32_t x = 0; x < output.extents.x; ++x) {
            const Int3 face{x, y, z};
            PressureCorrectionFaceRule face_rule;
            local = impl.pressure_boundary.face_rule_unchecked(
                axis, face, face_rule);
            bool pressure_outlet = false;
            if (local && face_rule.is_nonperiodic_boundary()) {
              const BoundaryFacePlan* boundary_face = nullptr;
              local = impl.boundary->face(
                  cartesian_face(axis, face_rule.high), boundary_face);
              if (local && boundary_face == nullptr)
                local = {StatusCode::invalid_plan, kPisoCoupler};
              pressure_outlet =
                  local && is_candidate_transport_outlet(boundary_face->flow_kind);
            }
            if (!local) break;
            const std::uint64_t offset =
                static_cast<std::uint64_t>(x) +
                static_cast<std::uint64_t>(output.extents.x) *
                    (static_cast<std::uint64_t>(y) +
                     static_cast<std::uint64_t>(output.extents.y) *
                         static_cast<std::uint64_t>(z));
            if (!face_rule.is_nonperiodic_boundary()) {
              local_nonphysical = hash_mix(local_nonphysical, offset);
              local_nonphysical = hash_mix(
                  local_nonphysical, double_bits(output.unchecked(face)));
            } else if (pressure_outlet) {
              local_pressure_outlet =
                  hash_mix(local_pressure_outlet, offset);
              local_pressure_outlet = hash_mix(
                  local_pressure_outlet, double_bits(output.unchecked(face)));
            }
          }
    }
    consensus = collective_status(
        impl.communicator, local, impl.rank, impl.size, lowest);
    if (!consensus) return consensus;
    Status provenance_status = impl.collective_candidate_provenance(
        local_nonphysical, UINT64_C(0x6e6f6e7068797367),
        nonphysical_flux_provenance);
    if (!provenance_status) return provenance_status;
    provenance_status = impl.collective_candidate_provenance(
        local_pressure_outlet, UINT64_C(0x70726f766f757467),
        pressure_outlet_provisional_provenance);
    if (!provenance_status) return provenance_status;
    std::uint64_t local_ibm =
        hash_mix(kFnvOffset, UINT64_C(0x69626d696e746572));
    local_ibm = hash_mix(
        local_ibm, impl.immersed_interface == nullptr
                       ? PlanFingerprint{0U}
                       : impl.immersed_interface->fingerprint());
    local_ibm = hash_mix(
        local_ibm, impl.continuity_activity.local_fingerprint);
    provenance_status = impl.collective_candidate_provenance(
        local_ibm, UINT64_C(0x69626d696e746567),
        ibm_interface_provenance);
    if (!provenance_status) return provenance_status;
    canonical = mix_candidate_field_values(canonical, candidate_density,
                                           cells, 1U, 1);
    canonical = hash_mix(canonical, nonphysical_flux_provenance);
    canonical = hash_mix(canonical,
                         pressure_outlet_provisional_provenance);
    canonical = hash_mix(canonical, ibm_interface_provenance);
  }
  std::uint64_t scratch =
      hash_mix(kFnvOffset, UINT64_C(0x763034666c757873));
  scratch = mix_complete_view_identity(scratch, candidate_density);
  scratch = mix_candidate_flux_binding(scratch, as_const(candidate_flux));
  std::uint64_t candidate_density_numeric =
      hash_mix(kFnvOffset, UINT64_C(0x63616e6464656e73));
  candidate_density_numeric = mix_candidate_field_values(
      candidate_density_numeric, candidate_density, cells, 1U, 1);
  std::uint64_t mechanical_flux_numeric =
      hash_mix(kFnvOffset, UINT64_C(0x6d656368666c786e));
  mechanical_flux_numeric = mix_candidate_flux_values(
      mechanical_flux_numeric, as_const(candidate_flux));

  PisoFixedMomentumFluxStageCertificate candidate;
  candidate.issuer_ = this;
  candidate.stage_lineage_ = authority.canonical_lineage_;
  candidate.velocity_lineage_ = velocity.canonical_lineage_;
  candidate.candidate_density_ =
      make_piso_field_revision_identity(candidate_density);
  candidate.candidate_density_view_ = candidate_density;
  candidate.candidate_flux_view_ = as_const(candidate_flux);
  candidate.face_flux_revision_ = candidate_flux.revision;
  candidate.face_flux_storage_ = candidate_flux.x.storage_identity;
  candidate.face_flux_revision_domain_ =
      candidate_flux.x.revision_domain;
  candidate.alpha_ = velocity.alpha_;
  candidate.nonphysical_flux_provenance_ =
      nonphysical_flux_provenance;
  candidate.pressure_outlet_provisional_provenance_ =
      pressure_outlet_provisional_provenance;
  candidate.ibm_interface_provenance_ = ibm_interface_provenance;
  candidate.ibm_geometry_fingerprint_ =
      impl.immersed_interface != nullptr
          ? impl.immersed_interface->fingerprint()
          : 0U;
  candidate.candidate_density_numeric_ =
      candidate_density_numeric == 0U ? 1U : candidate_density_numeric;
  candidate.mechanical_flux_numeric_ =
      mechanical_flux_numeric == 0U ? 1U : mechanical_flux_numeric;
  candidate.canonical_lineage_ = canonical == 0U ? 1U : canonical;
  candidate.scratch_binding_ = scratch == 0U ? 1U : scratch;
  candidate.scope_ = authority.scope_;
  candidate.corrector_ = authority.corrector_;
  Status issuance = candidate.valid()
                        ? Status{}
                        : Status{StatusCode::invalid_plan, kPisoCoupler};
  int issuance_lowest = -1;
  issuance = collective_status(impl.communicator, issuance, impl.rank,
                               impl.size, issuance_lowest);
  if (!issuance) return issuance;
  certificate = candidate;
  return {};
}

}  // namespace hundun
