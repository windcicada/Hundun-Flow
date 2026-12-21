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
using energy_detail::cell_offset;
using energy_detail::compiled_enthalpy_local_binding;
using energy_detail::compiled_enthalpy_numeric_revision;
using energy_detail::enthalpy_binding_revision;
using energy_detail::enthalpy_collective_fingerprint;
using energy_detail::face_shape;
using energy_detail::for_each_cell;
using energy_detail::hash_mix;
using energy_detail::inlet_source_interface;
using energy_detail::kFnvOffset;
using energy_detail::kPressureEnergyDiagonalBinding;
using energy_detail::kPressureEnergyPressureFluxSchema;
using energy_detail::mix_local_face;
using energy_detail::nonzero_hash;
using energy_detail::overlaps;
using energy_detail::same_shape;
using energy_detail::select_face;
using energy_detail::valid_activity;
using energy_detail::valid_face_view;
using energy_detail::valid_identity;
using energy_detail::valid_pressure_flux_activity;
using energy_detail::valid_scalar_view;

namespace {

constexpr std::uint32_t kPressureEnergyEnthalpyBinding = 5790U;

bool valid_enthalpy_authority(
    const PressureEnergyEnthalpyAuthority& authority) noexcept {
  return detail::valid_bdf_coefficients(authority.bdf) &&
         authority.target_time != 0U && authority.geometry != 0U &&
         authority.numeric_boundary != 0U && authority.thermodynamics != 0U &&
         authority.transport != 0U && authority.equation_semantics != 0U &&
         authority.thermodynamics_semantics != 0U &&
         authority.transport_semantics != 0U;
}

bool inlet_source_activity_matches(
    const IbmEquationInterfacePlan& source,
    PressureContinuityActivityView activity) noexcept {
  const Span<const std::uint8_t> expected = source.cell_activity();
  if (expected.data == nullptr || activity.cells.data == nullptr ||
      expected.size != activity.cells.size) {
    return false;
  }
  return std::memcmp(expected.data, activity.cells.data,
                     expected.size * sizeof(std::uint8_t)) == 0;
}

std::size_t pressure_energy_face_count(Int3 cells,
                                       CartesianAxis axis) noexcept {
  const Int3 shape = face_shape(cells, axis);
  return static_cast<std::size_t>(shape.x) *
         static_cast<std::size_t>(shape.y) *
         static_cast<std::size_t>(shape.z);
}

std::size_t pressure_energy_branch_count(Int3 cells) noexcept {
  return pressure_energy_face_count(cells, CartesianAxis::x) +
         pressure_energy_face_count(cells, CartesianAxis::y) +
         pressure_energy_face_count(cells, CartesianAxis::z);
}

bool compiled_enthalpy_workspace_present(
    const PressureEnergyEnthalpyCompiledWorkspace& workspace) noexcept {
  return workspace.local_diagonal.base != nullptr ||
         workspace.response_stage.base != nullptr ||
         workspace.directional_branches.values.data != nullptr ||
         workspace.directional_branches.values.size != 0U ||
         workspace.thermal_conductance.x.base != nullptr ||
         workspace.thermal_conductance.y.base != nullptr ||
         workspace.thermal_conductance.z.base != nullptr;
}

bool valid_compiled_enthalpy_workspace(
    const PressureEnergyEnthalpyCompiledWorkspace& workspace,
    Int3 cells) noexcept {
  return valid_scalar_view(workspace.local_diagonal, cells) &&
         valid_scalar_view(workspace.response_stage, cells) &&
         workspace.directional_branches.values.data != nullptr &&
         workspace.directional_branches.values.size ==
             pressure_energy_branch_count(cells) &&
         valid_face_view(as_const(workspace.thermal_conductance.x),
                         CartesianAxis::x, cells) &&
         valid_face_view(as_const(workspace.thermal_conductance.y),
                         CartesianAxis::y, cells) &&
         valid_face_view(as_const(workspace.thermal_conductance.z),
                         CartesianAxis::z, cells);
}

}  // namespace

PlanFingerprint pressure_energy_fixed_face_enthalpy_local_binding(
    const PressureEnergyFixedFaceEnthalpy& bound_state) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kPressureEnergyPressureFluxSchema);
  hash = hash_mix(hash, bound_state.revision);
  hash = hash_mix(hash, bound_state.reconstruction);
  hash = mix_local_face(hash, bound_state.x);
  hash = mix_local_face(hash, bound_state.y);
  hash = mix_local_face(hash, bound_state.z);
  return nonzero_hash(hash);
}

Status PressureEnergyEnthalpyOperator::bind_diagonal(
    const PressureEnergyEnthalpyBinding& binding, FieldView workspace,
    PressureEnergyDiagonalOperator& out,
    PressureEnergyDiagonalCertificate& certificate) noexcept {
  certificate = {};
  const Int3 cells = binding.assembled_diagonal.interior;
  const PressureEnergyCellActivity activity{
      binding.activity.cells, binding.activity.local_fingerprint,
      binding.activity.collective_fingerprint};
  const ConstFieldView inputs[]{binding.assembled_diagonal,
                                binding.target_enthalpy,
                                binding.density_enthalpy_derivative};
  if (binding.kernels == nullptr || binding.kernels->fingerprint() == 0U ||
      !same_shape(binding.kernels->cells(), cells) ||
      !detail::valid_bdf_coefficients(binding.authority.bdf) ||
      !valid_activity(activity, cells) || !valid_identity(binding.identity) ||
      !valid_scalar_view(workspace, cells))
    return {StatusCode::invalid_plan, kPressureEnergyDiagonalBinding};
  for (ConstFieldView input : inputs)
    if (!valid_scalar_view(input, cells) || overlaps(input, as_const(workspace)))
      return {StatusCode::invalid_plan, kPressureEnergyDiagonalBinding};
  if (binding.conservative_total_energy &&
      (!detail::valid_cell_view(binding.boundary_velocity, cells, 0U, 3U, 0U) ||
       overlaps(binding.boundary_velocity, as_const(workspace))))
    return {StatusCode::invalid_plan, kPressureEnergyDiagonalBinding};
  bool finite = true;
  for_each_cell(cells, [&](Int3 cell) {
    if (!active_cell(activity, cells, cell)) {
      workspace.unchecked(cell, 0U) = 1.0;
      return;
    }
    const double diagonal = binding.assembled_diagonal.unchecked(cell, 0U);
    const double h = binding.target_enthalpy.unchecked(cell, 0U) +
        (binding.conservative_total_energy
             ? detail::kinetic_energy(binding.boundary_velocity, cell) : 0.0);
    const double rho_h = binding.density_enthalpy_derivative.unchecked(cell, 0U);
    const double volume = detail::cell_volume(*binding.kernels, cell);
    // Hold the spatial couplings fixed and retain the temporal EOS response.
    // The ordinary enthalpy diagonal already contains a0*V*rho and its
    // diffusion proxy. Unlike the spatial operator, retain that proxy here.
    const double corrected = diagonal + binding.authority.bdf.a0 * volume * h * rho_h;
    finite = finite && std::isfinite(diagonal) && diagonal > 0.0 &&
        std::isfinite(h) && std::isfinite(rho_h) && rho_h < 0.0 &&
        std::isfinite(volume) && volume > 0.0 && std::isfinite(corrected);
    workspace.unchecked(cell, 0U) = corrected;
  });
  if (!finite)
    return {StatusCode::rejected_step, kPressureEnergyDiagonalBinding};
  return PressureEnergyDiagonalOperator::bind(
      {as_const(workspace), activity, binding.identity, 1.0},
      out, certificate);
}

bool PressureEnergyEnthalpyCertificate::valid() const noexcept {
  return linear.identity.symbolic != 0U && linear.identity.numeric != 0U &&
         linear.identity.hierarchy != 0U && linear.identity.workspace != 0U &&
         linear.identity.fingerprint != 0U &&
         linear.collective_fingerprint != 0U && linear.local_shape.x > 0 &&
         linear.local_shape.y > 0 && linear.local_shape.z > 0 &&
         linear.operator_class == LinearOperatorClass::nonsymmetric &&
         binding_revision != 0U && authority.target_time != 0U &&
         authority.geometry != 0U && authority.numeric_boundary != 0U &&
         authority.thermodynamics != 0U && authority.transport != 0U &&
         authority.equation_semantics != 0U &&
         authority.thermodynamics_semantics != 0U &&
         authority.transport_semantics != 0U && assembled_diagonal != 0U &&
         target_enthalpy != 0U && density_enthalpy_derivative != 0U &&
         heat_capacity != 0U && thermal_conductivity != 0U &&
         enthalpy_diffusivity != 0U && target_flux != 0U &&
         fixed_face_enthalpy != 0U && fixed_reconstruction != 0U &&
         fixed_local_binding != 0U && directional_reconstruction != 0U &&
         directional_branch_authority != 0U && kernels != 0U &&
         geometry_fingerprint != 0U && boundary_semantics != 0U &&
         boundary_rank_local_layout != 0U && halo_stage != 0U &&
         enthalpy_variation_field != 0U && temperature_variation_field != 0U &&
         enthalpy_variation_field != temperature_variation_field &&
         delta_temperature_revision != 0U && delta_temperature_storage != 0U &&
         delta_temperature_revision_domain != 0U &&
         directional_enthalpy_storage != 0U &&
         directional_enthalpy_revision_domain != 0U && halo_instance != 0U &&
         active_cells + inactive_cells ==
             static_cast<std::size_t>(linear.local_shape.x) *
                 static_cast<std::size_t>(linear.local_shape.y) *
                 static_cast<std::size_t>(linear.local_shape.z) &&
         ((activity_local_fingerprint == 0U) ==
          (activity_collective_fingerprint == 0U)) &&
         ((inlet_sources == 0U) == !fixed_inlet_source_variation) &&
         ((linearization_policy ==
               ConvectionJacobianLinearizationPolicy::classical_active_branch &&
           generalized_face_count == 0U) ||
          linearization_policy == ConvectionJacobianLinearizationPolicy::
                                      semismooth_generalized_zero_slope) &&
         detail::valid_bdf_coefficients(authority.bdf) &&
         exact_cartesian_spatial_response &&
         exact_temperature_space_conduction && !ibm_spatial_derivative &&
         inactive_rows_identity && inactive_interfaces_zero &&
         allocation_free_apply &&
         (compiled_factored_apply
              ? compiled_numeric_revision != 0U &&
                    compiled_local_binding != 0U
              : compiled_numeric_revision == 0U &&
                    compiled_local_binding == 0U);
}

Status PressureEnergyEnthalpyOperator::bind(
    const PressureEnergyEnthalpyBinding& binding,
    PressureEnergyEnthalpyOperator& out,
    PressureEnergyEnthalpyCertificate& certificate) noexcept {
  certificate = {};
  const Int3 cells = binding.patch.cells;
  std::array<HaloFieldSpec, 2U> halo_fields{{
      {binding.services.enthalpy_variation_field, 2U, 1U},
      {binding.services.temperature_variation_field, 1U, 1U},
  }};
  if (halo_fields[1U].field < halo_fields[0U].field) {
    std::swap(halo_fields[0U], halo_fields[1U]);
  }
  const bool valid_scheme = static_cast<std::uint8_t>(binding.convection) <=
                            static_cast<std::uint8_t>(ConvectionScheme::tvd2);
  const bool valid_policy =
      binding.linearization_policy ==
          ConvectionJacobianLinearizationPolicy::classical_active_branch ||
      binding.linearization_policy == ConvectionJacobianLinearizationPolicy::
                                          semismooth_generalized_zero_slope;
  const bool pointers_valid =
      binding.geometry != nullptr && binding.kernels != nullptr &&
      binding.boundary != nullptr && binding.services.halo != nullptr;
  const bool geometry_valid =
      pointers_valid && cells.x >= 2 && cells.y >= 2 && cells.z >= 2 &&
      binding.geometry->fingerprint() != 0U &&
      binding.geometry->topology_revision() == binding.authority.geometry &&
      same_shape(binding.kernels->cells(), cells) &&
      same_shape(binding.boundary->local_cells(), cells) &&
      binding.kernels->fingerprint() != 0U;
  const bool boundary_valid =
      pointers_valid && binding.boundary->revision() != 0U &&
      binding.boundary->semantic_fingerprint() != 0U &&
      binding.boundary->local_layout_fingerprint() != 0U &&
      binding.authority.numeric_boundary == binding.boundary->revision() &&
      binding.convection_context.closure == binding.authority.numeric_boundary;
  const bool semantics_valid =
      valid_scheme && valid_policy && valid_identity(binding.identity) &&
      valid_enthalpy_authority(binding.authority) &&
      binding.convection_context.collective_semantics ==
          binding.authority.equation_semantics;
  const bool services_valid =
      pointers_valid && binding.services.communicator != MPI_COMM_NULL &&
      binding.services.halo->ready() && binding.services.halo_stage != 0U &&
      binding.services.enthalpy_variation_field != 0U &&
      binding.services.temperature_variation_field != 0U &&
      binding.services.enthalpy_variation_field !=
          binding.services.temperature_variation_field;
  const bool halo_valid =
      pointers_valid && services_valid && boundary_valid &&
      static_cast<bool>(binding.services.halo->validate_contract(
          binding.services.communicator, binding.patch,
          {halo_fields.data(), halo_fields.size()},
          binding.boundary->halo_topology()));
  const bool cell_views_valid =
      pointers_valid &&
      (binding.boundary_velocity.base == nullptr ||
       (detail::valid_cell_view(binding.boundary_velocity, cells, 0U, 3U, 1U) &&
        binding.boundary_velocity.field == binding.boundary->velocity_field())) &&
      (!binding.conservative_total_energy ||
       binding.boundary_velocity.base != nullptr) &&
      valid_scalar_view(binding.assembled_diagonal, cells) &&
      detail::valid_cell_view(binding.target_enthalpy, cells, 0U, 1U, 2U) &&
      binding.target_enthalpy.field == binding.boundary->enthalpy_field() &&
      valid_scalar_view(binding.density_enthalpy_derivative, cells) &&
      detail::valid_cell_view(binding.heat_capacity, cells, 0U, 1U, 1U) &&
      detail::valid_cell_view(binding.thermal_conductivity, cells, 0U, 1U,
                              1U) &&
      detail::valid_cell_view(binding.enthalpy_diffusivity, cells, 0U, 1U,
                              1U) &&
      detail::valid_cell_view(as_const(binding.workspace.delta_temperature),
                              cells, 0U, 1U, 1U) &&
      binding.workspace.delta_temperature.field ==
          binding.services.temperature_variation_field;
  const bool face_views_valid =
      detail::valid_flux_view(binding.target_flux, cells,
                              binding.target_flux.revision) &&
      !binding.target_flux.certificate.valid() &&
      binding.fixed_face_enthalpy.valid() &&
      valid_face_view(binding.fixed_face_enthalpy.x, CartesianAxis::x,
                      cells) &&
      valid_face_view(binding.fixed_face_enthalpy.y, CartesianAxis::y,
                      cells) &&
      valid_face_view(binding.fixed_face_enthalpy.z, CartesianAxis::z,
                      cells) &&
      valid_face_view(as_const(binding.workspace.directional_enthalpy.x),
                      CartesianAxis::x, cells) &&
      valid_face_view(as_const(binding.workspace.directional_enthalpy.y),
                      CartesianAxis::y, cells) &&
      valid_face_view(as_const(binding.workspace.directional_enthalpy.z),
                      CartesianAxis::z, cells) &&
      valid_pressure_flux_activity(binding.activity, cells);
  const bool compiled_present =
      compiled_enthalpy_workspace_present(binding.workspace.compiled);
  const bool compiled_views_valid =
      !compiled_present ||
      ((binding.convection == ConvectionScheme::limited_central2 ||
        binding.convection == ConvectionScheme::tvd2) &&
       valid_compiled_enthalpy_workspace(binding.workspace.compiled, cells));
  const IbmEquationInterfacePlan* inlet_sources =
      inlet_source_interface(binding);
  const bool immersed_binding_valid =
      binding.immersed_interface == nullptr ||
      (binding.immersed_interface->fingerprint() != 0U &&
       inlet_source_activity_matches(*binding.immersed_interface,
                                      binding.activity));
  if (!pointers_valid || !geometry_valid || !boundary_valid ||
      !semantics_valid || !services_valid || !halo_valid || !cell_views_valid ||
      !face_views_valid || !compiled_views_valid ||
      !immersed_binding_valid) {
    return {StatusCode::invalid_plan, kPressureEnergyEnthalpyBinding};
  }
  if (inlet_sources != nullptr) {
    const Status source_flux =
        inlet_sources->validate_interface_flux(binding.target_flux);
    if (!source_flux) return source_flux;
    const Status source_enthalpy =
        inlet_sources->validate_fixed_source_face_values(
            {IbmInterfaceInletFieldKind::enthalpy, 0U},
            binding.fixed_face_enthalpy);
    if (!source_enthalpy) return source_enthalpy;
  }

  const ConstFieldView cell_views[]{
      binding.boundary_velocity,
      binding.assembled_diagonal,
      binding.target_enthalpy,
      binding.density_enthalpy_derivative,
      binding.heat_capacity,
      binding.thermal_conductivity,
      binding.enthalpy_diffusivity,
      as_const(binding.workspace.delta_temperature)};
  const ConstFaceFieldView face_views[]{
      binding.target_flux.x,
      binding.target_flux.y,
      binding.target_flux.z,
      binding.fixed_face_enthalpy.x,
      binding.fixed_face_enthalpy.y,
      binding.fixed_face_enthalpy.z,
      as_const(binding.workspace.directional_enthalpy.x),
      as_const(binding.workspace.directional_enthalpy.y),
      as_const(binding.workspace.directional_enthalpy.z)};
  bool aliases = false;
  for (std::size_t left = 0U; left < std::size(cell_views); ++left) {
    if (cell_views[left].base == nullptr) continue; // Optional branch velocity.
    for (std::size_t right = left + 1U; right < std::size(cell_views);
         ++right) {
      if (cell_views[right].base != nullptr)
        aliases = aliases || overlaps(cell_views[left], cell_views[right]);
    }
    for (ConstFaceFieldView face : face_views) {
      aliases =
          aliases || detail::cell_face_views_overlap(cell_views[left], face);
    }
  }
  for (std::size_t left = 0U; left < std::size(face_views); ++left) {
    for (std::size_t right = left + 1U; right < std::size(face_views);
         ++right) {
      aliases = aliases ||
                detail::face_views_overlap(face_views[left], face_views[right]);
    }
  }
  if (compiled_present) {
    const ConstFieldView compiled_cells[]{
        as_const(binding.workspace.compiled.local_diagonal),
        as_const(binding.workspace.compiled.response_stage)};
    const ConstFaceFieldView compiled_faces[]{
        as_const(binding.workspace.compiled.thermal_conductance.x),
        as_const(binding.workspace.compiled.thermal_conductance.y),
        as_const(binding.workspace.compiled.thermal_conductance.z)};
    for (ConstFieldView compiled_cell : compiled_cells) {
      for (ConstFieldView cell : cell_views)
        if (cell.base != nullptr)
          aliases = aliases || overlaps(compiled_cell, cell);
      for (ConstFaceFieldView face : face_views)
        aliases = aliases ||
                  detail::cell_face_views_overlap(compiled_cell, face);
      for (ConstFaceFieldView face : compiled_faces)
        aliases = aliases ||
                  detail::cell_face_views_overlap(compiled_cell, face);
    }
    aliases = aliases || overlaps(compiled_cells[0U], compiled_cells[1U]);
    for (std::size_t left = 0U; left < std::size(compiled_faces); ++left) {
      for (ConstFieldView cell : cell_views)
        if (cell.base != nullptr)
          aliases = aliases ||
                    detail::cell_face_views_overlap(cell, compiled_faces[left]);
      for (std::size_t right = left + 1U;
           right < std::size(compiled_faces); ++right) {
        aliases = aliases || detail::face_views_overlap(compiled_faces[left],
                                                        compiled_faces[right]);
      }
      for (ConstFaceFieldView face : face_views)
        aliases = aliases ||
                  detail::face_views_overlap(compiled_faces[left], face);
    }
  }
  if (aliases) {
    return {StatusCode::invalid_plan, kPressureEnergyEnthalpyBinding};
  }

  std::size_t active_cells = 0U;
  bool admissible = true;
  for_each_cell(cells, [&](Int3 cell) {
    if (binding.activity.cells.size != 0U &&
        binding.activity.cells.data[cell_offset(cells, cell)] == 0U) {
      return;
    }
    ++active_cells;
    const double diagonal = binding.assembled_diagonal.unchecked(cell, 0U);
    const double enthalpy = binding.target_enthalpy.unchecked(cell, 0U) +
        (binding.conservative_total_energy
             ? detail::kinetic_energy(binding.boundary_velocity, cell) : 0.0);
    const double rho_h =
        binding.density_enthalpy_derivative.unchecked(cell, 0U);
    const double cp = binding.heat_capacity.unchecked(cell, 0U);
    const double volume = detail::cell_volume(*binding.kernels, cell);
    const double proxy_diagonal = binding.immersed_interface != nullptr
        ? detail::IbmScalarTransport::diffusion_diagonal(*binding.immersed_interface, binding.enthalpy_diffusivity, cell)
        : detail::diffusion_diagonal(*binding.kernels, binding.enthalpy_diffusivity, cell);
    const double local = diagonal - proxy_diagonal +
                         binding.authority.bdf.a0 * volume * enthalpy * rho_h;
    if (!std::isfinite(diagonal) || !(diagonal > 0.0) ||
        !std::isfinite(enthalpy) || !std::isfinite(rho_h) || !(rho_h < 0.0) ||
        !std::isfinite(cp) || !(cp > 0.0) || !std::isfinite(volume) ||
        !(volume > 0.0) || !std::isfinite(proxy_diagonal) ||
        proxy_diagonal < 0.0 || !std::isfinite(local)) {
      admissible = false;
    }
  });
  for (CartesianAxis axis :
       {CartesianAxis::x, CartesianAxis::y, CartesianAxis::z}) {
    ConstFaceFieldView selected_flux =
        select_face(binding.target_flux.x, binding.target_flux.y,
                    binding.target_flux.z, axis);
    for (std::int32_t z = 0; z < selected_flux.extents.z; ++z) {
      for (std::int32_t y = 0; y < selected_flux.extents.y; ++y) {
        for (std::int32_t x = 0; x < selected_flux.extents.x; ++x) {
          const Int3 face{x, y, z};
          if (!std::isfinite(selected_flux.unchecked(face))) {
            admissible = false;
          }
          const double conductivity = detail::positive_transmissibility(
              *binding.kernels,
              binding.unity_lewis_total_enthalpy ? binding.enthalpy_diffusivity
                                                 : binding.thermal_conductivity,
              axis, face);
          const double proxy = detail::positive_transmissibility(
              *binding.kernels, binding.enthalpy_diffusivity, axis, face);
          if (!std::isfinite(conductivity) || !(conductivity > 0.0) ||
              !std::isfinite(proxy) || !(proxy > 0.0)) {
            admissible = false;
          }
        }
      }
    }
  }
  if (!admissible) {
    return {StatusCode::rejected_step, kPressureEnergyEnthalpyBinding};
  }

  ConvectionJacobianFaceDirectionalDerivative directional;
  Status directional_status =
      differentiate_fixed_cartesian_target_convection_faces(
          *binding.kernels, binding.convection, binding.target_flux,
          binding.target_enthalpy, 0U, binding.convection_context,
          binding.linearization_policy, binding.fixed_face_enthalpy,
          binding.target_enthalpy, 0U, binding.workspace.directional_enthalpy,
          directional);
  if (!directional_status)
    return directional_status;
  if (!directional.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergyEnthalpyBinding};
  }

  ConvectionJacobianBranchPlan compiled_branches;
  if (compiled_present) {
    const Status compiled_status = compile_fixed_limited_convection_branches(
        *binding.kernels, binding.convection, binding.target_flux,
        binding.target_enthalpy, 0U,
        binding.convection_context, binding.linearization_policy,
        binding.fixed_face_enthalpy,
        binding.workspace.compiled.directional_branches, compiled_branches);
    if (!compiled_status) return compiled_status;
    if (!compiled_branches.valid() ||
        compiled_branches.reconstruction != directional.reconstruction ||
        compiled_branches.branch_authority != directional.branch_authority ||
        compiled_branches.generalized_face_count !=
            directional.generalized_face_count ||
        compiled_branches.policy != directional.policy) {
      return {StatusCode::invalid_plan, kPressureEnergyEnthalpyBinding};
    }
    for_each_cell(cells, [&](Int3 cell) {
      double local = 1.0;
      if (binding.activity.cells.size == 0U ||
          binding.activity.cells.data[cell_offset(cells, cell)] != 0U) {
        const double diagonal =
            binding.assembled_diagonal.unchecked(cell, 0U);
        const double enthalpy = binding.target_enthalpy.unchecked(cell, 0U) +
            (binding.conservative_total_energy
                 ? detail::kinetic_energy(binding.boundary_velocity, cell) : 0.0);
        const double rho_h =
            binding.density_enthalpy_derivative.unchecked(cell, 0U);
        const double volume = detail::cell_volume(*binding.kernels, cell);
        const double proxy_diagonal = binding.immersed_interface != nullptr
            ? detail::IbmScalarTransport::diffusion_diagonal(*binding.immersed_interface, binding.enthalpy_diffusivity, cell)
            : detail::diffusion_diagonal(*binding.kernels, binding.enthalpy_diffusivity, cell);
        local = diagonal - proxy_diagonal +
                binding.authority.bdf.a0 * volume * enthalpy * rho_h;
      }
      binding.workspace.compiled.local_diagonal.unchecked(cell, 0U) = local;
      binding.workspace.compiled.response_stage.unchecked(cell, 0U) = 0.0;
    });
    for (CartesianAxis axis :
         {CartesianAxis::x, CartesianAxis::y, CartesianAxis::z}) {
      FaceFieldView output =
          axis == CartesianAxis::x
              ? binding.workspace.compiled.thermal_conductance.x
              : (axis == CartesianAxis::y
                     ? binding.workspace.compiled.thermal_conductance.y
                     : binding.workspace.compiled.thermal_conductance.z);
      for (std::int32_t z = 0; z < output.extents.z; ++z) {
        for (std::int32_t y = 0; y < output.extents.y; ++y) {
          for (std::int32_t x = 0; x < output.extents.x; ++x) {
            const Int3 face{x, y, z};
            output.unchecked(face) = detail::positive_transmissibility(
                *binding.kernels,
                binding.unity_lewis_total_enthalpy
                    ? binding.enthalpy_diffusivity
                    : binding.thermal_conductivity,
                axis, face);
          }
        }
      }
    }
  }

  PressureEnergyEnthalpyOperator candidate;
  candidate.geometry_ = binding.geometry;
  candidate.kernels_ = binding.kernels;
  candidate.boundary_ = binding.boundary;
  candidate.immersed_interface_ = binding.immersed_interface;
  candidate.patch_ = binding.patch;
  candidate.convection_ = binding.convection;
  candidate.services_ = binding.services;
  candidate.assembled_diagonal_ = binding.assembled_diagonal;
  candidate.target_enthalpy_ = binding.target_enthalpy;
  candidate.boundary_velocity_ = binding.boundary_velocity;
  candidate.density_enthalpy_derivative_ = binding.density_enthalpy_derivative;
  candidate.unity_lewis_total_enthalpy_ = binding.unity_lewis_total_enthalpy;
  candidate.heat_capacity_ = binding.heat_capacity;
  candidate.thermal_conductivity_ = binding.thermal_conductivity;
  candidate.enthalpy_diffusivity_ = binding.enthalpy_diffusivity;
  candidate.target_flux_ = binding.target_flux;
  candidate.convection_context_ = binding.convection_context;
  candidate.fixed_face_enthalpy_ = binding.fixed_face_enthalpy;
  candidate.workspace_ = binding.workspace;
  if (compiled_present) {
    candidate.compiled_directional_branches_ = compiled_branches;
    candidate.compiled_local_diagonal_ =
        as_const(binding.workspace.compiled.local_diagonal);
    candidate.thermal_conductance_x_ =
        as_const(binding.workspace.compiled.thermal_conductance.x);
    candidate.thermal_conductance_y_ =
        as_const(binding.workspace.compiled.thermal_conductance.y);
    candidate.thermal_conductance_z_ =
        as_const(binding.workspace.compiled.thermal_conductance.z);
    candidate.response_stage_ = binding.workspace.compiled.response_stage;
  }
  candidate.activity_ = binding.activity;
  candidate.certificate_.linear = {binding.identity,
                                   enthalpy_collective_fingerprint(binding),
                                   cells, LinearOperatorClass::nonsymmetric};
  candidate.certificate_.binding_revision =
      enthalpy_binding_revision(binding, directional.branch_authority);
  candidate.certificate_.authority = binding.authority;
  candidate.certificate_.assembled_diagonal =
      binding.assembled_diagonal.revision;
  candidate.certificate_.target_enthalpy = binding.target_enthalpy.revision;
  candidate.certificate_.density_enthalpy_derivative =
      binding.density_enthalpy_derivative.revision;
  candidate.certificate_.heat_capacity = binding.heat_capacity.revision;
  candidate.certificate_.thermal_conductivity =
      binding.thermal_conductivity.revision;
  candidate.certificate_.enthalpy_diffusivity =
      binding.enthalpy_diffusivity.revision;
  candidate.certificate_.target_flux = binding.target_flux.revision;
  candidate.certificate_.fixed_face_enthalpy =
      binding.fixed_face_enthalpy.revision;
  candidate.certificate_.fixed_reconstruction =
      binding.fixed_face_enthalpy.reconstruction;
  candidate.certificate_.fixed_local_binding =
      binding.fixed_face_enthalpy.local_binding;
  candidate.certificate_.directional_reconstruction =
      directional.reconstruction;
  candidate.certificate_.directional_branch_authority =
      directional.branch_authority;
  candidate.certificate_.geometry_fingerprint = binding.geometry->fingerprint();
  candidate.certificate_.kernels = binding.kernels->fingerprint();
  candidate.certificate_.boundary_semantics =
      binding.boundary->semantic_fingerprint();
  candidate.certificate_.boundary_rank_local_layout =
      binding.boundary->local_layout_fingerprint();
  candidate.certificate_.halo_stage = binding.services.halo_stage;
  candidate.certificate_.enthalpy_variation_field =
      binding.services.enthalpy_variation_field;
  candidate.certificate_.temperature_variation_field =
      binding.services.temperature_variation_field;
  candidate.certificate_.delta_temperature_revision =
      binding.workspace.delta_temperature.revision;
  candidate.certificate_.delta_temperature_storage =
      binding.workspace.delta_temperature.storage_identity;
  candidate.certificate_.delta_temperature_revision_domain =
      binding.workspace.delta_temperature.revision_domain;
  candidate.certificate_.directional_enthalpy_storage =
      binding.workspace.directional_enthalpy.x.storage_identity;
  candidate.certificate_.directional_enthalpy_revision_domain =
      binding.workspace.directional_enthalpy.x.revision_domain;
  candidate.certificate_.halo_instance =
      binding.services.halo->instance_identity();
  candidate.certificate_.activity_local_fingerprint =
      binding.activity.local_fingerprint;
  candidate.certificate_.activity_collective_fingerprint =
      binding.activity.collective_fingerprint;
  candidate.certificate_.inlet_sources =
      inlet_sources == nullptr ? 0U : inlet_sources->fingerprint();
  candidate.certificate_.active_cells = active_cells;
  candidate.certificate_.inactive_cells = cell_count(cells) - active_cells;
  candidate.certificate_.generalized_face_count =
      directional.generalized_face_count;
  candidate.certificate_.linearization_policy = binding.linearization_policy;
  candidate.certificate_.exact_cartesian_spatial_response = true;
  candidate.certificate_.exact_temperature_space_conduction = true;
  candidate.certificate_.ibm_spatial_derivative = false;
  candidate.certificate_.fixed_inlet_source_variation =
      inlet_sources != nullptr;
  candidate.certificate_.inactive_rows_identity = true;
  candidate.certificate_.inactive_interfaces_zero = true;
  candidate.certificate_.allocation_free_apply = true;
  candidate.certificate_.compiled_factored_apply = compiled_present;
  candidate.certificate_.conservative_total_energy =
      binding.conservative_total_energy;
  if (compiled_present) {
    candidate.certificate_.compiled_local_binding =
        compiled_enthalpy_local_binding(binding, compiled_branches);
    candidate.certificate_.compiled_numeric_revision =
        compiled_enthalpy_numeric_revision(binding, compiled_branches);
  }
  if (!candidate.certificate_.valid()) {
    return {StatusCode::invalid_plan, kPressureEnergyEnthalpyBinding};
  }
  out = std::move(candidate);
  certificate = out.certificate_;
  return {};
}

}  // namespace hundun
