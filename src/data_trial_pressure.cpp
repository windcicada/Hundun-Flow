// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kCoupledStateC1Stage;
using plan_detail::kProductBinding;
using plan_detail::make_pressure_energy_compiled_cell_views;
using plan_detail::make_pressure_face_views;

Status ProductDriver::Impl::Trial::revise_pressure_energy_workspaces() {
  Status revised = runtime_write_view(product.fields.pressure_energy_c_h,
                                      pressure_energy_c_h);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_c_h_row_scale,
        pressure_energy_c_h_row_scale);
  if (revised)
    revised = runtime_write_view(product.fields.pressure_energy_e_p,
                                 pressure_energy_e_p);
  if (revised)
    revised = runtime_write_view(product.fields.pressure_energy_e_h,
                                 pressure_energy_e_h);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_continuity_residual,
        pressure_energy_r_c);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_energy_residual,
        pressure_energy_r_e);
  if (revised)
    revised = runtime_write_view(product.fields.enthalpy_correction,
                                 enthalpy_correction);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_pressure,
        pressure_energy_candidate_pressure);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_pressure_correction,
        pressure_energy_candidate_pressure_correction);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy,
        pressure_energy_candidate_enthalpy);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_density,
        pressure_energy_candidate_density);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_temperature,
        pressure_energy_candidate_temperature);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_velocity,
        pressure_energy_candidate_velocity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_molecular_viscosity,
        pressure_energy_candidate_molecular_viscosity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_effective_viscosity,
        pressure_energy_candidate_effective_viscosity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_velocity_gradient,
        pressure_energy_candidate_velocity_gradient);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_compressibility,
        pressure_energy_candidate_compressibility);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy_compressibility,
        pressure_energy_candidate_enthalpy_compressibility);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_thermal_conductivity,
        pressure_energy_candidate_thermal_conductivity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_heat_capacity,
        pressure_energy_candidate_heat_capacity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy_diffusivity,
        pressure_energy_candidate_enthalpy_diffusivity);
  for (std::size_t species = 0U;
       species < product.fields.pressure_energy_candidate_species.size() &&
       revised;
       ++species)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_species[species],
        run.pressure_energy_candidate_species[species]);
  if (revised)
    revised = runtime_write_view(
        product.fields.schur_continuity_response,
        schur_continuity_response);
  if (revised)
    revised = runtime_write_view(
        product.fields.schur_eliminated_enthalpy,
        schur_eliminated_enthalpy);
  if (revised)
    revised = runtime_write_view(product.fields.schur_energy_response,
                                 schur_energy_response);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_delta_temperature,
        pressure_energy_delta_temperature);
  if (revised)
    revised = make_pressure_energy_compiled_cell_views(
        product.energy_compiled_enthalpy_cell_storage, cells,
        product.fields.pressure_energy_e_h, pressure_energy_e_h.revision,
        pressure_energy_compiled_enthalpy_local,
        pressure_energy_compiled_enthalpy_response);
  if (revised)
    pressure_energy_system = {
        pressure_energy_e_h, pressure_energy_r_c, pressure_energy_r_e,
        energy_assembly_x_coefficient, energy_assembly_y_coefficient,
        energy_assembly_z_coefficient};
  return revised;
}

Status ProductDriver::Impl::Trial::revise_pressure_energy_candidate_workspaces() {
  // A globalization sample is an independent numeric authority.  Revise
  // only its cold scratch and the reusable energy residual outputs; the
  // solved dp/dh direction and every live thermophysical workspace remain
  // untouched until a replay has passed the publication gate.
  Status revised = runtime_write_view(
      product.fields.pressure_energy_candidate_pressure,
      pressure_energy_candidate_pressure);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_pressure_correction,
        pressure_energy_candidate_pressure_correction);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy,
        pressure_energy_candidate_enthalpy);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_density,
        pressure_energy_candidate_density);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_temperature,
        pressure_energy_candidate_temperature);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_velocity,
        pressure_energy_candidate_velocity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_molecular_viscosity,
        pressure_energy_candidate_molecular_viscosity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_effective_viscosity,
        pressure_energy_candidate_effective_viscosity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_velocity_gradient,
        pressure_energy_candidate_velocity_gradient);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_compressibility,
        pressure_energy_candidate_compressibility);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy_compressibility,
        pressure_energy_candidate_enthalpy_compressibility);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_thermal_conductivity,
        pressure_energy_candidate_thermal_conductivity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_heat_capacity,
        pressure_energy_candidate_heat_capacity);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy_diffusivity,
        pressure_energy_candidate_enthalpy_diffusivity);
  for (std::size_t species = 0U;
       species < product.fields.pressure_energy_candidate_species.size() &&
       revised;
       ++species)
    revised = runtime_write_view(
        product.fields.pressure_energy_candidate_species[species],
        run.pressure_energy_candidate_species[species]);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_delta_temperature,
        pressure_energy_delta_temperature);
  if (revised)
    revised = runtime_write_view(product.fields.pressure_energy_e_h,
                                 pressure_energy_e_h);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_continuity_residual,
        pressure_energy_r_c);
  if (revised)
    revised = runtime_write_view(
        product.fields.pressure_energy_energy_residual,
        pressure_energy_r_e);
  if (revised)
    pressure_energy_system = {
        pressure_energy_e_h, pressure_energy_r_c, pressure_energy_r_e,
        energy_assembly_x_coefficient, energy_assembly_y_coefficient,
        energy_assembly_z_coefficient};
  return revised;
}

Status ProductDriver::Impl::Trial::revise_pressure_system_workspaces() {
  Status revised = runtime_write_view(product.fields.pressure_diagonal,
                                      pressure_diagonal);
  if (revised)
    revised = runtime_write_view(product.fields.pressure_rhs,
                                 pressure_rhs);
  if (revised)
    revised = runtime_write_view(product.fields.pressure_correction,
                                 pressure_correction);
  if (revised)
    pressure_system = {pressure_diagonal, pressure_rhs};
  return revised;
}

void ProductDriver::Impl::Trial::prepare_coupling() {
  Span<double> boundary_thermo_workspace;
  if (status && cold_method) {
    // CN never enters the pressure-energy candidate search below. Borrow its
    // compiled gradient storage while closing physical ghosts; the existing
    // owned-memory budget already includes this buffer.
    FieldView scratch;
    status = runtime_write_view(product.fields.pressure_energy_candidate_velocity_gradient,
                                scratch);
    detail::FieldStorageInterval interval;
    if (status && !detail::field_storage_interval(scratch, interval))
      status = {StatusCode::invalid_plan, kProductBinding};
    if (status)
      boundary_thermo_workspace = {reinterpret_cast<double*>(interval.begin),
          (interval.end - interval.begin) / sizeof(double)};
  }
  status = product.reductions.consensus(status);
  const std::size_t boundary_workspace_half = boundary_thermo_workspace.size / 2;
  boundary_close_workspace = {
      boundary_thermo_workspace.data, boundary_workspace_half};
  boundary_refresh_workspace = {
      boundary_thermo_workspace.data
          ? boundary_thermo_workspace.data + boundary_workspace_half : nullptr,
      boundary_thermo_workspace.size - boundary_workspace_half};
  cold_freeze_sgs = false;

  if (status)
    status = runtime_write_view(product.fields.pressure_diagonal,
                                pressure_diagonal);
  if (status)
    status = runtime_write_view(product.fields.pressure_rhs, pressure_rhs);
  if (status)
    status = runtime_write_view(product.fields.pressure_correction,
                                pressure_correction);
  if (status && !use_pressure_correction_warm_start)
    zero_field(pressure_correction);

  if (status)
    status = runtime_write_view(product.fields.pressure_energy_c_h,
                                pressure_energy_c_h);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_c_h_row_scale,
        pressure_energy_c_h_row_scale);
  if (status)
    status = runtime_write_view(product.fields.pressure_energy_e_p,
                                pressure_energy_e_p);
  if (status)
    status = runtime_write_view(product.fields.pressure_energy_e_h,
                                pressure_energy_e_h);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_continuity_residual,
        pressure_energy_r_c);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_energy_residual,
        pressure_energy_r_e);
  if (status)
    status = runtime_write_view(product.fields.enthalpy_correction,
                                enthalpy_correction);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_pressure,
        pressure_energy_candidate_pressure);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_pressure_correction,
        pressure_energy_candidate_pressure_correction);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy,
        pressure_energy_candidate_enthalpy);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_density,
        pressure_energy_candidate_density);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_temperature,
        pressure_energy_candidate_temperature);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_velocity,
        pressure_energy_candidate_velocity);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_molecular_viscosity,
        pressure_energy_candidate_molecular_viscosity);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_effective_viscosity,
        pressure_energy_candidate_effective_viscosity);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_velocity_gradient,
        pressure_energy_candidate_velocity_gradient);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_compressibility,
        pressure_energy_candidate_compressibility);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy_compressibility,
        pressure_energy_candidate_enthalpy_compressibility);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_thermal_conductivity,
        pressure_energy_candidate_thermal_conductivity);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_heat_capacity,
        pressure_energy_candidate_heat_capacity);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_candidate_enthalpy_diffusivity,
        pressure_energy_candidate_enthalpy_diffusivity);
  if (status)
    status = runtime_write_view(product.fields.schur_continuity_response,
                                schur_continuity_response);
  if (status)
    status = runtime_write_view(product.fields.schur_eliminated_enthalpy,
                                schur_eliminated_enthalpy);
  if (status)
    status = runtime_write_view(product.fields.schur_energy_response,
                                schur_energy_response);
  if (status)
    status = runtime_write_view(
        product.fields.pressure_energy_delta_temperature,
        pressure_energy_delta_temperature);
  if (status)
    status = make_pressure_energy_compiled_cell_views(
        product.energy_compiled_enthalpy_cell_storage, cells,
        product.fields.pressure_energy_e_h, pressure_energy_e_h.revision,
        pressure_energy_compiled_enthalpy_local,
        pressure_energy_compiled_enthalpy_response);

  if (status)
    status = make_pressure_face_views(
        product.energy_assembly_face_storage, cells,
        energy_assembly_x_coefficient, energy_assembly_y_coefficient,
        energy_assembly_z_coefficient);
  if (status)
    status = make_pressure_face_views(
        product.energy_frozen_enthalpy_face_storage, cells,
        energy_frozen_x_enthalpy, energy_frozen_y_enthalpy,
        energy_frozen_z_enthalpy);
  if (status)
    status = make_pressure_face_views(
        product.energy_directional_enthalpy_face_storage, cells,
        energy_directional_x_enthalpy, energy_directional_y_enthalpy,
        energy_directional_z_enthalpy);
  pressure_system = {pressure_diagonal,
                                                pressure_rhs};
  pressure_energy_system = {
      pressure_energy_e_h, pressure_energy_r_c, pressure_energy_r_e,
      energy_assembly_x_coefficient, energy_assembly_y_coefficient,
      energy_assembly_z_coefficient};
  pressure_energy_activity = product.topology.has_value()
          ? PressureEnergyCellActivity{
                {product.pressure_mg_cell_activity.data(),
                 product.pressure_mg_cell_activity.size()},
                product.pressure_mg_activity_fingerprint,
                product.pressure_mg_activity_collective}
          : PressureEnergyCellActivity{};
  pressure_energy_continuity_activity = product.topology.has_value()
          ? PressureContinuityActivityView{
                {product.pressure_mg_cell_activity.data(),
                 product.pressure_mg_cell_activity.size()},
                {product.pressure_mg_x_activity.data(),
                 product.pressure_mg_x_activity.size()},
                {product.pressure_mg_y_activity.data(),
                 product.pressure_mg_y_activity.size()},
                {product.pressure_mg_z_activity.data(),
                 product.pressure_mg_z_activity.size()},
                product.pressure_mg_activity_fingerprint,
                product.pressure_mg_activity_collective}
          : PressureContinuityActivityView{};

  if (status) {
    run.begin_timed_stage(40U);
    run.attempt_stage = 40U;
  }
  if (status && !cold_method) status = solve_epoch.begin(product.piso);
  if (status)
    status = refresh_coupled_state(
        kCoupledStateC1Stage,
        BoundaryThermophysicalGhostPhase::corrector_one, status);
}

}  // namespace hundun
