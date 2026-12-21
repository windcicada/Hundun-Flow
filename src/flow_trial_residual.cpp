// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::kFnvOffset;
using plan_detail::kProductPressureEnergy;

Status ProductDriver::Impl::Trial::assemble_pressure_energy_residual_from_flux(ConstFaceFluxView target_flux, EquationAssemblyScope scope) {
  Status assembled;
  if (assembled) {
    assembled = history(product.fields.rho, equation_state.density);
    if (assembled)
      assembled = history(product.fields.velocity,
                          equation_state.velocity);
    if (assembled)
      assembled = history(product.fields.pressure,
                          equation_state.pressure_perturbation);
    if (assembled)
      assembled = history(product.fields.enthalpy,
                          equation_state.enthalpy);
    if (assembled)
      assembled = history(product.fields.temperature,
                          equation_state.temperature);
    equation_state.pressure_reference = attempt_pressure_reference;
    equation_state.accepted_pressure_reference = run.pressure_reference;
    equation_state.previous_pressure_reference =
        run.previous_pressure_reference;
    equation_state.independent_species = {
        run.species_history.data(), run.species_history.size()};
    equation_state.passive_scalars = {
        run.passive_history.data(), run.passive_history.size()};
    material.molecular_viscosity = as_const(molecular_viscosity);
    material.effective_viscosity = as_const(effective_viscosity);
    material.thermal_conductivity = as_const(conductivity);
    material.heat_capacity = as_const(heat_capacity);
    material.enthalpy_diffusivity = as_const(enthalpy_diffusivity);
    material.pressure_compressibility = as_const(compressibility);
    assembly.scope = scope;
    assembly.face_flux = target_flux.revision;
    assembly.face_flux_authority =
        scope == EquationAssemblyScope::final_conservative
            ? target_flux.certificate.authority()
            : 0U;
    assembly.face_flux_storage =
        scope == EquationAssemblyScope::final_conservative
            ? target_flux.certificate.storage()
            : 0U;
    assembly.face_flux_revision_domain =
        scope == EquationAssemblyScope::final_conservative
            ? target_flux.certificate.revision_domain()
            : 0U;
    assembly.mass_flux = target_flux;
    assembly.provisional_mass_flux = false;
  }
  EquationAssemblyCertificate energy_certificate;
  auto enthalpy_assembly = assembly;
  select_enthalpy_sources(enthalpy_assembly);
  if (assembled && scope == EquationAssemblyScope::target_coupled &&
      enthalpy_contributions.size == 0U) {
    // Schur consumes A_h's diagonal; its spatial operator prepares its
    // own face coefficients. Retain that diagonal while evaluating the
    // expensive pressure/viscous terms once in attempt-local scratch.
    assembled = assemble_target_coupled_enthalpy_residual(
        product.equations.enthalpy(), equation_state, material,
        as_const(velocity_gradient), enthalpy_assembly,
        pressure_energy_r_e,
        {pressure_energy_e_h, pressure_energy_r_c, pressure_energy_e_p,
         true},
        energy_certificate);
  } else if (assembled)
    assembled = assemble_enthalpy(
        product.equations.enthalpy(), equation_state, material,
        as_const(velocity_gradient), enthalpy_contributions,
        enthalpy_assembly, pressure_energy_system, energy_certificate);
  if (assembled && product.ibm_equations.has_value()) {
    zero_field(pressure_energy_e_p);
    if (!product.equations.enthalpy().conservative_total_energy())
      assembled = product.ibm_equations->correct_pressure_work(
          as_const(trial_pressure), as_const(trial_velocity),
          pressure_energy_e_p);
    for (std::int32_t z = 0; z < cells.z && assembled; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          pressure_energy_r_e.unchecked(cell, 0U) -=
              detail::cell_volume(product.equations.kernels(), cell) *
              pressure_energy_e_p.unchecked(cell, 0U);
        }
    if (assembled) {
      zero_field(pressure_energy_e_p);
      assembled = product.ibm_equations->correct_zero_normal_diffusion(
          product.unity_lewis_enthalpy ? as_const(trial_enthalpy)
                                : as_const(trial_temperature),
          product.unity_lewis_enthalpy ? as_const(enthalpy_diffusivity)
                                : as_const(conductivity),
          pressure_energy_e_p);
    }
    for (std::int32_t z = 0; z < cells.z && assembled; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          pressure_energy_r_e.unchecked(cell, 0U) -=
              detail::cell_volume(product.equations.kernels(), cell) *
              pressure_energy_e_p.unchecked(cell, 0U);
        }
  }
  if (assembled && product.topology.has_value()) {
    const Span<const std::uint8_t> active =
        product.topology->region();
    std::size_t offset = 0U;
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x, ++offset)
          if (active.data[offset] == 0U)
            pressure_energy_r_e.unchecked({x, y, z}, 0U) = 0.0;
  }
  return product.reductions.consensus(assembled);
}

Status ProductDriver::Impl::Trial::inspect_pressure_energy_target_flux(const PisoIntermediateCertificate& intermediate) {
  ConstFaceFluxView target_flux;
  Status inspected = product.coupler.inspect_intermediate_flux(
      intermediate, target_flux);
  inspected = product.reductions.consensus(inspected);
  if (inspected) pressure_energy_target_flux = target_flux;
  return inspected;
}

Status ProductDriver::Impl::Trial::assemble_pressure_energy_residual(const PisoIntermediateCertificate& intermediate) {
  Status inspected = inspect_pressure_energy_target_flux(intermediate);
  if (inspected)
    inspected = assemble_pressure_energy_residual_from_flux(
        pressure_energy_target_flux,
        EquationAssemblyScope::target_coupled);
  ConvectionJacobianFaceField bound_state;
  if (inspected) {
    const auto scheme = product.equations.thermophysical_predictor()
                            .enthalpy_convection();
    const ConvectionJacobianContext context{
        product.equations.semantic_fingerprint(),
        product.boundary.revision()};
    const ConvectionJacobianFaceOutput output{
        energy_fixed_x_enthalpy, energy_fixed_y_enthalpy,
        energy_fixed_z_enthalpy};
    if (product.ibm_equations.has_value() &&
        product.ibm_equations->has_inlet_sources())
      inspected = product.ibm_equations->capture_source_convection_faces(
          {IbmInterfaceInletFieldKind::enthalpy, 0U}, scheme,
          pressure_energy_target_flux, as_const(trial_enthalpy), 0U,
          context, output, bound_state);
    else
      inspected = capture_cartesian_target_convection_faces(
          product.equations.kernels(), scheme,
          pressure_energy_target_flux, as_const(trial_enthalpy), 0U,
          context, output, bound_state);
  }
  inspected = product.reductions.consensus(inspected);
  if (inspected) {
    pressure_energy_fixed_enthalpy = bound_state;
  }
  return inspected;
}

Status ProductDriver::Impl::Trial::solve_coupling_species(ConstFaceFluxView flux, bool final_flux) {
  // Provisional flux is admitted only for an uncommitted composition guess.
  // Its caller must reject that coupling iterate; final acceptance uses the
  // independently certified final-flux species equation below.
  halo_count = 0U;
  append_scalar_halo_views(product.fields, run.species_trial, run.passive_trial,
                           run.halo_views, halo_count);
  FieldView diagonal, rhs, residual, coefficient;
  Status solved = runtime_write_view(product.fields.pressure_energy_c_h,
                                     diagonal);
  if (solved)
    solved = runtime_write_view(product.fields.pressure_energy_c_h_row_scale,
                                 rhs);
  if (solved)
    solved = runtime_write_view(product.fields.pressure_energy_e_p, residual);
  if (solved)
    solved = runtime_write_view(product.fields.scalar_diffusivity, coefficient);
  if (solved) solved = history(product.fields.rho, equation_state.density);
  equation_state.independent_species = {run.species_history.data(),
                                        run.species_history.size()};
  material.molecular_viscosity = as_const(molecular_viscosity);
  material.effective_viscosity = as_const(effective_viscosity);
  auto context = assembly;
  context.scope = final_flux ? EquationAssemblyScope::final_conservative
                             : EquationAssemblyScope::momentum_predictor;
  context.mass_flux = flux;
  context.face_flux = flux.revision;
  context.face_flux_authority = final_flux ? flux.certificate.authority() : 0U;
  context.face_flux_storage = final_flux ? flux.certificate.storage() : 0U;
  context.face_flux_revision_domain =
      final_flux ? flux.certificate.revision_domain() : 0U;
  context.provisional_mass_flux = !final_flux;
  if (!final_flux) context.contribution_stage = 176U;
  solved = product.reductions.consensus(solved);
  if (solved)
    solved = run.scalar_remap->solve_target_species(
        product.equations, equation_state, material, context,
        {diagonal, rhs, residual}, coefficient,
        {run.halo_views.data(), halo_count}, pressure_energy_activity.cells,
        boundary_values, product.reductions, run.scalar_remap_report);
  if (solved)
    solved = run.scalar_remap->update_coupling_guess(
        {run.halo_views.data(), halo_count}, pressure_energy_activity.cells,
        product.reductions, run.scalar_remap_report);
  return solved;
}

LinearIdentity ProductDriver::Impl::Trial::linear_identity(const PressureCorrectionCertificate& p) {
  LinearIdentity identity;
  // Symbolic/hierarchy are rank-invariant semantic authorities. Numeric and
  // workspace identities remain rank-local and are validated locally by the
  // operator/preconditioner lifecycle.
  identity.symbolic = product.piso.fingerprint();
  identity.numeric = p.state;
  identity.hierarchy = product.geometry.fingerprint();
  identity.workspace = product.krylov_workspace.fingerprint();
  std::uint64_t fingerprint = kFnvOffset;
  fingerprint = detail::product_mix(fingerprint, identity.symbolic);
  fingerprint = detail::product_mix(fingerprint, identity.numeric);
  fingerprint = detail::product_mix(fingerprint, identity.hierarchy);
  fingerprint = detail::product_mix(fingerprint, identity.workspace);
  identity.fingerprint = fingerprint == 0U ? 1U : fingerprint;
  return identity;
}

bool ProductDriver::Impl::Trial::pressure_energy_active(std::size_t offset) noexcept {
  return !product.topology.has_value() ||
         product.pressure_mg_cell_activity[offset] != 0U;
}

Status ProductDriver::Impl::Trial::form_pressure_energy_blocks() {
  Status formed;
  std::size_t offset = 0U;
  for (std::int32_t z = 0; z < cells.z && formed; ++z) {
    for (std::int32_t y = 0; y < cells.y && formed; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x, ++offset) {
        const Int3 cell{x, y, z};
        if (!pressure_energy_active(offset)) {
          pressure_energy_c_h.unchecked(cell, 0U) = 0.0;
          pressure_energy_c_h_row_scale.unchecked(cell, 0U) = 1.0;
          pressure_energy_e_p.unchecked(cell, 0U) = 0.0;
          pressure_energy_e_h.unchecked(cell, 0U) = 1.0;
          pressure_energy_r_c.unchecked(cell, 0U) = 0.0;
          pressure_energy_r_e.unchecked(cell, 0U) = 0.0;
          continue;
        }
        const double volume =
            detail::cell_volume(product.equations.kernels(), cell);
        const double rho = trial_density.unchecked(cell, 0U);
        const double h = trial_enthalpy.unchecked(cell, 0U);
        const double rho_p = compressibility.unchecked(cell, 0U);
        const double rho_h =
            enthalpy_compressibility.unchecked(cell, 0U);
        const double kinetic =
            product.equations.enthalpy().conservative_total_energy()
                ? detail::kinetic_energy(as_const(trial_velocity), cell)
                : 0.0;
        const double c_h = run.effective_bdf.a0 * volume * rho_h;
        const double temporal_reference =
            std::abs(run.effective_bdf.a0 * volume * rho /
                     std::max(std::abs(h), 1.0));
        const double row_scale =
            std::max(std::abs(c_h), temporal_reference);
        const double e_p =
            run.effective_bdf.a0 * volume * ((h + kinetic) * rho_p - 1.0);
        // Keep ordinary A_h positive and unchanged. The typed E_h
        // operator adds the signed (h+K)*rho_h temporal response.
        const double e_h = pressure_energy_e_h.unchecked(cell, 0U);
        const double continuity_residual =
            -pressure_rhs.unchecked(cell, 0U);
        if (!std::isfinite(volume) || !(volume > 0.0) ||
            !std::isfinite(rho) || !(rho > 0.0) ||
            !std::isfinite(h) || !std::isfinite(rho_p) ||
            !std::isfinite(rho_h) || !std::isfinite(c_h) ||
            !std::isfinite(row_scale) || !(row_scale > 0.0) ||
            std::abs(c_h) / row_scale < 1.0e-12 ||
            !std::isfinite(e_p) || !std::isfinite(e_h) ||
            !std::isfinite(continuity_residual) ||
            !std::isfinite(pressure_energy_r_e.unchecked(cell, 0U))) {
          formed = {StatusCode::rejected_step,
                    kProductPressureEnergy};
          break;
        }
        pressure_energy_c_h.unchecked(cell, 0U) = c_h;
        pressure_energy_c_h_row_scale.unchecked(cell, 0U) = row_scale;
        pressure_energy_e_p.unchecked(cell, 0U) = e_p;
        pressure_energy_e_h.unchecked(cell, 0U) = e_h;
        pressure_energy_r_c.unchecked(cell, 0U) = continuity_residual;
      }
    }
  }
  return product.reductions.consensus(formed);
}

}  // namespace hundun
