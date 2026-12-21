// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::convective_cfl_acceptance_status;
using plan_detail::kIbmGradientDonorStage;
using plan_detail::kProductBinding;
using plan_detail::kProductConvectiveCfl;
using plan_detail::make_pressure_face_views;
using plan_detail::publish_numerical_failure_context;

Status ProductDriver::Impl::Trial::publish_momentum_state(StageId halo_stage, Status prerequisite, bool enter_collective) {
  if (prerequisite) {
    run.halo_views[0U] = trial_density;
    run.halo_views[1U] = trial_velocity;
    run.halo_views[2U] = trial_pressure;
    run.halo_views[3U] = effective_viscosity;
    run.halo_views[4U] = velocity_gradient;
  }
  // grad(U) and turbulence are rank-local, while the momentum halo is an
  // existing collective preflight. Feed a local failure into that preflight
  // whenever peers may already be entering it.
  if (enter_collective)
    prerequisite =
        exchange(product.stage_halos[3U], halo_stage, 5U, prerequisite);
  if (prerequisite) {
    trial_density = run.halo_views[0U];
    trial_velocity = run.halo_views[1U];
    trial_pressure = run.halo_views[2U];
    effective_viscosity = run.halo_views[3U];
    velocity_gradient = run.halo_views[4U];
    std::array<FieldView, 4U> zero_gradient_fields{
        trial_density, molecular_viscosity, effective_viscosity,
        velocity_gradient};
    prerequisite = apply_physical_zero_gradient(
        product.boundary,
        {zero_gradient_fields.data(), zero_gradient_fields.size()});
    if (prerequisite)
      prerequisite = apply_boundary_ghosts(
          BoundaryStage::pressure, product.boundary,
          {&trial_pressure, 1U}, boundary_values);
    if (prerequisite)
      prerequisite = BoundaryThermophysicalFaceClosure::refresh_inlet_material(
          product.boundary, product.thermodynamics, product.transport,
          attempt_pressure_reference, as_const(trial_pressure),
          {trial_density, {}, {}, {}, {}, molecular_viscosity,
           conductivity, enthalpy_diffusivity}, effective_viscosity,
          as_const(trial_enthalpy), {run.species_accepted.data(), run.species_accepted.size()});
  }
  prerequisite = product.reductions.consensus(prerequisite);
  if (prerequisite && product.ibm_momentum_donors.has_value()) {
    std::array<FieldView, 2U> donor_fields{effective_viscosity,
                                          trial_pressure};
    prerequisite = product.ibm_momentum_donors->exchange(
        130U, {donor_fields.data(), donor_fields.size()});
    effective_viscosity = donor_fields[0U];
    trial_pressure = donor_fields[1U];
  }
  return product.reductions.consensus(prerequisite);
}

Status ProductDriver::Impl::Trial::run_momentum_predictor(Status prerequisite, bool time_stage, StageId solve_stage, std::uint8_t predictor_pass) {
  if (prerequisite && time_stage) {
    run.begin_timed_stage(30U);
    run.attempt_stage = 30U;
  }
  if (prerequisite)
    prerequisite = runtime_write_view(product.fields.momentum_diagonal,
                                      momentum_diagonal);
  if (prerequisite)
    prerequisite = runtime_write_view(product.fields.momentum_rhs,
                                      momentum_rhs);
  if (prerequisite)
    prerequisite = runtime_write_view(product.fields.momentum_residual,
                                      momentum_residual);
  if (prerequisite)
    prerequisite = runtime_write_view(product.fields.h_by_a,
                                      momentum_low_order_rhs_delta);
  if (prerequisite)
    prerequisite = make_pressure_face_views(
        product.pressure_face_storage, cells, x_coefficient,
        y_coefficient, z_coefficient);
  if (prerequisite) {
    prerequisite = history(product.fields.rho, equation_state.density);
    if (prerequisite)
      prerequisite =
          history(product.fields.velocity, equation_state.velocity);
    if (prerequisite)
      prerequisite = history(product.fields.pressure,
                             equation_state.pressure_perturbation);
    if (prerequisite)
      prerequisite =
          history(product.fields.enthalpy, equation_state.enthalpy);
    if (prerequisite)
      prerequisite = history(product.fields.temperature,
                             equation_state.temperature);
  }
  equation_state.pressure_reference = attempt_pressure_reference;
  equation_state.accepted_pressure_reference = run.pressure_reference;
  equation_state.previous_pressure_reference =
      run.previous_pressure_reference;
  equation_state.independent_species = {run.species_history.data(),
                                        run.species_history.size()};
  equation_state.passive_scalars = {run.passive_history.data(),
                                    run.passive_history.size()};
  material.molecular_viscosity = as_const(molecular_viscosity);
  material.effective_viscosity = as_const(effective_viscosity);
  material.thermal_conductivity = as_const(conductivity);
  material.heat_capacity = as_const(heat_capacity);
  material.enthalpy_diffusivity = as_const(enthalpy_diffusivity);
  material.pressure_compressibility = as_const(compressibility);
  assembly = {};
  assembly.dt = step.dt;
  assembly.bdf = run.effective_bdf;
  assembly.time = step.generation;
  assembly.geometry = product.geometry.topology_revision();
  assembly.boundary = product.boundary.revision();
  assembly.thermo = product.thermodynamics.fingerprint();
  assembly.transport = product.transport.fingerprint();
  assembly.face_flux = provisional_flux.revision;
  assembly.contribution_stage = 1U;
  assembly.scope = EquationAssemblyScope::momentum_predictor;
  assembly.mass_flux = as_const(provisional_flux);
  assembly.provisional_mass_flux = true;
  assembly.box = full_box;
  assembly.immersed_interface = product.ibm_equations.has_value()
                                    ? &*product.ibm_equations
                                    : nullptr;
  assembly.wall_treatment = product.ibm_equations.has_value()
                                ? &product.turbulence
                                : nullptr;
  momentum_system = {momentum_diagonal, momentum_rhs,
                     momentum_residual, x_coefficient, y_coefficient,
                     z_coefficient};
  momentum_certificate = {};
  if (cold_method) return product.reductions.consensus(prerequisite);
  if (prerequisite)
    prerequisite = assemble_momentum_predictor(
        product.equations.momentum(), equation_state, material,
        as_const(velocity_gradient), momentum_contributions, assembly,
        momentum_system, momentum_low_order_rhs_delta,
        momentum_certificate);
  // Equation kernels are rank-local. Resolve a local failure before the
  // next halo collective so every rank follows the same rollback path.
  prerequisite = product.reductions.consensus(prerequisite);

  std::array<FaceFluxView, 3U> momentum_limiter_faces{};
  FaceFluxView momentum_limiter_alpha;
  const auto limiter_revision = [](RevisionToken base,
                                   RevisionToken offset) noexcept {
    return base <= std::numeric_limits<RevisionToken>::max() - offset
               ? base + offset
               : base - offset;
  };
  for (std::size_t component = 0U;
       component < momentum_limiter_faces.size() && prerequisite;
       ++component) {
    const RevisionToken revision = limiter_revision(
        momentum_certificate.state,
        static_cast<RevisionToken>(component + 1U));
    prerequisite = product.phi_workspace.workspace_view(
        2U + component, revision, momentum_limiter_faces[component]);
  }
  if (prerequisite) {
    const RevisionToken alpha_revision =
        limiter_revision(momentum_certificate.state, 4U);
    prerequisite = product.phi_workspace.workspace_view(
        5U, alpha_revision, momentum_limiter_alpha);
  }
  if (prerequisite)
    prerequisite = limit_momentum_predictor_correction(
        run.communicator, product.equations.momentum(), product.boundary,
        product.patch, momentum_certificate, as_const(trial_velocity),
        as_const(trial_density), step.dt,
        product.time.spec().convective_cfl_limit(), as_const(provisional_flux),
        momentum_activity, momentum_system,
        {momentum_low_order_rhs_delta, momentum_limiter_faces,
         momentum_limiter_alpha,
         product.ibm_equations.has_value() ? &*product.ibm_equations : nullptr},
        product.momentum_limiter_halo, product.reductions,
        run.momentum_predictor_limiter, product.time.spec().convective_cfl_definition);
  if (prerequisite) {
    const MomentumAdvectiveCflCertificate& cfl =
        run.momentum_predictor_limiter.advective_cfl;
    if (!cfl.valid() || cfl.plan != momentum_certificate.plan ||
        cfl.time != momentum_certificate.time ||
        cfl.density != trial_density.revision ||
        cfl.density_storage != trial_density.storage_identity ||
        cfl.density_revision_domain != trial_density.revision_domain ||
        !cfl.density_view_identity.matches(as_const(trial_density)) ||
        cfl.face_flux != provisional_flux.revision ||
        cfl.face_flux_storage != provisional_flux.x.storage_identity ||
        cfl.face_flux_revision_domain !=
            provisional_flux.x.revision_domain ||
        !cfl.face_flux_view_identity.matches(as_const(provisional_flux)) ||
        cfl.activity_collective !=
            momentum_activity.collective_fingerprint ||
        cfl.dt != momentum_certificate.dt ||
        momentum_certificate.dt != step.dt ||
        cfl.limit != product.time.spec().convective_cfl_limit() ||
        cfl.definition != product.time.spec().convective_cfl_definition) {
      prerequisite = {StatusCode::invalid_plan,
                      kProductConvectiveCfl};
    } else {
      prerequisite = convective_cfl_acceptance_status(
          product.time.spec().control, cfl.admitted_max(), cfl.limit);
    }
  }
  // The certificate carries rank-local storage and revision-domain
  // facts. Resolve any mismatch before another rank enters FGMRES.
  prerequisite = product.reductions.consensus(prerequisite);
  if (prerequisite) run.attempt_stage = solve_stage;
  if (prerequisite)
    prerequisite = solve_momentum_predictor(
        run.communicator, product.equations.momentum(), product.boundary,
        product.patch, momentum_certificate, as_const(provisional_flux),
        momentum_activity, momentum_system, trial_velocity,
        product.krylov_halo,
        product.piso.pressure_algorithm() == LinearAlgorithm::fgmres
            ? product.krylov_workspace
            : product.auxiliary_krylov_workspace,
        product.reductions, &run.resources, run.momentum_predictor_solve,
        !run.species_trial.empty() ||
            product.equations.enthalpy().conservative_total_energy());
  if (prerequisite)
    prerequisite = run.transaction.revise_trial(product.fields.velocity);
  if (prerequisite)
    prerequisite = product.layers.view(
        StateRole::trial, product.fields.velocity, trial_velocity);
  if (prerequisite)
    run.momentum_predictor_solve.predictor_passes = predictor_pass;
  return prerequisite;
}

void ProductDriver::Impl::Trial::predict_momentum() {
  // The effective temporal method is now fixed.  Form its momentum history
  // before the existing stage-20 exchange so predictor, momentum and PISO
  // cannot consume different BDF authorities.  Moving this three-component
  // payload from stage 10 keeps the ordinary-path exchange count and total
  // structured bytes unchanged.
  FieldView temporal_momentum;
  if (status) {
    run.begin_timed_stage(20U);
    run.attempt_stage = 20U;
  }
  if (status)
    status = runtime_write_view(product.fields.h_by_a, temporal_momentum);
  for (std::int32_t z = 0; z < cells.z && status; ++z) {
    for (std::int32_t y = 0; y < cells.y && status; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double rho_n = rho_history.accepted.unchecked(cell, 0U);
        const double rho_nm1 = run.effective_bdf.order == 2U
                                   ? rho_history.previous.unchecked(cell, 0U)
                                   : 0.0;
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          const double momentum =
              (-run.effective_bdf.a1 * rho_n *
                   velocity_history.accepted.unchecked(cell, component) -
               run.effective_bdf.a2 * rho_nm1 *
                   (run.effective_bdf.order == 2U
                        ? velocity_history.previous.unchecked(cell, component)
                        : 0.0)) /
              run.effective_bdf.a0;
          if (!std::isfinite(momentum)) {
            status = {StatusCode::numerical_failure, kProductBinding};
            break;
          }
          temporal_momentum.unchecked(cell, component) = momentum;
        }
        if (!status) break;
      }
    }
  }
  if (status) {
    run.halo_views[0U] = trial_velocity;
    run.halo_views[1U] = temporal_momentum;
  }
  // The predictor/thermophysical path immediately before stage 20 can report
  // a rank-local numerical status.  Fuse it into the halo's existing
  // preflight so no rank can skip this collective boundary.
  status = exchange(product.stage_halos[2U], 20U, 2U, status);
  if (!status && status.code == StatusCode::numerical_failure) {
    const NumericalFailureContext local_failure = run.numerical_failure;
    NumericalFailureContext selected_failure;
    const Status published = publish_numerical_failure_context(
        run.communicator, local_failure, selected_failure);
    if (!published) {
      status = published;
    } else if (selected_failure.valid) {
      run.numerical_failure = selected_failure;
    }
  }
  const bool momentum_path_active = static_cast<bool>(status);
  if (status) {
    trial_velocity = run.halo_views[0U];
    temporal_momentum = run.halo_views[1U];
    status = apply_boundary_ghosts(BoundaryStage::momentum, product.boundary,
                                   {&trial_velocity, 1U}, boundary_values);
  }
  status = product.reductions.consensus(status);
  if (status && product.ibm_gradient_donors.has_value()) {
    std::array<FieldView, 1U> donor_fields{trial_velocity};
    status = product.ibm_gradient_donors->exchange(
        kIbmGradientDonorStage, {donor_fields.data(), donor_fields.size()});
    trial_velocity = donor_fields[0U];
  }
  status = product.reductions.consensus(status);
  if (status)
    status = runtime_write_view(product.fields.velocity_gradient,
                                velocity_gradient);
  if (status) {
    const std::array<ConstFieldView, 1U> reads{as_const(trial_velocity)};
    const std::array<FieldView, 1U> writes{velocity_gradient};
    const KernelInvocation gradient_call{
        {reads.data(), reads.size()}, {writes.data(), writes.size()},
        full_box, 0U, 0U, 3U, 0U, nullptr};
    status = cartesian_gradient(product.equations.kernels(), gradient_call);
  }
  if (status && product.ibm_equations.has_value())
    status = product.ibm_equations->correct_velocity_gradient(
        as_const(trial_velocity), velocity_gradient);

  if (status) {
    const TurbulenceUpdateInput turbulence_input{
        as_const(trial_density), as_const(molecular_viscosity), {},
        velocity_gradient.revision, as_const(velocity_gradient)};
    status = product.turbulence.update(turbulence_input, effective_viscosity,
                                       turbulence_certificate);
  }
  if (momentum_path_active)
    status = refresh_live_effective_thermal_ghosts(20U, status);

  status = publish_momentum_state(30U, status, momentum_path_active);

  if (status) {
    const auto divide_temporal = [&](Int3 cell) noexcept {
      const double rho = trial_density.unchecked(cell, 0U);
      if (!std::isfinite(rho) || rho <= 0.0) return false;
      for (std::uint8_t component = 0U; component < 3U; ++component) {
        const double value =
            temporal_momentum.unchecked(cell, component) / rho;
        if (!std::isfinite(value)) return false;
        temporal_momentum.unchecked(cell, component) = value;
      }
      return true;
    };
    for (std::int32_t z = 0; z < cells.z && status; ++z)
      for (std::int32_t y = 0; y < cells.y && status; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          if (!divide_temporal({x, y, z})) {
            status = {StatusCode::numerical_failure, kProductBinding};
            break;
          }
    for (std::size_t face_index = 0U; face_index < 6U && status;
         ++face_index) {
      const auto face = static_cast<CartesianFace>(face_index);
      const BoundaryFacePlan* plan = nullptr;
      if (!product.boundary.face(face, plan) || plan == nullptr) {
        status = {StatusCode::invalid_plan, kProductBinding};
        break;
      }
      if (plan->local_owner && !plan->periodic) continue;
      const bool high = (face_index & 1U) != 0U;
      const CartesianAxis axis =
          face_index < 2U
              ? CartesianAxis::x
              : (face_index < 4U ? CartesianAxis::y : CartesianAxis::z);
      const std::int32_t inner_count =
          axis == CartesianAxis::x ? cells.y : cells.x;
      const std::int32_t outer_count =
          axis == CartesianAxis::z ? cells.y : cells.z;
      for (std::int32_t outer = 0; outer < outer_count && status; ++outer) {
        for (std::int32_t inner = 0; inner < inner_count; ++inner) {
          Int3 ghost{};
          if (axis == CartesianAxis::x)
            ghost = {high ? cells.x : -1, inner, outer};
          else if (axis == CartesianAxis::y)
            ghost = {inner, high ? cells.y : -1, outer};
          else
            ghost = {inner, outer, high ? cells.z : -1};
          if (!divide_temporal(ghost)) {
            status = {StatusCode::numerical_failure, kProductBinding};
            break;
          }
        }
      }
    }
  }
  if (status) {
    FieldView temporal_velocity = temporal_momentum;
    temporal_velocity.field = product.fields.velocity;
    status = apply_boundary_ghosts(BoundaryStage::momentum,
                                   product.boundary,
                                   {&temporal_velocity, 1U}, boundary_values);
    temporal_momentum = temporal_velocity;
    temporal_momentum.field = product.fields.h_by_a;
  }
  if (status) {
    const RevisionToken paired_revision = provisional_flux.revision;
    const RevisionToken temporal_revision =
        paired_revision == std::numeric_limits<RevisionToken>::max()
            ? paired_revision - 1U
            : paired_revision + 1U;
    status = product.phi_workspace.workspace_view(0U, temporal_revision,
                                                  temporal_flux);
  }
  if (status) {
    const std::array<ConstFieldView, 2U> reads{
        as_const(trial_density), as_const(temporal_momentum)};
    const KernelInvocation reconstruct{
        {reads.data(), reads.size()}, {}, full_box, 0U, 0U, 1U, 0U,
        nullptr};
    status = reconstruct_mass_flux(product.equations.kernels(), reconstruct,
                                   temporal_flux);
  }
  if (status && product.ibm_equations.has_value())
    status = product.ibm_equations->zero_interface_flux(temporal_flux);

   equation_state.fixed_thermodynamic_pressure=product.thermodynamics.fixed_pressure_pa();
  equation_state.mass_source = coupled_mass_source;

  momentum_activity = product.topology.has_value()
          ? MgDomainActivityView{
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
          : MgDomainActivityView{};

  status = run_momentum_predictor(status, true, 31U, 1U);

  // The momentum predictor is complete.  Open domains now hand density
  // authority from the conservative predictor state to the pressure/EOS
  // state before C1.  C1's existing density halo publishes its ghosts, so
  // this handoff is one local scalar copy and no additional communication.
  if (status && pressure_reference_kind ==
                    PressureReferenceKind::boundary_absolute)
    status = run.transaction.revise_trial(product.fields.rho);
  if (status && pressure_reference_kind ==
                    PressureReferenceKind::boundary_absolute)
    status = product.layers.view(StateRole::trial, product.fields.rho,
                                 trial_density);
  if (status && pressure_reference_kind ==
                    PressureReferenceKind::boundary_absolute)
    status = copy_interior(as_const(eos_density), trial_density);

  // A pressure-energy corrector is a same-target nonlinear state, not a
  // pressure-only post-process.  Publish every primitive/material field that
  // the next continuity and energy residual consumes before asking the
  // coupler for HbyA/phiHbyA.  Effective thermal fields are published only
  // after the resulting velocity ghosts have refreshed turbulence.
}

}  // namespace hundun
