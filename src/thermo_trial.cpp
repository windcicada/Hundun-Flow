// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "thermo_diffusion_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::exchange_effective_thermal_ghosts;
using plan_detail::kLocalFlux;
using plan_detail::kProductBinding;
using plan_detail::refresh_effective_thermal_transport;
using plan_detail::resolve_static_boundary_values;

namespace plan_detail {

Status refresh_effective_thermal_transport(
    const TransportPlan& transport, ConstFieldView molecular_viscosity,
    ConstFieldView effective_viscosity, ConstFieldView heat_capacity,
    FieldView conductivity, FieldView enthalpy_diffusivity,
    ConstFieldView molecular_conductivity, double turbulent_prandtl) noexcept {
  const bool gas_les = molecular_conductivity.base != nullptr;
  if (!gas_les && !transport.has_effective_enthalpy_transport()) return {};
  const Int3 cells = molecular_viscosity.interior;
  const auto valid_scalar = [&](ConstFieldView view) noexcept {
    return view.base != nullptr && view.components == 1U &&
           view.interior.x == cells.x && view.interior.y == cells.y &&
           view.interior.z == cells.z;
  };
  if (cells.x <= 0 || cells.y <= 0 || cells.z <= 0 ||
      !valid_scalar(effective_viscosity) || !valid_scalar(heat_capacity) ||
      (gas_les && (!valid_scalar(molecular_conductivity) ||
                   transport.has_effective_enthalpy_transport() ||
                   !(turbulent_prandtl > 0.))) ||
      !valid_scalar(as_const(conductivity)) ||
      !valid_scalar(as_const(enthalpy_diffusivity))) {
    return {StatusCode::invalid_plan, kProductBinding};
  }
  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        double lambda = 0.0;
        double gamma_h = 0.0;
        const double mu = molecular_viscosity.unchecked(cell, 0U);
        const double mu_eff = effective_viscosity.unchecked(cell, 0U);
        const double cp = heat_capacity.unchecked(cell, 0U);
        if (gas_les) {
          // Use the accepted molecular property on every correction. The
          // live coefficient may already contain the previous eddy term.
          const double base = molecular_conductivity.unchecked(cell, 0U);
          lambda = base + detail::eddy_conductivity(cp, mu_eff - mu, turbulent_prandtl);
          gamma_h = lambda / cp;
          if (!(base > 0. && mu_eff >= mu && cp > 0. && gamma_h > 0.) ||
              !std::isfinite(lambda) || !std::isfinite(gamma_h))
            return {StatusCode::numerical_failure, kProductBinding};
        } else {
          const Status status = transport.effective_enthalpy_transport(
              mu, mu_eff, cp, lambda, gamma_h);
          if (!status) return status;
        }
        conductivity.unchecked(cell, 0U) = lambda;
        enthalpy_diffusivity.unchecked(cell, 0U) = gamma_h;
      }
    }
  }
  return {};
}

Status exchange_effective_thermal_ghosts(
    HaloEngine& halo, StageId stage, const BoundaryPlan& boundary,
    FieldView& conductivity, FieldView& enthalpy_diffusivity,
    FieldView& molecular_viscosity, FieldView& effective_viscosity,
    FieldView& velocity_gradient,
    Status prerequisite, bool physical_zero_gradient) noexcept {
  std::array<FieldView, 5U> fields{conductivity, enthalpy_diffusivity,
                                  molecular_viscosity, effective_viscosity,
                                  velocity_gradient};
  HaloTicket ticket;
  Status status =
      halo.begin(stage, {fields.data(), fields.size()}, prerequisite, ticket);
  if (status)
    status = halo.finish(ticket, {fields.data(), fields.size()});
  if (status) {
    conductivity = fields[0U];
    enthalpy_diffusivity = fields[1U];
    // Keep generic Fourier coefficients EOS-closed. Molecular/effective
    // viscosities follow the existing momentum and species-rate owner
    // extrapolation together, including conditional outlet backflow. A later
    // refresh_inlet_material reinstates the distinct fixed physical inlet.
    if (physical_zero_gradient)
      status = apply_physical_zero_gradient(
          boundary, {fields.data(), fields.size()});
    else
      status = apply_physical_zero_gradient(boundary, {fields.data() + 2U, 3U});
    conductivity = fields[0U];
    enthalpy_diffusivity = fields[1U];
    molecular_viscosity = fields[2U];
    effective_viscosity = fields[3U];
    velocity_gradient = fields[4U];
  }
  return status;
}

}  // namespace plan_detail

void ProductDriver::Impl::Trial::update_esf_mean(const double* energy_shift) {
  const auto mapping=product.reaction.species_indices();
  std::size_t i{};
  for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
    const Int3 c{x,y,z};
    if(product.topology && !product.topology->is_fluid_global(
        {x+product.patch.begin.x,y+product.patch.begin.y,z+product.patch.begin.z}))continue;
    for(std::size_t j=0;j<product.fields.esf_components;++j) {
      long double mean{};
      for(std::size_t f=0;f<product.fields.esf_fields.size();++f)
        mean+=static_cast<long double>(esf_trial[f].unchecked(c,j))/product.fields.esf_fields.size();
      esf_mean_anchor.unchecked(c,j)=static_cast<double>(mean);
    }
    for(std::size_t j=0;j<mapping.size;++j)
      run.species_trial[j].unchecked(c,0)=esf_mean_anchor.unchecked(c,mapping.data[j]);
    trial_enthalpy.unchecked(c,0)=esf_mean_anchor.unchecked(c,mapping.size+1)+(energy_shift ? energy_shift[i] : 0.);
  }
}

Status ProductDriver::Impl::Trial::evaluate_selected_reference(Int3 c,double reference,double pi,double h, Span<const double> y,Real3 velocity,CoupledThermoState& out,double hint, bool pressure_trial) {
  const bool fluid=!product.topology || product.topology->is_fluid_global(
      {c.x+product.patch.begin.x,c.y+product.patch.begin.y,c.z+product.patch.begin.z});
  CoupledThermoState candidate;
  Status evaluated;
  if(dual_esf && fluid) {
    std::array<double,UINT8_MAX> mean;
    detail::ProductEsf::DualState selected;
    evaluated=product.esf.evaluate_dual_state_cell(c,
        {esf_trial.data(),product.fields.esf_fields.size()},as_const(esf_auxiliary),
        product.thermodynamics.eos_pressure(reference+pi),h-esf_mean_anchor.unchecked(c,product.fields.esf_components-1),velocity,
        product.reaction,product.thermodynamics,{step.accepted_step,step.generation,1},
        {mean.data(),product.fields.esf_components},selected,pressure_trial);
    if(evaluated) {
      const auto mapping=product.reaction.species_indices();
      for(std::size_t j=0;j<mapping.size;++j)
        if(!std::isfinite(y.data[j]) || std::abs(y.data[j]-mean[mapping.data[j]])>2e-12)
          return Status{StatusCode::numerical_failure,17853};
      static_cast<ThermoState&>(candidate)=selected.physical;
      candidate.pressure={selected.pressure.density_kg_per_m3,
          selected.pressure.density_pressure_derivative,selected.pressure.density_enthalpy_derivative};
    }
  } else {
    evaluated=product.thermodynamics.evaluate_from_reference_pressure(reference,pi,h,y,velocity,candidate,hint);
    candidate.pressure={candidate.rho,candidate.drho_dp_hY,candidate.drho_dh_pY};
  }
  if(evaluated)out=candidate;
  return evaluated;
}

Status ProductDriver::Impl::Trial::evaluate_selected_density(Int3 c,double rho,double h, Span<const double> y,Real3 velocity,double& p,CoupledThermoState& out,double hint, bool pressure_trial) {
  if(fixed_eos) {
    p=run.pressure_reference+trial_pressure.unchecked(c,0);
    return evaluate_selected_reference(c,run.pressure_reference,trial_pressure.unchecked(c,0),h,y,velocity,out,hint,pressure_trial);
  }
  if(!dual_esf) {
    const auto evaluated=product.thermodynamics.evaluate_from_density(rho,h,y,velocity,p,out,hint);
    if(evaluated)out.pressure={out.rho,out.drho_dp_hY,out.drho_dh_pY};
    return evaluated;
  }
  CoupledThermoState candidate;
  double psi{};
  Status evaluated;
  if ((product.development_mask & kLocalFlux) &&
      (!product.topology || product.topology->is_fluid_global(
          {c.x+product.patch.begin.x,c.y+product.patch.begin.y,c.z+product.patch.begin.z}))) {
    evaluated=product.esf.evaluate_pressure_field(c,as_const(esf_auxiliary),
        product.thermodynamics.eos_pressure(run.pressure_reference+trial_pressure.unchecked(c,0)),
        h-esf_mean_anchor.unchecked(c,product.fields.esf_components-1), product.reaction,
        product.thermodynamics,{step.accepted_step,step.generation,1},psi);
  } else {
    CoupledThermoState base;
    evaluated=evaluate_selected_reference(c,run.pressure_reference,trial_pressure.unchecked(c,0),
                                          h,y,velocity,base,hint);
    if(evaluated)psi=base.pressure.drho_dp_hY;
  }
  if(!evaluated)return evaluated;
  const double target=rho/psi;
  if(!std::isfinite(rho) || rho<=0 || !std::isfinite(target) || target<=0)
    return Status{StatusCode::numerical_failure,17854};
  evaluated=evaluate_selected_reference(c,target,0,h,y,velocity,candidate,hint,pressure_trial);
  if(evaluated){p=target;out=candidate;}
  return evaluated;
}

Status ProductDriver::Impl::Trial::update_thermo_from_authority(double p_ref, bool coupled_pressure_authority) {
  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        for (std::size_t species = 0U; species < run.species_trial.size();
             ++species)
          run.species_values[species] =
              run.species_trial[species].unchecked(cell, 0U);
        const Real3 velocity{
            trial_velocity.unchecked(cell, 0U),
            trial_velocity.unchecked(cell, 1U),
            trial_velocity.unchecked(cell, 2U)};
        double density_value = trial_density.unchecked(cell, 0U);
        double absolute_pressure = 0.0;
        CoupledThermoState thermo;
        Status evaluated;
        const bool use_density_authority =
            !coupled_pressure_authority &&
            pressure_reference_kind == PressureReferenceKind::closed_mass;
        if (use_density_authority) {
          evaluated = evaluate_selected_density(cell,
              density_value, trial_enthalpy.unchecked(cell, 0U),
              {run.species_values.data(), run.species_values.size()}, velocity,
              absolute_pressure, thermo,
              temperature_history.accepted.unchecked(cell, 0U));
        } else {
          evaluated =
              evaluate_selected_reference(cell,
                  p_ref, trial_pressure.unchecked(cell, 0U),
                  trial_enthalpy.unchecked(cell, 0U),
                  {run.species_values.data(), run.species_values.size()}, velocity,
                  thermo,
                  temperature_history.accepted.unchecked(cell, 0U));
          if (evaluated) {
            absolute_pressure =
                p_ref + trial_pressure.unchecked(cell, 0U);
            density_value = thermo.pressure.rho;
          }
        }
        MolecularTransportState transport;
        if (evaluated)
          evaluated = product.transport.evaluate(
              thermo.temperature,
              {run.species_values.data(), run.species_values.size()}, transport);
        if (!evaluated) {
          capture_thermo_failure(cell, p_ref, evaluated);
          return evaluated;
        }
        const double pi = use_density_authority
                              ? absolute_pressure - p_ref
                              : trial_pressure.unchecked(cell, 0U);
        const double oracle_density = thermo.pressure.rho;
        if (!std::isfinite(pi) || !std::isfinite(oracle_density) ||
            oracle_density <= 0.0) {
          const Status failure{StatusCode::numerical_failure,
                               kProductBinding};
          capture_thermo_failure(cell, p_ref, failure);
          return failure;
        }
        if (use_density_authority)
          trial_pressure.unchecked(cell, 0U) = pi;
        if (use_density_authority || coupled_pressure_authority)
          trial_density.unchecked(cell, 0U) = density_value;
        eos_density.unchecked(cell, 0U) = oracle_density;
        trial_temperature.unchecked(cell, 0U) = thermo.temperature;
        compressibility.unchecked(cell, 0U) = thermo.pressure.drho_dp_hY;
        enthalpy_compressibility.unchecked(cell, 0U) = thermo.pressure.drho_dh_pY;
        heat_capacity.unchecked(cell, 0U) = thermo.cp;
        molecular_viscosity.unchecked(cell, 0U) = transport.viscosity;
        effective_viscosity.unchecked(cell, 0U) = transport.viscosity;
        conductivity.unchecked(cell, 0U) = transport.conductivity;
        enthalpy_diffusivity.unchecked(cell, 0U) =
            transport.conductivity / thermo.cp;
      }
    }
  }
  return Status{};
}

bool ProductDriver::Impl::Trial::pressure_energy_temporal_scale(double target_pressure_reference, ConstFieldView target_density, ConstFieldView target_enthalpy, ConstFieldView target_pressure, Int3 cell, double volume, double& scale) noexcept {
  detail::ProductPressureEnergyTemporalState previous{};
  if (run.effective_bdf.order == 2U) {
    previous = {
        rho_history.previous.unchecked(cell, 0U),
        enthalpy_history.previous.unchecked(cell, 0U),
        product.thermodynamics.eos_pressure(run.previous_pressure_reference +
            pressure_history.previous.unchecked(cell, 0U))};
  }
  return detail::product_pressure_energy_temporal_operand_scale(
      run.effective_bdf, volume,
      {target_density.unchecked(cell, 0U),
       target_enthalpy.unchecked(cell, 0U),
       product.thermodynamics.eos_pressure(target_pressure_reference +
           target_pressure.unchecked(cell, 0U))},
      {rho_history.accepted.unchecked(cell, 0U),
       enthalpy_history.accepted.unchecked(cell, 0U),
       product.thermodynamics.eos_pressure(run.pressure_reference +
           pressure_history.accepted.unchecked(cell, 0U))},
      previous, scale);
}

bool ProductDriver::Impl::Trial::refresh_thermo() {
  if (status)
    status = product.layers.view(StateRole::trial, product.fields.temperature,
                                 trial_temperature);
  if (status)
    status = runtime_write_view(product.fields.molecular_viscosity,
                                molecular_viscosity);
  if (status)
    status = runtime_write_view(product.fields.effective_viscosity,
                                effective_viscosity);
  if (status)
    status = runtime_write_view(product.fields.compressibility,
                                compressibility);
  if (status)
    status = runtime_write_view(product.fields.enthalpy_compressibility,
                                enthalpy_compressibility);
  if (status)
    status = runtime_write_view(product.fields.thermal_conductivity,
                                conductivity);
  if (status && product.fields.molecular_conductivity)
    status = runtime_write_view(*product.fields.molecular_conductivity,
                                molecular_conductivity);
  if (status)
    status = runtime_write_view(product.fields.heat_capacity,
                                heat_capacity);
  if (status)
    status = runtime_write_view(product.fields.enthalpy_diffusivity,
                                enthalpy_diffusivity);
  if (status)
    status = runtime_write_view(product.fields.eos_density, eos_density);

  if (status && dual_esf) status=runtime_write_view(product.fields.esf_mean,esf_mean_anchor);

  if(status && dual_esf) {
    update_esf_mean();
    halo_count=0;
    run.halo_views[halo_count++]=trial_enthalpy;
    append_scalar_halo_views(product.fields,run.species_trial,run.passive_trial,run.halo_views,halo_count);
    status=exchange(product.stage_halos[1U],15U,halo_count,status);
  }

  pressure_reference_kind = product.equations.pressure_reference().kind();

  attempt_pressure_reference = run.pressure_reference;

  if (status) {
    run.begin_timed_stage(12U);
    run.trace_state(step, 14U);
    run.attempt_stage = 12U;
  }
  if (status && product.contributions.plan() == nullptr)
    status = {StatusCode::invalid_plan, kProductBinding};
  if (status) {
    run.begin_timed_stage(15U);
    run.attempt_stage = 15U;
  }
  // A fixed absolute-pressure boundary evaluates its EOS density now but
  // keeps the conservative predictor density paired with the provisional
  // face flux through turbulence and the momentum predictor.  The explicit
  // handoff to the EOS density occurs only after momentum has converged.
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  // Exercise collective rollback before EquationStateView histories bind.
  if (cold_method) {
    if (std::getenv("HUNDUN_COLD_PREPARE_NEGATIVE") != nullptr && status)
      status = {StatusCode::invalid_plan, 17851U};
    status = product.reductions.consensus(status);
  }
#endif
  if (status)
    status = update_thermo_from_authority(attempt_pressure_reference, false);
  // Material refresh below includes a collective result. Every rank enters
  // that stage with the same prerequisite, including a local EOS failure.
  status = product.reductions.consensus(status);
  // REFERENCE viscos is evaluated before the current step's PDF transport.
  // Its molecular material must depend on accepted history, not a guess.
  if(cold_method && status){
    for(int z=0;z<cells.z && status;++z)for(int y=0;y<cells.y && status;++y)for(int x=0;x<cells.x;++x){
      const Int3 c{x,y,z};
      for(std::size_t s=0;s<run.species_history.size();++s)
        run.species_values[s]=run.species_history[s].accepted.unchecked(c,0U);
      MolecularTransportState old_material;
      status=product.transport.evaluate(temperature_history.accepted.unchecked(c,0U),
          {run.species_values.data(),run.species_values.size()},old_material);
      if(!status)break;
      molecular_viscosity.unchecked(c,0U)=old_material.viscosity;
      effective_viscosity.unchecked(c,0U)=old_material.viscosity;
      if (molecular_conductivity.base)
        molecular_conductivity.unchecked(c,0U)=old_material.conductivity;
      conductivity.unchecked(c,0U)=old_material.conductivity;
      enthalpy_diffusivity.unchecked(c,0U)=old_material.conductivity/heat_capacity.unchecked(c,0U);
    }
    status=product.reductions.consensus(status);if(!status)return false;
  }
  if (status) run.trace_state(step, 15U);
  // normalize_closed_gauge performs a checked_sum after local structural and
  // positivity checks.  Freeze those checks into one rank-consistent
  // prerequisite so no peer can return while another enters the reduction.
  status = product.reductions.consensus(status);

  if (status && product.equations.pressure_reference().kind() ==
                    PressureReferenceKind::closed_mass) {
    status = product.equations.pressure_reference().normalize_closed_gauge(
        trial_pressure, as_const(compressibility), product.reductions,
        attempt_pressure_reference);
    ClosedMassResult closed_result;
    if (status) {
      const ClosedMassDensityFieldView closed_cells{
          as_const(trial_pressure),
          as_const(trial_density),
          as_const(compressibility),
          &product.geometry,
          product.patch,
          product.topology.has_value()
              ? product.topology->region()
              : Span<const std::uint8_t>{},
          predictor_certificate.state};
      status = product.equations.pressure_reference()
                   .certify_closed_mass_density_fields(
                       run.communicator, product.closed_mass,
                       product.thermodynamics, predictor_certificate,
                       product.equations.pressure_reference().service_stage(),
                       closed_cells, attempt_closed_mass_target,
                       attempt_pressure_reference, closed_result,
                       pressure_reference_certificate);
    }
    if (status) {
      attempt_pressure_reference = closed_result.pressure_reference;
      if (!std::isfinite(attempt_pressure_reference) ||
          attempt_pressure_reference <= 0.0) {
        status = {StatusCode::numerical_failure, kProductBinding};
      }
    }
  } else if (status) {
    status = product.equations.pressure_reference().certify_open_boundary(
        attempt_pressure_reference, product.boundary.revision(),
        predictor_certificate, pressure_reference_certificate);
  }
  if (status) {
    for (std::size_t species = 0U; species < run.species_trial.size(); ++species)
      run.species_accepted[species] = as_const(run.species_trial[species]);
    for (std::size_t passive = 0U; passive < run.passive_trial.size(); ++passive)
      run.passive_accepted[passive] = as_const(run.passive_trial[passive]);
  }
  status = resolve_static_boundary_values(
      run.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
      product.geometry, product.patch,
      product.thermodynamics, attempt_pressure_reference,
      pressure_reference_kind == PressureReferenceKind::boundary_absolute
          ? as_const(eos_density)
          : as_const(trial_density),
      as_const(trial_velocity),
      as_const(trial_enthalpy),
      {run.species_accepted.data(), run.species_accepted.size()},
      {run.passive_accepted.data(), run.passive_accepted.size()},
      {run.species_values.data(), run.species_values.size()}, run.boundary_scalars,
      run.boundary_vectors, run.boundary_normal_gradients, true, status, as_const(trial_pressure));

  if(status && dual_esf) {
    // The new ensemble mean owns the physical boundary mirrors as well as
    // the interior. Inlet/outlet material queries below reconstruct the
    // face from the current owner and its matching ghost.
    halo_count=0;
    append_scalar_halo_views(product.fields,run.species_trial,run.passive_trial,run.halo_views,halo_count);
    status=apply_boundary_ghosts(BoundaryStage::scalar,product.boundary,
        {run.halo_views.data(),halo_count},boundary_values);
    if(status)status=apply_boundary_ghosts(BoundaryStage::enthalpy,product.boundary,
        {&trial_enthalpy,1},boundary_values);
  }
  return true;
}

}  // namespace hundun
