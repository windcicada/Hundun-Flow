// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;

Status ProductDriver::Impl::Trial::solve_cold_scalars(CnSweep& cn, unsigned cold_outer, bool endpoint) {
  if(dual_esf && !strict_esf) {
    // input.F90 disables the ordinary h equation when PDF is enabled.
    // Its thermochemical state was advanced once by fieldpdf before iter.
    auto refreshed=prepare_mixture_faces(cn, as_const(provisional_flux));
    if(refreshed)refreshed=refresh_scalar_thermodynamics(cn, !endpoint);
    return refreshed;
  }
  int rank{};
  MPI_Comm_rank(run.communicator,&rank);
  EquationAssemblyContext cold_energy_context;
  if (!endpoint && product.reaction.interval_enabled()) {
    status=product.reaction.clear_interval(product.layers,cells,cold_outer==0U);
    status=product.reductions.consensus(status);
    if (!status) return status;
  }
  // The final remap has already bound the species and scalar halos.
  // Keep this sweep's transport coefficients for the independent audit.
  if (!endpoint) {
    status=prepare_mixture_faces(cn, as_const(provisional_flux));
    if (!status) return status;
  }
  cold_energy_context.mixture_transport=&cn.mixture_faces;
  cold_energy_context.dt = step.dt;
  cold_energy_context.time = step.generation;
  cold_energy_context.geometry = product.geometry.topology_revision();
  cold_energy_context.boundary = product.boundary.revision();
  cold_energy_context.thermo = product.thermodynamics.fingerprint();
  cold_energy_context.transport = product.transport.fingerprint();
  cold_energy_context.contribution_stage = 1;
  cold_energy_context.box = full_box;
  cold_energy_context.immersed_interface =
      product.ibm_equations ? &*product.ibm_equations : nullptr;
  cold_energy_context.wall_treatment =
      product.ibm_equations ? &product.turbulence : nullptr;
  const auto assemble_pressure_energy_residual_from_flux =
      [&](ConstFaceFluxView target_flux, EquationAssemblyScope scope) {
        Status assembled;
        if (assembled) {
          assembled =
              history(product.fields.rho, equation_state.density);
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
          equation_state.pressure_reference =
              attempt_pressure_reference;
          equation_state.accepted_pressure_reference =
              run.pressure_reference;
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
          material.enthalpy_diffusivity =
              as_const(enthalpy_diffusivity);
          material.pressure_compressibility = as_const(compressibility);
          cold_energy_context.scope = scope;
          cold_energy_context.face_flux = target_flux.revision;
          cold_energy_context.face_flux_authority =
              scope == EquationAssemblyScope::final_conservative
                  ? target_flux.certificate.authority()
                  : 0U;
          cold_energy_context.face_flux_storage =
              scope == EquationAssemblyScope::final_conservative
                  ? target_flux.certificate.storage()
                  : 0U;
          cold_energy_context.face_flux_revision_domain =
              scope == EquationAssemblyScope::final_conservative
                  ? target_flux.certificate.revision_domain()
                  : 0U;
          cold_energy_context.mass_flux = target_flux;
          cold_energy_context.provisional_mass_flux = false;
        }
        if (assembled) assembled = prepare_midpoint(cn, cold_energy_context);
        EquationAssemblyCertificate energy_certificate;
        auto enthalpy_assembly = cold_energy_context;
        select_enthalpy_sources(enthalpy_assembly);
        if (assembled)
          assembled = assemble_enthalpy(
              product.equations.enthalpy(), equation_state, material,
              as_const(velocity_gradient), enthalpy_contributions,
              enthalpy_assembly, pressure_energy_system,
              energy_certificate);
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
                    detail::cell_volume(product.equations.kernels(),
                                        cell) *
                    pressure_energy_e_p.unchecked(cell, 0U);
              }
          if (assembled) {
            zero_field(pressure_energy_e_p);
            assembled = product.ibm_equations
                            ->correct_impermeable_scalar_diffusion(
                                product.unity_lewis_enthalpy ? thermal_h(cn) : thermal_T(cn),
                                product.unity_lewis_enthalpy
                                    ? as_const(enthalpy_diffusivity)
                                    : as_const(conductivity),
                                pressure_energy_e_p);
          }
          for (std::int32_t z = 0; z < cells.z && assembled; ++z)
            for (std::int32_t y = 0; y < cells.y; ++y)
              for (std::int32_t x = 0; x < cells.x; ++x) {
                const Int3 cell{x, y, z};
                pressure_energy_r_e.unchecked(cell, 0U) -=
                    detail::cell_volume(product.equations.kernels(),
                                        cell) *
                    pressure_energy_e_p.unchecked(cell, 0U);
              }
        }
        if (assembled && product.solid_heat)
          assembled = assemble_wall_heat(cn,equation_state.independent_species);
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
        if(assembled && dual_esf) {
              auto anchor=as_const(esf_mean_anchor);
              anchor.base+=(product.fields.esf_components-1)*anchor.component_stride;
              anchor.components=1;anchor.field=product.fields.enthalpy;
              assembled=esf_energy_ledger.prepare(product.equations.kernels(),anchor,
                  as_const(enthalpy_diffusivity),target_flux,cn.mixture_faces,
                  product.ibm_equations ? &*product.ibm_equations : nullptr);
              if(assembled)assembled=esf_energy_ledger.add_residual(pressure_energy_r_e,
                  product.topology ? product.topology->region() : Span<const std::uint8_t>{});
            }
            return product.reductions.consensus(assembled);
      };
  cold_energy_context.bdf = {1 / step.dt, -1 / step.dt, 0, 1};
  if (!run.species_trial.empty() && !dual_esf) {
    const double species_begin = MPI_Wtime();
    halo_count = 0U;
    append_scalar_halo_views(product.fields, run.species_trial,
                             run.passive_trial, run.halo_views, halo_count);
    FieldView y_diagonal, y_rhs, y_residual, y_diffusivity;
    status = runtime_write_view(product.fields.pressure_energy_c_h,
                                y_diagonal);
    if (status)
      status = runtime_write_view(
          product.fields.pressure_energy_c_h_row_scale, y_rhs);
    if (status)
      status = runtime_write_view(product.fields.pressure_energy_e_p,
                                  y_residual);
    if (status)
      status = runtime_write_view(product.fields.scalar_diffusivity,
                                  y_diffusivity);
    if (status)
      status = history(product.fields.rho, equation_state.density);
    for (std::size_t isp = 0; isp < run.species_trial.size(); ++isp)
      run.species_history[isp].trial = as_const(run.species_trial[isp]);
    equation_state.independent_species = {run.species_history.data(),
                                          run.species_history.size()};
    material.molecular_viscosity = as_const(molecular_viscosity);
    material.effective_viscosity = as_const(effective_viscosity);
    if (product.gas_diffusion) {
      material.gas_diffusion=product.gas_diffusion.get();
      if (status) status=history(product.fields.pressure,equation_state.pressure_perturbation);
      if (status) status=history(product.fields.temperature,equation_state.temperature);
      equation_state.pressure_reference=attempt_pressure_reference;
    }
    auto y_context = cold_energy_context;
    y_context.scope = EquationAssemblyScope::momentum_predictor;
    y_context.mass_flux = as_const(provisional_flux);
    y_context.face_flux = provisional_flux.revision;
    y_context.provisional_mass_flux = true;
    y_context.contribution_stage = product.reaction.coupling_source_stage();
    if (product.spray.enabled()) y_context.additional_contribution_stage=2;
    detail::ScalarMassRemap::Report y_report;
    status = product.reductions.consensus(status);
    if (!status)
      return status;
    // Each transport/reactor correction starts from the same accepted
    // composition. A reacted guess introduces trace products into the
    // source-free transport iteration and contaminates stiff kinetics
    // through its intentionally inexact intermediate stopping rule.
    if (product.reaction.interval_enabled())
      for (std::size_t j=0; j<run.species_trial.size(); ++j)
        for (int z=0; z<cells.z; ++z) for (int y=0; y<cells.y; ++y)
          for (int x=0; x<cells.x; ++x)
            run.species_trial[j].unchecked({x,y,z},0)=
                run.species_history[j].accepted.unchecked({x,y,z},0);
    // REFERENCE's continuity-reduced row supplies the first coupling
    // guess. A terminal residual request targets the full conservative
    // row: a represented mass residual can otherwise bias a trace
    // species after the reduced search reaches its half-ULP floor.
    status = run.scalar_remap->solve_target_species(
        product.equations, equation_state, material, y_context,
        {y_diagonal, y_rhs, y_residual}, y_diffusivity,
        {run.halo_views.data(), halo_count},
        product.topology ? product.topology->region()
                         : Span<const std::uint8_t>{},
        boundary_values, product.reductions, y_report, true,
        &product.thermodynamics,as_const(trial_temperature),
        {cn.mixture_energy_residual.data(),cn.mixture_energy_residual.size()},
        cn.species_residual_limits.empty(),
        current_species_contributions(),
        {cn.species_residual_limits.data(), cn.species_residual_limits.size()});
    ++report.cold.species_solve_calls;
    report.cold.species_iterations += y_report.iterations;
    double species_s = MPI_Wtime() - species_begin, global_species_s{};
    MPI_Allreduce(&species_s, &global_species_s, 1, MPI_DOUBLE, MPI_MAX,
                  run.communicator);
    cn.cold_Y = y_report.initial_species_residual;
    if (rank == 0)
      std::fprintf(
          stdout,
          "cold_species outer=%u status=%u/%u iterations=%u "
          "initial_residual=%.17g final_residual=%.17g "
          "convergence_residual=%.17g reference_ratio=%.17g reference_quantized=%d solve_s=%.17g temporal=BE "
          "source=%s SGS=midpoint step_committed=0\n",
          cold_outer, unsigned(status.code), status.detail,
          y_report.iterations, y_report.initial_species_residual,
          y_report.residual, y_report.convergence_residual,
          y_report.requested_residual_ratio, int(y_report.quantized_coupling_guess), global_species_s,
          product.reaction.interval_enabled() ? "transport_reactor" :
              product.reaction.mixing_enabled() ? "frozen_pasr" :
              product.reaction.enabled() ? "frozen_mean" : "none");
    if (!status)
      return status;
    // Seed h at the current temperature when Y changes, using the
    // same thermophysical coupling predictor as the public BE path.
    // The conservative energy equation below remains the acceptance
    // authority for this uncommitted guess.
    if (!product.reaction.interval_enabled())
      status=run.scalar_remap->copy_thermophysical_coupling_guess(
        product.thermodynamics,attempt_pressure_reference,
        as_const(trial_pressure),trial_enthalpy,
        {run.halo_views.data(),halo_count},
        {run.species_values.data(),run.species_values.size()},true);
    status=product.reductions.consensus(status);
    if (!status) return status;
    run.scalar_remap->copy_solution({run.halo_views.data(), halo_count},
                                TransportedScalarRole::species);
    if (product.reaction.interval_enabled()) {
      double change{}, maximum_change{};
      std::uint64_t internal_steps{}, total_internal_steps{};
      const double reaction_begin=MPI_Wtime();
      status=detail::measure_elapsed(run.physics_nanoseconds[1U], true, [&]() noexcept {
        return product.reaction.advance_transport(equation_state,
          product.thermodynamics, product.layers,
          {run.species_trial.data(),run.species_trial.size()}, cells,
          {product.pressure_mg_cell_activity.data(),product.pressure_mg_cell_activity.size()},
          run.time.time(),step.dt,step.accepted_step,step.generation,
          change,internal_steps,run.communicator);
      });
      status=product.reductions.consensus(status);
      double elapsed=MPI_Wtime()-reaction_begin, maximum_elapsed{};
      MPI_Allreduce(&elapsed,&maximum_elapsed,1,MPI_DOUBLE,MPI_MAX,run.communicator);
      double response_local[2]{change,product.reaction.interval_response_error()}, response_global[2]{};
      MPI_Allreduce(response_local,response_global,2,MPI_DOUBLE,MPI_MAX,run.communicator);
      maximum_change=response_global[0];
      std::uint64_t local_counts[2]{internal_steps,product.reaction.interval_response_reused_cells()}, global_counts[2]{};
      MPI_Allreduce(local_counts,global_counts,2,MPI_UINT64_T,MPI_SUM,run.communicator);
      total_internal_steps=global_counts[0];
      const auto total_reused=global_counts[1];
      if(rank==0) std::fprintf(stdout,
          "mean_reactor outer=%u status=%u/%u start=%.17g dt=%.17g "
          "change=%.17g internal_steps=%llu seconds=%.17g source_reused_cells=%llu source_response_ratio=%.17g source_response_rtol=%.17g step_committed=0\n",
          cold_outer,unsigned(status.code),status.detail,run.time.time(),step.dt,
          maximum_change,static_cast<unsigned long long>(total_internal_steps),maximum_elapsed,
          static_cast<unsigned long long>(total_reused),response_global[1],product.reaction.interval_response_tolerance());
      if(!status) return status;
    }
    halo_count = 0U;
    run.halo_views[halo_count++] = trial_enthalpy;
    append_scalar_halo_views(product.fields, run.species_trial,
                             run.passive_trial, run.halo_views, halo_count);
    status = exchange(product.stage_halos[1U], 15U, halo_count, status);
    if (!status)
      return status;
    trial_enthalpy = run.halo_views[0U];
    std::size_t y_index{}, passive_index_cold{};
    for (std::size_t slot = 0; slot < product.fields.scalars.size();
         ++slot) {
      if (product.fields.scalar_roles[slot] ==
          TransportedScalarRole::species) {
        run.species_trial[y_index] = run.halo_views[slot + 1U];
        run.species_history[y_index].trial =
            as_const(run.species_trial[y_index]);
        run.species_accepted[y_index] = as_const(run.species_trial[y_index]);
        ++y_index;
      } else
        run.passive_trial[passive_index_cold++] = run.halo_views[slot + 1U];
    }

  }

  if(strict_esf && !endpoint) {
    const double begin=MPI_Wtime();
    status=correct_esf_for_flux(cn, as_const(provisional_flux),false,cn.cold_Y,cn.coupled_predictor);
    if(!status)return status;
    // Publishing the ensemble mean changes owned scalar values. C1
    // exchanges U/rho/p/h/T only; exchange Y here before its physical
    // boundary closure and the coupled energy/material assembly.
    halo_count=0;
    run.halo_views[halo_count++]=trial_enthalpy;
    append_scalar_halo_views(product.fields,run.species_trial,run.passive_trial,run.halo_views,halo_count);
    status=exchange(product.stage_halos[1U],15U,halo_count,status);
    if(!status)return status;
    for(std::size_t j=0;j<run.species_trial.size();++j) {
      run.species_history[j].trial=as_const(run.species_trial[j]);
      run.species_accepted[j]=as_const(run.species_trial[j]);
    }
    equation_state.independent_species={run.species_history.data(),run.species_history.size()};
    double seconds=MPI_Wtime()-begin,maximum_seconds{};
    MPI_Allreduce(&seconds,&maximum_seconds,1,MPI_DOUBLE,MPI_MAX,run.communicator);
    if(rank==0)std::fprintf(stdout,
        "cold_esf_flux outer=%u residual=%.17g seconds=%.17g physical_mean=ensemble density=field0 step_committed=0\n",
        cold_outer,cn.cold_Y,maximum_seconds);
    if (cn.coupled_predictor && rank==0)
      std::fprintf(stdout,"esf_flux_predictor outer=%u scaled_update=%.17g step_committed=0\n",
                   cold_outer,cn.predictor_update);
  }
  if(!endpoint && !run.species_trial.empty()) {
    status=refresh_scalar_thermodynamics(cn, /*pressure_trial=*/true);
    if(!status)return status;
  }
  // Use the transported ensemble h for the first pressure predictor.
  // Apply full conservative h corrections after mass remapping.
  if(strict_esf && cold_outer==0) {
    ++report.cold.enthalpy_retained_calls;
    return {};
  }
  const double energy_begin = MPI_Wtime();
  status = assemble_pressure_energy_residual_from_flux(
      as_const(provisional_flux),
      EquationAssemblyScope::target_coupled);
  double energy_local[5]{};
  if (status)
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x) {
          Int3 c{x, y, z};
          if (product.topology &&
              !product.topology->is_fluid_global(
                  {x + product.patch.begin.x, y + product.patch.begin.y,
                   z + product.patch.begin.z}))
            continue;
          const double residual = pressure_energy_r_e.unchecked(c, 0),
                       diagonal = pressure_energy_e_h.unchecked(c, 0),
                       cp = heat_capacity.unchecked(c, 0);
          const double volume =
              detail::cell_volume(product.equations.kernels(), c);
          energy_local[0] += residual;
          energy_local[1] =
              std::max(energy_local[1], std::abs(residual) / volume);
          energy_local[2] =
              std::max(energy_local[2], std::abs(residual / diagonal));
          energy_local[3] = std::max(
              energy_local[3], std::abs(residual / diagonal / cp));
          energy_local[4] = std::max(
              energy_local[4],
              std::abs(residual) /
                  (volume * trial_density.unchecked(c, 0) * cp *
                   trial_temperature.unchecked(c, 0) / step.dt));
        }
  double energy_global[5]{};
  MPI_Allreduce(energy_local, energy_global, 5, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  MPI_Allreduce(energy_local, energy_global, 1, MPI_DOUBLE, MPI_SUM,
                run.communicator);
  const double energy_time = MPI_Wtime() - energy_begin;
  double energy_max_time{};
  MPI_Allreduce(&energy_time, &energy_max_time, 1, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  if (rank == 0)
    std::fprintf(
        stdout,
        "cold_energy_audit status=%u/%u conservative_total_energy=%d "
        "assembly_audit_s=%.17g imbalance_W=%.17g "
        "max_residual_W_m3=%.17g diagonal_dh_max=%.17g "
        "diagonal_dT_max=%.17g rho_cp_T_dt_scaled=%.17g temporal=%s "
        "step_committed=0\n",
        unsigned(status.code), status.detail,
        int(product.equations.enthalpy().conservative_total_energy()),
        energy_max_time, energy_global[0], energy_global[1],
        energy_global[2], energy_global[3], energy_global[4],
        product.midpoint_enthalpy ? "CN" : "BE");
  if (!status)
    return status;
  cn.cold_E = energy_global[4];
  if (cn.reference_stopping)
    cn.cold_reference_E = energy_global[1] / report.cold.enthalpy_reference_scale;
  if (cn.coupled_predictor && rank == 0)
    std::fprintf(stdout, "coupled_energy_input outer=%u reference_E=%.17g "
        "integral_W=%.17g screen=%.17g endpoint=%d step_committed=0\n",
        cold_outer, cn.cold_reference_E, energy_global[0], predictor_tolerance(cn),
        int(endpoint));
  // The projection changes the flux used to remap the random fields.
  // Near convergence spend this sweep's one h solve on that remapped
  // state. Keep density and face flux fixed and update p from the EOS.
  // The screen only schedules work. If the independent terminal checks
  // reject it, resume the ordinary ordering on all subsequent sweeps.
  if (cn.coupled_predictor && !cn.endpoint_attempted && !fixed_eos &&
      !product.midpoint_enthalpy && !product.reference_outer_iterations &&
      cold_outer >= 2 && cn.cold_reference_E <
          std::min(.1 * cn.cold_energy_audit_tolerance, 10. * cn.energy_balance_limit)) {
    cn.defer_enthalpy = cn.endpoint_attempted = true;
    return {};
  }
  // Once the full energy row is requested, retain a state which already
  // meets that row's original tolerance. An extra Newton correction at
  // the discrete EOS plateau can move h to a worse adjacent FP64 value.
  // Momentum/pressure and the final independent audit still follow.
  // A small local row can coexist with an appreciable signed energy
  // defect. Keep the h correction on the first candidate and while
  // the integrated residual exceeds the previous endpoint budget.
  // At the FP64 plateau an extra Newton update is counterproductive.
  const bool energy_ready = !cn.coupled_predictor ||
      cn.cold_reference_E <= 64 * std::numeric_limits<double>::epsilon() ||
      (cn.last_balance_scale > 0. &&
       std::abs(energy_global[0]) < cn.last_balance_scale * cn.energy_balance_limit);
  const bool retain_converged_energy = !endpoint && cn.conservative_energy_requested &&
      energy_ready &&
      (cn.reference_stopping ? cn.cold_reference_E : cn.cold_E) < predictor_tolerance(cn);
  if (retain_converged_energy) ++report.cold.enthalpy_retained_calls;
  if (retain_converged_energy && rank==0)
    std::fprintf(stdout,
        "cold_enthalpy_retained outer=%u residual=%.17g tolerance=%.17g energy_row=full_conservative final_audit=required step_committed=0\n",
        cold_outer,cn.reference_stopping ? cn.cold_reference_E : cn.cold_E,
        predictor_tolerance(cn));
  std::vector<double> thermal_pressure_base;
  thermal_pressure_base.reserve(std::size_t(cells.x) * cells.y *
                                cells.z);
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x)
        thermal_pressure_base.push_back(
            trial_pressure.unchecked({x, y, z}, 0));
  for (unsigned energy_pass = 0; energy_pass < 1 && !retain_converged_energy; ++energy_pass) {
    std::vector<detail::ColdPressureRow> hrows;
    const double h_begin = MPI_Wtime();
    double derivative_error{};
    bool sampled = false;
    for (int z = 0; z < cells.z && status; ++z)
      for (int y = 0; y < cells.y && status; ++y)
        for (int x = 0; x < cells.x; ++x) {
          Int3 c{x, y, z};
          if (product.topology &&
              !product.topology->is_fluid_global(
                  {x + product.patch.begin.x, y + product.patch.begin.y,
                   z + product.patch.begin.z}))
            continue;
          // A mixture's h/Y solve just refreshed these derivatives in
          // refresh_scalar_thermodynamics. Energy assembly reads that
          // same state without changing rho, h or composition. Reuse
          // its EOS result; the species-free branch has no such refresh.
          if (energy_pass == 0 && ((strict_esf && !cn.coupled_predictor) ||
                                   run.species_trial.empty())) {
            for (std::size_t isp = 0; isp < run.species_trial.size(); ++isp)
              run.species_values[isp] = run.species_trial[isp].unchecked(c, 0);
            CoupledThermoState refreshed_thermo;
            double eos_pressure{};
            status = evaluate_selected_density(c,
                trial_density.unchecked(c, 0),
                trial_enthalpy.unchecked(c, 0),
                {run.species_values.data(), run.species_values.size()},
                {trial_velocity.unchecked(c, 0),
                 trial_velocity.unchecked(c, 1),
                 trial_velocity.unchecked(c, 2)},
                eos_pressure, refreshed_thermo,
                trial_temperature.unchecked(c, 0));
            if (!status)
              break;
            compressibility.unchecked(c, 0) =
                refreshed_thermo.pressure.drho_dp_hY;
            enthalpy_compressibility.unchecked(c, 0) =
                refreshed_thermo.pressure.drho_dh_pY;
          }
          const double psi = compressibility.unchecked(c, 0),
                       chi = enthalpy_compressibility.unchecked(c, 0);
          const double dpdh = fixed_eos ? 0. : -chi / psi;
          if (!std::isfinite(dpdh) || (!fixed_eos && dpdh <= 0)) {
            status = {StatusCode::numerical_failure, 17817};
            break;
          }
          pressure_energy_e_h.unchecked(c, 0) -=
              detail::cell_volume(product.equations.kernels(), c) *
              dpdh / step.dt;
          if (!sampled && !fixed_eos) {
            sampled = true;
            for (std::size_t isp = 0; isp < run.species_trial.size(); ++isp)
              run.species_values[isp] = run.species_trial[isp].unchecked(c, 0);
            const double epsilon = .01 * heat_capacity.unchecked(c, 0);
            double plus{}, minus{};
            CoupledThermoState tplus, tminus;
            status = evaluate_selected_density(c,
                trial_density.unchecked(c, 0),
                trial_enthalpy.unchecked(c, 0) + epsilon,
                {run.species_values.data(), run.species_values.size()}, {},
                plus, tplus, trial_temperature.unchecked(c, 0));
            if (status)
              status = evaluate_selected_density(c,
                  trial_density.unchecked(c, 0),
                  trial_enthalpy.unchecked(c, 0) - epsilon,
                  {run.species_values.data(), run.species_values.size()}, {},
                  minus, tminus, trial_temperature.unchecked(c, 0));
            if (!status)
              break;
            derivative_error =
                std::abs((plus - minus) / (2 * epsilon) - dpdh) / dpdh;
          }
        }
    status = product.reductions.consensus(status);
    if (!status)
      return status;
    double global_derivative_error{};
    MPI_Allreduce(&derivative_error, &global_derivative_error, 1,
                  MPI_DOUBLE, MPI_MAX, run.communicator);
    if (rank == 0)
      std::fprintf(stdout,
                   "cold_EOS_derivative pass=%u "
                   "finite_difference_relative=%.17g\n",
                   energy_pass, global_derivative_error);
    if (global_derivative_error > 1e-6)
      return {StatusCode::invalid_plan, 17818};
    status = detail::close_cold_enthalpy_rows(
        product.equations.kernels(), product.patch,
        product.geometry.global_cells(),
        product.topology ? &*product.topology : nullptr,
        product.boundary, equation_state, cold_energy_context,
        pressure_energy_system, hrows, !cn.conservative_energy_requested);
    status = product.reductions.consensus(status);
    if (!status)
      return status;
    LinearIdentity identity{product.piso.fingerprint(),
                            0x434f4c4448454e00ULL + energy_pass,
                            product.geometry.fingerprint(),
                            cn.equation_workspace.fingerprint(),
                            0x434f4c4448454e31ULL + energy_pass};
    detail::ColdPressureOperator hop(hrows, cells, product.krylov_halo,
                                     identity);
    const bool compact_h=dual_esf && detail::cold_flow_reuse();
    if (compact_h) hop.prepare_fixed_stencil(product.esf.stencil_storage());
    detail::ColdPressureDilu hpc(hrows, cells, identity, false,
        compact_h ? product.esf.pressure_sweeps() : nullptr);
    status = hpc.prepare();
    status = product.reductions.consensus(status);
    if (!status)
      return status;
    std::size_t index{};
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x, ++index) {
          // Block row operation R_T = R_E - sum((h_s-h_dep)*R_Ys).
          // It preserves the energy/species root while keeping an
          // inexact composition solve from generating artificial heat.
          // A terminal energy request solves R_E itself, so rounded
          // mass/species residuals cannot bias the final heat balance.
          pressure_rhs.unchecked({x, y, z}, 0) = hrows[index].rhs+
              (cn.conservative_energy_requested || cn.mixture_energy_residual.empty()
                  ? 0.0 : cn.mixture_energy_residual[index]);
          pressure_correction.unchecked({x, y, z}, 0) = 0.0;
        }
    const auto hsolve =
        solve_fgmres(hop, hpc,
                     {as_const(pressure_rhs), pressure_correction,
                      identity, cn.equation_solve},
                     cn.equation_workspace, product.reductions);
    ++report.cold.enthalpy_solve_calls;
    report.cold.enthalpy_iterations += hsolve.iterations;
    report.cold.final_enthalpy = hsolve;
    status = hsolve.status;
    if (!status)
      return status;
    const double post_begin = cn.report_ph ? MPI_Wtime() : 0.;
    double hstats[5]{};
    for (int z = 0; z < cells.z && status; ++z)
      for (int y = 0; y < cells.y && status; ++y)
        for (int x = 0; x < cells.x; ++x) {
          Int3 c{x, y, z};
          if (product.topology &&
              !product.topology->is_fluid_global(
                  {x + product.patch.begin.x, y + product.patch.begin.y,
                   z + product.patch.begin.z}))
            continue;
          const double h_base=trial_enthalpy.unchecked(c,0);
          double dh=pressure_correction.unchecked(c, 0);
          double next_h=h_base+dh;
          hstats[0] = std::max(hstats[0],
              std::abs(next_h-trial_enthalpy.unchecked(c,0)));
          trial_enthalpy.unchecked(c, 0) = next_h;
          for (std::size_t isp = 0; isp < run.species_trial.size(); ++isp)
            run.species_values[isp] = run.species_trial[isp].unchecked(c, 0);
          CoupledThermoState thermo;
          double absolute_pressure{};
          for(unsigned backtrack=0; ;++backtrack) {
          status = evaluate_selected_density(c,
              trial_density.unchecked(c, 0), next_h,
              {run.species_values.data(), run.species_values.size()},
              {trial_velocity.unchecked(c, 0),
               trial_velocity.unchecked(c, 1),
               trial_velocity.unchecked(c, 2)},
              absolute_pressure, thermo,
              trial_temperature.unchecked(c, 0), /*pressure_trial=*/!endpoint);
          if(status || !strict_esf || status.detail!=10216 || backtrack==16)break;
          dh*=0.5;
          next_h=h_base+dh;
          trial_enthalpy.unchecked(c,0)=next_h;
          }
          if (!status)
            break;
          // Keep an EOS-compatible pressure only while resolving a
          // full energy request. Ordinary h/Y guesses refresh pressure
          // directly so roundoff retention adds no thermodynamic lag.
          if (cn.conservative_energy_requested && !fixed_eos)
            absolute_pressure=detail::cold_density_pressure_candidate(
              trial_density.unchecked(c,0),thermo.pressure.drho_dp_hY,
              attempt_pressure_reference+trial_pressure.unchecked(c,0),absolute_pressure,
              // Mean-reacting reference audits resolve the pressure
              // work and its EOS derivative together. Even an adjacent
              // retained pressure can form a dead band in that Newton
              // response, so this closure uses the evaluated pressure.
              product.reaction.interval_enabled() && cn.reference_stopping
                  ? 0.0
                  : std::numeric_limits<double>::infinity());
          if(fixed_eos) trial_density.unchecked(c,0)=thermo.pressure.rho;
          else trial_pressure.unchecked(c, 0) =
              absolute_pressure - attempt_pressure_reference;
          hstats[1] = std::max(
              hstats[1], std::abs(product.thermodynamics.eos_pressure(attempt_pressure_reference +
                                   trial_pressure.unchecked(c, 0)) *
                                      thermo.pressure.drho_dp_hY -
                                  trial_density.unchecked(c, 0)) /
                             trial_density.unchecked(c, 0));
          trial_temperature.unchecked(c, 0) = thermo.temperature;
          heat_capacity.unchecked(c, 0) = thermo.cp;
          compressibility.unchecked(c, 0) = thermo.pressure.drho_dp_hY;
          enthalpy_compressibility.unchecked(c, 0) = thermo.pressure.drho_dh_pY;
          enthalpy_diffusivity.unchecked(c, 0) =
              conductivity.unchecked(c, 0) / thermo.cp;
        }
    if (cn.report_ph && !endpoint) cn.after_h += MPI_Wtime() - post_begin;
    status = product.reductions.consensus(status);
    if (!status)
      return status;
    // The next outer refreshes all coupled fields before assembling
    // rows. Use the already measured pre-h residual only as a candidate
    // gate; the independent terminal audit always reassembles the true
    // final state.
    hstats[4] = MPI_Wtime() - h_begin;
    double hglobal[5]{};
    MPI_Allreduce(hstats, hglobal, 5, MPI_DOUBLE, MPI_MAX,
                  run.communicator);
    if (rank == 0)
      std::fprintf(stdout,
                   "cold_enthalpy_EOS pass=%u iterations=%u "
                   "final_linear=%.17g total_s=%.17g dh_max=%.17g "
                   "EOS_density_gap=%.17g energy_before_h_scaled=%.17g "
                   "energy_row=%s final_energy_audit=required endpoint=%d step_committed=0\n",
                   energy_pass, hsolve.iterations,
                   hsolve.final_true_residual, hglobal[4], hglobal[0],
                   hglobal[1], energy_global[4],
                   cn.conservative_energy_requested ? "full_conservative" : "temperature_guess",
                   int(endpoint));
  }
  double thermal_final[4]{};
  std::size_t thermal_index{};
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x, ++thermal_index) {
        Int3 c{x, y, z};
        if (product.topology &&
            !product.topology->is_fluid_global(
                {x + product.patch.begin.x, y + product.patch.begin.y,
                 z + product.patch.begin.z}))
          continue;
        const double vol = detail::cell_volume(
                         product.equations.kernels(), c),
                     rho = trial_density.unchecked(c, 0);
        const double div =
            (provisional_flux.x.unchecked({x + 1, y, z}) -
             provisional_flux.x.unchecked(c) +
             provisional_flux.y.unchecked({x, y + 1, z}) -
             provisional_flux.y.unchecked(c) +
             provisional_flux.z.unchecked({x, y, z + 1}) -
             provisional_flux.z.unchecked(c)) /
            vol;
        const double continuity =
            (rho - rho_history.accepted.unchecked(c, 0)) / step.dt +
            div - detail::mass_source_rate(coupled_mass_source,c);
        thermal_final[0] += continuity * vol;
        thermal_final[1] = std::max(
            thermal_final[1], std::abs(continuity) / (rho / step.dt));
        thermal_final[2] =
            std::max(thermal_final[2],
                     std::abs(trial_pressure.unchecked(c, 0) -
                              thermal_pressure_base[thermal_index]));
        thermal_final[3] = std::max(
            thermal_final[3],
            double(!std::isfinite(trial_pressure.unchecked(c, 0)) ||
                   product.thermodynamics.eos_pressure(attempt_pressure_reference +
                           trial_pressure.unchecked(c, 0)) <=
                       0 ||
                   !std::isfinite(trial_temperature.unchecked(c, 0)) ||
                   trial_temperature.unchecked(c, 0) <= 0));
      }
  double thermal_global[4]{};
  MPI_Allreduce(thermal_final, thermal_global, 4, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  MPI_Allreduce(thermal_final, thermal_global, 1, MPI_DOUBLE, MPI_SUM,
                run.communicator);
  if (rank == 0)
    std::fprintf(
        stdout,
        "cold_thermal_final mass_defect=%.17g continuity_rho_dt=%.17g "
        "thermal_dp_max=%.17g invalid_state=%g "
        "momentum_recorrection=%s step_committed=0\n",
        thermal_global[0], thermal_global[1], thermal_global[2],
        thermal_global[3], endpoint ? "audit" : "pending");
  if (thermal_global[3] != 0 ||
      // At fixed p0, h/Y changes density; the following pressure
      // projection restores continuity before the terminal audit.
      (!fixed_eos && cold_outer > 0 && thermal_global[1] >
       128 * std::numeric_limits<double>::epsilon()))
    return {StatusCode::invalid_plan, 17819};

  return status;
}

}  // namespace hundun
