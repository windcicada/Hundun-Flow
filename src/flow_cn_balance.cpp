// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_diffusion_detail.hpp"
#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::convective_cfl_acceptance_status;
using plan_detail::kProductBinding;

Status ProductDriver::Impl::Trial::finish_cn_flux(CnSweep& cn, int outer_rank, const double (&final_global)[6]) {
  const auto flux_hash = [](ConstFaceFluxView flux) {
    std::uint64_t hash = 1469598103934665603ULL;
    for (auto face : {flux.x, flux.y, flux.z})
      for (int z = 0; z < face.extents.z; ++z)
        for (int y = 0; y < face.extents.y; ++y)
          for (int x = 0; x < face.extents.x; ++x) {
            const double value = face.unchecked({x, y, z});
            std::uint64_t bits{};
            std::memcpy(&bits, &value, sizeof(bits));
            hash = (hash ^ bits) * 1099511628211ULL;
          }
    return hash;
  };
  const double pending_begin = MPI_Wtime();
  const auto accepted_hash = flux_hash(accepted_flux);
  status = run.final_flux_writer.begin_pending(
      run.transaction, product.final_flux, run.pending_flux);
  if (status)
    status = run.final_flux_writer.copy_pending(as_const(provisional_flux),
                                            run.pending_flux);
  status = product.reductions.consensus(status);
  if (!status)
    return status;
  const RevisionSourceId reference_source =
      static_cast<RevisionSourceId>(product.layers.field_count() + 1U);
  status = run.transaction.bind_dependency(
      {reference_source,
       pressure_reference_certificate.pressure_reference});
  std::size_t dependency{};
  for (auto field : {product.fields.rho, product.fields.velocity,
                     product.fields.pressure, product.fields.enthalpy,
                     product.fields.temperature})
    run.final_dependencies[dependency++] = {
        AttemptTransaction::field_revision_source(field),
        run.transaction.trial_revision(field)};
  for (std::size_t slot = 0; slot < product.fields.scalars.size();
       ++slot)
    if (product.fields.scalar_roles[slot] ==
        TransportedScalarRole::species) {
      auto field = product.fields.scalars[slot];
      run.final_dependencies[dependency++] = {
          AttemptTransaction::field_revision_source(field),
          run.transaction.trial_revision(field)};
    }
  run.final_dependencies[dependency++] = {
      reference_source,
      pressure_reference_certificate.pressure_reference};
  if (dependency != run.final_dependencies.size())
    status = {StatusCode::invalid_plan, 17827};
  if (status)
    status = run.final_flux_writer.preflight_publish_pending(
        {run.final_dependencies.data(), run.final_dependencies.size()},
        run.pending_flux);
  const auto published_revision = run.pending_flux.revision();
  ConstFaceFluxView cold_final_flux;
  status = product.reductions.consensus(status);
  if (status)
    status = run.final_flux_writer.publish_pending(
        {run.final_dependencies.data(), run.final_dependencies.size()},
        run.pending_flux);
  if (status)
    status = run.final_flux_writer.published_pending(run.transaction,
                                                 cold_final_flux);
  status = product.reductions.consensus(status);
  if (!status)
    return status;
  // copy_pending preserved the face values used by the terminal
  // equations. Bind the same coefficients to their published revision.
  cn.mixture_faces.face_flux=cold_final_flux.revision;
  ConstFaceFluxView current;
  if (status)
    status = run.final_flux_writer.committed(product.final_flux, current);
  if (status && (flux_hash(current) != accepted_hash ||
                 current.revision != accepted_flux.revision))
    status = {StatusCode::invalid_plan, 17828};
  status = product.reductions.consensus(status);
  double pending_s = MPI_Wtime() - pending_begin, max_pending_s{};
  MPI_Allreduce(&pending_s, &max_pending_s, 1, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  if (outer_rank == 0)
    std::fprintf(
        stdout,
        "cold_pending_flux status=%u/%u pending_revision=%llu "
        "accepted_revision=%llu dependencies=%zu staged=1 published=1 "
        "committed_unchanged=%d seconds=%.17g step_committed=0\n",
        unsigned(status.code), status.detail,
        (unsigned long long)published_revision,
        (unsigned long long)accepted_flux.revision, dependency,
        int(bool(status)), max_pending_s);
  if (!status)
    return status;

  // Certify the exact published pending flux, with both global CFL
  // winners carrying the terms used in the cell formula.
  const Int3 global_cells = product.geometry.global_cells();
  std::array<ReductionMaximumLocation, 3U> local_cfl{}, global_cfl{};
  const std::array<std::uint8_t, 6U> active_faces{1, 1, 1, 1, 1, 1};
  double local_continuity = 0.0;
  double max_eddy_heat{}, max_heat_defect{};
  const double pr = product.turbulence.turbulent_prandtl();
  for (int z = 0; z < cells.z && status; ++z)
    for (int y = 0; y < cells.y && status; ++y)
      for (int x = 0; x < cells.x; ++x) {
        const Int3 c{x, y, z};
        const Int3 global{x + product.patch.begin.x,
                          y + product.patch.begin.y,
                          z + product.patch.begin.z};
        if (product.topology &&
            !product.topology->is_fluid_global(global))
          continue;
        const double volume =
            detail::cell_volume(product.equations.kernels(), c);
        const double rho = trial_density.unchecked(c, 0U);
        const std::array<double, 6U> fluxes{
            cold_final_flux.x.unchecked(c),
            cold_final_flux.x.unchecked({x + 1, y, z}),
            cold_final_flux.y.unchecked(c),
            cold_final_flux.y.unchecked({x, y + 1, z}),
            cold_final_flux.z.unchecked(c),
            cold_final_flux.z.unchecked({x, y, z + 1})};
        detail::CellConvectiveCflResult cfl;
        if (detail::evaluate_cell_convective_cfl(
                rho, volume, fluxes, active_faces, step.dt, cfl) !=
            detail::CellConvectiveCflStatus::success) {
          status = {StatusCode::numerical_failure, 17825U};
          break;
        }
        const std::uint64_t gid =
            (std::uint64_t(global.z) * global_cells.y + global.y) *
                global_cells.x +
            global.x;
        for (std::size_t index = 0U; index < local_cfl.size();
             ++index) {
          const double value = index == 0U ? cfl.out : index == 1U ? cfl.absolute : cfl.directional_max;
          auto &winner = local_cfl[index];
          if (!winner.valid || value > winner.value ||
              (value == winner.value && gid < winner.global_location))
            winner = {true,
                      value,
                      gid,
                      outer_rank,
                      {cfl.out, cfl.absolute, cfl.density_volume,
                       cfl.outgoing_mass_flow, cfl.absolute_mass_flow,
                       cfl.directional_max, cfl.maximum_face_mass_flow}};
        }
        const double continuity =
            (rho - equation_state.density.accepted.unchecked(c, 0U)) *
                volume / step.dt +
            fluxes[1] - fluxes[0] + fluxes[3] - fluxes[2] + fluxes[5] -
            fluxes[4] - volume*detail::mass_source_rate(coupled_mass_source,c);
        if (molecular_conductivity.base) {
          const double cp = heat_capacity.unchecked(c, 0);
          const double excess = conductivity.unchecked(c, 0) -
                                molecular_conductivity.unchecked(c, 0);
          const double eddy = effective_viscosity.unchecked(c, 0) -
                              molecular_viscosity.unchecked(c, 0);
          max_eddy_heat = std::max(max_eddy_heat, excess);
          max_heat_defect = std::max(max_heat_defect,
              std::abs(excess - detail::eddy_conductivity(cp, eddy, pr)));
        }
        local_continuity =
            std::max(local_continuity,
                     std::abs(continuity) * step.dt / (rho * volume));
      }
  status = product.reductions.consensus(status);
  if (status)
    status = product.reductions.checked_max_locations(
        {local_cfl.data(), local_cfl.size()},
        {global_cfl.data(), global_cfl.size()});
  const double local_max[]{local_continuity, max_eddy_heat, max_heat_defect};
  double global_max[3]{};
  const auto nmax = molecular_conductivity.base ? 3U : 1U;
  if (status)
    status = product.reductions.checked_max({local_max, nmax}, {global_max, nmax});
  if (!status)
    return status;
  report.continuity_residual = global_max[0];
  if (!outer_rank && molecular_conductivity.base)
    std::fprintf(stdout, "gas_heat target=transport_balance Pr_t=%.17g "
                 "max_lambda_t_W_m_K=%.17g max_defect_W_m_K=%.17g step_committed=0\n",
                 pr, global_max[1], global_max[2]);
  const auto cfl_witness = [&](const ReductionMaximumLocation &winner) {
    ConvectiveCflFailureWitness witness;
    if (!winner.valid)
      return witness;
    const auto plane = std::uint64_t(global_cells.x) * global_cells.y;
    witness.valid = true;
    witness.global_cell = {
        static_cast<int>(winner.global_location % global_cells.x),
        static_cast<int>((winner.global_location / global_cells.x) %
                         global_cells.y),
        static_cast<int>(winner.global_location / plane)};
    witness.rank = winner.rank;
    witness.out = winner.payload[0U];
    witness.absolute = winner.payload[1U];
    witness.density_volume = winner.payload[2U];
    witness.outgoing_mass_flow = winner.payload[3U];
    witness.absolute_mass_flow = winner.payload[4U];
    witness.directional = winner.payload[5U];
    witness.maximum_face_mass_flow = winner.payload[6U];
    return witness;
  };
  auto &cfl_certificate = report.committed_convective_cfl;
  cfl_certificate.plan = detail::product_mix(
      product.equations.fingerprint(), product.midpoint_enthalpy
          ? UINT64_C(0x434e544845524d31) : UINT64_C(0x434e4245434f4c44));
  cfl_certificate.correction_state = detail::product_mix(
      cfl_certificate.plan, run.transaction.attempt_identity());
  cfl_certificate.density = trial_density.revision;
  cfl_certificate.final_flux = cold_final_flux.revision;
  cfl_certificate.density_storage = trial_density.storage_identity;
  cfl_certificate.density_revision_domain =
      trial_density.revision_domain;
  cfl_certificate.face_flux_storage =
      cold_final_flux.x.storage_identity;
  cfl_certificate.face_flux_revision_domain =
      cold_final_flux.x.revision_domain;
  cfl_certificate.density_view_identity = {as_const(trial_density)};
  cfl_certificate.face_flux_view_identity = {cold_final_flux};
  cfl_certificate.activity_collective =
      pressure_energy_activity.collective_fingerprint;
  cfl_certificate.dt = step.dt;
  cfl_certificate.out_max = global_cfl[0U].value;
  cfl_certificate.absolute_max = global_cfl[1U].value;
  cfl_certificate.limit = product.time.spec().convective_cfl_limit();
  cfl_certificate.definition = product.time.spec().convective_cfl_definition;
  cfl_certificate.directional_max = global_cfl[2U].value;
  cfl_certificate.directional_winner = cfl_witness(global_cfl[2U]);
  cfl_certificate.out_winner = cfl_witness(global_cfl[0U]);
  cfl_certificate.absolute_winner = cfl_witness(global_cfl[1U]);
  if (cfl_certificate.out_max >
      cfl_certificate.limit *
          (1.0 + 64.0 * std::numeric_limits<double>::epsilon()))
    cfl_certificate.failure_witness = {true, cfl_certificate.out_winner,
                                       cfl_certificate.absolute_winner};
  status = product.reductions.consensus(
      cfl_certificate.valid()
          ? Status{}
          : Status{StatusCode::invalid_plan, 17826U});
  if (!status)
    return status;
  report.committed_convective_cfl_out_max = cfl_certificate.out_max;
  report.committed_convective_cfl_abs_max =
      cfl_certificate.absolute_max;
  report.committed_convective_cfl_limit = cfl_certificate.limit;
  report.final_flux_revision = cold_final_flux.revision;
  status = convective_cfl_acceptance_status(product.time.spec().control,
                                            cfl_certificate.admitted_max(),
                                            cfl_certificate.limit);
  if (!status)
    return status;

  const BdfCoefficients cold_be{1 / step.dt, -1 / step.dt, 0, 1};
  const double balance_begin = MPI_Wtime();
  status = detail::collect_terminal_equations(
      product.equations.kernels(), equation_state, cold_be,
      cold_final_flux, as_const(momentum_residual),
      as_const(pressure_energy_r_e), pressure_energy_activity.cells,
      product.reductions, run.terminal_equations,
      product.geometry.global_cells(), product.patch, outer_rank,
      product.topology ? product.topology->interface_cells()
                       : Span<const std::uint32_t>{});
  if (status)
    status = runtime_write_view(product.fields.h_by_a,
                                momentum_low_order_rhs_delta);
  if (status)
    status = runtime_write_view(product.fields.pressure_energy_e_p,
                                pressure_energy_e_p);
  const bool species_transport=!dual_esf && (product.material ||
      product.reaction.interval_enabled() ||
      (product.reaction.mixing_enabled() && !product.spray.enabled()));
  if(status && species_transport) {
    status=port_rates.start(product.patch_inlets,product.boundary,cells,
                             pressure_energy_activity.cells,product.gas_phase(),1);
  }
  status=product.reductions.consensus(status);
  const auto statistical_balance=esf_energy_ledger.balance(enthalpy_sources[statistical_heat_slot].explicit_source_density);
  if (status)
    status = detail::collect_boundary_balance(
        product.equations.enthalpy(), product.equations.kernels(),
        product.schemes, product.boundary, equation_state, material,
        as_const(velocity_gradient), cold_be, cold_final_flux,
        pressure_energy_activity.cells, momentum_low_order_rhs_delta,
        pressure_energy_e_p, run.time.accepted_step(), run.balance_history,
        product.reductions, run.conservation, run.pending_balance,
        product.ibm_equations ? &*product.ibm_equations : nullptr,
        &cn.mixture_faces,false,dual_esf ? &statistical_balance : nullptr, phase_sources,
        product.midpoint_enthalpy ? &cn.midpoint : nullptr,port_rates.patches?&port_rates:nullptr);
  status = product.reductions.consensus(status);
  if (!status)
    return status;
  double balance_s = MPI_Wtime() - balance_begin, max_balance_s{};
  if(species_transport) {
    using Ledger=detail::CompositionBalanceLedger;
    Ledger mean_ledger;
    if (material.gas_diffusion) {
      const auto& measure=material.gas_diffusion->summary();
      const double local[]{measure.max_raw_sum,measure.max_defect,measure.max_mass_flux};
      double maximum[3]{};
      if (MPI_Allreduce(local,maximum,3,MPI_DOUBLE,MPI_MAX,run.communicator)!=MPI_SUCCESS)
        return {StatusCode::invalid_plan,kProductBinding};
      if (!outer_rank)
        std::fprintf(stdout,"mixture_diffusion target=transport max_raw_sum_J_kg_m2_s=%.17g "
                    "max_sum_J_kg_m2_s=%.17g max_independent_J_kg_m2_s=%.17g\n",
                    maximum[0],maximum[1],maximum[2]);
    }
    const auto phase=product.gas_phase();
    status=mean_ledger.initialize(*phase.identity,phase.independent,phase.closure,
        1,step.generation,step.dt,false);
    const auto chemistry=product.reaction.contributions();
    if(chemistry.size!=(product.material?0:run.species_trial.size()))
      status={StatusCode::invalid_plan,kProductBinding};
    FieldView gamma;
    if(status)status=runtime_write_view(product.fields.scalar_diffusivity,gamma);
    status=product.reductions.consensus(status);if(!status)return status;
    std::size_t i{};
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
      if(pressure_energy_activity.cells.size && !pressure_energy_activity.cells.data[i])continue;
      const Int3 c{x,y,z};
      const double volume=detail::cell_volume(product.equations.kernels(),c);
      const double before=rho_history.accepted.unchecked(c,0),after=trial_density.unchecked(c,0);
      mean_ledger.add_total_storage(volume,before,after);
      // Independent gas-phase deposition is registered separately from
      // homogeneous chemistry. The last species follows total phase mass.
      if(product.spray.enabled())
        mean_ledger.add_total(Ledger::phase,static_cast<long double>(volume)*
            spray_mass.unchecked(c,0));
      for(std::size_t j=0;j<run.species_trial.size();++j) {
        mean_ledger.add_storage(j,volume,before,after,
            run.species_history[j].accepted.unchecked(c,0),run.species_trial[j].unchecked(c,0));
        // Record the actual registered source: reweighted interval
        // chemistry or the accepted-state PaSR source. Do not infer
        // chemistry or transport from a residual closure identity.
        if(product.spray.enabled())
          mean_ledger.add(j,Ledger::phase,static_cast<long double>(volume)*
              spray_sources[j].unchecked(c,0));
        if(!product.material)
          mean_ledger.add(j,Ledger::chemistry,static_cast<long double>(volume)*
              chemistry.data[j].explicit_source_density.unchecked(c,0));
      }
    }
    mean_ledger.add_total(Ledger::transport,Ledger::flux_sum(
        product.equations.kernels(),cold_final_flux,pressure_energy_activity.cells));
    for(std::size_t j=0;j<run.species_trial.size() && status;++j) {
      const auto& spec=*product.equations.species().spec(j);
      for(int z=-1;z<=cells.z;++z)for(int y=-1;y<=cells.y;++y)for(int x=-1;x<=cells.x;++x) {
        if((x<0 || x>=cells.x)+(y<0 || y>=cells.y)+(z<0 || z>=cells.z)>1)continue;
        const Int3 c{x,y,z};const double mu=molecular_viscosity.unchecked(c,0);
        gamma.unchecked(c,0)=detail::schmidt_coefficient(mu, std::max(0., effective_viscosity.unchecked(c,0)-mu), spec);
      }
      // The interval reactor retains a pre-reaction transport state;
      // frozen PaSR uses the final species in its BE equation. Export
      // that same equation's face operator and IBM faces. The terminal
      // row coefficients are dead scratch at this point.
      auto species_faces=cn.mixture_faces;
      if (material.gas_diffusion) species_faces.species_flux=material.gas_diffusion->faces(j);
      status=form_cartesian_mixture_transport_flux(product.equations.kernels(),
          species_faces,as_const(gamma),cold_final_flux,
          product.reaction.interval_enabled() ? run.scalar_remap->target_species(j) : as_const(run.species_trial[j]),
          {x_coefficient,y_coefficient,z_coefficient});
      if(status && product.ibm_equations)
        status=detail::IbmScalarTransport::constrain_flux(*product.ibm_equations,
            {detail::IbmScalarTransport::Quantity::independent_species,j},cold_final_flux,
            {x_coefficient,y_coefficient,z_coefficient});
      if(status) {
        const ConstFaceFluxView flux{as_const(x_coefficient),as_const(y_coefficient),
            as_const(z_coefficient),cold_final_flux.revision};
        port_rates.species(j,flux);
        mean_ledger.hold_transport(j,Ledger::flux_sum(
            product.equations.kernels(),flux,pressure_energy_activity.cells));
        // Pressure transport is already included in the final flux.
        mean_ledger.add_pressure(j,0);
      }
    }
    status=product.reductions.consensus(status);if(!status)return status;
    status=mean_ledger.finish(product.reductions,run.conservation,&product.esf.fuels());
    if(!status)return status;
  }
  if(esf_composition_ledger.active()) {
    using Ledger=detail::CompositionBalanceLedger;
    const auto initial_density=esf_ledger_initial_density;
    const auto mapping=product.reaction.species_indices();
    const auto fields=product.fields.esf_fields.size();
    std::size_t i{};
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x,++i) {
      if(pressure_energy_activity.cells.size && !pressure_energy_activity.cells.data[i])continue;
      const Int3 cell{x,y,z};
      const double volume=detail::cell_volume(product.equations.kernels(),cell);
      const double initial=initial_density.unchecked(cell,0),current=trial_density.unchecked(cell,0);
      esf_composition_ledger.add_total_storage(volume,initial,current);
      const long double density_rate=static_cast<long double>(volume)*(static_cast<long double>(current)-initial)/step.dt;
      esf_composition_ledger.add_total(Ledger::density_update,density_rate);
      for(std::size_t c=0;c<run.species_trial.size();++c) {
        // Physical composition is the ensemble, rather than the
        // separately rounded cache used by material queries. Average
        // the original tuples in the ledger's accumulation precision.
        long double initial_mean{},current_mean{};
        for(std::size_t f=0;f<fields;++f) {
          initial_mean+=esf_ledger_initial_fields[f].unchecked(cell,mapping.data[c]);
          current_mean+=esf_trial[f].unchecked(cell,mapping.data[c]);
        }
        esf_composition_ledger.add_storage(c,volume,initial,current,
            initial_mean/fields,current_mean/fields);
        esf_composition_ledger.add(c,Ledger::density_update,density_rate*current_mean/fields);
      }
    }
    status=esf_composition_ledger.finish(product.reductions,run.conservation,&product.esf.fuels());
    if(status)for(const auto& species:run.conservation.species_balance) {
      if(outer_rank==0)std::fprintf(stdout,
          "esf_species_balance species=%s defect_kg_s=%.17g relative=%.17g limit=1e-6 storage_roundoff_bound=%.17g roundoff_applied=%d revision=%llu step_committed=0\n",
          species.name.c_str(),species.defect,species.relative_defect,
          species.storage_roundoff_bound,int(species.roundoff_applied),
          static_cast<unsigned long long>(run.conservation.composition_revision));
      if(outer_rank==0 && product.esf.deterministic())std::fprintf(stdout,
          "split_species_balance species=%s advective=%.17g density_update=%.17g transport_residual=%.17g unexplained=%.17g step_committed=0\n",
          species.name.c_str(),species.advective_conversion,species.density_update,
          species.transport_equation_residual,species.unexplained_defect);
      if(product.esf.deterministic() && !strict_esf ? !Ledger::split_admissible(species) :
          ((!dual_esf || strict_esf) && !Ledger::admissible(species)))
        status={StatusCode::numerical_failure,17861};
    }
    if(status)for(const auto& element:run.conservation.element_balance) {
      if(outer_rank==0)std::fprintf(stdout,
          "esf_element_balance element=%s defect_kmol_s=%.17g relative=%.17g limit=1e-6 storage_roundoff_bound=%.17g roundoff_applied=%d revision=%llu step_committed=0\n",
          element.name.c_str(),element.defect,element.relative_defect,
          element.storage_roundoff_bound,int(element.roundoff_applied),
          static_cast<unsigned long long>(run.conservation.composition_revision));
      if(product.esf.deterministic() && !strict_esf ? !Ledger::split_admissible(element) :
          ((!dual_esf || strict_esf) && !Ledger::admissible(element)))
        status={StatusCode::numerical_failure,17861};
    }
    status=product.reductions.consensus(status);if(!status)return status;
  }
  MPI_Allreduce(&balance_s, &max_balance_s, 1, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  if (outer_rank == 0)
    std::fprintf(stdout,
                 "cold_final_balance status=%u/%u mass_defect=%.17g "
                 "energy_defect=%.17g mass_out=%.17g pending_valid=%d "
                 "seconds=%.17g temporal=%s step_committed=0\n",
                 unsigned(status.code), status.detail,
                 run.conservation.mass_balance_defect,
                 run.conservation.total_energy_balance_defect,
                 run.conservation.mass_outflow, int(run.pending_balance.valid),
                 max_balance_s,product.midpoint_enthalpy ? "CN" : "BE");

  const double decomposition_begin = MPI_Wtime();
  const auto integrate_fluid = [&](ConstFieldView field) {
    long double sum{};
    std::size_t flat{};
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x, ++flat) {
          Int3 c{x, y, z};
          if (pressure_energy_activity.cells.size &&
              pressure_energy_activity.cells.data[flat] == 0)
            continue;
          sum += static_cast<long double>(detail::cell_volume(
                     product.equations.kernels(), c)) *
                 field.unchecked(c, 0);
        }
    return static_cast<double>(sum);
  };
  double parts[4]{};
  for (int z = 0; z < cells.z && status; ++z)
    for (int y = 0; y < cells.y && status; ++y)
      for (int x = 0; x < cells.x; ++x) {
        Int3 c{x, y, z};
        double w{};
        status = detail::cartesian_viscous_heating(
            product.equations.kernels(), equation_state.velocity.trial,
            as_const(velocity_gradient), material.effective_viscosity,
            c, w, true);
        if (!status)
          break;
        pressure_energy_e_p.unchecked(c, 0) = w;
      }
  if (status && product.ibm_equations)
    status = product.ibm_equations->correct_viscous_heating(
        equation_state.velocity.trial, as_const(velocity_gradient),
        equation_state.density.trial, material.molecular_viscosity,
        material.effective_viscosity, &product.turbulence,
        pressure_energy_e_p, full_box, true);
  status = product.reductions.consensus(status);
  if (!status)
    return status;
  parts[0] = integrate_fluid(as_const(pressure_energy_e_p));
  const auto thermal_coordinate = product.unity_lewis_enthalpy
      ? thermal_h(cn) : thermal_T(cn);
  const auto thermal_coefficient = product.unity_lewis_enthalpy
      ? material.enthalpy_diffusivity : material.thermal_conductivity;
  const std::array<ConstFieldView, 1> reads{
      thermal_coordinate};
  const std::array<FieldView, 1> writes{pressure_energy_e_p};
  status = cartesian_diffusion(product.equations.kernels(),
                               thermal_coefficient,
                               {{reads.data(), reads.size()},
                                {writes.data(), writes.size()},
                                full_box,
                                0,
                                0,
                                1,
                                0,
                                nullptr});
  if (status && product.ibm_equations)
    status =
        product.ibm_equations->correct_impermeable_scalar_diffusion(
            thermal_coordinate,
            thermal_coefficient, pressure_energy_e_p);
  if (status)
    status = detail::apply_heat_flux_boundary(
        product.equations.enthalpy(), product.equations.kernels(),
        thermal_coordinate, thermal_coefficient, full_box, pressure_energy_e_p,
        pressure_energy_activity.cells);
  status = product.reductions.consensus(status);
  if (!status)
    return status;
  if (material.solid_heat)
    material.solid_heat->add_rate(pressure_energy_e_p);
  parts[1] = integrate_fluid(as_const(pressure_energy_e_p));
  zero_field(pressure_energy_e_p);
  status = detail::MixtureEnthalpyDiffusion::add_rate(
      product.equations.enthalpy(), equation_state, material,
      product.ibm_equations ? &*product.ibm_equations : nullptr,
      full_box, pressure_energy_e_p);
  status = product.reductions.consensus(status);
  if (!status)
    return status;
  parts[2] = integrate_fluid(as_const(pressure_energy_e_p));
  long double temporal{};
  std::size_t flat{};
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x, ++flat) {
        Int3 c{x, y, z};
        if (pressure_energy_activity.cells.size &&
            pressure_energy_activity.cells.data[flat] == 0)
          continue;
        const long double now =
            static_cast<long double>(
                equation_state.density.trial.unchecked(c, 0)) *
                (equation_state.enthalpy.trial.unchecked(c, 0) +
                 static_cast<long double>(detail::kinetic_energy(
                     equation_state.velocity.trial, c))) -
            equation_state.eos_pressure(equation_state.pressure_reference,
                equation_state.pressure_perturbation.trial.unchecked(c, 0));
        const long double old =
            static_cast<long double>(
                equation_state.density.accepted.unchecked(c, 0)) *
                (equation_state.enthalpy.accepted.unchecked(c, 0) +
                 static_cast<long double>(detail::kinetic_energy(
                     equation_state.velocity.accepted, c))) -
            equation_state.eos_pressure(equation_state.accepted_pressure_reference,
                equation_state.pressure_perturbation.accepted.unchecked(c, 0));
        temporal += (now - old) / step.dt *
                    detail::cell_volume(product.equations.kernels(), c);
      }
  parts[3] = static_cast<double>(temporal);
  double global_parts[4]{};
  MPI_Allreduce(parts, global_parts, 4, MPI_DOUBLE, MPI_SUM,
                run.communicator);
  double decomp_s = MPI_Wtime() - decomposition_begin, max_decomp_s{};
  MPI_Allreduce(&decomp_s, &max_decomp_s, 1, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  if (outer_rank == 0)
    std::fprintf(
        stdout,
        "cold_energy_decomposition viscous_volume=%.17g "
        "viscous_boundary=%.17g conduction_volume=%.17g "
        "conduction_boundary=%.17g species_heat_volume=%.17g "
        "species_heat_boundary=%.17g temporal_cellwise=%.17g "
        "temporal_inventory=%.17g enthalpy_out=%.17g kinetic_out=%.17g "
        "energy_row_sum=%.17g seconds=%.17g step_committed=0\n",
        global_parts[0], run.conservation.viscous_work_input,
        global_parts[1], run.conservation.conductive_heat_input,
        global_parts[2], run.conservation.species_enthalpy_diffusion_input,
        global_parts[3], run.conservation.total_energy_bdf_rate,
        run.conservation.enthalpy_outflow,
        run.conservation.kinetic_energy_outflow,
        run.terminal_equations.energy_signed, max_decomp_s);
  if (std::abs(global_parts[1] - run.conservation.conductive_heat_input) >
      1e-9)
    return {StatusCode::numerical_failure, 17835};
  // The endpoint rate rebuild samples reacted gas. Keep the heat that
  // actually entered the accepted transport equation before that refresh.
  if (material.solid_heat) {
    status=plan_detail::product_local_stage(run.communicator,[&]() -> Status {
      run.conservation.internal_walls=material.solid_heat->walls.zones;
      return {};
    });
    if (!status) return status;
  }
  if(port_rates.patches) port_rates.publish(run.conservation);
  return finish_cn_rates(cn, outer_rank, final_global, reference_source, cold_final_flux, cold_be);
}

}  // namespace hundun
