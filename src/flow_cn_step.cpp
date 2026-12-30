// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_diffusion_detail.hpp"
#include "flow_trial_detail.hpp"
#include "app_advance_detail.hpp"

namespace hundun {

using plan_detail::append_scalar_halo_views;
using plan_detail::boundary_owner_cell;
using plan_detail::kCoupledStateC1Stage;
using plan_detail::kLocalFlux;
using plan_detail::kPdfProjection;
using plan_detail::kProductBinding;

Status ProductDriver::Impl::Trial::solve_cn(SolverWorkspace& equation_workspace, LinearSolveControl& equation_solve) {
  detail::LocalPhaseTimer<kCnPhaseNames.size()> phase_timer(run.cn_phase_nanoseconds);
  CnSweep cn{equation_workspace, equation_solve, phase_timer};
  report.cold.active = true;
  report.cold.independent_species_count =
      static_cast<std::uint32_t>(run.species_trial.size());
  report.cold.passive_scalar_count=static_cast<std::uint32_t>(run.passive_trial.size());
  report.cold.midpoint_passive=!run.passive_trial.empty();
  report.cold.stopping = product.cold_stopping;
  report.cold.reference_outer_iterations = product.reference_outer_iterations;
  report.cold.pdf_before_flow = dual_esf && !strict_esf;
  report.cold.midpoint_enthalpy = product.midpoint_enthalpy;
  report.cold.pressure_iccg = !dual_esf && product.piso.pressure_algorithm() == LinearAlgorithm::pcg;
  // Prerequisite failure can leave the equation histories unbound. Keep
  // its original cause and let the shared finish path prepare rollback.
  if (!status) return status;
  cn.reference_stopping = product.cold_stopping.has_value();
  cn.reference_momentum_scale = 0.;
  cn.checked_momentum = false;
  if (dual_esf) {
    const char* flag=std::getenv("HF_P6_MOMENTUM");
    const double opt_out=flag && flag[0]=='1' && !flag[1] ? 0. : 1.;
    double any_opt_out{};
    status=product.reductions.checked_max({&opt_out,1},{&any_opt_out,1});
    if(!status)return status;
    cn.checked_momentum=any_opt_out==0.;
  }
  // CN exits before PISO candidate evaluation. Its preallocated rho/T
  // buffers are dormant here; alias them as h_mid/T_mid without extending
  // persistent fields, Restart storage or the resource budget.
  cn.mid_h = pressure_energy_candidate_density;
  cn.mid_T = pressure_energy_candidate_temperature;
  cn.mid_h.field = product.fields.enthalpy;
  cn.mid_T.field = product.fields.temperature;
  cn.midpoint = {as_const(cn.mid_h),as_const(cn.mid_T)};

  // This branch returns before the PISO enthalpy reconstruction. Its
  // preallocated face workspace holds the common scalar conductance.
  cn.mixture_workspace = {energy_fixed_x_enthalpy,
      energy_fixed_y_enthalpy,energy_fixed_z_enthalpy,step.generation};

  cn.mixture_species = std::vector<ConstFieldView>(run.species_trial.size());
  cn.mixture_energy_residual = std::vector<double>(run.species_trial.empty() ? 0U :
      std::size_t(cells.x)*cells.y*cells.z,0.0);
  cn.mixture_composition = std::vector<double>(run.species_trial.size());

  for (unsigned f=0; f<6; ++f) {
    const auto face=static_cast<CartesianFace>(f);
    const BoundaryFacePlan* plan=nullptr;
    if (product.boundary.face(face,plan) && plan && plan->local_owner && !plan->periodic)
      cn.mixture_reflected_faces[f]=product.boundary.has_thermophysical_inlet_face(face) ||
          plan->flow_kind==BoundaryKind::pressure_outlet ||
          plan->thermal_kind==BoundaryKind::isothermal_wall;
  }

  std::vector<std::uint8_t> nascent_species_reference;
  {
    const detail::CnReference packet(run.species_history.size());
    // ewt/ewt_pdf run before the REFERENCE PDF/flow updates. Freeze the
    // conservative maxima of the accepted state. Initially absent
    // components use the first resolved response, frozen below.
    std::vector<double> local(packet.size(), 0.0);
    std::vector<double> global(local.size(), 0.0);
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x) {
          const Int3 c{x, y, z};
          const double rho = equation_state.density.accepted.unchecked(c, 0);
          const double p = product.thermodynamics.eos_pressure(run.pressure_reference +
              equation_state.pressure_perturbation.accepted.unchecked(c, 0));
          const double speed = std::hypot(
              equation_state.velocity.accepted.unchecked(c, 0),
              equation_state.velocity.accepted.unchecked(c, 1),
              equation_state.velocity.accepted.unchecked(c, 2));
          const double mach = speed * std::sqrt(rho / p);
          if (!(rho > 0.0) || !(p > 0.0) || !std::isfinite(mach))
            local.back() = 1.0;
          else
            local[packet.mach] = std::max(local[packet.mach], mach);
          if (!cn.reference_stopping && !dual_esf) continue;
          for (unsigned k = 0; k < 3; ++k)
            local[k] = std::max(local[k], std::abs(rho *
                equation_state.velocity.accepted.unchecked(c, k)));
          local[3] = std::max(local[3], std::abs(rho *
              equation_state.enthalpy.accepted.unchecked(c, 0)));
          double sum{};
          for (std::size_t j = 0; j < run.species_history.size(); ++j) {
            const double q = run.species_history[j].accepted.unchecked(c, 0);
            sum += q;
            local[4 + j] = std::max(local[4 + j], std::abs(rho * q));
          }
          local[4 + run.species_history.size()] = std::max(
              local[4 + run.species_history.size()], std::abs(rho * (1.0 - sum)));
        }
    // Fixed inlet composition is part of the reference state, including
    // species entering an initially species-free interior. Evaluate the
    // prescribed face value from the accepted scalar boundary closure.
    if (cn.reference_stopping) {
      for (unsigned face_id = 0; face_id < 6U; ++face_id) {
        const auto face = static_cast<CartesianFace>(face_id);
        const BoundaryFacePlan* face_plan{};
        if (!product.boundary.face(face, face_plan) || !face_plan ||
            !face_plan->local_owner ||
            !product.boundary.has_thermophysical_inlet_face(face)) continue;
        const unsigned axis = face_id / 2U;
        const bool high = (face_id & 1U) != 0U;
        const int inner_count = axis == 0U ? cells.y : cells.x;
        const int outer_count = axis == 2U ? cells.y : cells.z;
        for (int outer = 0; outer < outer_count; ++outer)
          for (int inner = 0; inner < inner_count; ++inner) {
            const Int3 owner = boundary_owner_cell(face, cells, inner, outer);
            if (product.boundary.wall_background(face,owner)) continue;
            if (product.topology && !product.topology->is_fluid_global(
                {owner.x + product.patch.begin.x, owner.y + product.patch.begin.y,
                 owner.z + product.patch.begin.z})) continue;
            Int3 ghost = owner;
            if (axis == 0U) ghost.x = high ? cells.x : -1;
            if (axis == 1U) ghost.y = high ? cells.y : -1;
            if (axis == 2U) ghost.z = high ? cells.z : -1;
            const int normal = high ? (axis == 0U ? cells.x : axis == 1U ? cells.y : cells.z) : 0;
            const double rho = equation_state.density.accepted.unchecked(ghost, 0);
            double sum{};
            for (std::size_t j = 0; j < run.species_history.size(); ++j) {
              const auto field = run.species_history[j].accepted;
              const double q = detail::interpolate_face(product.equations.kernels(),
                  static_cast<CartesianAxis>(axis), normal,
                  field.unchecked(high ? owner : ghost, 0),
                  field.unchecked(high ? ghost : owner, 0));
              sum += q;
              local[4 + j] = std::max(local[4 + j], std::abs(rho * q));
            }
            local[4 + run.species_history.size()] = std::max(
                local[4 + run.species_history.size()], std::abs(rho * (1.0 - sum)));
          }
      }
    }
    if (cn.reference_stopping) {
      const auto& inlets = product.patch_inlets;
      for (std::size_t inlet = 0; inlet < inlets.patches.size(); ++inlet) {
        const double rho = inlets.inlet_density[inlet];
        double sum{};
        for (std::size_t j = 0; j < run.species_history.size(); ++j) {
          const double q = inlets.independent_species[inlet][j];
          sum += q;
          local[4 + j] = std::max(local[4 + j], std::abs(rho * q));
        }
        local[4 + run.species_history.size()] = std::max(
            local[4 + run.species_history.size()], std::abs(rho * (1.0 - sum)));
      }
    }
    status = product.reductions.checked_max({local.data(), local.size()},
                                            {global.data(), global.size()});
    if (!status) return status;
    if (global.back() != 0.0)
      return {StatusCode::numerical_failure, 17852U};
    cn.reference_momentum_tvd = detail::cold_momentum_uses_tvd(global[packet.mach]);
    int rank{};
    MPI_Comm_rank(run.communicator, &rank);
    if (rank == 0)
      std::fprintf(stdout,
          "cold_momentum_policy accepted_isothermal_Mach_max=%.17g "
          "tvd=%d threshold=0.60 base=central2 scope=global_step\n",
          global[packet.mach], int(cn.reference_momentum_tvd));
    cn.reference_momentum_scale=std::max(1e-15,std::hypot(global[0],global[1],global[2]))/
        (product.cold_stopping ? product.cold_stopping->reference_time : step.dt);
    cn.quiescent_reference_pending = (cn.reference_stopping || product.esf.deterministic()) &&
        std::hypot(global[0],global[1],global[2])<=1e-15;
    if (cn.reference_stopping) {
      const double reference_time = product.cold_stopping->reference_time;
      report.cold.momentum_reference_scale =
          std::max(1e-15, std::hypot(global[0], global[1], global[2])) / reference_time;
      report.cold.enthalpy_reference_scale = std::max(1e-15, global[3]) / reference_time;
      report.cold.species_reference_scales.resize(run.species_history.size() + 1U);
      for (std::size_t j = 0; j < report.cold.species_reference_scales.size(); ++j)
        report.cold.species_reference_scales[j] = std::max(1e-15, global[4 + j]) / reference_time;
      if (std::any_of(global.begin() + 4, global.begin() + packet.mach,
                      [](double value) { return value <= 1e-15; })) {
        nascent_species_reference.resize(run.species_history.size() + 1U);
        for (std::size_t j = 0; j < nascent_species_reference.size(); ++j)
          nascent_species_reference[j] = global[4 + j] <= 1e-15;
      }
      const auto finite_scale = [](double value) {
        return std::isfinite(value) && value > 0.0;
      };
      if (!finite_scale(report.cold.momentum_reference_scale) ||
          !finite_scale(report.cold.enthalpy_reference_scale) ||
          !std::all_of(report.cold.species_reference_scales.begin(),
                       report.cold.species_reference_scales.end(), finite_scale))
        return {StatusCode::numerical_failure, 17850U};
    }
  }

  cn.cold_energy_audit_tolerance = cn.reference_stopping
      ? product.cold_stopping->enthalpy : 1e-10;
  cn.cold_energy_tolerance = cn.cold_energy_audit_tolerance;
  // The full-step predictor may cross the local energy tolerance while
  // pressure work is still evolving. Avoid skipping h and paying for an
  // extra endpoint remap at that point. This only delays the candidate
  // audit. Both the equation and the global balance must still pass.

  // Only the opt-in full projection with local ESF sweeps uses this
  // predictor. No change to the transported fields or restart history.
  cn.coupled_predictor = strict_esf && cn.reference_stopping && product.reaction.enabled() &&
      (product.development_mask & kPdfProjection) &&
      (product.development_mask & kLocalFlux) &&
      product.equations.enthalpy().conservative_total_energy();
  cn.last_balance_scale = 0.;

  cn.conservative_energy_requested = {strict_esf};
  // Physical composition follows the complete random-field transport
  // and reactor state. Field0 remains REFERENCE's frozen noise-reduced
  // pressure anchor; pressure work shifts h0 and physical h together.

  // PDF transport/mixing/chemistry is complete before the flow sweeps.
  // Bind the frozen transport ledger and close its mean boundary trace once.
  // Flow pressure corrections never re-solve the random fields.
  if(dual_esf) {
    status=esf_energy_ledger.start_correction();
    if(esf_composition_ledger.active()){
      esf_composition_ledger.start_pressure();
      port_rates.start_pressure(accepted_flux);
    }
    const auto density=product.spray.enabled() ? as_const(post_rho) : rho_history.accepted;
    std::array<FieldView,UINT8_MAX> mean_scalars{};
    std::size_t si{},pi{};
    for(std::size_t j=0;j<product.fields.scalars.size();++j)
      mean_scalars[j]=product.fields.scalar_roles[j]==TransportedScalarRole::species
          ? run.species_trial[si++] : run.passive_trial[pi++];
    const auto heat_component=product.fields.esf_components-1;
    for(int z=-1;z<=cells.z;++z)for(int y=-1;y<=cells.y;++y)for(int x=-1;x<=cells.x;++x)
      if(int(x<0 || x>=cells.x)+int(y<0 || y>=cells.y)+int(z<0 || z>=cells.z)==1)
        esf_mean_anchor.unchecked({x,y,z},heat_component)=0;
    for(std::size_t f=0;f<product.fields.esf_fields.size() && status;++f) {
      status=close_esf_boundaries({&esf_trial[f],1},{},trial_enthalpy,
          {mean_scalars.data(),product.fields.scalars.size()},density,
          as_const(trial_velocity),attempt_pressure_reference);
      auto frame=esf_trial[f];frame.field=product.fields.esf_mean;
      HaloTicket ticket;
      status=product.esf_transport_halo.begin(178,{&frame,1},status,ticket);
      if(status)status=product.esf_transport_halo.finish(ticket,{&frame,1});
      auto h=as_const(esf_trial[f]);h.base+=heat_component*h.component_stride;
      h.components=1;h.field=product.fields.enthalpy;
      if(status)status=esf_energy_ledger.add_pressure(product.boundary,h,
          as_const(trial_velocity),accepted_flux,accepted_flux);
      if(esf_composition_ledger.active())
        for(std::size_t c=0;c<product.reaction.species_indices().size;++c)
          esf_composition_ledger.add_pressure(c,0);
      for(int z=-1;z<=cells.z;++z)for(int y=-1;y<=cells.y;++y)for(int x=-1;x<=cells.x;++x)
        if(int(x<0 || x>=cells.x)+int(y<0 || y>=cells.y)+int(z<0 || z>=cells.z)==1)
          esf_mean_anchor.unchecked({x,y,z},heat_component)+=h.unchecked({x,y,z},0)/product.fields.esf_fields.size();
    }
    status=product.reductions.consensus(status);if(!status)return status;
  }
  cn.report_ph = dual_esf && (product.development_mask & kLocalFlux);

  // Each scalar solve uses the same accepted history and current flux.
  cn.defer_enthalpy = false;
  cn.endpoint_attempted = false;

  double previous_energy_screen=std::numeric_limits<double>::infinity();
  const auto outer_limit = strict_esf && !product.reference_outer_iterations ? ColdCouplingReport::maximum_outer_iterations : product.reference_outer_iterations != 0U
      ? product.reference_outer_iterations : dual_esf ? 2U : ColdCouplingReport::maximum_outer_iterations;
  for (unsigned cold_outer = 0; cold_outer < outer_limit; ++cold_outer) {
    report.cold.outer_iterations = cold_outer + 1U;
    const double outer_begin = MPI_Wtime();
    if (cn.report_ph) {
      product.esf.begin_ph_report();
      cn.before_h = cn.after_h = 0.;
    }
    cn.phase_timer.phase(1);
    if ((product.development_mask & kPdfProjection) && cold_outer) {
      double gain{};
      // Nearly parallel increments can require large coefficients even
      // when the extrapolated state change is small. Bound that change
      // independently in the predictor before writing any field.
      const double weight_limit = cn.coupled_predictor ? 16. : 4.;
      status = detail::extrapolate_outer(cold_outer, product.esf.outer_history(),
          trial_density, trial_enthalpy, trial_velocity, provisional_flux,
          as_const(esf_mean_anchor), as_const(heat_capacity), as_const(trial_temperature),
          product.reductions, gain, weight_limit);
      if (!status) return status;
      int rank{};
      MPI_Comm_rank(run.communicator, &rank);
      if (rank == 0)
        std::fprintf(stdout, "cold_outer_predictor outer=%u weight_l1=%.9g step_committed=0\n",
                     cold_outer, gain);
    }
    cn.defer_enthalpy = false;
    status=solve_cold_scalars(cn, cold_outer, false);
    if(status && dual_esf && !strict_esf)status=solve_cold_passives(cn, as_const(provisional_flux));
    if (!status) return status;
    if (status) {
      const Status solved = solve_cn_momentum(cn);
      if (!solved) return solved;
    }
    if (status) {
      const Status solved = solve_cn_pressure(cn, cold_outer);
      if (!solved) return solved;
    }

    // At rest the accepted momentum reference is the numerical floor.
    // Freeze the first resolved flow response before auditing this step;
    // subsequent corrections cannot enlarge their own reference scale.
    if (cn.quiescent_reference_pending) {
      double local_momentum[3]{}, global_momentum[3]{};
      std::size_t flat{};
      for (int z = 0; z < cells.z; ++z)
        for (int y = 0; y < cells.y; ++y)
          for (int x = 0; x < cells.x; ++x, ++flat) {
            if (pressure_energy_activity.cells.size &&
                pressure_energy_activity.cells.data[flat] == 0) continue;
            const Int3 c{x, y, z};
            for (unsigned k = 0; k < 3; ++k)
              local_momentum[k] = std::max(local_momentum[k], std::abs(
                  trial_density.unchecked(c, 0) * trial_velocity.unchecked(c, k)));
          }
      status = product.reductions.checked_max({local_momentum, 3U}, {global_momentum, 3U});
      if (!status) return status;
      const double magnitude = std::hypot(global_momentum[0], global_momentum[1], global_momentum[2]);
      if (magnitude > 1e-15) {
        cn.reference_momentum_scale = magnitude /
            (product.cold_stopping ? product.cold_stopping->reference_time : step.dt);
        report.cold.momentum_reference_scale = cn.reference_momentum_scale;
        report.cold.momentum_reference_from_corrector = true;
        cn.quiescent_reference_pending = false;
      }
    }
    // A product initially absent from the accepted mixture has only a
    // numerical reference floor. Use its first conservative response for
    // this attempt, including the dependent species, then freeze the scale.
    // Later corrections retain the same convergence target.
    if (!nascent_species_reference.empty()) {
      std::vector<double> local_y(nascent_species_reference.size(), 0.0);
      std::vector<double> global_y(local_y.size(), 0.0);
      std::size_t flat{};
      for (int z = 0; z < cells.z; ++z)
        for (int y = 0; y < cells.y; ++y)
          for (int x = 0; x < cells.x; ++x, ++flat) {
            if (pressure_energy_activity.cells.size &&
                pressure_energy_activity.cells.data[flat] == 0) continue;
            const Int3 c{x, y, z};
            const double rho = trial_density.unchecked(c, 0);
            double sum{};
            for (std::size_t j = 0; j < run.species_trial.size(); ++j) {
              const double value = run.species_trial[j].unchecked(c, 0);
              sum += value;
              if (nascent_species_reference[j])
                local_y[j] = std::max(local_y[j], std::abs(rho * value));
            }
            if (nascent_species_reference.back())
              local_y.back() = std::max(local_y.back(), std::abs(rho * (1.0 - sum)));
          }
      status = product.reductions.checked_max({local_y.data(), local_y.size()},
                                              {global_y.data(), global_y.size()});
      if (!status) return status;
      for (std::size_t j = 0; j < global_y.size(); ++j)
        if (nascent_species_reference[j])
          report.cold.species_reference_scales[j] = std::max(1e-15, global_y[j]) /
              product.cold_stopping->reference_time;
      nascent_species_reference.clear();
    }
    cn.phase_timer.phase(9);
    const double outer_elapsed = MPI_Wtime() - outer_begin;
    double maximum_outer_elapsed{};
    MPI_Allreduce(&outer_elapsed, &maximum_outer_elapsed, 1, MPI_DOUBLE,
                  MPI_MAX, run.communicator);
    int outer_rank{};
    MPI_Comm_rank(run.communicator, &outer_rank);
    if (cn.report_ph) {
      const auto ph = product.esf.end_ph_report(
          run.communicator, outer_rank, cold_outer, cn.before_h, cn.after_h);
      if (!ph) return ph;
    }
    if (outer_rank == 0)
      std::fprintf(
          stdout,
          "cold_outer outer=%u seconds=%.17g Y_transport=BE step_committed=0\n",
          cold_outer, maximum_outer_elapsed);
    // The energy residual above precedes its correction. Extrapolate
    // its observed contraction only to schedule the full candidate audit;
    // acceptance still uses all original equation and physical thresholds.
    const double energy_screen=cn.reference_stopping ? cn.cold_reference_E : cn.cold_E;
    double predicted_energy=energy_screen;
    if (std::isfinite(previous_energy_screen) &&
        previous_energy_screen>energy_screen && previous_energy_screen>0.0)
      predicted_energy*=energy_screen/previous_energy_screen;
    previous_energy_screen=energy_screen;
    // Fixed reference scheduling always audits the requested endpoint.
    // A composition-coupled temperature guess solves R_E - sum(h_s R_Ys),
    // not R_E alone. Its pre-correction energy residual can stagnate until
    // the terminal audit requests full conservative h/Y rows. Every mixture
    // must reach that audit; using this guess as its gate creates a cycle.
    if (dual_esf ? (strict_esf ? (cn.defer_enthalpy || cold_outer+1==outer_limit || (!product.reference_outer_iterations && cold_outer>=2 && energy_screen<predictor_tolerance(cn))) : cold_outer + 1U == outer_limit) :
        ((product.reference_outer_iterations != 0U && cold_outer + 1U == outer_limit) ||
         product.reaction.interval_enabled() || !cn.mixture_energy_residual.empty() ||
         predicted_energy < energy_audit_target(cn))) {
      if (outer_rank == 0)
        std::fprintf(
            stdout,
            "cold_outer_stop outer=%u E=%.17g Y=%.17g "
            "closure=candidate final_audit=required step_committed=0\n",
            cold_outer, cn.cold_E, cn.cold_Y);

      if(strict_esf) {
        // Pressure has just changed phi. Close the physical random
        // fields against this endpoint before the read-only audit;
        // local trace-species residuals retain their original target.
        const double endpoint_begin=MPI_Wtime();double endpoint_residual{};
        status=correct_esf_for_flux(cn, as_const(provisional_flux),false,endpoint_residual);
        if(!status)return status;
        ++report.cold.species_endpoint_solve_calls;
        halo_count=0;run.halo_views[halo_count++]=trial_enthalpy;
        append_scalar_halo_views(product.fields,run.species_trial,run.passive_trial,run.halo_views,halo_count);
        status=exchange(product.stage_halos[1U],15U,halo_count,status);
        if(!status)return status;
        for(std::size_t j=0;j<run.species_trial.size();++j) {
          run.species_history[j].trial=as_const(run.species_trial[j]);
          run.species_accepted[j]=as_const(run.species_trial[j]);
        }
        equation_state.independent_species={run.species_history.data(),run.species_history.size()};
        status=refresh_scalar_thermodynamics(cn);
        if(!status)return status;
        double elapsed=MPI_Wtime()-endpoint_begin,maximum{};
        MPI_Allreduce(&elapsed,&maximum,1,MPI_DOUBLE,MPI_MAX,run.communicator);
        if(outer_rank==0)std::fprintf(stdout,
            "cold_esf_endpoint outer=%u residual=%.17g seconds=%.17g field0=frozen history=accepted step_committed=0\n",
            cold_outer,endpoint_residual,maximum);
        if (cn.defer_enthalpy) {
          status = solve_cold_scalars(cn, cold_outer, true);
          if (!status) return status;
        }
      }
      bool audit_negative = false;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      audit_negative = std::getenv("HUNDUN_COLD_AUDIT_NEGATIVE") != nullptr;
#endif
      if (audit_negative) {
        const Int3 global{9, 207, 21}, c{global.x - product.patch.begin.x,
                                         global.y - product.patch.begin.y,
                                         global.z - product.patch.begin.z};
        if (c.x >= 0 && c.x < cells.x && c.y >= 0 && c.y < cells.y &&
            c.z >= 0 && c.z < cells.z)
          trial_velocity.unchecked(c, 0) += 1e-3;
      }
      const double final_audit_begin = MPI_Wtime();
      double reference_local[3]{};
      double final_local[6]{}; // M, E, Y, EOS, solid U, invalid state
      double species_mass_scale_min = std::numeric_limits<double>::infinity();
      const bool refine_momentum = product.reaction.interval_enabled() &&
          product.equations.enthalpy().conservative_total_energy() && !audit_negative;
      for(unsigned refinement_pass=0; refinement_pass<2; ++refinement_pass) {
        double refinement_local[2]{}; // represented velocity change, speed
        const double reference_begin = MPI_Wtime();
        cold_hold_sgs = false;
        std::vector<double> endpoint_velocity;
        endpoint_velocity.reserve(std::size_t(cells.x) * cells.y * cells.z *
                                  3);
        for (int z = 0; z < cells.z; ++z)
          for (int y = 0; y < cells.y; ++y)
            for (int x = 0; x < cells.x; ++x)
              for (unsigned component = 0; component < 3; ++component) {
                Int3 c{x, y, z};
                const double endpoint =
                    trial_velocity.unchecked(c, component);
                endpoint_velocity.push_back(endpoint);
                trial_velocity.unchecked(c, component) =
                    .5 *
                    (endpoint + equation_state.velocity.accepted.unchecked(
                                    c, component));
              }
        status = refresh_coupled_state(
            kCoupledStateC1Stage,
            BoundaryThermophysicalGhostPhase::corrector_one, status);
        if (!status)
          return status;

        cold_hold_sgs = true;
        Status probe_status =
            history(product.fields.rho, equation_state.density);
        if (probe_status)
          probe_status =
              history(product.fields.velocity, equation_state.velocity);
        if (probe_status)
          probe_status = history(product.fields.pressure,
                                 equation_state.pressure_perturbation);
        material.molecular_viscosity = as_const(molecular_viscosity);
        material.effective_viscosity = as_const(effective_viscosity);
        assembly.mass_flux = as_const(provisional_flux);
        assembly.face_flux = provisional_flux.revision;
        if (probe_status)
          probe_status = assemble_momentum_predictor(
              product.equations.momentum(), equation_state, material,
              as_const(velocity_gradient), momentum_contributions, assembly,
              momentum_system, momentum_low_order_rhs_delta,
              momentum_certificate);
        probe_status = product.reductions.consensus(probe_status);
        const double reference_time = MPI_Wtime() - reference_begin;
        const double assemble_begin = MPI_Wtime();
        std::array<std::vector<detail::ColdPressureRow>, 3> rows;
        detail::ColdMomentumClosureReport observed;
        if (probe_status)
          probe_status = detail::close_cold_momentum_rows(
              product.equations.kernels(), product.patch,
              product.geometry.global_cells(),
              product.topology ? &*product.topology : nullptr,
              product.boundary, equation_state, assembly, momentum_system,
              rows, observed, product.schemes.momentum(),
            cn.reference_momentum_tvd);
        std::size_t restore_index{};
        for (int z = 0; z < cells.z; ++z)
          for (int y = 0; y < cells.y; ++y)
            for (int x = 0; x < cells.x; ++x)
              for (unsigned component = 0; component < 3; ++component)
                trial_velocity.unchecked({x, y, z}, component) =
                    endpoint_velocity[restore_index++];
        probe_status = product.reductions.consensus(probe_status);
        const double assembly_time = MPI_Wtime() - assemble_begin;
        int rank{};
        MPI_Comm_rank(run.communicator, &rank);
        if (!probe_status) {
          if (rank == 0)
            std::fprintf(stdout, "cold_momentum_prepare status=%u/%u\n",
                         unsigned(probe_status.code), probe_status.detail);
          return probe_status;
        }

        for (unsigned component = 0; component < 3; ++component) {
          LinearIdentity identity{product.piso.fingerprint(),
                                  0x434f4c444d4f4d00ULL + component,
                                  product.geometry.fingerprint(),
                                  cn.equation_workspace.fingerprint(),
                                  0x434f4c444d4f4d31ULL + component};
          detail::ColdPressureOperator op(rows[component], cells,
                                          product.krylov_halo, identity);
          for (int z = 0; z < cells.z; ++z)
            for (int y = 0; y < cells.y; ++y)
              for (int x = 0; x < cells.x; ++x)
                pressure_correction.unchecked({x, y, z}, 0) =
                    trial_velocity.unchecked({x, y, z}, component);
          FieldView solution = pressure_correction;
          solution.field = product.fields.krylov_vectors;
          status = op.residual(solution, pressure_rhs);
          status = product.reductions.consensus(status);
          if (!status)
            return status;
          std::size_t index{};
          for (int z = 0; z < cells.z; ++z)
            for (int y = 0; y < cells.y; ++y)
              for (int x = 0; x < cells.x; ++x, ++index) {
                Int3 c{x, y, z};
                const double residual = pressure_rhs.unchecked(c, 0);
                if(refine_momentum && refinement_pass==0) {
                  const double value=trial_velocity.unchecked(c,component);
                  const double next=value-residual/rows[component][index].diagonal;
                  endpoint_velocity[3*index+component]=next;
                  refinement_local[0]=std::max(refinement_local[0],std::abs(next-value));
                  refinement_local[1]=std::max(refinement_local[1],std::abs(value));
                  if(!std::isfinite(next)) final_local[5]=1;
                }
                const double rho_bar =
                    .5 * (trial_density.unchecked(c, 0) +
                          equation_state.density.accepted.unchecked(c, 0));
                if (!std::isfinite(residual) || !std::isfinite(rho_bar) ||
                    rho_bar <= 0)
                  final_local[5] = 1;
                if (cn.reference_stopping)
                  reference_local[0] = std::max(reference_local[0],
                      std::abs(residual) / report.cold.momentum_reference_scale);
                final_local[0] = std::max(final_local[0],
                                          std::abs(residual) /
                                              (rho_bar / step.dt * 150.0));
                momentum_residual.unchecked(c, component) =
                    residual *
                    detail::cell_volume(product.equations.kernels(), c);
              }
        }
        status = refresh_coupled_state(
            kCoupledStateC1Stage,
            BoundaryThermophysicalGhostPhase::corrector_one, status);
        if (!status)
          return status;
        if(refine_momentum && refinement_pass==0) {
          const double local[4]{cn.reference_stopping ? reference_local[0] : final_local[0],
              refinement_local[0],refinement_local[1],final_local[5]};
          double global[4]{};
          status=product.reductions.checked_max({local,4},{global,4});
          if(!status) return status;
          const double tolerance=cn.reference_stopping ? product.cold_stopping->momentum : 1e-10;
          const double rounding_scale=64*std::numeric_limits<double>::epsilon()*std::max(1.,global[2]);
          // Pressure/enthalpy correction can leave a representationally
          // small velocity defect. Refine its assembled momentum row,
          // then rebuild and audit the equations on the corrected state.
          if(global[3]==0 && global[0]>=tolerance && global[1]>0 &&
             global[1]<=rounding_scale) {
            std::size_t index{};
            for(int z=0;z<cells.z;++z) for(int y=0;y<cells.y;++y) for(int x=0;x<cells.x;++x)
              for(unsigned component=0;component<3;++component)
                trial_velocity.unchecked({x,y,z},component)=endpoint_velocity[index++];
            if(rank==0) std::fprintf(stdout,
                "cold_momentum_refine outer=%u sweep=1 method=diagonal defect=%.17g delta_U=%.17g roundoff_scale=%.17g candidate_velocity_updated=1 final_audit=required step_committed=0\n",
                cold_outer,global[0],global[1],rounding_scale);
            reference_local[0]=0; final_local[0]=0; final_local[5]=0;
            continue;
          }
        }
        break;
      }
      // A failed momentum row rejects this candidate, but a coupled
      // mixture still needs the E/Y audit to request its full conservative
      // scalar rows. Skipping it can repeat the temperature guess forever:
      // its unresolved composition then keeps the momentum gate open.
      // Once both requests are retained, a failed momentum row can skip
      // the repeated E/Y audit. The first mixture audit must still run,
      // and every candidate that can be accepted receives the full audit.
      const double momentum_gate_local[3]{reference_local[0], final_local[0], final_local[5]};
      double momentum_gate[3]{};
      status = product.reductions.checked_max({momentum_gate_local, 3U}, {momentum_gate, 3U});
      if (!status) return status;
      const double momentum_gate_residual = cn.reference_stopping ? momentum_gate[0] : momentum_gate[1];
      const double momentum_gate_tolerance = cn.reference_stopping ? product.cold_stopping->momentum : 1e-10;
      const bool scalar_requests_retained = cn.mixture_energy_residual.empty() ||
          (cn.conservative_energy_requested && !cn.species_residual_limits.empty());
      if (!dual_esf && !audit_negative && scalar_requests_retained &&
          !(product.reference_outer_iterations != 0U && cold_outer + 1U == outer_limit) &&
          momentum_gate[2] == 0.0 &&
          momentum_gate_residual >= momentum_gate_tolerance) {
        double elapsed = MPI_Wtime() - final_audit_begin, maximum_elapsed{};
        status = product.reductions.checked_max({&elapsed, 1U}, {&maximum_elapsed, 1U});
        if (!status) return status;
        if (outer_rank == 0)
          std::fprintf(stdout, "cold_terminal_momentum_reject outer=%u residual=%.17g tolerance=%.17g seconds=%.17g energy_species_audit=skipped step_committed=0\n",
              cold_outer, momentum_gate_residual, momentum_gate_tolerance, maximum_elapsed);
        continue;
      }
      if(strict_esf) {
        double statistical_residual{};
        status=correct_esf_for_flux(cn, as_const(provisional_flux),true,statistical_residual);
        if(!status)return status;
        final_local[2]=reference_local[2]=statistical_residual;
      }
      {
        EquationAssemblyContext cold_energy_context;
        // Audit the same frozen face operator used by this transport
        // correction, as REFERENCE condif/step/cgstab do within one jstep.
        // Rebuilding the limiter here would audit a different matrix.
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
            [&](ConstFaceFluxView target_flux,
                EquationAssemblyScope scope) {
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
                equation_state.independent_species = {
                    run.species_history.data(), run.species_history.size()};
                equation_state.passive_scalars = {run.passive_history.data(),
                                                  run.passive_history.size()};
                material.molecular_viscosity =
                    as_const(molecular_viscosity);
                material.effective_viscosity =
                    as_const(effective_viscosity);
                material.thermal_conductivity = as_const(conductivity);
                material.heat_capacity = as_const(heat_capacity);
                material.enthalpy_diffusivity =
                    as_const(enthalpy_diffusivity);
                material.pressure_compressibility =
                    as_const(compressibility);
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
              // The inner transport solve owns the converged Y halos.
              // Refresh p,T and eddy viscosity after pressure correction
              // without replacing that target by reacted mass fractions.
              auto target=equation_state;
              if (assembled && (material.gas_diffusion || product.solid_heat) &&
                  product.reaction.interval_enabled())
                target.independent_species=run.scalar_remap->transport_target();
              if (assembled && material.gas_diffusion)
                assembled=material.gas_diffusion->update(target,material);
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
                if (!product.equations.enthalpy()
                         .conservative_total_energy())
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
                assembled = assemble_wall_heat(cn,target.independent_species);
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

        status = assemble_pressure_energy_residual_from_flux(
            as_const(provisional_flux),
            EquationAssemblyScope::target_coupled);
        if (!status)
          return status;
        for (int z = 0; z < cells.z && status; ++z)
          for (int y = 0; y < cells.y && status; ++y)
            for (int x = 0; x < cells.x; ++x) {
              Int3 c{x, y, z};
              if (product.topology &&
                  !product.topology->is_fluid_global(
                      {x + product.patch.begin.x, y + product.patch.begin.y,
                       z + product.patch.begin.z})) {
                for (unsigned k = 0; k < 3; ++k)
                  final_local[4] =
                      std::max(final_local[4],
                               std::abs(trial_velocity.unchecked(c, k)));
                continue;
              }
              const double rho = trial_density.unchecked(c, 0),
                           T = trial_temperature.unchecked(c, 0),
                           cp = heat_capacity.unchecked(c, 0);
              const double absolute_pressure = product.thermodynamics.eos_pressure(
                  attempt_pressure_reference +
                  trial_pressure.unchecked(c, 0));
              const double volume =
                  detail::cell_volume(product.equations.kernels(), c);
              if (!std::isfinite(pressure_energy_r_e.unchecked(c, 0)) ||
                  !std::isfinite(cp) || cp <= 0)
                final_local[5] = 1;
              if (cn.reference_stopping)
                reference_local[1] = std::max(reference_local[1],
                    std::abs(pressure_energy_r_e.unchecked(c, 0)) /
                        (volume * report.cold.enthalpy_reference_scale));
              final_local[1] =
                  std::max(final_local[1],
                           std::abs(pressure_energy_r_e.unchecked(c, 0)) /
                               (volume * rho * cp * T / step.dt));
              double sum{};
              for (std::size_t j = 0; j < run.species_trial.size(); ++j) {
                double q = run.species_trial[j].unchecked(c, 0);
                run.species_values[j] = q;
                sum += q;
                if (!std::isfinite(q) || q < 0 || q > 1)
                  final_local[5] = 1;
              }
              if (sum >
                      1.0 + 128 * std::numeric_limits<double>::epsilon() ||
                  !std::isfinite(rho) || rho <= 0 || !std::isfinite(T) ||
                  T <= 0 || !std::isfinite(absolute_pressure) ||
                  absolute_pressure <= 0)
                final_local[5] = 1;
              CoupledThermoState eos;
              status = evaluate_selected_reference(c,
                  absolute_pressure,0, trial_enthalpy.unchecked(c, 0),
                  {run.species_values.data(), run.species_values.size()},
                  {trial_velocity.unchecked(c, 0),
                   trial_velocity.unchecked(c, 1),
                   trial_velocity.unchecked(c, 2)},
                  eos, T);
              if (!status)
                break;
              final_local[3] =
                  std::max(final_local[3], std::abs(eos.pressure.rho - rho) / rho);
            }
        status = product.reductions.consensus(status);
        if (!status)
          return status;
        if(!dual_esf) {
        FieldView yd, yr, ye, yg;
        status = runtime_write_view(product.fields.pressure_energy_c_h, yd);
        if (status)
          status = runtime_write_view(
              product.fields.pressure_energy_c_h_row_scale, yr);
        if (status)
          status =
              runtime_write_view(product.fields.pressure_energy_e_p, ye);
        if (status)
          status =
              runtime_write_view(product.fields.scalar_diffusivity, yg);
        status = product.reductions.consensus(status);
        if (!status)
          return status;
        auto yc = cold_energy_context;
        yc.contribution_stage=product.reaction.coupling_source_stage();
        if(product.spray.enabled())yc.additional_contribution_stage=2;
        yc.scope = EquationAssemblyScope::momentum_predictor;
        yc.provisional_mass_flux = true;
        yc.mass_flux = as_const(provisional_flux);
        yc.face_flux = provisional_flux.revision;
        std::vector<ConstFieldView> diffusivity(run.species_trial.size(),
                                                as_const(yg));
        auto ym = material;
        ym.scalar_mass_diffusivity = {diffusivity.data(),
                                      diffusivity.size()};
        // Y_dep = 1 - sum(Y_j), with its face transport closed by total
        // mass transport. Its signed residual is R_mass - sum(R_Yj).
        std::vector<double> independent_residual_sum;
        if (cn.reference_stopping)
          independent_residual_sum.assign(std::size_t(cells.x) * cells.y * cells.z, 0.0);
        auto species_audit_state=equation_state;
        decltype(run.species_history) transport_history;
        if (product.reaction.interval_enabled()) {
          transport_history=run.species_history;
          for(std::size_t j=0;j<transport_history.size();++j)
            transport_history[j].trial=run.scalar_remap->target_species(j);
          species_audit_state.independent_species={transport_history.data(),transport_history.size()};
          status=product.reaction.reweight_interval(equation_state,product.layers,cells,
              {product.pressure_mg_cell_activity.data(),product.pressure_mg_cell_activity.size()},
              {transport_history.data(),transport_history.size()},
              {run.species_trial.data(),run.species_trial.size()},step.dt);
          status=product.reductions.consensus(status);
          if(!status) return status;
        }
        for (std::size_t j = 0; j < run.species_trial.size() && status; ++j) {
          const auto &spec = *product.equations.species().spec(j);
          for (int z = -1; z <= cells.z; ++z)
            for (int y = -1; y <= cells.y; ++y)
              for (int x = -1; x <= cells.x; ++x) {
                if ((x < 0 || x >= cells.x) + (y < 0 || y >= cells.y) +
                        (z < 0 || z >= cells.z) >
                    1)
                  continue;
                Int3 c{x, y, z};
                const double mu = molecular_viscosity.unchecked(c, 0);
                yg.unchecked(c, 0) =
                    detail::schmidt_coefficient(mu, std::max(0., effective_viscosity.unchecked(c, 0) - mu), spec);
              }
          Span<const EquationContributionView> sources;
          if (!detail::select_species_sources(current_species_contributions(),
                spec.field, sources)) {
            status = {StatusCode::invalid_plan, kProductBinding};
            break;
          }
          yc.reaction_endpoint=product.reaction.interval_enabled()
              ? as_const(run.species_trial[j]) : ConstFieldView{};
          status = detail::assemble_species_coupling_rows(
              product.equations.species(), j, species_audit_state, ym, yc,
              {yd, yr, ye, x_coefficient, y_coefficient, z_coefficient}, sources);
          if (!status)
            break;
          for (int z = 0; z < cells.z; ++z)
            for (int y = 0; y < cells.y; ++y)
              for (int x = 0; x < cells.x; ++x) {
                Int3 c{x, y, z};
                if (product.topology && !product.topology->is_fluid_global(
                                            {x + product.patch.begin.x,
                                             y + product.patch.begin.y,
                                             z + product.patch.begin.z}))
                  continue;
                const double scale =
                    (trial_density.unchecked(c, 0) +
                     equation_state.density.accepted.unchecked(c, 0)) /
                    step.dt;
                if (!cn.reference_stopping)
                  species_mass_scale_min = std::min(species_mass_scale_min, scale);
                if (!std::isfinite(ye.unchecked(c, 0)))
                  final_local[5] = 1;
                if (cn.reference_stopping) {
                  reference_local[2] = std::max(reference_local[2],
                      std::abs(ye.unchecked(c, 0)) / report.cold.species_reference_scales[j]);
                  independent_residual_sum[(std::size_t(z) * cells.y + y) * cells.x + x] +=
                      ye.unchecked(c, 0);
                }
                final_local[2] = std::max(
                    final_local[2], std::abs(ye.unchecked(c, 0)) / scale);
              }
        }
        if (status && cn.reference_stopping)
          for (int z = 0; z < cells.z; ++z)
            for (int y = 0; y < cells.y; ++y)
              for (int x = 0; x < cells.x; ++x) {
                const Int3 c{x,y,z};
                if (product.topology && !product.topology->is_fluid_global(
                    {x + product.patch.begin.x, y + product.patch.begin.y,
                     z + product.patch.begin.z})) continue;
                const double volume = detail::cell_volume(product.equations.kernels(), c);
                const double mass_residual =
                    (trial_density.unchecked(c, 0) -
                     equation_state.density.accepted.unchecked(c, 0)) / step.dt +
                    (provisional_flux.x.unchecked({x+1,y,z}) - provisional_flux.x.unchecked(c) +
                     provisional_flux.y.unchecked({x,y+1,z}) - provisional_flux.y.unchecked(c) +
                     provisional_flux.z.unchecked({x,y,z+1}) - provisional_flux.z.unchecked(c)) / volume -
                    detail::mass_source_rate(coupled_mass_source,c);
                const double dependent_residual = mass_residual -
                    independent_residual_sum[(std::size_t(z) * cells.y + y) * cells.x + x];
                if (!std::isfinite(dependent_residual)) final_local[5] = 1;
                reference_local[2] = std::max(reference_local[2],
                    std::abs(dependent_residual) / report.cold.species_reference_scales.back());
              }
        status = product.reductions.consensus(status);
        if (!status)
          return status;
        }
      }
      double final_global[6]{};
      MPI_Allreduce(final_local, final_global, 6, MPI_DOUBLE, MPI_MAX,
                    run.communicator);
      double final_s = MPI_Wtime() - final_audit_begin, max_final_s{};
      MPI_Allreduce(&final_s, &max_final_s, 1, MPI_DOUBLE, MPI_MAX,
                    run.communicator);
      if (cn.reference_stopping) {
        status = product.reductions.checked_max({reference_local, 3U},
            {report.cold.reference_residual.data(), report.cold.reference_residual.size()});
        if (!status) return status;
        if (outer_rank == 0)
          std::fprintf(stdout, "reference_terminal_norm outer=%u M=%.17g E=%.17g Y=%.17g rtime=%.17g\n",
              cold_outer, report.cold.reference_residual[0], report.cold.reference_residual[1],
              report.cold.reference_residual[2], product.cold_stopping->reference_time);
      }
      const bool equations_converged = cn.reference_stopping
          ? report.cold.reference_residual[0] < product.cold_stopping->momentum &&
            // Only the configured equation tolerance and the fresh
            // global energy balance below can accept this endpoint.
            report.cold.reference_residual[1] <
                (cn.coupled_predictor ? cn.cold_energy_audit_tolerance : energy_audit_target(cn)) &&
            report.cold.reference_residual[2] < product.cold_stopping->species
          : final_global[0] < 1e-10 && final_global[1] < energy_audit_target(cn) &&
            final_global[2] < 128 * std::numeric_limits<double>::epsilon();
      if ((cn.reference_stopping ? report.cold.reference_residual[1] : final_global[1]) >=
          cn.cold_energy_tolerance)
        cn.conservative_energy_requested = true;
      // The terminal equation audit can require more accuracy than an
      // inexpensive intermediate scalar solve. Retain that request across
      // outer corrections instead of repeating the same inexact solve.
      if (cn.reference_stopping && !run.species_trial.empty() &&
          report.cold.reference_residual[2] >= product.cold_stopping->species) {
        cn.species_residual_limits.resize(run.species_trial.size());
        const double dependent_budget = report.cold.species_reference_scales.back() /
            double(run.species_trial.size());
        for (std::size_t j = 0; j < run.species_trial.size(); ++j)
          cn.species_residual_limits[j] = .5 * product.cold_stopping->species *
              std::min(report.cold.species_reference_scales[j], dependent_budget);
      }
      if (!cn.reference_stopping && !dual_esf && !run.species_trial.empty() &&
          final_global[2] >= 128 * std::numeric_limits<double>::epsilon()) {
        // The local-time audit scales each conservative row by
        // (rho_trial + rho_accepted) / dt. A common absolute budget based
        // on the global minimum scale meets every fluid cell's gate.
        // Retain the same half-budget margin as reference stopping and
        // request the full conservative row on the next outer solve.
        double minimum_scale{};
        if (MPI_Allreduce(&species_mass_scale_min, &minimum_scale, 1,
                          MPI_DOUBLE, MPI_MIN, run.communicator) != MPI_SUCCESS)
          return {StatusCode::mpi_failure, kProductBinding};
        cn.species_residual_limits.assign(run.species_trial.size(),
            64 * std::numeric_limits<double>::epsilon() * minimum_scale);
      }
      double reaction_input_residual{};
      if (product.reaction.interval_enabled()) {
        const double local_input=product.reaction.interval_input_residual(
            equation_state,as_const(heat_capacity),cells,
            {product.pressure_mg_cell_activity.data(),product.pressure_mg_cell_activity.size()});
        MPI_Allreduce(&local_input,&reaction_input_residual,1,MPI_DOUBLE,MPI_MAX,run.communicator);
        if(outer_rank==0) std::fprintf(stdout,
            "mean_reactor_consistency outer=%u input_residual=%.17g limit=1e-10 step_committed=0\n",
            cold_outer,reaction_input_residual);
      }
      const bool final_converged = equations_converged && reaction_input_residual<1e-10 &&
          final_global[3] < 128 * std::numeric_limits<double>::epsilon() &&
          final_global[4] == 0 && final_global[5] == 0;
      if (outer_rank == 0)
        std::fprintf(stdout,
                     "cold_terminal_audit outer=%u M=%.17g E=%.17g Y=%.17g "
                     "EOS=%.17g solid_U=%.17g invalid=%.17g seconds=%.17g "
                     "passed=%d owned_state_updated=0 step_committed=0\n",
                     cold_outer, final_global[0], final_global[1],
                     final_global[2], final_global[3], final_global[4],
                     final_global[5], max_final_s, int(final_converged));

      if (audit_negative) {
        if (outer_rank == 0)
          std::fprintf(
              stdout,
              "cold_terminal_negative momentum_perturbation=0.001 "
              "rejected=%d stale_start_gate_passed=1 step_committed=0\n",
              int(!final_converged));
        return {StatusCode::invalid_plan,
                final_converged ? 17832U : 17831U};
      }
      if (dual_esf && (final_global[4]!=0 || final_global[5]!=0))
        return {StatusCode::numerical_failure,17819};
      if (strict_esf ? !final_converged : (!dual_esf && !final_converged) ||
          (product.reference_outer_iterations != 0U && cold_outer + 1U < outer_limit))
        continue;

      // A reaction can drive a small energy flux relative to rho*cp*T/dt.
      // Audit its physical balance before staging any final flux. Tighten
      // the solve target when needed, while retaining the configured
      // equation gate and this global balance as the acceptance criteria.
      // Every eligible outer state is audited: a previous solve target
      // can be stricter than needed for its new, actual global balance.
      if ((!dual_esf || strict_esf) && product.reaction.enabled() &&
          product.equations.enthalpy().conservative_total_energy()) {
        DriverConservationReport candidate_balance;
        detail::ProductBoundaryBalanceHistory candidate_history;
        // Match the final publication below: the frozen face coefficients
        // are evaluated with the flux just used by the terminal equations.
        auto balance_mixture = cn.mixture_faces;
        balance_mixture.face_flux = provisional_flux.revision;
        status = runtime_write_view(product.fields.h_by_a,
                                    momentum_low_order_rhs_delta);
        if (status) status = runtime_write_view(product.fields.pressure_energy_e_p,
                                                pressure_energy_e_p);
        status = product.reductions.consensus(status);
        const auto statistical_balance=esf_energy_ledger.balance(enthalpy_sources[statistical_heat_slot].explicit_source_density);
        if (status) status = detail::collect_boundary_balance(
            product.equations.enthalpy(), product.equations.kernels(),
            product.schemes, product.boundary, equation_state, material,
            as_const(velocity_gradient), {1/step.dt,-1/step.dt,0,1},
            as_const(provisional_flux), pressure_energy_activity.cells,
            momentum_low_order_rhs_delta, pressure_energy_e_p,
            run.time.accepted_step(), run.balance_history, product.reductions,
            candidate_balance, candidate_history,
            product.ibm_equations ? &*product.ibm_equations : nullptr,
            &balance_mixture, true,dual_esf ? &statistical_balance : nullptr,
            phase_sources, product.midpoint_enthalpy ? &cn.midpoint : nullptr);
        status = product.reductions.consensus(status);
        if (!status) return status;
        const double scale = std::max({1.0,
            std::abs(candidate_balance.total_energy_bdf_rate),
            std::abs(candidate_balance.enthalpy_outflow),
            std::abs(candidate_balance.kinetic_energy_outflow),
            std::abs(candidate_balance.mechanical_pressure_work_outflow),
            std::abs(candidate_balance.conductive_heat_input),
            std::abs(candidate_balance.species_enthalpy_diffusion_input),
            std::abs(candidate_balance.viscous_work_input),
            std::abs(candidate_balance.phase_energy_input)});
        const double relative = std::abs(candidate_balance.total_energy_balance_defect)/scale;
        if (outer_rank==0) std::fprintf(stdout,
            "reacting_energy_balance outer=%u relative=%.17g limit=1e-6 step_committed=0\n",
            cold_outer,relative);
        if (!std::isfinite(relative) || !std::isfinite(scale))
          return {StatusCode::numerical_failure,17817};
        if (relative>=cn.energy_balance_limit) {
          const double residual=cn.reference_stopping
              ? report.cold.reference_residual[1] : final_global[1];
          if (cn.coupled_predictor) {
            // Scale the next local screen by the measured shortfall.
            // This schedules a check, never a substitute for the balance.
            cn.last_balance_scale = scale;
            cn.cold_energy_tolerance = std::max(std::numeric_limits<double>::epsilon(),
                std::min(.5 * predictor_tolerance(cn),
                         residual * (cn.energy_balance_limit / relative)));
          } else {
            cn.cold_energy_tolerance=std::min(.5*cn.cold_energy_tolerance,
                                           .25*residual*(cn.energy_balance_limit/relative));
          }
          cn.conservative_energy_requested=true;
          continue;
        }
      }

      return finish_cn_flux(cn, outer_rank, final_global);
    }
  }
  return {StatusCode::numerical_failure, 17837};
}

Status ProductDriver::Impl::Trial::advance_cn() {
  // Pressure selects its own Krylov workspace. Momentum and enthalpy
  // retain their FGMRES workspace and controls in either configuration.
  auto& equation_workspace = product.piso.pressure_algorithm() == LinearAlgorithm::fgmres
      ? product.krylov_workspace : product.auxiliary_krylov_workspace;
  auto equation_solve = product.piso.pressure_solve();
  equation_solve.restart = equation_workspace.requirements().maximum_restart;

  status = solve_cn(equation_workspace, equation_solve);
  // The split solves bypass the legacy PISO SolveEpoch. Count their actual
  // work here so resource snapshots also include rejected attempts.
  const std::uint64_t cold_iterations = report.cold.momentum_iterations +
      report.cold.pressure_iterations + report.cold.enthalpy_iterations +
      report.cold.species_iterations + report.cold.passive_iterations;
  run.resources.linear_iterations = cold_iterations > UINT64_MAX - run.resources.linear_iterations
      ? UINT64_MAX : run.resources.linear_iterations + cold_iterations;
  if (!prepared.valid()) {
    status = detail::review_attempt(run.communicator, run.transaction, status, prepared);
  }
  run.finish_stage_timings();
  return status;
}

}  // namespace hundun
