// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"
#include "flow_piso_detail.hpp"

namespace hundun {

using plan_detail::kCoupledStateC1Stage;
using plan_detail::kIbmPressureCorrectionDonorStage;
using plan_detail::kLocalFlux;
using plan_detail::kPdfProjection;
using plan_detail::kProductCapacity;
using plan_detail::kProductCollective;
using plan_detail::make_pressure_face_views;
using plan_detail::product_double_bits;

Status ProductDriver::Impl::Trial::solve_cn_pressure(CnSweep& cn, unsigned cold_outer) {
  cn.phase_timer.phase(5);
  std::vector<detail::ColdPressureRow> rows;
  std::vector<std::array<detail::ColdPressureFace, 6>> faces;
  detail::ColdGridReport observed;
  Status probe_status;
  const double begin = MPI_Wtime();
  if (product.ibm_equations)
    probe_status = product.ibm_equations->validate_interface_flux(
        as_const(provisional_flux));
  const bool full_step = (product.development_mask & kPdfProjection) != 0;
  const auto projection = full_step ? detail::ColdProjection::full_step
                                    : detail::ColdProjection::midpoint;
  if (probe_status &&
      !detail::assemble_midpoint_cold_grid(
          product.equations.kernels(), product.patch,
          product.geometry.global_cells(),
          product.topology ? &*product.topology : nullptr,
          product.boundary, as_const(trial_density),
          rho_history.accepted, as_const(trial_velocity),
          velocity_history.accepted, as_const(trial_pressure),
          attempt_pressure_reference, step.dt,
          as_const(provisional_flux), rows, observed, &faces,
          coupled_mass_source, step.generation, fixed_eos, projection,
          product.ibm_equations && product.ibm_equations->mirrors_wall_pressure()))
    probe_status = {StatusCode::invalid_plan, 17778};
  PressureCorrectionBoundaryPlan cold_boundary;
  if (probe_status)
    probe_status = PressureCorrectionBoundaryPlan::compile(
        product.geometry, product.patch, product.boundary,
        cold_boundary);
  if (probe_status)
    probe_status =
        detail::eliminate_cold_boundaries(cold_boundary, cells, rows, projection);
  const double assembly = MPI_Wtime() - begin;
  const auto matrix_revision = detail::product_mix(
      detail::product_mix(UINT64_C(1469598103934665603),
                          step.generation), cold_outer + 1U) | 1U;
  auto& pressure_workspace=dual_esf ? product.transport_krylov_workspace : product.krylov_workspace;
  LinearIdentity identity{
      product.piso.fingerprint(), matrix_revision,
      product.geometry.fingerprint(),
      pressure_workspace.fingerprint(), matrix_revision};
  const bool use_iccg = !dual_esf && product.piso.pressure_algorithm() == LinearAlgorithm::pcg;
  auto& scaled_rows=run.iccg_scaled_rows;
  auto& iccg_parent=run.iccg_component_parent;
  auto& iccg_grounded=run.iccg_component_grounded;
  auto& iccg=run.iccg_factor;
  detail::IccgMatrixAdmissionReport iccg_admission;
  auto pressure_control = product.piso.pressure_solve();
  if(dual_esf) {
    double local[2]{},global[2]{};
    for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)for(int x=0;x<cells.x;++x) {
      const double rho=equation_state.density.accepted.unchecked({x,y,z},0);
      local[0]+=rho*rho;local[1]+=1.;
    }
    probe_status=product.reductions.checked_sum({local,2},{global,2},probe_status);
    if(!probe_status)return probe_status;
    const double scale=std::sqrt(global[0]/global[1])/
        (product.cold_stopping ? product.cold_stopping->reference_time : step.dt);
    if(product.esf.deterministic()) {
      // Retain the configured precision and iteration budget under
      // COAST's density/reference-time normalization. A hard-coded
      // 1e-4 can silently skip a real thermal expansion correction.
      pressure_control.absolute_tolerance=std::max(pressure_control.absolute_tolerance,
          pressure_control.relative_tolerance*scale);
      if (strict_esf)
        pressure_control.absolute_tolerance =
            std::min(pressure_control.absolute_tolerance, 1.e-14 * scale);
      pressure_control.relative_tolerance=0.;
      pressure_control.restart=0;
      pressure_control.maximum_norm=true;
      pressure_control.accept_iteration_limit=true;
      pressure_control.bounded_recurrence=true;
    } else {
      // A short reference time can make 1e-4*rho/t_ref larger
      // than the entire expansion or evaporation source. Honour
      // the tighter configured pressure tolerance in split PDF
      // runs. Keep the conservative remap's original stricter gate.
      const double specified = std::max(pressure_control.absolute_tolerance,
                                        pressure_control.relative_tolerance * scale);
      const double limit = fixed_eos ? std::min(1e-15 * scale, specified) :
          strict_esf ? 1e-14 * scale : std::min(1e-4 * scale, specified);
      pressure_control = {limit, 0., 500, 501, 0, true, true, true};
    }
  }
  double original_l2_limit = 1.;
  detail::ColdPressureOperator op(use_iccg ? scaled_rows : rows, cells,
      product.krylov_halo, identity, use_iccg ? LinearOperatorClass::spd : LinearOperatorClass::nonsymmetric);
  const bool checked_pressure=dual_esf && strict_esf && !use_iccg &&
      (product.development_mask & kLocalFlux);
  detail::ColdPressureDilu dilu(rows, cells, identity, false,
      dual_esf ? product.esf.pressure_sweeps() : nullptr,checked_pressure);
  detail::VolumeScaledPreconditioner mg(run.pressure_mg,
      product.equations.kernels(), pressure_energy_e_p);
  double local_ratio{};
  if (probe_status) probe_status =
      detail::ColdDiagonalScaling::maximum_ratio(rows, local_ratio);
  double global_ratio{};
  probe_status = product.reductions.consensus(probe_status);
  if (probe_status) probe_status = product.reductions.checked_max(
      {&local_ratio, 1U}, {&global_ratio, 1U});
  const bool use_diagonal = dual_esf && product.esf.dyn711() &&
      !use_iccg && detail::ColdDiagonalScaling::admitted(global_ratio);
  detail::ColdDiagonalScaling diagonal_pc(rows, cells, identity);
  const bool use_mg = !dual_esf && !use_iccg && global_ratio > 0.5;
  cn.phase_timer.phase(6);
  const double setup_begin = MPI_Wtime();
  if (probe_status && dual_esf && !use_iccg)
    op.prepare_fixed_stencil(product.esf.stencil_storage(),nullptr,false,
        checked_pressure ? product.esf.coefficient_storage() :
                           Span<detail::ColdStencilCoefficients>{});
  if (probe_status && use_iccg) {
    probe_status=product.reductions.consensus(iccg && scaled_rows.size()==rows.size() &&
        iccg_parent.size()==rows.size() && iccg_grounded.size()==rows.size()
            ? Status{} : Status{StatusCode::invalid_plan,kProductCapacity});
    if(probe_status)iccg->reset_identity(identity);
    double inverse_volume_max = 0., global_inverse_volume_max = 0.;
    if (probe_status) {
      std::size_t i=0;
      for(int z=0;z<cells.z;++z)for(int y=0;y<cells.y;++y)
        for(int x=0;x<cells.x;++x,++i) {
          const Int3 c{x,y,z};
          const double volume=detail::cell_volume(product.equations.kernels(),c);
          const auto scaled=detail::scale_iccg_row(rows[i],volume,scaled_rows[i]);
          if(!scaled)probe_status=scaled;
          pressure_diagonal.unchecked(c,0)=volume;
          pressure_rhs.unchecked(c,0)=rows[i].rhs;
          inverse_volume_max=std::max(inverse_volume_max,1/volume);
        }
    }
    probe_status=product.reductions.checked_max({&inverse_volume_max,1},
        {&global_inverse_volume_max,1},probe_status);
    std::array<bool,3> periodic{};
    for(unsigned a=0;a<3;++a)
      periodic[a]=product.boundary_specs[2*a].flow_kind==BoundaryKind::periodic;
    FieldView scratch=pressure_correction;scratch.field=product.fields.krylov_vectors;
    const auto exchange = [&](FieldView field) -> Status {
      HaloTicket ticket;
      auto result=product.krylov_halo.begin(140U,{&field,1U},ticket);
      if(result)result=product.krylov_halo.finish(ticket,{&field,1U});
      return result;
    };
    if(probe_status)probe_status=detail::admit_iccg_matrix(scaled_rows,
        product.patch,product.geometry.global_cells(),periodic,scratch,
        {iccg_parent.data(),iccg_parent.size()},
        {iccg_grounded.data(),iccg_grounded.size()},exchange,product.reductions,iccg_admission);
    double rhs_norm=0;
    if(probe_status)probe_status=detail::iccg_original_l2(as_const(pressure_rhs),product.reductions,rhs_norm);
    if(probe_status) {
      original_l2_limit=std::max(pressure_control.absolute_tolerance,
          pressure_control.relative_tolerance*rhs_norm);
      // min(V)*original_limit is a sufficient scaled L2 gate;
      // the supplementary audit also checks original L2/continuity.
      pressure_control.absolute_tolerance=original_l2_limit/global_inverse_volume_max;
      pressure_control.relative_tolerance=0.;
      if(!(pressure_control.absolute_tolerance>0) ||
          !std::isfinite(pressure_control.absolute_tolerance))
        probe_status={StatusCode::invalid_plan,17873};
      else probe_status=iccg->prepare();
    }
  } else if (probe_status && use_mg) {
    probe_status = make_pressure_face_views(product.pressure_face_storage,
        cells, x_coefficient, y_coefficient, z_coefficient);
    if (probe_status) {
      std::size_t index{};
      for (int z=0; z<cells.z; ++z) for(int y=0; y<cells.y; ++y)
        for(int x=0; x<cells.x; ++x, ++index) {
          const Int3 c{x,y,z};
          const double volume = detail::cell_volume(product.equations.kernels(),c);
          const bool fluid = momentum_activity.cells.size == 0U ||
              momentum_activity.cells.data[index] != 0U;
          double diagonal = fluid ? (fixed_eos ? 0. : volume*trial_density.unchecked(c,0)/
              ((attempt_pressure_reference+trial_pressure.unchecked(c,0))*step.dt)) : 1.0;
          for(unsigned f=0; f<6; ++f) {
            auto at = c;
            if(f%2) (f/2 == 0 ? at.x : f/2 == 1 ? at.y : at.z)++;
            const int coordinate = f/2 == 0 ? at.x+product.patch.begin.x
                : f/2 == 1 ? at.y+product.patch.begin.y : at.z+product.patch.begin.z;
            const int extent = f/2 == 0 ? product.geometry.global_cells().x
                : f/2 == 1 ? product.geometry.global_cells().y : product.geometry.global_cells().z;
            const auto& face = faces[index][f];
            const bool exterior = (coordinate == 0 || coordinate == extent) &&
                product.boundary_specs[f].flow_kind != BoundaryKind::periodic;
            const double coefficient = exterior || face.solid_neighbour ? 0.0
                : face.projection + 0.5*face.limiter_diffusion;
            if (fluid) {
              diagonal += coefficient;
              if (exterior && product.boundary_specs[f].flow_kind == BoundaryKind::pressure_outlet)
                diagonal += (full_step ? 1.0 : 2.0) * face.projection;
            }
            if(f/2 == 0) x_coefficient.unchecked(at) = coefficient;
            else if(f/2 == 1) y_coefficient.unchecked(at) = coefficient;
            else z_coefficient.unchecked(at) = coefficient;
          }
          pressure_diagonal.unchecked(c,0) = diagonal;
        }
    }
    const MgCoefficientViews coefficients{as_const(pressure_diagonal),
        as_const(x_coefficient), as_const(y_coefficient), as_const(z_coefficient)};
    const MgCoefficientIdentity numeric{matrix_revision, matrix_revision, 0.0};
    if (probe_status && !run.pressure_mg_initialized) {
      NativeCartesianMgSpec spec;
      spec.communicator = run.communicator;
      spec.geometry = &product.geometry;
      spec.patch = product.patch;
      spec.identity = identity;
      spec.coefficients = numeric;
      spec.policy = detail::production_pressure_mg_policy();
      spec.correction_scaling = product.piso.pressure_correction_scaling();
      spec.operator_class = MgOperatorClass::symmetric_diagonally_dominant_m_matrix;
      spec.activity = momentum_activity;
      MgBoundaryKind* kinds[]{&spec.boundaries.x_min, &spec.boundaries.x_max,
          &spec.boundaries.y_min, &spec.boundaries.y_max,
          &spec.boundaries.z_min, &spec.boundaries.z_max};
      for(unsigned f=0; f<6; ++f) *kinds[f] =
          product.boundary_specs[f].flow_kind == BoundaryKind::periodic
              ? MgBoundaryKind::periodic : MgBoundaryKind::neumann;
      const MgRuntimeServices services{&product.mg_halo, &product.reductions,
          &product.mg_workspace, {product.coarse_halo_pointers.data(),
                                  product.coarse_halo_pointers.size()}};
      probe_status = NativeCartesianMgPlan::compile(spec, services, coefficients,
          run.pressure_mg, &run.pressure_mg_counters);
      if (probe_status) {
        run.pressure_mg_initialized = true;
        static_cast<void>(run.pressure_mg.set_apply_profiling(run.pressure_mg_profiling));
      }
    } else if (probe_status) {
      probe_status = run.pressure_mg.update_coefficients(identity, numeric,
          coefficients, &run.pressure_mg_counters);
    }
  } else if (probe_status && !use_diagonal) probe_status = dilu.prepare();
  detail::ColdKrylovExchange pressure_exchange;
  if (probe_status && checked_pressure) {
    if(!use_diagonal) dilu.bind_stencil(op);
    probe_status=pressure_exchange.enter(product.krylov_halo);
    if(probe_status) op.use_checked_halo();
  }
  const double setup = MPI_Wtime() - setup_begin;
  probe_status = product.reductions.consensus(probe_status);
  int rank{};
  MPI_Comm_rank(run.communicator, &rank);
  if (!probe_status) {
    if (rank == 0)
      std::fprintf(stdout, "cold_prepare status=%u/%u\n",
                   unsigned(probe_status.code), probe_status.detail);
    return probe_status;
  }
  LinearPreconditioner& pc = use_diagonal
      ? static_cast<LinearPreconditioner&>(diagonal_pc)
      : use_iccg ? static_cast<LinearPreconditioner&>(*iccg)
      : use_mg ? static_cast<LinearPreconditioner&>(mg) : static_cast<LinearPreconditioner&>(dilu);
  if (rank == 0) std::fprintf(stdout, "cn_pressure_preconditioner kind=%s face_diagonal_ratio=%.17g spd_admitted=%d grounding_exchanges=%u\n",
      use_diagonal ? "diagonal" : use_iccg ? "iccg" : use_mg ? "multigrid" : "dilu", global_ratio,
      int(iccg_admission.spd),iccg_admission.grounding_exchanges);
  if (run.pressure_mg_profiling) {
    // Diagnostic identity of the actual distributed matrix and RHS.
    // Rank and row order bind the decomposition; solver identities
    // are excluded so different Krylov methods can share this input.
    std::uint64_t hashes[2]{UINT64_C(1469598103934665603),
                            UINT64_C(1469598103934665603)};
    for (auto& hash : hashes) hash = detail::product_mix(hash,static_cast<std::uint64_t>(rank));
    for (const auto& row : rows) {
      hashes[0] = detail::product_mix(hashes[0],product_double_bits(row.diagonal));
      for (double value : row.neighbour)
        hashes[0] = detail::product_mix(hashes[0],product_double_bits(value));
      hashes[1] = detail::product_mix(hashes[1],product_double_bits(row.rhs));
    }
    std::uint64_t global[2]{};
    if (MPI_Allreduce(hashes,global,2,MPI_UINT64_T,MPI_BXOR,run.communicator) != MPI_SUCCESS)
      return {StatusCode::mpi_failure,kProductCollective};
    if (rank == 0) std::fprintf(stdout,
        "cold_matrix outer=%u matrix=%016llx rhs=%016llx algorithm=%s\n",
        cold_outer,static_cast<unsigned long long>(global[0]),
        static_cast<unsigned long long>(global[1]),
        dual_esf ? "bicgstab" : product.piso.pressure_algorithm() == LinearAlgorithm::pcg ? "iccg" : product.piso.pressure_algorithm() == LinearAlgorithm::fgmres ? "fgmres" : "bicgstab");
  }
  std::size_t ordinal{};
  for (int z = 0; z < cells.z; ++z)
    for (int y = 0; y < cells.y; ++y)
      for (int x = 0; x < cells.x; ++x, ++ordinal) {
        pressure_rhs.unchecked({x, y, z}, 0) = use_iccg ? scaled_rows[ordinal].rhs : rows[ordinal].rhs;
        pressure_correction.unchecked({x, y, z}, 0) = 0;
      }
  cn.phase_timer.phase(7);
  const double solve_begin = MPI_Wtime();
  detail::ColdPressureContinuityAudit continuity_audit(
      as_const(trial_density),as_const(trial_pressure),attempt_pressure_reference,step.dt,
      product.topology ? product.topology->region() : Span<const std::uint8_t>{},
      detail::product_mix(product.piso.fingerprint(),UINT64_C(0x434f4c4441554431)),fixed_eos);
  detail::IccgOriginalEquationAudit iccg_audit(continuity_audit,
      as_const(pressure_diagonal),pressure_energy_e_p,original_l2_limit,
      detail::product_mix(product.piso.fingerprint(),UINT64_C(0x4943434752415544)));
  const LinearSolveInvocation pressure_call{
      as_const(pressure_rhs), pressure_correction, identity,
      pressure_control,dual_esf ? nullptr : use_iccg ? static_cast<LinearConvergenceAudit*>(&iccg_audit) : &continuity_audit};
  const auto solved = dual_esf
      ? detail::solve_bicgstab_impl(op,pc,pressure_call,pressure_workspace,
          product.reductions,nullptr,checked_pressure)
      : use_iccg
      ? solve_pcg(op,pc,pressure_call,product.krylov_workspace,product.reductions)
      : product.piso.pressure_algorithm() == LinearAlgorithm::fgmres
          ? solve_fgmres(op, pc, pressure_call, product.krylov_workspace, product.reductions)
          : solve_bicgstab(op, pc, pressure_call, product.krylov_workspace, product.reductions);
  pressure_exchange.close();
  const double solve_time = MPI_Wtime() - solve_begin;
  cn.phase_timer.phase(8);
  ++report.cold.pressure_solve_calls;
  report.cold.pressure_iterations += solved.iterations;
  report.cold.final_pressure = solved;
  report.cold.pressure_original_l2 = use_iccg ? iccg_audit.last_original_l2() : solved.final_true_residual;
  report.cold.pressure_original_l2_limit = use_iccg ? original_l2_limit : solved.true_residual_limit;
  if(rank==0)std::fprintf(stdout,
      "cold_pressure_continuity_audit calls=%llu rejected=%llu metric=%.17g limit=%.17g true_residual_limit=%.17g step_committed=0\n",
      static_cast<unsigned long long>(solved.convergence_audits),
      static_cast<unsigned long long>(solved.convergence_rejections),
      solved.final_convergence_metric,solved.convergence_limit,solved.true_residual_limit);

  probe_status = solved.status;
  if (probe_status && dual_esf &&
      !(solved.final_true_residual <= solved.true_residual_limit))
    probe_status = {StatusCode::numerical_failure, 17816};
  FieldView dp = pressure_correction;
  dp.field = product.fields.krylov_vectors;
  HaloTicket ticket;
  if (probe_status)
    probe_status = product.krylov_halo.begin(140U, {&dp, 1U}, ticket);
  if (probe_status)
    probe_status = product.krylov_halo.finish(ticket, {&dp, 1U});
  if (probe_status)
    probe_status = detail::fill_cold_pressure_ghosts(cold_boundary, dp, projection);
  probe_status = product.reductions.consensus(probe_status);
  const double audit_begin = MPI_Wtime();
  detail::PressureResidualSquares pressure_rows;
  double update_audit[4]{};
  double audit[6]{}; // max matrix residual, conservative continuity,
                     // parity, relative residual, max dp, integrated
                     // defect
  if (probe_status) {
    ordinal = 0;
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x, ++ordinal) {
          const Int3 c{x, y, z};
          if (product.topology &&
              !product.topology->is_fluid_global(
                  {x + product.patch.begin.x, y + product.patch.begin.y,
                   z + product.patch.begin.z}))
            continue;
          const auto &row = rows[ordinal];
          const auto &fs = faces[ordinal];
          const Int3 nb[] = {{x - 1, y, z}, {x + 1, y, z},
                             {x, y - 1, z}, {x, y + 1, z},
                             {x, y, z - 1}, {x, y, z + 1}};
          const double center = dp.unchecked(c, 0),
                       rho = trial_density.unchecked(c, 0);
          const double derivative = fixed_eos ? 0. :
              rho / (attempt_pressure_reference +
                     trial_pressure.unchecked(c, 0));
          const double volume =
              detail::cell_volume(product.equations.kernels(), c);
          double ax = row.diagonal * center;
          double continuity =
              (rho - rho_history.accepted.unchecked(c, 0)) / step.dt +
              derivative * center / step.dt -
              detail::mass_source_rate(coupled_mass_source,c);
          double scale =
              std::abs(row.rhs) + std::abs(row.diagonal * center);
          double physical_scale =
              std::abs((rho - rho_history.accepted.unchecked(c, 0)) /
                       step.dt) +
              std::abs(derivative * center / step.dt) +
              std::abs(detail::mass_source_rate(coupled_mass_source,c));
          for (unsigned f = 0; f < 6; ++f) {
            if (row.neighbour[f] != 0) {
              ax -= row.neighbour[f] * dp.unchecked(nb[f], 0);
              scale +=
                  std::abs(row.neighbour[f] * dp.unchecked(nb[f], 0));
            }
            const auto &face = fs[f];
            double flux = face.mass_flux;
            if (!face.solid_neighbour && !face.prescribed_mass_flux) {
              const double lower = dp.unchecked(f % 2 ? c : nb[f], 0),
                           upper = dp.unchecked(f % 2 ? nb[f] : c, 0);
              flux -= (face.projection + 0.5 * face.limiter_diffusion) *
                      (upper - lower);
              flux += 0.5 * face.density_flux *
                      (face.owner_lower_weight * lower +
                       (1 - face.owner_lower_weight) * upper);
            }
            continuity += (f % 2 ? 1 : -1) * flux / volume;
            physical_scale +=
                (std::abs(flux) + std::abs(face.mass_flux)) / volume;
          }
          const double residual = ax - row.rhs;
          const double absolute_p = attempt_pressure_reference +
                                    trial_pressure.unchecked(c, 0);
          const double new_p = absolute_p + center,
                       new_rho = rho + derivative * center;
          const double physical_continuity =
              continuity + (new_rho - rho) / step.dt -
              derivative * center / step.dt;
          update_audit[0] = std::max(
              update_audit[0],
              std::abs(new_rho - (fixed_eos ? rho : rho * new_p / absolute_p)) / rho);
          update_audit[1] =
              std::max(update_audit[1], std::abs(physical_continuity));
          update_audit[2] =
              std::max(update_audit[2],
                       double(!std::isfinite(new_p) || (!fixed_eos && new_p <= 0) ||
                              !std::isfinite(new_rho) || new_rho <= 0));
          update_audit[3] += physical_continuity * volume;
          pressure_rows.add(residual);
          audit[0] = std::max(audit[0], std::abs(residual));
          audit[1] = std::max(audit[1], std::abs(continuity));
          audit[2] = std::max(
              audit[2], std::abs(continuity - residual) /
                            std::max(1.0, scale + physical_scale));
          audit[3] = std::max(audit[3], std::abs(residual) /
                                            std::max(1.0, scale));
          audit[4] = std::max(audit[4], std::abs(center));
          audit[5] += continuity * volume;
        }
  }
  double global_update[4]{};
  MPI_Allreduce(update_audit, global_update, 3, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  MPI_Allreduce(update_audit + 3, global_update + 3, 1, MPI_DOUBLE,
                MPI_SUM, run.communicator);
  double global_audit[6]{};
  if (MPI_Allreduce(audit, global_audit, 5, MPI_DOUBLE, MPI_MAX,
                    run.communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCollective};
  // Reuse the integral reduction. Do not alter the stopping norm,
  // preconditioned system, or the independent continuity checks.
  const double sums[]{audit[5], pressure_rows.relative_to(global_audit[0]),
                      static_cast<double>(pressure_rows.count),
                      pressure_rows.valid ? 0. : 1.};
  double totals[4]{};
  if (MPI_Allreduce(sums, totals, 4, MPI_DOUBLE, MPI_SUM,
                    run.communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCollective};
  global_audit[5] = totals[0];
  report.cold.pressure_algorithm_used = dual_esf
      ? LinearAlgorithm::bicgstab : product.piso.pressure_algorithm();
  report.cold.pressure_stop_maximum = !use_iccg && pressure_control.maximum_norm;
  report.cold.pressure_residual_cells = static_cast<std::uint64_t>(totals[2]);
  report.cold.pressure_residual_linf = global_audit[0];
  report.cold.pressure_residual_l2 = global_audit[0] * std::sqrt(totals[1]);
  if (totals[3] != 0. || !std::isfinite(report.cold.pressure_residual_l2))
    return {StatusCode::numerical_failure, 17816};
  const double audit_time = MPI_Wtime() - audit_begin;
  double times[] = {assembly, setup, solve_time, audit_time,
      solved.operator_nanoseconds * 1e-9, solved.preconditioner_nanoseconds * 1e-9,
      solved.arnoldi_dot_nanoseconds * 1e-9, solved.arnoldi_reduce_nanoseconds * 1e-9,
      solved.arnoldi_update_nanoseconds * 1e-9}, max_times[9]{};
  MPI_Allreduce(times, max_times, 9, MPI_DOUBLE, MPI_MAX, run.communicator);
  if (rank == 0)
    std::fprintf(
        stdout,
        "cold_solve status=%u/%u termination=%u iterations=%u "
        "initial=%.17g final=%.17g assembly=%.17g setup=%.17g "
        "solve=%.17g audit=%.17g matrix_max=%.17g continuity_max=%.17g "
        "parity=%.17g relative_max=%.17g dp_max=%.17g "
        "mass_defect=%.17g dt=%.17g step_committed=0 "
        "algorithm=%s operator_s=%.17g preconditioner_s=%.17g "
        "arnoldi_dot_s=%.17g arnoldi_reduce_s=%.17g arnoldi_update_s=%.17g "
        "operator_calls=%llu preconditioner_calls=%llu reduction_calls=%llu\n",
        unsigned(probe_status.code), probe_status.detail,
        unsigned(solved.termination), solved.iterations,
        solved.initial_true_residual, solved.final_true_residual,
        max_times[0], max_times[1], max_times[2], max_times[3],
        global_audit[0], global_audit[1], global_audit[2],
        global_audit[3], global_audit[4], global_audit[5], step.dt,
        dual_esf ? "bicgstab" : product.piso.pressure_algorithm() == LinearAlgorithm::pcg ? "iccg" : product.piso.pressure_algorithm() == LinearAlgorithm::fgmres ? "fgmres" : "bicgstab",
        max_times[4], max_times[5], max_times[6], max_times[7], max_times[8],
        static_cast<unsigned long long>(solved.operator_applies),
        static_cast<unsigned long long>(solved.preconditioner_applies),
        static_cast<unsigned long long>(solved.reduction_calls));
  if (rank == 0)
    std::fprintf(stdout,
                 "cold_update fixed_T_Y_EOS=%.17g "
                 "stored_density_continuity_max=%.17g invalid_state=%g "
                 "stored_density_mass_defect=%.17g\n",
                 global_update[0], global_update[1], global_update[2],
                 global_update[3]);
  if (!probe_status)
    return probe_status;
  if (global_update[2] != 0 ||
      global_update[0] > detail::kColdEosRoundoff)
    return {StatusCode::invalid_plan, 17805};
  if (global_audit[2] > 128 * std::numeric_limits<double>::epsilon())
    return {StatusCode::invalid_plan, 17804};
  const double gradient_begin = MPI_Wtime();
  FieldView gradient;
  probe_status =
      runtime_write_view(product.fields.pressure_gradient, gradient);
  if (probe_status && product.ibm_pressure_donors)
    probe_status = product.ibm_pressure_donors->exchange(
        kIbmPressureCorrectionDonorStage, {&pressure_correction, 1});
  const ConstFieldView correction_read = as_const(pressure_correction);
  if (probe_status)
    probe_status = cartesian_gradient(product.equations.kernels(),
                                      {{&correction_read, 1},
                                       {&gradient, 1},
                                       {{0, 0, 0}, cells},
                                       0,
                                       0,
                                       1,
                                       0,
                                       nullptr});
  if (probe_status && product.ibm_equations)
    probe_status = product.ibm_equations->correct_pressure_gradient(
        correction_read, gradient);
  probe_status = product.reductions.consensus(probe_status);
  const double gradient_time = MPI_Wtime() - gradient_begin;
  const double update_begin = MPI_Wtime();
  double local_update[7]{};
  if (probe_status) {
    ordinal = 0;
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x, ++ordinal) {
          const Int3 c{x, y, z};
          const bool active =
              !product.topology ||
              product.topology->is_fluid_global(
                  {x + product.patch.begin.x, y + product.patch.begin.y,
                   z + product.patch.begin.z});
          const Int3 nb[] = {{x - 1, y, z}, {x + 1, y, z},
                             {x, y - 1, z}, {x, y + 1, z},
                             {x, y, z - 1}, {x, y, z + 1}};
          if (!active) {
            for (unsigned a = 0; a < 3; ++a)
              trial_velocity.unchecked(c, a) = 0;
            continue;
          }
          const double rho = trial_density.unchecked(c, 0),
                       absolute_p = attempt_pressure_reference +
                                    trial_pressure.unchecked(c, 0);
          const double correction = pressure_correction.unchecked(c, 0);
          for (unsigned a = 0; a < 3; ++a) {
            const double du = (full_step ? -step.dt / rho
                : -2 * step.dt / (rho + rho_history.accepted.unchecked(c, 0))) *
                gradient.unchecked(c, a);
            const double value = trial_velocity.unchecked(c, a) + du;
            local_update[0] = std::max(
                local_update[0], std::abs(gradient.unchecked(c, a)));
            local_update[1] = std::max(local_update[1], std::abs(du));
            local_update[2] =
                std::max(local_update[2], std::abs(value));
            if (!std::isfinite(value))
              probe_status = {StatusCode::numerical_failure, 17806};
            trial_velocity.unchecked(c, a) = value;
          }
          trial_pressure.unchecked(c, 0) += correction;
          if(!fixed_eos) trial_density.unchecked(c, 0) +=
              rho / absolute_p * correction;
          for (unsigned f = 0; f < 6; ++f) {
            const auto &face = faces[ordinal][f];
            double flux = face.mass_flux;
            if (!face.solid_neighbour && !face.prescribed_mass_flux) {
              const double lower = pressure_correction.unchecked(
                               f % 2 ? c : nb[f], 0),
                           upper = pressure_correction.unchecked(
                               f % 2 ? nb[f] : c, 0);
              flux -= (face.projection + 0.5 * face.limiter_diffusion) *
                      (upper - lower);
              flux += 0.5 * face.density_flux *
                      (face.owner_lower_weight * lower +
                       (1 - face.owner_lower_weight) * upper);
            }
            const Int3 at = f % 2 ? nb[f] : c;
            if (f / 2 == 0)
              provisional_flux.x.unchecked(at) = flux;
            else if (f / 2 == 1)
              provisional_flux.y.unchecked(at) = flux;
            else
              provisional_flux.z.unchecked(at) = flux;
          }
        }
    if (probe_status && product.ibm_equations)
      probe_status = product.ibm_equations->validate_interface_flux(
          as_const(provisional_flux));
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x) {
          const Int3 c{x, y, z};
          const bool active =
              !product.topology ||
              product.topology->is_fluid_global(
                  {x + product.patch.begin.x, y + product.patch.begin.y,
                   z + product.patch.begin.z});
          if (!active) {
            for (unsigned a = 0; a < 3; ++a)
              local_update[6] =
                  std::max(local_update[6],
                           std::abs(trial_velocity.unchecked(c, a)));
            continue;
          }
          const double volume =
              detail::cell_volume(product.equations.kernels(), c);
          const double div =
              (provisional_flux.x.unchecked({x + 1, y, z}) -
               provisional_flux.x.unchecked(c)) +
              (provisional_flux.y.unchecked({x, y + 1, z}) -
               provisional_flux.y.unchecked(c)) +
              (provisional_flux.z.unchecked({x, y, z + 1}) -
               provisional_flux.z.unchecked(c));
          const double residual =
              (trial_density.unchecked(c, 0) -
               rho_history.accepted.unchecked(c, 0)) /
                  step.dt +
              div / volume - detail::mass_source_rate(coupled_mass_source,c);
          local_update[3] =
              std::max(local_update[3], std::abs(residual));
          local_update[4] += residual * volume;
          local_update[5] = std::max(
              local_update[5],
              std::abs(residual) /
                  std::max(1.0, std::abs(trial_density.unchecked(c, 0) /
                                         step.dt)));
        }
  }
  probe_status = product.reductions.consensus(probe_status);
  const double update_time = MPI_Wtime() - update_begin;
  double global_u[7]{};
  MPI_Allreduce(local_update, global_u, 7, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  MPI_Allreduce(local_update + 4, global_u + 4, 1, MPI_DOUBLE, MPI_SUM,
                run.communicator);
  double local_u_time[] = {gradient_time, update_time},
         global_u_time[2]{};
  MPI_Allreduce(local_u_time, global_u_time, 2, MPI_DOUBLE, MPI_MAX,
                run.communicator);
  if (rank == 0)
    std::fprintf(
        stdout,
        "cold_velocity status=%u/%u gradient_s=%.17g update_s=%.17g "
        "gradient_max=%.17g du_max=%.17g component_max=%.17g "
        "continuity_max=%.17g mass_defect=%.17g "
        "continuity_rho_dt=%.17g solid_velocity_max=%.17g "
        "stored_fields=1 step_committed=0\n",
        unsigned(probe_status.code), probe_status.detail,
        global_u_time[0], global_u_time[1], global_u[0], global_u[1],
        global_u[2], global_u[3], global_u[4], global_u[5],
        global_u[6]);
  if (!probe_status)
    return probe_status;
  if (global_u[6] != 0 ||
      (!dual_esf && global_u[5] > 64 * std::numeric_limits<double>::epsilon()))
    return {StatusCode::invalid_plan, 17807};
  status = refresh_coupled_state(
      kCoupledStateC1Stage,
      BoundaryThermophysicalGhostPhase::corrector_one, probe_status);
  return status;
}

}  // namespace hundun
