// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::kCoupledStateC1Stage;

Status ProductDriver::Impl::Trial::solve_cn_momentum(CnSweep& cn) {
  cn.phase_timer.phase(2);
  const double reference_begin = MPI_Wtime();
  cold_freeze_sgs = false;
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

  const double state_refresh_time = MPI_Wtime() - reference_begin;
  cold_freeze_sgs = true;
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
  cn.phase_timer.phase(3);
  const double source_kernel_begin = MPI_Wtime();
  if (probe_status)
    probe_status = assemble_momentum_predictor(
        product.equations.momentum(), equation_state, material,
        as_const(velocity_gradient), momentum_contributions, assembly,
        momentum_system, momentum_low_order_rhs_delta,
        momentum_certificate);
  const double source_kernel_time = MPI_Wtime() - source_kernel_begin;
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
  cn.phase_timer.phase(4);
  double total_solve{}, max_delta{}, max_velocity{};
  auto& momentum_workspace=dual_esf ? product.transport_krylov_workspace : cn.equation_workspace;
  for (unsigned component = 0; component < 3; ++component) {
    LinearIdentity identity{product.piso.fingerprint(),
                            0x434f4c444d4f4d00ULL + component,
                            product.geometry.fingerprint(),
                            momentum_workspace.fingerprint(),
                            0x434f4c444d4f4d31ULL + component};
    detail::ColdPressureOperator op(rows[component], cells,
                                    product.krylov_halo, identity);
    const bool compact_u=dual_esf && detail::cold_flow_reuse();
    detail::ColdPressureDilu pc(rows[component], cells, identity, false,
        compact_u ? product.esf.pressure_sweeps() : nullptr,cn.checked_momentum);
    const double solve_begin = MPI_Wtime();
    if (compact_u) op.prepare_frozen_stencil(product.esf.stencil_storage());
    probe_status = pc.prepare();
    detail::ColdKrylovExchange exchange;
    if (probe_status && cn.checked_momentum) {
      probe_status=exchange.enter(product.krylov_halo);
      if(probe_status) op.use_checked_halo();
    }
    probe_status = product.reductions.consensus(probe_status);
    if (!probe_status)
      return probe_status;
    std::size_t index{};
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x, ++index) {
          pressure_rhs.unchecked({x, y, z}, 0) =
              rows[component][index].rhs;
          pressure_correction.unchecked({x, y, z}, 0) =
              trial_velocity.unchecked({x, y, z}, component);
        }
    // Solve A*delta_u = b-A*u. Scaling the inner tolerance by the
    // complete momentum RHS can accept a small but unresolved velocity
    // defect without an iteration. Keep the configured controls and
    // apply them to the correction equation instead.
    if (!dual_esf) {
      FieldView correction_seed = pressure_correction;
      // Same halo-compatible view used by the terminal momentum audit.
      correction_seed.field = product.fields.krylov_vectors;
      probe_status = op.residual(correction_seed, pressure_rhs);
      probe_status = product.reductions.consensus(probe_status);
      if (!probe_status)
        return probe_status;
      for (int z = 0; z < cells.z; ++z)
        for (int y = 0; y < cells.y; ++y)
          for (int x = 0; x < cells.x; ++x) {
            const Int3 c{x, y, z};
            pressure_rhs.unchecked(c, 0) = -pressure_rhs.unchecked(c, 0);
            pressure_correction.unchecked(c, 0) = 0.0;
          }
    }
    // The selected Krylov solver owns its true-residual evaluations.
    // The independent terminal audit checks the final coupled state.
    // Keep partition errors from the pressure and momentum solves
    // below the next step's chemistry and mixing perturbations.
    const double momentum_tolerance = fixed_eos ? 1.e-14 :
        strict_esf && product.esf.deterministic() ? 1.e-13 :
        strict_esf ? (cn.reference_stopping ? std::min(1e-7, product.cold_stopping->momentum) : 1e-13) :
        product.esf.deterministic()
        ? (product.cold_stopping ? product.cold_stopping->momentum : 1e-6) : 1e-4;
    auto momentum_control=dual_esf
        ? LinearSolveControl{momentum_tolerance*cn.reference_momentum_scale,0.,product.esf.deterministic() ? 100U : 50U,product.esf.deterministic() ? 101U : 51U,0,true,true,true}
        : cn.equation_solve;
    // A quiescent fixed-p0 seed has no accepted rho*u scale until
    // the first corrector. The assembled source is already nonzero.
    // Anchor just that solve to its own RHS, then use the measured
    // corrector momentum as for all other quiescent starts.
    if (dual_esf && fixed_eos && cn.quiescent_reference_pending)
      momentum_control.relative_tolerance = momentum_tolerance;
    const LinearSolveInvocation momentum_call{as_const(pressure_rhs),pressure_correction,
        identity,momentum_control};
    auto solved=dual_esf
        ? solve_bicgstab(op,pc,momentum_call,momentum_workspace,product.reductions)
        : solve_fgmres(op,pc,momentum_call,momentum_workspace,product.reductions);
    ++report.cold.momentum_solve_calls;
    report.cold.momentum_iterations += solved.iterations;
    report.cold.final_momentum[component] = solved;
    probe_status = solved.status;
    if(probe_status && (product.esf.deterministic() || fixed_eos) &&
        solved.final_true_residual>solved.true_residual_limit)
      probe_status={StatusCode::numerical_failure,17816};
    const double elapsed = MPI_Wtime() - solve_begin;
    total_solve += elapsed;
    double max_elapsed{};
    MPI_Allreduce(&elapsed, &max_elapsed, 1, MPI_DOUBLE, MPI_MAX,
                  run.communicator);
    if (rank == 0)
      std::fprintf(
          stdout,
          "cold_momentum_solve component=%u status=%u/%u iterations=%u "
          "solve_setup_s=%.17g initial=%.17g final=%.17g rhs_basis=%s\n",
          component, unsigned(probe_status.code), probe_status.detail,
          solved.iterations, max_elapsed, solved.initial_true_residual,
          solved.final_true_residual,
          dual_esf ? "total_velocity" : "velocity_correction");
    if (!probe_status)
      return probe_status;
    index = 0;
    for (int z = 0; z < cells.z; ++z)
      for (int y = 0; y < cells.y; ++y)
        for (int x = 0; x < cells.x; ++x, ++index) {
          Int3 c{x, y, z};
          const double v = dual_esf
              ? pressure_correction.unchecked(c, 0)
              : pressure_correction.unchecked(c, 0) +
                    trial_velocity.unchecked(c, component);
          max_delta = std::max(
              max_delta,
              std::abs(v - trial_velocity.unchecked(c, component)));
          max_velocity = std::max(max_velocity, std::abs(v));
          trial_velocity.unchecked(c, component) = v;
        }
  }
  double local[] = {reference_time, assembly_time, total_solve,
                    max_delta, max_velocity, state_refresh_time,
                    source_kernel_time}, global[7]{};
  MPI_Allreduce(local, global, 7, MPI_DOUBLE, MPI_MAX, run.communicator);
  std::uint64_t counts[] = {observed.solid_rows, observed.cut_links,
                            observed.physical_links},
                global_counts[3]{};
  MPI_Allreduce(counts, global_counts, 3, MPI_UINT64_T, MPI_SUM,
                run.communicator);
  if (rank == 0)
    std::fprintf(
        stdout,
        "cold_momentum_complete source_assembly_s=%.17g "
        "closure_s=%.17g solve_setup_s=%.17g "
        "delta_from_outer_start=%.17g "
        "velocity_max=%.17g solid_rows=%llu removed_cut_links=%llu "
        "physical_component_faces=%llu dt=%.17g "
        "state_refresh_s=%.17g source_kernel_s=%.17g step_committed=0\n",
        global[0], global[1], global[2], global[3], global[4],
        (unsigned long long)global_counts[0],
        (unsigned long long)global_counts[1],
        (unsigned long long)global_counts[2], step.dt, global[5], global[6]);
  cn.phase_timer.phase(2);
  status = refresh_coupled_state(
      kCoupledStateC1Stage,
      BoundaryThermophysicalGhostPhase::corrector_one, probe_status);
  return status;
}

}  // namespace hundun
