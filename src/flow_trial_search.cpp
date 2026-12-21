// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::diagnostic_global_cell;
using plan_detail::kProductBinding;
using plan_detail::kProductPressureEnergy;
using plan_detail::product_double_bits;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_candidate_globalization_diagnostic;
using plan_detail::g_candidate_globalization_published;
using plan_detail::publish_candidate_globalization_diagnostic;
#endif

bool ProductDriver::Impl::Trial::pressure_energy_loop_merit(const PressureEnergyCandidateLoopResult& loop, double& merit) noexcept {
  merit = 0.0;
  return loop.replay_valid && detail::product_pressure_coupled_merit(
      loop.replay.sample.global_normalized_continuity,
      loop.replay.sample.energy_merit_weight *
          loop.replay.sample.global_normalized_energy, merit);
}

bool ProductDriver::Impl::Trial::pressure_energy_components_converged(const PressureEnergyCandidateLoopResult& loop) noexcept {
  return loop.replay_valid &&
         loop.replay.sample.thermodynamically_admissible &&
         loop.replay.sample.state_and_flux_finite &&
         std::isfinite(
             loop.replay.sample.global_normalized_continuity) &&
         std::isfinite(loop.replay.sample.global_normalized_energy) &&
         loop.replay.sample.global_normalized_continuity <=
             coupled_continuity_target &&
         loop.replay.sample.global_normalized_energy <=
             product.summary.terminal_continuity_tolerance;
}

LinearSolveControl ProductDriver::Impl::Trial::pressure_inexact_control(const PressureEnergyCandidateLoopResult* loop, double previous_merit, bool previous_merit_available) noexcept {
  detail::ProductPressureInexactForcingState forcing;
  forcing.previous_merit = previous_merit;
  forcing.terminal_tolerance =
      coupled_continuity_target;
  forcing.previous_merit_available = previous_merit_available;
  double merit = 0.0;
  if (loop != nullptr && pressure_energy_loop_merit(*loop, merit)) {
    forcing.normalized_continuity =
        loop->replay.sample.global_normalized_continuity;
    forcing.normalized_energy =
        loop->replay.sample.energy_merit_weight *
            loop->replay.sample.global_normalized_energy;
    forcing.residual_available = true;
  }
  return detail::product_pressure_inexact_forcing_control(
      product.piso.pressure_solve(), forcing);
}

Status ProductDriver::Impl::Trial::run_pressure_energy_candidate_loop(std::uint8_t corrector, std::uint8_t refinement_iteration, const PressureEnergyJacobianObservation& jacobian_observation, const PisoIntermediateCertificate& intermediate, const PressureCorrectionCertificate& pressure, ConstFaceFluxView baseline_flux, double extrapolated_alpha, bool stationary_only, PressureEnergyCandidateLoopResult& loop) {
  loop = {};
  run.pressure_energy_globalization.last_loop_work = {};
  run.pressure_energy_globalization.last_extrapolation = {};
  run.pressure_energy_globalization.candidate_evaluation_status = {};
  const DriverResourceReport candidate_resource_before =
      run.resource_snapshot();
  const std::size_t expected_energy_values =
      static_cast<std::size_t>(cells.x) *
      static_cast<std::size_t>(cells.y) *
      static_cast<std::size_t>(cells.z);
  if (run.pressure_energy_baseline_energy_residual.size() !=
      expected_energy_values)
    return Status{StatusCode::invalid_plan, kProductBinding};
  // The live residual is an independent alpha-zero oracle only for an
  // armed diagnostic in a periodic/closed domain.  Open boundaries must
  // first install the candidate's final physical flux, so their baseline
  // is captured after the first candidate energy assembly instead.
  if (alpha_zero_diagnostic_oracle_armed() &&
      pressure_reference_kind !=
          PressureReferenceKind::boundary_absolute) {
    std::size_t baseline_energy_offset = 0U;
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x;
             ++x, ++baseline_energy_offset)
          run.pressure_energy_baseline_energy_residual
              [baseline_energy_offset] =
                  pressure_energy_r_e.unchecked({x, y, z}, 0U);
  }
  double local_direction[2U]{};
  Status local;
  loop.direction = pressure_energy_direction_fingerprint(
      corrector, pressure, local_direction, local);
  if (local &&
      (!std::isfinite(extrapolated_alpha) ||
       extrapolated_alpha < 1.0 ||
       extrapolated_alpha > kPressureEnergyAitkenMaximumAlpha))
    local = {StatusCode::invalid_plan, kProductPressureEnergy};
  double global_direction[2U]{};
  Status candidate_status = product.reductions.checked_max(
      {local_direction, 2U}, {global_direction, 2U}, local);
  if (!candidate_status) return candidate_status;
  loop.maximum_pressure_direction = global_direction[0U];
  loop.maximum_enthalpy_direction = global_direction[1U];

  PisoFixedMomentumStageAuthority bound_state;
  candidate_status =
      product.coupler.make_fixed_momentum_stage_authority(
          intermediate, pressure, bound_state);
  if (!candidate_status)
    return Status{candidate_status.code,
                  kProductPressureEnergy + 101U};
  loop.authority = bound_state;
  const auto tracked_evaluate =
      [&](double alpha, std::size_t ordinal,
          const PisoFixedMomentumExactCandidateCertificate*
              exact_baseline,
          PressureEnergyCandidateArtifacts& artifacts) {
        auto& total = run.pressure_energy_globalization.work;
        auto& current = run.pressure_energy_globalization.last_loop_work;
        for (auto* work : {&total, &current}) {
          if (alpha == 0.0)
            ++work->baseline_evaluations;
          else if (alpha > 1.0)
            ++work->extrapolation_evaluations;
          else
            ++work->ladder_evaluations;
        }
        const auto begin = std::chrono::steady_clock::now();
        const auto before_phases = current.local_phase_nanoseconds;
        const Status result = evaluate_pressure_energy_candidate(
            corrector, bound_state, pressure, exact_baseline, loop.direction,
            alpha, ordinal, baseline_flux, artifacts);
        for (std::size_t i = 0U; i < before_phases.size(); ++i)
          total.local_phase_nanoseconds[i] +=
              current.local_phase_nanoseconds[i] - before_phases[i];
        const auto elapsed = static_cast<std::uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - begin)
                .count());
        for (auto* work : {&total, &current}) {
          if (!result) ++work->incomplete_evaluations;
          auto& accumulated = work->local_evaluation_nanoseconds;
          accumulated = elapsed > UINT64_MAX - accumulated
                            ? UINT64_MAX
                            : accumulated + elapsed;
        }
        return result;
      };
  constexpr std::size_t baseline_ordinal =
      kPressureEnergyGlobalizationCandidateCount;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const bool inspect_linear_target = g_candidate_globalization_published.load(
      std::memory_order_acquire);
  if (inspect_linear_target) {
    // Ch and its row scaling have no live consumer after the Schur
    // solve and are rebuilt at the next solve. Candidate energy uses
    // both residual fields as output/scratch, so retain both RHSs.
    candidate_status = copy_interior(as_const(pressure_energy_r_c),
                                      pressure_energy_c_h);
    if (candidate_status)
      candidate_status = copy_interior(as_const(pressure_energy_r_e),
                                        pressure_energy_c_h_row_scale);
    if (!candidate_status) return candidate_status;
  }
#endif
  PressureEnergyCandidateArtifacts baseline_artifacts;
  candidate_status = tracked_evaluate(0.0, baseline_ordinal, nullptr,
                                      baseline_artifacts);
  if (!candidate_status) return candidate_status;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (inspect_linear_target) {
    std::array<double, 2U> local_gap{}, global_gap{};
    std::uint64_t local_worst_cell = UINT64_MAX;
    Status gap_status;
    std::size_t flat = 0U;
    for (std::int32_t z = 0; z < cells.z && gap_status; ++z)
      for (std::int32_t y = 0; y < cells.y && gap_status; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x, ++flat) {
          if (!pressure_energy_active(flat)) continue;
          const Int3 cell{x, y, z};
          const double volume = detail::cell_volume(product.equations.kernels(), cell);
          const double rho = pressure_energy_candidate_density.unchecked(cell, 0U);
          const auto flux = baseline_artifacts.flux;
          const double temporal = volume * (run.effective_bdf.a0 * rho +
              run.effective_bdf.a1 * rho_history.accepted.unchecked(cell, 0U) +
              (run.effective_bdf.order == 2U ? run.effective_bdf.a2 *
                  rho_history.previous.unchecked(cell, 0U) : 0.0));
          const double exact_c = temporal + flux.x.unchecked({x + 1, y, z}) -
              flux.x.unchecked(cell) + flux.y.unchecked({x, y + 1, z}) -
              flux.y.unchecked(cell) + flux.z.unchecked({x, y, z + 1}) -
              flux.z.unchecked(cell);
          const double scale_c = 2.0 * std::abs(volume * run.effective_bdf.a0 * rho) +
              std::abs(flux.x.unchecked({x + 1, y, z})) + std::abs(flux.x.unchecked(cell)) +
              std::abs(flux.y.unchecked({x, y + 1, z})) + std::abs(flux.y.unchecked(cell)) +
              std::abs(flux.z.unchecked({x, y, z + 1})) + std::abs(flux.z.unchecked(cell));
          double scale_e = 0.0;
          if (!pressure_energy_temporal_scale(attempt_pressure_reference,
                  as_const(trial_density), as_const(trial_enthalpy),
                  as_const(trial_pressure), cell, volume, scale_e)) {
            gap_status = {StatusCode::invalid_plan, kProductPressureEnergy};
            break;
          }
          const double c_gap =
              std::abs(exact_c - pressure_energy_c_h.unchecked(cell, 0U)) / scale_c;
          if (c_gap > local_gap[0U]) {
            local_gap[0U] = c_gap;
            const Int3 global{x + product.patch.begin.x,
                              y + product.patch.begin.y,
                              z + product.patch.begin.z};
            local_worst_cell = diagnostic_global_cell(global, product.geometry.global_cells());
          }
          local_gap[1U] = std::max(local_gap[1U],
              std::abs(pressure_energy_r_e.unchecked(cell, 0U) -
                  pressure_energy_c_h_row_scale.unchecked(cell, 0U)) / scale_e);
        }
    candidate_status = product.reductions.checked_max(
        {local_gap.data(), local_gap.size()},
        {global_gap.data(), global_gap.size()}, gap_status);
    if (!candidate_status) return candidate_status;
    if (local_gap[0U] != global_gap[0U]) local_worst_cell = UINT64_MAX;
    std::uint64_t global_worst_cell = UINT64_MAX;
    if (MPI_Allreduce(&local_worst_cell, &global_worst_cell, 1,
                      MPI_UINT64_T, MPI_MIN, run.communicator) != MPI_SUCCESS)
      return Status{StatusCode::mpi_failure, kProductPressureEnergy};
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    auto diagnostic = g_candidate_globalization_diagnostic;
    const std::size_t slot = corrector == 1U ? 0U : 1U + refinement_iteration;
    if (slot < diagnostic.linear_target_gap.size()) {
      diagnostic.linear_target_gap[slot] = global_gap;
      diagnostic.linear_target_observed[slot] = true;
      diagnostic.linear_target_continuity_worst_cell[slot] = global_worst_cell;
    }
    publish_candidate_globalization_diagnostic(diagnostic);
#endif
  }
#endif
  loop.exact_baseline = baseline_artifacts.exact_certificate;
  const bool exact_baseline_binding =
      loop.exact_baseline.valid() &&
      loop.exact_baseline.alpha() == 0.0 &&
      loop.exact_baseline.corrector() == corrector &&
      loop.exact_baseline.target_time() == step.generation &&
      loop.exact_baseline.baseline_state_provenance() ==
          loop.exact_baseline.candidate_state_provenance() &&
      loop.exact_baseline.baseline_mass_flux_provenance() ==
          loop.exact_baseline.candidate_mass_flux_provenance() &&
      baseline_artifacts.sample.state_provenance ==
          loop.exact_baseline.baseline_state_provenance() &&
      baseline_artifacts.sample.mass_flux_provenance ==
          loop.exact_baseline.baseline_mass_flux_provenance();
  candidate_status = product.reductions.consensus(
      exact_baseline_binding
          ? Status{}
          : Status{StatusCode::invalid_plan,
                   kProductPressureEnergy});
  if (!candidate_status) return candidate_status;
  loop.direction = loop.exact_baseline.correction_direction();
  const PressureEnergyGlobalizationSample baseline =
      baseline_artifacts.sample;

  std::array<PressureEnergyGlobalizationSample,
             kPressureEnergyGlobalizationCandidateCount>
      candidates{};
  std::array<PlanFingerprint,
             kPressureEnergyGlobalizationCandidateCount>
      residual_replay_provenance{};
  const bool baseline_terminal_compatible =
      baseline.thermodynamically_admissible &&
      baseline.state_and_flux_finite &&
      baseline_artifacts.alpha_zero_byte_equivalent &&
      baseline.global_normalized_continuity <=
          coupled_continuity_target &&
      baseline.global_normalized_energy <=
          product.summary.terminal_continuity_tolerance;
  if (stationary_only && !baseline_terminal_compatible) {
    loop.replay = baseline_artifacts;
    return Status{};
  }
  bool selection_valid = false;
  bool selected_artifact_valid = false;
  // A terminal exact baseline is a typed no-op authority regardless of
  // the (unconsumed) raw Newton direction.  Even a uniform converged
  // state can produce roundoff-sized nonzero dp/dh; sending that
  // direction through Armijo would require an impossible strict descent
  // from an already-terminal merit.  The stationary certificate itself
  // still proves that the alpha-zero scaled corrections are exactly
  // zero and binds the complete exact baseline residual/state/flux.
  if (baseline_terminal_compatible) {
    candidate_status = product.coupler.certify_fixed_momentum_stationary(
        bound_state, loop.exact_baseline,
        baseline.global_normalized_continuity,
        baseline.global_normalized_energy, product.reductions,
        loop.stationary);
    if (!candidate_status || !loop.stationary.valid())
      return candidate_status
                 ? Status{StatusCode::invalid_plan,
                          kProductPressureEnergy}
                 : candidate_status;
    loop.selected_alpha = 0.0;
    loop.selected_ordinal =
        static_cast<std::uint8_t>(baseline_ordinal);
    // The exact alpha-zero evaluation already occupies the candidate
    // scratch and carries the complete state/flux certificate.  Keep
    // that immutable artifact for publication instead of replaying the
    // same no-op candidate through every full-field product kernel.
    loop.replay = baseline_artifacts;
    selected_artifact_valid = true;
  } else {
    Status selection_status{StatusCode::rejected_step,
                            kProductPressureEnergy};
    const auto exact_candidate_matches =
        [&](const PressureEnergyCandidateArtifacts& artifacts,
            const PressureEnergyGlobalizationSample& sample,
            double alpha) noexcept {
          const PisoFixedMomentumExactCandidateCertificate& exact =
              artifacts.exact_certificate;
          return exact.valid() && exact.alpha() == alpha &&
                 exact.corrector() == corrector &&
                 exact.target_time() == baseline.target_time &&
                 exact.correction_direction() ==
                     baseline.correction_direction &&
                 exact.baseline_state_provenance() ==
                     baseline.state_provenance &&
                 exact.baseline_mass_flux_provenance() ==
                     baseline.mass_flux_provenance &&
                 exact.candidate_state_provenance() ==
                     sample.state_provenance &&
                 exact.candidate_mass_flux_provenance() ==
                     sample.mass_flux_provenance;
        };
    if (extrapolated_alpha > 1.0) {
      PressureEnergyCandidateArtifacts extrapolated;
      auto& recorded = run.pressure_energy_globalization.last_extrapolation;
      recorded.attempted = true;
      recorded.alpha = extrapolated_alpha;
      candidate_status = tracked_evaluate(
          extrapolated_alpha, 0U, &loop.exact_baseline, extrapolated);
      recorded.evaluation_status = candidate_status;
      recorded.complete = static_cast<bool>(candidate_status);
      recorded.sample = extrapolated.sample;
      const bool complete_sample =
          static_cast<bool>(candidate_status);
      if (!candidate_status &&
          candidate_status.code != StatusCode::rejected_step &&
          candidate_status.code != StatusCode::numerical_failure)
        return candidate_status;
      if (complete_sample) {
        candidates[0U] = extrapolated.sample;
        candidate_status = product.reductions.consensus(
            exact_candidate_matches(extrapolated, candidates[0U],
                                    extrapolated_alpha)
                ? Status{}
                : Status{StatusCode::invalid_plan,
                         kProductPressureEnergy});
        if (!candidate_status) return candidate_status;
        residual_replay_provenance[0U] =
            extrapolated.residual_replay_provenance;
        loop.evaluated_candidates = 1U;
        selection_status = select_pressure_energy_extrapolation(
            baseline, candidates[0U], loop.selection);
        recorded.selection_attempted = true;
        recorded.selection_status = selection_status;
        recorded.selected = static_cast<bool>(selection_status);
        if (selection_status.code == StatusCode::rejected_step) {
          ++run.pressure_energy_globalization.work.rejected_extrapolations;
          ++run.pressure_energy_globalization.last_loop_work
                .rejected_extrapolations;
        }
        if (selection_status) {
          selection_valid = true;
          loop.replay = extrapolated;
          selected_artifact_valid = true;
        } else if (selection_status.code !=
                   StatusCode::rejected_step) {
          return selection_status;
        }
      } else {
        candidate_status = {};
      }
    }
    if (!selection_valid) {
      for (std::size_t index = 0U; index < candidates.size(); ++index) {
        const double alpha =
            std::ldexp(1.0, -static_cast<int>(index));
        PressureEnergyCandidateArtifacts artifacts;
        candidate_status = tracked_evaluate(
            alpha, index, &loop.exact_baseline, artifacts);
        run.pressure_energy_globalization.candidate_evaluation_status[index] =
            candidate_status;
        candidates[index] = artifacts.sample;
        const bool complete_sample =
            static_cast<bool>(candidate_status);
        if (!candidate_status) {
          if (candidate_status.code != StatusCode::rejected_step &&
              candidate_status.code != StatusCode::numerical_failure)
            return candidate_status;
          PressureEnergyGlobalizationSample& rejected =
              candidates[index];
          rejected.alpha = alpha;
          rejected.corrector = baseline.corrector;
          rejected.target_time = baseline.target_time;
          rejected.correction_direction =
              baseline.correction_direction;
          rejected.global_normalized_continuity =
              std::numeric_limits<double>::infinity();
          rejected.global_normalized_energy =
              std::numeric_limits<double>::infinity();
          rejected.thermodynamically_admissible = false;
          rejected.state_and_flux_finite = false;
          PlanFingerprint state = baseline.state_provenance;
          PlanFingerprint flux = baseline.mass_flux_provenance;
          do {
            ++state;
            if (state == 0U) ++state;
          } while (state == baseline.state_provenance ||
                   std::any_of(
                       candidates.begin(), candidates.begin() + index,
                       [state](const PressureEnergyGlobalizationSample&
                                   prior) noexcept {
                         return prior.state_provenance == state;
                       }));
          do {
            ++flux;
            if (flux == 0U) ++flux;
          } while (flux == baseline.mass_flux_provenance ||
                   std::any_of(
                       candidates.begin(), candidates.begin() + index,
                       [flux](const PressureEnergyGlobalizationSample&
                                  prior) noexcept {
                         return prior.mass_flux_provenance == flux;
                       }));
          rejected.state_provenance = state;
          rejected.mass_flux_provenance = flux;
          candidate_status = {};
        } else {
          candidate_status = product.reductions.consensus(
              exact_candidate_matches(artifacts, candidates[index], alpha)
                  ? Status{}
                  : Status{StatusCode::invalid_plan,
                           kProductPressureEnergy});
          if (!candidate_status) return candidate_status;
        }
        residual_replay_provenance[index] =
            complete_sample
                ? artifacts.residual_replay_provenance
                : PlanFingerprint{};
        loop.evaluated_candidates =
            static_cast<std::uint8_t>(index + 1U);
        selection_status = select_pressure_energy_globalization(
            baseline,
            {candidates.data(), loop.evaluated_candidates},
            loop.selection);
        if (selection_status) {
          selection_valid = true;
          // Selection is attempted immediately after this candidate was
          // evaluated.  Earlier admissible candidates would already
          // have terminated the loop, so the selected artifact is the
          // one still resident in the preallocated candidate scratch.
          // Promote its typed certificate rather than evaluating it a
          // second time.
          loop.replay = artifacts;
          selected_artifact_valid = complete_sample;
          break;
        }
        if (selection_status.code != StatusCode::rejected_step)
          return selection_status;
      }
    }
    run.pressure_energy_globalization.valid = true;
    run.pressure_energy_globalization.corrector = corrector;
    run.pressure_energy_globalization.sample_count =
        loop.evaluated_candidates;
    run.pressure_energy_globalization.maximum_absolute_pressure_correction =
        loop.maximum_pressure_direction;
    run.pressure_energy_globalization.maximum_absolute_enthalpy_correction =
        loop.maximum_enthalpy_direction;
    run.pressure_energy_globalization.baseline = baseline;
    run.pressure_energy_globalization.candidates = candidates;
    if (!selection_valid) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      publish_pressure_energy_candidate_loop_diagnostic(
          baseline, candidates, loop, false, false);
#endif
      return selection_status;
    }
    loop.selected_alpha = loop.selection.alpha;
    loop.selected_ordinal = loop.selection.selected_halvings;
  }

  candidate_status = product.reductions.consensus(
      selected_artifact_valid
          ? Status{}
          : Status{StatusCode::invalid_plan,
                   kProductPressureEnergy});
  if (!candidate_status) {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    publish_pressure_energy_candidate_loop_diagnostic(
        baseline, candidates, loop, selection_valid, false);
#endif
    return candidate_status;
  }
  const PressureEnergyGlobalizationSample& expected =
      loop.stationary.valid()
          ? baseline
          : candidates[loop.selection.selected_halvings];
  const PlanFingerprint expected_residual_replay =
      loop.stationary.valid()
          ? baseline_artifacts.residual_replay_provenance
          : residual_replay_provenance[
                loop.selection.selected_halvings];
  const PressureEnergyGlobalizationSample& replay = loop.replay.sample;
  const bool matching_replay =
      replay.energy_merit_weight == expected.energy_merit_weight &&
      replay.energy_merit_weight == energy_merit_weight &&
      replay.alpha == expected.alpha &&
      replay.corrector == expected.corrector &&
      replay.target_time == expected.target_time &&
      replay.correction_direction == expected.correction_direction &&
      replay.state_provenance == expected.state_provenance &&
      replay.mass_flux_provenance == expected.mass_flux_provenance &&
      product_double_bits(replay.global_normalized_continuity) ==
          product_double_bits(
              expected.global_normalized_continuity) &&
      product_double_bits(replay.global_normalized_energy) ==
          product_double_bits(expected.global_normalized_energy) &&
      replay.thermodynamically_admissible ==
          expected.thermodynamically_admissible &&
      replay.state_and_flux_finite == expected.state_and_flux_finite &&
      loop.replay.residual_replay_provenance ==
          expected_residual_replay &&
      (!loop.stationary.valid() ||
       loop.replay.alpha_zero_byte_equivalent) &&
      (loop.stationary.valid() ||
       (loop.selection.valid() &&
        loop.selection.energy_merit_weight == energy_merit_weight &&
        replay.state_provenance ==
            loop.selection.candidate_state_provenance &&
        replay.mass_flux_provenance ==
            loop.selection.candidate_mass_flux_provenance));
  candidate_status = product.reductions.consensus(
      matching_replay
          ? Status{}
          : Status{StatusCode::invalid_plan,
                   kProductPressureEnergy});
  loop.replay_valid = static_cast<bool>(candidate_status);
  const DriverResourceReport candidate_resource_after =
      run.resource_snapshot();
  const ExecutionStage* const candidate_stage =
      product.graph.stage(corrector == 1U ? 40U : 50U);
  const bool monotonic_candidate_resources =
      candidate_resource_after.structured_messages >=
          candidate_resource_before.structured_messages &&
      candidate_resource_after.structured_bytes >=
          candidate_resource_before.structured_bytes &&
      candidate_resource_after.ibm_messages >=
          candidate_resource_before.ibm_messages &&
      candidate_resource_after.ibm_bytes >=
          candidate_resource_before.ibm_bytes &&
      ((candidate_resource_after.structured_bytes -
        candidate_resource_before.structured_bytes) %
           2U ==
       0U);
  if (monotonic_candidate_resources && candidate_stage != nullptr) {
    const std::uint64_t structured_messages =
        candidate_resource_after.structured_messages -
        candidate_resource_before.structured_messages;
    const std::uint64_t structured_bytes =
        candidate_resource_after.structured_bytes -
        candidate_resource_before.structured_bytes;
    const std::uint64_t ibm_messages =
        candidate_resource_after.ibm_messages -
        candidate_resource_before.ibm_messages;
    const std::uint64_t ibm_bytes =
        candidate_resource_after.ibm_bytes -
        candidate_resource_before.ibm_bytes;
    loop.runtime_halo_messages =
        ibm_messages > UINT64_MAX - structured_messages
            ? UINT64_MAX
            : structured_messages + ibm_messages;
    loop.runtime_halo_bytes =
        ibm_bytes > UINT64_MAX - structured_bytes / 2U
            ? UINT64_MAX
            : structured_bytes / 2U + ibm_bytes;
    loop.sealed_halo_messages =
        candidate_stage->resources.merged_halo_messages;
    loop.sealed_halo_bytes =
        candidate_stage->resources.merged_halo_bytes;
  }
  const bool resources_within_seal =
      monotonic_candidate_resources && candidate_stage != nullptr &&
      loop.runtime_halo_messages <= loop.sealed_halo_messages &&
      loop.runtime_halo_bytes <= loop.sealed_halo_bytes;
  candidate_status = product.reductions.consensus(
      candidate_status && resources_within_seal
          ? Status{}
          : Status{StatusCode::invalid_plan,
                   kProductPressureEnergy});
  loop.replay_valid = loop.replay_valid && resources_within_seal &&
                      static_cast<bool>(candidate_status);
  if (candidate_status) {
    const std::size_t trajectory_index =
        run.pressure_energy_globalization.trajectory_count;
    const bool trajectory_available =
        trajectory_index <
        run.pressure_energy_globalization.trajectory.size();
    // trajectory_count is advanced on every rank by the same selected
    // candidate loop.  Capacity is therefore a deterministic local
    // hot-resource contract and does not require another collective.
    if (!trajectory_available)
      candidate_status = {StatusCode::invalid_plan,
                          kProductPressureEnergy};
    if (candidate_status) {
      PressureEnergyGlobalizationIterationReport& iteration =
          run.pressure_energy_globalization
              .trajectory[trajectory_index];
      iteration.valid = true;
      iteration.corrector = corrector;
      iteration.refinement_iteration = refinement_iteration;
      iteration.jacobian_scope_valid = jacobian_observation.valid;
      iteration.jacobian_scope = jacobian_observation.scope;
      iteration.maximum_absolute_pressure_correction =
          loop.maximum_pressure_direction;
      iteration.maximum_absolute_enthalpy_correction =
          loop.maximum_enthalpy_direction;
      iteration.baseline = baseline;
      iteration.selected = loop.replay.sample;
      iteration.work = run.pressure_energy_globalization.last_loop_work;
      iteration.extrapolation =
          run.pressure_energy_globalization.last_extrapolation;
      ++run.pressure_energy_globalization.trajectory_count;
    }
  }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  publish_pressure_energy_candidate_loop_diagnostic(
      baseline, candidates, loop, selection_valid, false);
#endif
  return candidate_status;
}

}  // namespace hundun
