// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun::prediction {

Status PredictorFallback::limit() noexcept {
  double local_theta = 1.0;
  ThermophysicalPredictorDiagnostics local_diagnostics;
  local_diagnostics.theta = 1.0;
  local_diagnostics.mass_flux_scale = low_mass_flux_scale;
  local_diagnostics.low_order_substeps = substeps;
  local_diagnostics.low_order_halo_exchanges = low_halo_exchanges;
  local_diagnostics.low_state = low_state;
  local_diagnostics.enthalpy_endpoint = enthalpy_endpoint_result;
  local_diagnostics.enthalpy_endpoint_alpha = enthalpy_endpoint_alpha;
  local_diagnostics.bdf_endpoint_alpha = bdf_endpoint_alpha;
  local_diagnostics.source_endpoint_alpha = source_endpoint_alpha;
  local_diagnostics.enthalpy_solve_calls = enthalpy_solve_calls;
  const auto constrain = [&](double low_margin, double high_margin,
                             double scale, bool strict,
                             ThermophysicalAdmissibilityConstraint constraint,
                             Int3 cell) noexcept {
    double candidate = 1.0;
    double target_margin = 0.0;
    if (!affine_admissibility_factor(low_margin, high_margin, scale, strict,
                                     candidate, &target_margin)) {
      candidate = -1.0;
    }
    if (candidate < local_theta) {
      local_theta = candidate;
      local_diagnostics.theta = candidate;
      // Evidence margins are measured from the guarded interior target.  This
      // preserves the established nonnegative/negative limiter certificate
      // even when a physically positive high margin lies inside the reserved
      // binary64 representation band.
      local_diagnostics.low_margin = low_margin - target_margin;
      local_diagnostics.high_margin = high_margin - target_margin;
      local_diagnostics.constraint = constraint;
      local_diagnostics.limiting_cell = {
          cell.x + patch_begin_.x,
          cell.y + patch_begin_.y,
          cell.z + patch_begin_.z};
      local_diagnostics.limiting_rank = rank;
    }
  };

  for (std::int32_t z = 0; z < end.z && local; ++z) {
    for (std::int32_t y = 0; y < end.y && local; ++y) {
      for (std::int32_t x = 0; x < end.x && local; ++x) {
        const Int3 cell{x, y, z};
        const double rho_low =
            output.low_order_density_workspace.unchecked(cell, 0U);
        const double rho_high = output.density_workspace.unchecked(cell, 0U);
        if (!active_cell(cell)) continue;
        // Density is the sole strict inequality.  A zero high endpoint must
        // therefore select an inward theta rather than masquerade as an
        // admissible zero-margin constraint.
        const double density_high_margin =
            rho_high > 0.0
                ? rho_high
                : (rho_high < 0.0
                       ? rho_high
                       : -std::numeric_limits<double>::epsilon() *
                             std::max(1.0, std::abs(rho_low)));
        constrain(rho_low, density_high_margin,
                  std::max({1.0, std::abs(rho_low), std::abs(rho_high)}),
                  true,
                  ThermophysicalAdmissibilityConstraint::density, cell);
        double species_sum_low = 0.0;
        double species_sum_high = 0.0;
        double lower_low = rho_low * dependent_enthalpy_minimum_;
        double lower_high = rho_high * dependent_enthalpy_minimum_;
        double upper_low = rho_low * dependent_enthalpy_maximum_;
        double upper_high = rho_high * dependent_enthalpy_maximum_;
        for (std::size_t index = 0U; index < species_count; ++index) {
          const double species_low =
              rho_low * output.low_order_independent_species.data[index]
                            .unchecked(cell, 0U);
          const double high_species_value =
              output.independent_species.data[index].unchecked(cell, 0U);
          // predict_high_local stores the conserved numerator directly when
          // rho_high is exactly zero; such a state can only reach this slow
          // path and is never published in intensive form.
          const double species_high =
              rho_high == 0.0 ? high_species_value
                              : rho_high * high_species_value;
          constrain(species_low, species_high,
                    std::max({1.0, std::abs(rho_low), std::abs(rho_high),
                              std::abs(species_low), std::abs(species_high)}),
                    false,
                    ThermophysicalAdmissibilityConstraint::independent_species,
                    cell);
          species_sum_low += species_low;
          species_sum_high += species_high;
          lower_low += species_low *
                       (species_enthalpy_minimum_[index] -
                        dependent_enthalpy_minimum_);
          lower_high += species_high *
                        (species_enthalpy_minimum_[index] -
                         dependent_enthalpy_minimum_);
          upper_low += species_low *
                       (species_enthalpy_maximum_[index] -
                        dependent_enthalpy_maximum_);
          upper_high += species_high *
                        (species_enthalpy_maximum_[index] -
                         dependent_enthalpy_maximum_);
        }
        const double dependent_low = rho_low - species_sum_low;
        const double dependent_high = rho_high - species_sum_high;
        constrain(dependent_low, dependent_high,
                  std::max({1.0, std::abs(rho_low), std::abs(rho_high),
                            std::abs(dependent_low),
                            std::abs(dependent_high)}),
                  false,
                  ThermophysicalAdmissibilityConstraint::dependent_species,
                  cell);
        const double density_enthalpy_low =
            rho_low *
            output.low_order_enthalpy_workspace.unchecked(cell, 0U);
        const double high_enthalpy_value =
            output.enthalpy.unchecked(cell, 0U);
        const double density_enthalpy_high =
            rho_high == 0.0 ? high_enthalpy_value
                            : rho_high * high_enthalpy_value;
        constrain(density_enthalpy_low - lower_low,
                  density_enthalpy_high - lower_high,
                  std::max({1.0, std::abs(density_enthalpy_low),
                            std::abs(density_enthalpy_high),
                            std::abs(lower_low), std::abs(lower_high)}),
                  false,
                  ThermophysicalAdmissibilityConstraint::enthalpy_lower,
                  cell);
        constrain(upper_low - density_enthalpy_low,
                  upper_high - density_enthalpy_high,
                  std::max({1.0, std::abs(density_enthalpy_low),
                            std::abs(density_enthalpy_high),
                            std::abs(upper_low), std::abs(upper_high)}),
                  false,
                  ThermophysicalAdmissibilityConstraint::enthalpy_upper,
                  cell);
        for (std::size_t index=0U; index<input.passive_intervals.size; ++index) {
          const auto interval=input.passive_intervals.data[index];
          const double low=rho_low*output.low_order_passive_scalars.data[index].unchecked(cell,0U);
          const double high_value=output.passive_scalars.data[index].unchecked(cell,0U);
          const double high=rho_high==0.0 ? high_value : rho_high*high_value;
          const double scale=std::max({std::abs(low),std::abs(high),
              std::abs(rho_low*interval.lower),std::abs(rho_low*interval.upper),
              std::abs(rho_high*interval.lower),std::abs(rho_high*interval.upper)});
          constrain(low-rho_low*interval.lower, high-rho_high*interval.lower,
                    scale,false,ThermophysicalAdmissibilityConstraint::passive_lower,cell);
          constrain(rho_low*interval.upper-low, rho_high*interval.upper-high,
                    scale,false,ThermophysicalAdmissibilityConstraint::passive_upper,cell);
        }
      }
    }
  }

  struct ThetaRank {
    double theta;
    int rank;
  } local_theta_rank{local_theta, rank}, global_theta_rank{};
  if (MPI_Allreduce(&local_theta_rank, &global_theta_rank, 1, MPI_DOUBLE_INT,
                    MPI_MINLOC, communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  ++blocking_collectives;
  if (!std::isfinite(global_theta_rank.theta) ||
      global_theta_rank.theta < 0.0 || global_theta_rank.theta > 1.0 ||
      global_theta_rank.rank < 0 || global_theta_rank.rank >= size) {
    const int failure_root = global_theta_rank.rank >= 0 &&
                                     global_theta_rank.rank < size
                                 ? global_theta_rank.rank
                                 : 0;
    if (rank == failure_root) {
      const auto constraint = local_diagnostics.constraint;
      const bool has_cell =
          local_diagnostics.limiting_rank >= 0 && constraint !=
                                                     ThermophysicalAdmissibilityConstraint::none;
      mark_failure(
          failure, ThermophysicalPredictorFailureReason::limiter_theta,
          failure_field_for_constraint(constraint), UINT32_MAX, constraint,
          failure_root,
          has_cell ? local_diagnostics.limiting_cell : Int3{-1, -1, -1}, 0U,
          has_cell, false,
          std::isfinite(local_diagnostics.low_margin) &&
              std::isfinite(local_diagnostics.high_margin),
          local_diagnostics.low_margin, local_diagnostics.high_margin);
      if (failure.valid) {
        record_scalar(failure,
                      ThermophysicalPredictorFailure::scalar_observed_value,
                      failure.observed_value, global_theta_rank.theta);
        record_scalar(failure,
                      ThermophysicalPredictorFailure::scalar_allowed_lower,
                      failure.allowed_lower, 0.0);
        record_scalar(failure,
                      ThermophysicalPredictorFailure::scalar_allowed_upper,
                      failure.allowed_upper, 1.0);
      }
    }
    const Status failure_status =
        broadcast_failure(communicator, failure_root, rank, failure);
    if (!failure_status) return failure_status;
    return publish_failure(
        {StatusCode::numerical_failure, kPredictorNumerical});
  }
  std::array<double, 3U> selected_reals{};
  std::array<std::uint64_t, 9U> selected_integers{};
  if (rank == global_theta_rank.rank) {
    selected_reals = {global_theta_rank.theta,
                      local_diagnostics.low_margin,
                      local_diagnostics.high_margin};
    selected_integers = {
        local_diagnostics.low_order_substeps,
        local_diagnostics.low_order_halo_exchanges,
        low_transport_passes,
        static_cast<std::uint64_t>(local_diagnostics.limiting_cell.x),
        static_cast<std::uint64_t>(local_diagnostics.limiting_cell.y),
        static_cast<std::uint64_t>(local_diagnostics.limiting_cell.z),
        static_cast<std::uint64_t>(local_diagnostics.limiting_rank),
        static_cast<std::uint64_t>(local_diagnostics.constraint),
        1U};
  }
  if (MPI_Bcast(selected_reals.data(),
                static_cast<int>(selected_reals.size()), MPI_DOUBLE,
                global_theta_rank.rank, communicator) != MPI_SUCCESS ||
      MPI_Bcast(selected_integers.data(),
                static_cast<int>(selected_integers.size()), MPI_UINT64_T,
                global_theta_rank.rank, communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  blocking_collectives += 2U;
  if (!std::isfinite(selected_reals[0U]) ||
      !std::isfinite(selected_reals[1U]) ||
      !std::isfinite(selected_reals[2U]) ||
      selected_reals[0U] != global_theta_rank.theta ||
      !(selected_reals[1U] >= 0.0) || !(selected_reals[2U] < 0.0) ||
      selected_integers[0U] != substeps ||
      selected_integers[1U] != low_halo_exchanges ||
      selected_integers[2U] != low_transport_passes ||
      selected_integers[0U] >
          std::numeric_limits<std::uint32_t>::max() ||
      selected_integers[1U] >
          std::numeric_limits<std::uint32_t>::max() ||
      selected_integers[3U] >
          static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max()) ||
      selected_integers[4U] >
          static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max()) ||
      selected_integers[5U] >
          static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max()) ||
      selected_integers[6U] >= static_cast<std::uint64_t>(size) ||
      selected_integers[7U] < static_cast<std::uint64_t>(
                                  ThermophysicalAdmissibilityConstraint::
                                      density) ||
      selected_integers[7U] > static_cast<std::uint64_t>(
                                  ThermophysicalAdmissibilityConstraint::
                                      passive_upper) ||
      selected_integers[8U] != 1U) {
    const bool metadata_constraint_valid =
        selected_integers[7U] >= static_cast<std::uint64_t>(
                                     ThermophysicalAdmissibilityConstraint::
                                         density) &&
        selected_integers[7U] <= static_cast<std::uint64_t>(
                                     ThermophysicalAdmissibilityConstraint::
                                         passive_upper);
    const auto metadata_constraint = metadata_constraint_valid
                                         ? static_cast<
                                               ThermophysicalAdmissibilityConstraint>(
                                               selected_integers[7U])
                                         : ThermophysicalAdmissibilityConstraint::
                                               none;
    const bool metadata_cell_valid =
        selected_integers[3U] <= static_cast<std::uint64_t>(
                                     std::numeric_limits<std::int32_t>::max()) &&
        selected_integers[4U] <= static_cast<std::uint64_t>(
                                     std::numeric_limits<std::int32_t>::max()) &&
        selected_integers[5U] <= static_cast<std::uint64_t>(
                                     std::numeric_limits<std::int32_t>::max());
    mark_failure(
        failure, ThermophysicalPredictorFailureReason::limiter_metadata,
        failure_field_for_constraint(metadata_constraint), UINT32_MAX,
        metadata_constraint,
        selected_integers[6U] < static_cast<std::uint64_t>(size)
            ? static_cast<std::int32_t>(selected_integers[6U])
            : -1,
        metadata_cell_valid
            ? Int3{static_cast<std::int32_t>(selected_integers[3U]),
                   static_cast<std::int32_t>(selected_integers[4U]),
                   static_cast<std::int32_t>(selected_integers[5U])}
            : Int3{-1, -1, -1},
        0U, metadata_cell_valid, false,
        std::isfinite(selected_reals[1U]) &&
            std::isfinite(selected_reals[2U]),
        selected_reals[1U], selected_reals[2U]);
    if (failure.valid) {
      record_scalar(failure,
                    ThermophysicalPredictorFailure::scalar_observed_value,
                    failure.observed_value, selected_reals[0U]);
      record_scalar(failure,
                    ThermophysicalPredictorFailure::scalar_allowed_lower,
                    failure.allowed_lower, 0.0);
      record_scalar(failure,
                    ThermophysicalPredictorFailure::scalar_allowed_upper,
                    failure.allowed_upper, 1.0);
    }
    return publish_failure(
        {StatusCode::numerical_failure, kPredictorNumerical});
  }
  ThermophysicalPredictorDiagnostics selected;
  selected.theta = selected_reals[0U];
  selected.low_margin = selected_reals[1U];
  selected.high_margin = selected_reals[2U];
  selected.low_order_substeps =
      static_cast<std::uint32_t>(selected_integers[0U]);
  selected.low_order_halo_exchanges =
      static_cast<std::uint32_t>(selected_integers[1U]);
  selected.low_order_transport_passes = selected_integers[2U];
  selected.mass_flux_scale = low_mass_flux_scale;
  selected.limiting_cell = {
      static_cast<std::int32_t>(selected_integers[3U]),
      static_cast<std::int32_t>(selected_integers[4U]),
      static_cast<std::int32_t>(selected_integers[5U])};
  selected.limiting_rank =
      static_cast<std::int32_t>(selected_integers[6U]);
  selected.constraint = static_cast<ThermophysicalAdmissibilityConstraint>(
      selected_integers[7U]);
  selected.low_state = low_state;
  selected.enthalpy_endpoint = enthalpy_endpoint_result;
  selected.enthalpy_endpoint_alpha = enthalpy_endpoint_alpha;
  selected.bdf_endpoint_alpha = bdf_endpoint_alpha;
  selected.source_endpoint_alpha = source_endpoint_alpha;
  selected.enthalpy_solve_calls = enthalpy_solve_calls;
  selected.limited = true;

  const double theta = global_theta_rank.theta;
  for (std::int32_t z = 0; z < end.z && local; ++z) {
    for (std::int32_t y = 0; y < end.y && local; ++y) {
      for (std::int32_t x = 0; x < end.x && local; ++x) {
        const Int3 cell{x, y, z};
        // Both endpoint paths represent the same stationary placeholder.
        // Keep the already held high output bitwise unchanged (rho*q/rho
        // and the global affine blend need not reproduce the same bits).
        if (!active_cell(cell)) continue;
        const double rho_low =
            output.low_order_density_workspace.unchecked(cell, 0U);
        const double rho_high = output.density_workspace.unchecked(cell, 0U);
        if (theta == 0.0) {
          if (!std::isfinite(rho_low) || !(rho_low > 0.0)) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::blended_density,
                ThermophysicalPredictorFailureField::density, 0U,
                ThermophysicalAdmissibilityConstraint::density, rank,
                {cell.x + patch_begin_.x, cell.y + patch_begin_.y,
                 cell.z + patch_begin_.z},
                0U, true, false, false);
            if (failure.valid) {
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_density_current,
                  failure.density_current, rho_low);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_density_next,
                  failure.density_next, rho_high);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_observed_value,
                  failure.observed_value, rho_low);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_allowed_lower,
                  failure.allowed_lower, 0.0);
            }
            local = {StatusCode::numerical_failure, kPredictorNumerical};
            break;
          }
          output.density_workspace.unchecked(cell, 0U) = rho_low;
          output.enthalpy.unchecked(cell, 0U) =
              output.low_order_enthalpy_workspace.unchecked(cell, 0U);
          for (std::size_t index = 0U; index < species_count; ++index) {
            output.independent_species.data[index].unchecked(cell, 0U) =
                output.low_order_independent_species.data[index].unchecked(
                    cell, 0U);
          }
          for (std::size_t index = 0U; index < passive_count; ++index) {
            output.passive_scalars.data[index].unchecked(cell, 0U) =
                output.low_order_passive_scalars.data[index].unchecked(cell,
                                                                       0U);
          }
          continue;
        }
        const double rho = rho_low + theta * (rho_high - rho_low);
        if (!std::isfinite(rho) || !(rho > 0.0)) {
          mark_failure(
              failure,
              ThermophysicalPredictorFailureReason::blended_density,
              ThermophysicalPredictorFailureField::density, 0U,
              ThermophysicalAdmissibilityConstraint::density, rank,
              {cell.x + patch_begin_.x, cell.y + patch_begin_.y,
               cell.z + patch_begin_.z},
              0U, true, false, false);
          if (failure.valid) {
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_density_current,
                failure.density_current, rho_low);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_density_next,
                failure.density_next, rho_high);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_observed_value,
                failure.observed_value, rho);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_allowed_lower,
                failure.allowed_lower, 0.0);
          }
          local = {StatusCode::numerical_failure, kPredictorNumerical};
          break;
        }
        const auto blend = [&](double low, double high) noexcept {
          const double conserved_low = rho_low * low;
          const double conserved_high =
              rho_high == 0.0 ? high : rho_high * high;
          return (conserved_low + theta * (conserved_high - conserved_low)) /
                 rho;
        };
        output.enthalpy.unchecked(cell, 0U) = blend(
            output.low_order_enthalpy_workspace.unchecked(cell, 0U),
            output.enthalpy.unchecked(cell, 0U));
        for (std::size_t index = 0U; index < species_count; ++index) {
          output.independent_species.data[index].unchecked(cell, 0U) = blend(
              output.low_order_independent_species.data[index].unchecked(cell,
                                                                          0U),
              output.independent_species.data[index].unchecked(cell, 0U));
        }
        for (std::size_t index = 0U; index < passive_count; ++index) {
          output.passive_scalars.data[index].unchecked(cell, 0U) = blend(
              output.low_order_passive_scalars.data[index].unchecked(cell,
                                                                      0U),
              output.passive_scalars.data[index].unchecked(cell, 0U));
        }
        output.density_workspace.unchecked(cell, 0U) = rho;
      }
    }
  }
  if (local && !low_flux_is_high) {
    double extrapolate_accepted = 0.0;
    double extrapolate_previous = 0.0;
    if (!bdf_matches_dt(input.dt, input.bdf, extrapolate_accepted,
                        extrapolate_previous)) {
      local = {StatusCode::invalid_plan, kPredictorPlan};
    }
    const ConstFaceFieldView accepted_fields[]{
        input.mass_flux_accepted.x, input.mass_flux_accepted.y,
        input.mass_flux_accepted.z};
    const ConstFaceFieldView previous_fields[]{
        input.mass_flux_previous.x, input.mass_flux_previous.y,
        input.mass_flux_previous.z};
    const FaceFieldView paired_fields[]{output.paired_mass_flux.x,
                                        output.paired_mass_flux.y,
                                        output.paired_mass_flux.z};
    for (std::size_t axis = 0U; axis < 3U && local; ++axis) {
      const Int3 extents = paired_fields[axis].extents;
      for (std::int32_t z = 0; z < extents.z && local; ++z) {
        for (std::int32_t y = 0; y < extents.y && local; ++y) {
          for (std::int32_t x = 0; x < extents.x; ++x) {
            const Int3 face{x, y, z};
            const double accepted = accepted_fields[axis].unchecked(face);
            const double previous =
                second_order ? previous_fields[axis].unchecked(face) : 0.0;
            const double high = extrapolate_accepted * accepted +
                                extrapolate_previous * previous;
            const double low =
                low_flux_is_accepted
                    ? accepted
                    : paired_fields[axis].unchecked(face);
            const double blended = low + theta * (high - low);
            if (!std::isfinite(blended)) {
              local = {StatusCode::numerical_failure, kPredictorNumerical};
              break;
            }
            paired_fields[axis].unchecked(face) = blended;
          }
        }
      }
    }
  }
  if (local && slow_path.immersed_interface != nullptr)
    local = slow_path.immersed_interface->zero_interface_flux(
        output.paired_mass_flux);
  if (local &&
      !tuple_admissible(as_const(output.density_workspace),
                        as_const(output.enthalpy),
                        output.independent_species,
                        output.passive_scalars)) {
    capture_tuple_failure(
        as_const(output.density_workspace), as_const(output.enthalpy),
        output.independent_species, output.passive_scalars,
        ThermophysicalPredictorFailureReason::final_tuple_admissibility, 0U);
    local = {StatusCode::numerical_failure, kPredictorNumerical};
  }
  if (local) local = audit_paired_mass();
  consensus = collective_status(communicator, local, rank, size, failure,
                               failure);
  if (!consensus) return publish_failure(consensus);
  ++blocking_collectives;

  high_certificate.state =
      hash_mix(high_certificate.state, double_bits(theta));
  high_certificate.state = hash_mix(high_certificate.state, substeps);
  high_certificate.state =
      hash_mix(high_certificate.state, static_cast<std::uint64_t>(low_state));
  high_certificate.state =
      hash_mix(high_certificate.state, double_bits(low_mass_flux_scale));
  high_certificate.state =
      hash_mix(high_certificate.state, double_bits(enthalpy_endpoint_alpha));
  high_certificate.state =
      hash_mix(high_certificate.state, double_bits(bdf_endpoint_alpha));
  high_certificate.state =
      hash_mix(high_certificate.state, double_bits(source_endpoint_alpha));
  high_certificate.state =
      high_certificate.state == 0U ? 1U : high_certificate.state;
  diagnostics = selected;
  diagnostics.blocking_collectives = blocking_collectives;
  certificate = high_certificate;
  return {};
}

}  // namespace hundun::prediction
