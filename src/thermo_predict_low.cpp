// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun::prediction {

void PredictorFallback::convert_bdf_to_intensive() noexcept {
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        if (!active_cell(cell)) {
          hold_low_intensive(cell);
          continue;
        }
        const double rho =
            output.low_order_density_workspace.unchecked(cell, 0U);
        output.low_order_enthalpy_workspace.unchecked(cell, 0U) /=
            rho;
        for (std::size_t index = 0U; index < species_count; ++index) {
          output.low_order_independent_species.data[index].unchecked(
              cell, 0U) /= rho;
        }
        for (std::size_t index = 0U; index < passive_count; ++index) {
          output.low_order_passive_scalars.data[index].unchecked(
              cell, 0U) /= rho;
        }
      }
    }
  }
}

Status PredictorFallback::from_accepted_rate() noexcept {
  // The low endpoint is built in conserved form.  Keeping rho*q in the cold
  // workspace lets the scaled-Euler successor reuse the one accepted
  // transport divergence even when the BDF endpoint itself is inadmissible.
  bool bdf_candidate_finite = true;
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        const double rho_n =
            input.density_accepted.unchecked(cell, 0U);
        if (!active_cell(cell)) {
          output.low_order_density_workspace.unchecked(cell, 0U) = rho_n;
          continue;
        }
        const double rho_previous =
            second_order ? input.density_previous.unchecked(cell, 0U) : 0.0;
        const double divergence =
            flux_divergence_density(*kernels_, input.mass_flux_accepted, cell);
        const double rho_bdf =
            (-input.bdf.a1 * rho_n -
             (second_order ? input.bdf.a2 * rho_previous : 0.0) -
             divergence) /
            input.bdf.a0;
        output.low_order_density_workspace.unchecked(cell, 0U) = rho_bdf;
        bdf_candidate_finite =
            bdf_candidate_finite && std::isfinite(rho_n) &&
            std::isfinite(rho_previous) && std::isfinite(divergence) &&
            std::isfinite(rho_bdf);
      }
    }
  }

  const auto build_bdf_quantity =
      [&](ConstFieldView accepted, ConstFieldView previous,
          PredictorRateHistory rate, FieldView candidate) noexcept {
        bool finite = true;
        for (std::int32_t z = 0; z < end.z; ++z) {
          for (std::int32_t y = 0; y < end.y; ++y) {
            for (std::int32_t x = 0; x < end.x; ++x) {
              const Int3 cell{x, y, z};
              const double q_n = accepted.unchecked(cell, 0U);
              if (!active_cell(cell)) {
                candidate.unchecked(cell, 0U) =
                    input.density_accepted.unchecked(cell, 0U) * q_n;
                continue;
              }
              const double q_previous =
                  second_order ? previous.unchecked(cell, 0U) : 0.0;
              const double divergence = first_order_upwind_divergence(
                  *kernels_, *boundary_, input.mass_flux_accepted, accepted, cell);
              const double rhs =
                  rate_is_zero(rate.accepted)
                      ? 0.0
                      : rate.accepted.unchecked(cell, 0U);
              const double rho_n =
                  input.density_accepted.unchecked(cell, 0U);
              const double rho_previous =
                  second_order
                      ? input.density_previous.unchecked(cell, 0U)
                      : 0.0;
              const double conserved_bdf =
                  (-input.bdf.a1 * rho_n * q_n -
                   (second_order ? input.bdf.a2 * rho_previous * q_previous
                                 : 0.0) -
                   (divergence - rhs)) /
                  input.bdf.a0;
              candidate.unchecked(cell, 0U) = conserved_bdf;
              finite =
                  finite && std::isfinite(q_n) &&
                  std::isfinite(q_previous) && std::isfinite(divergence) &&
                  std::isfinite(rhs) && std::isfinite(conserved_bdf);
            }
          }
        }
        return finite;
      };

  bdf_candidate_finite =
      build_bdf_quantity(input.enthalpy_accepted, input.enthalpy_previous,
                         input.enthalpy_nonadvective_rhs,
                         output.low_order_enthalpy_workspace) &&
      bdf_candidate_finite;
  if (local && slow_path.immersed_interface != nullptr)
    local = slow_path.immersed_interface
                ->add_source_first_order_upwind_correction(
                    {IbmInterfaceInletFieldKind::enthalpy, 0U},
                    input.enthalpy_accepted, -1.0 / input.bdf.a0,
                    output.low_order_enthalpy_workspace);
  for (std::size_t index = 0U; index < species_count; ++index) {
    bdf_candidate_finite =
        build_bdf_quantity(
            input.species_accepted.data[index],
            input.species_previous.data[index],
            input.species_nonadvective_rhs.data[index],
        output.low_order_independent_species.data[index]) &&
        bdf_candidate_finite;
    if (local && slow_path.immersed_interface != nullptr)
      local = slow_path.immersed_interface
                  ->add_source_first_order_upwind_correction(
                      {IbmInterfaceInletFieldKind::independent_species,
                       index},
                      input.species_accepted.data[index],
                      -1.0 / input.bdf.a0,
                      output.low_order_independent_species.data[index]);
  }
  for (std::size_t index = 0U; index < passive_count; ++index) {
    bdf_candidate_finite =
        build_bdf_quantity(
            input.passive_scalars_accepted.data[index],
            input.passive_scalars_previous.data[index],
            input.passive_scalar_nonadvective_rhs.data[index],
            output.low_order_passive_scalars.data[index]) &&
        bdf_candidate_finite;
    if (slow_path.immersed_interface != nullptr && local)
      local = slow_path.immersed_interface->add_source_first_order_upwind_correction(
          {IbmInterfaceInletFieldKind::passive_scalar, index},
          input.passive_scalars_accepted.data[index], -1.0 / input.bdf.a0,
          output.low_order_passive_scalars.data[index]);
  }

  const bool locally_bdf_admissible =
      local && bdf_candidate_finite &&
      tuple_admissible(as_const(output.low_order_density_workspace),
                       as_const(output.low_order_enthalpy_workspace),
                       output.low_order_independent_species,
                       output.low_order_passive_scalars, true);
  int local_bdf_route = locally_bdf_admissible ? 1 : 0;
  int global_bdf_route = 0;
  if (MPI_Allreduce(&local_bdf_route, &global_bdf_route, 1, MPI_INT,
                    MPI_MIN, communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  ++blocking_collectives;

  if (global_high_nonenthalpy != 0 &&
      std::isfinite(global_accepted_flux) && global_accepted_flux > 0.0) {
    low_state = ThermophysicalLowStateKind::implicit_upwind;
    low_transport_passes = 1U;
    low_mass_flux_scale = 1.0;
    low_flux_is_high = true;
    for (std::int32_t z = 0; z < end.z; ++z) {
      for (std::int32_t y = 0; y < end.y; ++y) {
        for (std::int32_t x = 0; x < end.x; ++x) {
          const Int3 cell{x, y, z};
          output.low_order_density_workspace.unchecked(cell, 0U) =
              output.density_workspace.unchecked(cell, 0U);
          for (std::size_t index = 0U; index < species_count; ++index) {
            output.low_order_independent_species.data[index].unchecked(
                cell, 0U) =
                output.independent_species.data[index].unchecked(cell, 0U);
          }
          for (std::size_t index = 0U; index < passive_count; ++index) {
            output.low_order_passive_scalars.data[index].unchecked(cell, 0U) =
                output.passive_scalars.data[index].unchecked(cell, 0U);
          }
        }
      }
    }
    if (slow_path.enthalpy_endpoint == nullptr) {
      mark_failure(
          failure,
          ThermophysicalPredictorFailureReason::implicit_enthalpy_endpoint,
          ThermophysicalPredictorFailureField::enthalpy, 0U,
          ThermophysicalAdmissibilityConstraint::none, rank,
          {-1, -1, -1}, 0U, false, false, false);
      local = {StatusCode::numerical_failure, kPredictorNumerical};
    }
    consensus = collective_status(communicator, local, rank, size, failure,
                                  failure);
    if (!consensus) return publish_failure(consensus);
    ++blocking_collectives;
    const ConservativeEnthalpyEndpointInput endpoint_input{
        input.bdf,
        input.time,
        as_const(output.density_workspace),
        input.enthalpy_accepted,
        as_const(output.enthalpy),
        input.mass_flux_accepted,
        output.accepted_advection_workspace,
        output.previous_advection_workspace,
        output.low_order_enthalpy_workspace,
        slow_path.resources};
    ++enthalpy_solve_calls;
    local = slow_path.enthalpy_endpoint->solve(endpoint_input,
                                               enthalpy_endpoint_result);
    if (!local) {
      mark_failure(
          failure,
          ThermophysicalPredictorFailureReason::implicit_enthalpy_endpoint,
          ThermophysicalPredictorFailureField::enthalpy, 0U,
          ThermophysicalAdmissibilityConstraint::none, rank,
          {-1, -1, -1}, 0U, false, false, false);
    }

    // Certify the converged implicit endpoint against the nonzero,
    // composition-dependent thermophysical interval.  The accepted
    // enthalpy is the common reference while density and composition remain
    // the already-admissible high values.  A communicator-wide alpha scales
    // the complete implicit defect; it does not clip a cell or damp mass
    // flux.
    double local_endpoint_alpha = local ? 1.0 : -1.0;
    for (std::int32_t z = 0; z < end.z && local; ++z) {
      for (std::int32_t y = 0; y < end.y && local; ++y) {
        for (std::int32_t x = 0; x < end.x && local; ++x) {
          const Int3 cell{x, y, z};
          if (!active_cell(cell)) {
            hold_low_intensive(cell);
            continue;
          }
          const Int3 global_cell{cell.x + patch_begin_.x,
                                 cell.y + patch_begin_.y,
                                 cell.z + patch_begin_.z};
          const double rho =
              output.low_order_density_workspace.unchecked(cell, 0U);
          const double accepted = input.enthalpy_accepted.unchecked(cell, 0U);
          const double implicit =
              output.low_order_enthalpy_workspace.unchecked(cell, 0U);
          double fraction_sum = 0.0;
          double lower = rho * dependent_enthalpy_minimum_;
          double upper = rho * dependent_enthalpy_maximum_;
          for (std::size_t index = 0U; index < species_count; ++index) {
            const double value =
                output.low_order_independent_species.data[index].unchecked(
                    cell, 0U);
            const double species_density = rho * value;
            fraction_sum += value;
            lower += species_density *
                     (species_enthalpy_minimum_[index] -
                      dependent_enthalpy_minimum_);
            upper += species_density *
                     (species_enthalpy_maximum_[index] -
                      dependent_enthalpy_maximum_);
          }
          const double dependent_density = rho * (1.0 - fraction_sum);
          const double accepted_conserved = rho * accepted;
          const double implicit_conserved = rho * implicit;
          ThermophysicalAdmissibilityConstraint constraint =
              ThermophysicalAdmissibilityConstraint::none;
          if (!std::isfinite(rho) || !(rho > 0.0) ||
              !std::isfinite(dependent_density) || dependent_density < 0.0 ||
              !std::isfinite(lower) || !std::isfinite(upper) ||
              !(lower <= upper) || !std::isfinite(accepted_conserved) ||
              !std::isfinite(implicit_conserved)) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::
                    implicit_enthalpy_endpoint,
                ThermophysicalPredictorFailureField::enthalpy, 0U,
                constraint, rank, global_cell, 1U, true, true, false);
            local = {StatusCode::numerical_failure, kPredictorNumerical};
            local_endpoint_alpha = -1.0;
            break;
          }
          if (accepted_conserved < lower) {
            constraint =
                ThermophysicalAdmissibilityConstraint::enthalpy_lower;
          } else if (accepted_conserved > upper) {
            constraint =
                ThermophysicalAdmissibilityConstraint::enthalpy_upper;
          }
          if (constraint != ThermophysicalAdmissibilityConstraint::none) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::
                    implicit_enthalpy_endpoint,
                ThermophysicalPredictorFailureField::enthalpy, 0U,
                constraint, rank, global_cell, 1U, true, true, true,
                accepted_conserved - lower, upper - accepted_conserved);
            if (failure.valid) {
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_density_current,
                  failure.density_current, rho);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_quantity_current,
                  failure.quantity_current, accepted);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_observed_value,
                  failure.observed_value, accepted_conserved);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_allowed_lower,
                  failure.allowed_lower, lower);
              record_scalar(
                  failure,
                  ThermophysicalPredictorFailure::scalar_allowed_upper,
                  failure.allowed_upper, upper);
            }
            local = {StatusCode::numerical_failure, kPredictorNumerical};
            local_endpoint_alpha = -1.0;
            break;
          }

          double candidate = 1.0;
          if (implicit_conserved < lower) {
            const double denominator =
                accepted_conserved - implicit_conserved;
            candidate = (accepted_conserved - lower) / denominator;
          } else if (implicit_conserved > upper) {
            const double denominator =
                implicit_conserved - accepted_conserved;
            candidate = (upper - accepted_conserved) / denominator;
          }
          if (!std::isfinite(candidate) || candidate < 0.0 ||
              candidate > 1.0) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::
                    implicit_enthalpy_endpoint,
                ThermophysicalPredictorFailureField::enthalpy, 0U,
                implicit_conserved < lower
                    ? ThermophysicalAdmissibilityConstraint::enthalpy_lower
                    : ThermophysicalAdmissibilityConstraint::enthalpy_upper,
                rank, global_cell, 1U, true, true, false);
            local = {StatusCode::numerical_failure, kPredictorNumerical};
            local_endpoint_alpha = -1.0;
            break;
          }
          local_endpoint_alpha =
              std::min(local_endpoint_alpha, candidate);
        }
      }
    }
    double global_endpoint_alpha = -1.0;
    if (MPI_Allreduce(&local_endpoint_alpha, &global_endpoint_alpha, 1,
                      MPI_DOUBLE, MPI_MIN, communicator) != MPI_SUCCESS) {
      return {StatusCode::mpi_failure, kPredictorPlan};
    }
    ++blocking_collectives;
    if (local && std::isfinite(global_endpoint_alpha) &&
        global_endpoint_alpha >= 0.0 && global_endpoint_alpha <= 1.0) {
      if (global_endpoint_alpha < 1.0) {
        constexpr double kEndpointSafety =
            1.0 - 64.0 * std::numeric_limits<double>::epsilon();
        global_endpoint_alpha = std::nextafter(
            global_endpoint_alpha * kEndpointSafety, 0.0);
        low_state =
            ThermophysicalLowStateKind::implicit_upwind_source_limited;
        for (std::int32_t z = 0; z < end.z; ++z) {
          for (std::int32_t y = 0; y < end.y; ++y) {
            for (std::int32_t x = 0; x < end.x; ++x) {
              const Int3 cell{x, y, z};
              const double accepted =
                  input.enthalpy_accepted.unchecked(cell, 0U);
              const double implicit =
                  output.low_order_enthalpy_workspace.unchecked(cell, 0U);
              output.low_order_enthalpy_workspace.unchecked(cell, 0U) =
                  accepted + global_endpoint_alpha * (implicit - accepted);
            }
          }
        }
      }
      enthalpy_endpoint_alpha = global_endpoint_alpha;
      if (!tuple_admissible(
              as_const(output.low_order_density_workspace),
              as_const(output.low_order_enthalpy_workspace),
              output.low_order_independent_species,
              output.low_order_passive_scalars)) {
        capture_tuple_failure(
            as_const(output.low_order_density_workspace),
            as_const(output.low_order_enthalpy_workspace),
            output.low_order_independent_species,
            output.low_order_passive_scalars,
            ThermophysicalPredictorFailureReason::implicit_enthalpy_endpoint,
            1U);
        local = {StatusCode::numerical_failure, kPredictorNumerical};
      }
    }
    consensus = collective_status(communicator, local, rank, size, failure,
                                  failure);
    if (!consensus) return publish_failure(consensus);
    ++blocking_collectives;
  } else if (global_bdf_route != 0) {
    convert_bdf_to_intensive();
    low_flux_is_accepted = true;
  } else {
    return from_local_donor();
  }
  return {};
}

}  // namespace hundun::prediction
