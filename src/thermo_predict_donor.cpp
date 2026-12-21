// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun::prediction {

Status PredictorFallback::from_local_donor() noexcept {
  // Build the zero-incoming BDF/source base in conserved form.  It must be
  // admissible before any outgoing transport is admitted; incoming upwind
  // donor tuples are then convex-cone additions.
  const auto donor_intensive_admissible = [&](Int3 donor) noexcept {
    const double h = detail::scalar_upwind_donor(*boundary_,input.enthalpy_accepted,donor);
    double fraction_sum = 0.0;
    double lower = dependent_enthalpy_minimum_;
    double upper = dependent_enthalpy_maximum_;
    for (std::size_t index = 0U; index < species_count; ++index) {
      const double value =
          detail::scalar_upwind_donor(*boundary_,input.species_accepted.data[index],donor);
      if (!std::isfinite(value) || value < 0.0) return false;
      fraction_sum += value;
      lower += value * (species_enthalpy_minimum_[index] -
                        dependent_enthalpy_minimum_);
      upper += value * (species_enthalpy_maximum_[index] -
                        dependent_enthalpy_maximum_);
    }
    if (!std::isfinite(h) || !std::isfinite(fraction_sum) ||
        fraction_sum > 1.0 || !std::isfinite(lower) ||
        !std::isfinite(upper) || h < lower || h > upper) {
      return false;
    }
    for (std::size_t index = 0U; index < passive_count; ++index) {
      if (!std::isfinite(detail::scalar_upwind_donor(*boundary_,
                           input.passive_scalars_accepted.data[index],donor))) {
        return false;
      }
    }
    return true;
  };
  const auto source_free_base_quantity = [&](ConstFieldView accepted,
                                             ConstFieldView previous,
                                             Int3 cell) noexcept {
    const double rho_n = input.density_accepted.unchecked(cell, 0U);
    if (!active_cell(cell)) return rho_n * accepted.unchecked(cell, 0U);
    const double rho_nm1 =
        second_order ? input.density_previous.unchecked(cell, 0U) : 0.0;
    const double q_n = accepted.unchecked(cell, 0U);
    const double q_nm1 = second_order ? previous.unchecked(cell, 0U) : 0.0;
    return (-input.bdf.a1 * rho_n * q_n -
            input.bdf.a2 * rho_nm1 * q_nm1) /
           input.bdf.a0;
  };
  const auto full_source_base_quantity =
      [&](ConstFieldView accepted, ConstFieldView previous,
          PredictorRateHistory rate, Int3 cell) noexcept {
    const double rho_n = input.density_accepted.unchecked(cell, 0U);
    if (!active_cell(cell)) return rho_n * accepted.unchecked(cell, 0U);
    const double rho_nm1 =
        second_order ? input.density_previous.unchecked(cell, 0U) : 0.0;
    const double q_n = accepted.unchecked(cell, 0U);
    const double q_nm1 = second_order ? previous.unchecked(cell, 0U) : 0.0;
    const double source = rate_is_zero(rate.accepted)
                              ? 0.0
                              : rate.accepted.unchecked(cell, 0U);
    return (-input.bdf.a1 * rho_n * q_n -
            input.bdf.a2 * rho_nm1 * q_nm1 + source) /
           input.bdf.a0;
  };
  bool local_base_valid = true;
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        const double rho_n = input.density_accepted.unchecked(cell, 0U);
        const double rho_nm1 =
            second_order ? input.density_previous.unchecked(cell, 0U) : 0.0;
        const double base_rho =
            active_cell(cell)
                ? (-input.bdf.a1 * rho_n - input.bdf.a2 * rho_nm1) / input.bdf.a0
                : rho_n;
        output.low_order_density_workspace.unchecked(cell, 0U) = base_rho;
        local_base_valid =
            local_base_valid && std::isfinite(rho_n) && rho_n > 0.0 &&
            donor_intensive_admissible(cell);
        output.low_order_enthalpy_workspace.unchecked(cell, 0U) =
            source_free_base_quantity(input.enthalpy_accepted,
                                      input.enthalpy_previous, cell);
        for (std::size_t index = 0U; index < species_count; ++index) {
          output.low_order_independent_species.data[index].unchecked(
              cell, 0U) =
              source_free_base_quantity(input.species_accepted.data[index],
                                        input.species_previous.data[index],
                                        cell);
        }
        for (std::size_t index = 0U; index < passive_count; ++index) {
          output.low_order_passive_scalars.data[index].unchecked(cell, 0U) =
              source_free_base_quantity(
                  input.passive_scalars_accepted.data[index],
                  input.passive_scalars_previous.data[index], cell);
        }
      }
    }
  }
  local_base_valid = local_base_valid && tuple_admissible(
      as_const(output.low_order_density_workspace),
      as_const(output.low_order_enthalpy_workspace),
      output.low_order_independent_species,
      output.low_order_passive_scalars, true);
  if (!local_base_valid) {
    capture_tuple_failure(
        as_const(output.low_order_density_workspace),
        as_const(output.low_order_enthalpy_workspace),
        output.low_order_independent_species,
        output.low_order_passive_scalars,
        ThermophysicalPredictorFailureReason::
            low_bdf_source_base_admissibility,
        1U, true);
    local = {StatusCode::numerical_failure, kPredictorNumerical};
  }

  double local_source_endpoint_alpha = local_base_valid ? 1.0 : -1.0;
  for (std::int32_t z = 0; z < end.z && local; ++z) {
    for (std::int32_t y = 0; y < end.y && local; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        if (!active_cell(cell)) continue;
        const double base_rho =
            output.low_order_density_workspace.unchecked(cell, 0U);
        bool valid = std::isfinite(base_rho) && base_rho > 0.0;
        double cell_factor = 1.0;
        const auto constrain_source = [&](double anchor_margin,
                                          double trial_margin,
                                          bool strict) noexcept {
          double candidate = 1.0;
          valid = valid && affine_admissibility_factor(
                               anchor_margin, trial_margin,
                               std::max({1.0, std::abs(anchor_margin),
                                         std::abs(trial_margin)}),
                               strict, candidate, nullptr);
          cell_factor = std::min(cell_factor, candidate);
        };

        constrain_source(base_rho, base_rho, true);
        double base_species_sum = 0.0;
        double full_species_sum = 0.0;
        double base_lower = base_rho * dependent_enthalpy_minimum_;
        double full_lower = base_lower;
        double base_upper = base_rho * dependent_enthalpy_maximum_;
        double full_upper = base_upper;
        for (std::size_t index = 0U; index < species_count; ++index) {
          const double base_species =
              output.low_order_independent_species.data[index].unchecked(
                  cell, 0U);
          const double full_species = full_source_base_quantity(
              input.species_accepted.data[index],
              input.species_previous.data[index],
              input.species_nonadvective_rhs.data[index], cell);
          constrain_source(base_species, full_species, false);
          base_species_sum += base_species;
          full_species_sum += full_species;
          const double lower_delta = species_enthalpy_minimum_[index] -
                                     dependent_enthalpy_minimum_;
          const double upper_delta = species_enthalpy_maximum_[index] -
                                     dependent_enthalpy_maximum_;
          base_lower += base_species * lower_delta;
          full_lower += full_species * lower_delta;
          base_upper += base_species * upper_delta;
          full_upper += full_species * upper_delta;
        }
        constrain_source(base_rho - base_species_sum,
                         base_rho - full_species_sum, false);

        const double base_enthalpy =
            output.low_order_enthalpy_workspace.unchecked(cell, 0U);
        const double full_enthalpy = full_source_base_quantity(
            input.enthalpy_accepted, input.enthalpy_previous,
            input.enthalpy_nonadvective_rhs, cell);
        constrain_source(base_enthalpy - base_lower,
                         full_enthalpy - full_lower, false);
        constrain_source(base_upper - base_enthalpy,
                         full_upper - full_enthalpy, false);

        for (std::size_t index = 0U; index < passive_count; ++index) {
          const double base_passive =
              output.low_order_passive_scalars.data[index].unchecked(cell,
                                                                     0U);
          const double full_passive = full_source_base_quantity(
              input.passive_scalars_accepted.data[index],
              input.passive_scalars_previous.data[index],
              input.passive_scalar_nonadvective_rhs.data[index], cell);
          valid = valid && std::isfinite(base_passive) &&
                  std::isfinite(full_passive);
          if (input.passive_intervals.size != 0U) {
            const auto interval=input.passive_intervals.data[index];
            constrain_source(base_passive-base_rho*interval.lower,
                             full_passive-base_rho*interval.lower,false);
            constrain_source(base_rho*interval.upper-base_passive,
                             base_rho*interval.upper-full_passive,false);
          }
        }
        if (!valid || !std::isfinite(cell_factor) || cell_factor < 0.0 ||
            cell_factor > 1.0) {
          mark_failure(
              failure,
              ThermophysicalPredictorFailureReason::low_tuple_admissibility,
              ThermophysicalPredictorFailureField::nonadvective_rhs,
              UINT32_MAX, ThermophysicalAdmissibilityConstraint::none, rank,
              {cell.x + patch_begin_.x, cell.y + patch_begin_.y,
               cell.z + patch_begin_.z},
              1U, true, true, false);
          local = {StatusCode::numerical_failure, kPredictorNumerical};
          local_source_endpoint_alpha = -1.0;
          break;
        }
        local_source_endpoint_alpha =
            std::min(local_source_endpoint_alpha, cell_factor);
      }
    }
  }

  double global_source_endpoint_alpha = -1.0;
  if (MPI_Allreduce(&local_source_endpoint_alpha,
                    &global_source_endpoint_alpha, 1, MPI_DOUBLE, MPI_MIN,
                    communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  ++blocking_collectives;
  if (!std::isfinite(global_source_endpoint_alpha) ||
      global_source_endpoint_alpha < 0.0 ||
      global_source_endpoint_alpha > 1.0) {
    consensus = collective_status(communicator, local, rank, size, failure,
                                  failure);
    ++blocking_collectives;
    if (consensus) {
      mark_failure(
          failure,
          ThermophysicalPredictorFailureReason::low_tuple_admissibility,
          ThermophysicalPredictorFailureField::nonadvective_rhs,
          UINT32_MAX, ThermophysicalAdmissibilityConstraint::none, rank,
          {-1, -1, -1}, 1U, false, true, false);
      consensus = {StatusCode::numerical_failure, kPredictorNumerical};
    }
    return publish_failure(consensus);
  }
  source_endpoint_alpha = global_source_endpoint_alpha;

  const auto publish_source_quantity =
      [&](ConstFieldView accepted, ConstFieldView previous,
          PredictorRateHistory rate, FieldView destination) noexcept {
    for (std::int32_t z = 0; z < end.z; ++z) {
      for (std::int32_t y = 0; y < end.y; ++y) {
        for (std::int32_t x = 0; x < end.x; ++x) {
          const Int3 cell{x, y, z};
          const double full = full_source_base_quantity(
              accepted, previous, rate, cell);
          if (source_endpoint_alpha == 1.0) {
            destination.unchecked(cell, 0U) = full;
          } else if (source_endpoint_alpha != 0.0) {
            const double anchor = destination.unchecked(cell, 0U);
            destination.unchecked(cell, 0U) =
                anchor + source_endpoint_alpha * (full - anchor);
          }
        }
      }
    }
  };
  publish_source_quantity(input.enthalpy_accepted,
                          input.enthalpy_previous,
                          input.enthalpy_nonadvective_rhs,
                          output.low_order_enthalpy_workspace);
  for (std::size_t index = 0U; index < species_count; ++index) {
    publish_source_quantity(
        input.species_accepted.data[index],
        input.species_previous.data[index],
        input.species_nonadvective_rhs.data[index],
        output.low_order_independent_species.data[index]);
  }
  for (std::size_t index = 0U; index < passive_count; ++index) {
    publish_source_quantity(
        input.passive_scalars_accepted.data[index],
        input.passive_scalars_previous.data[index],
        input.passive_scalar_nonadvective_rhs.data[index],
        output.low_order_passive_scalars.data[index]);
  }
  if (!tuple_admissible(
          as_const(output.low_order_density_workspace),
          as_const(output.low_order_enthalpy_workspace),
          output.low_order_independent_species,
          output.low_order_passive_scalars, true)) {
    capture_tuple_failure(
        as_const(output.low_order_density_workspace),
        as_const(output.low_order_enthalpy_workspace),
        output.low_order_independent_species,
        output.low_order_passive_scalars,
        ThermophysicalPredictorFailureReason::low_tuple_admissibility, 1U,
        true);
    local = {StatusCode::numerical_failure, kPredictorNumerical};
  }

  double local_minimum_factor = 1.0;
  for (std::int32_t z = 0; z < end.z && local; ++z) {
    for (std::int32_t y = 0; y < end.y && local; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        if (!active_cell(cell)) {
          output.low_order_density_workspace.unchecked(cell, 0U) = 1.0;
          continue;
        }
        const double volume = detail::cell_volume(*kernels_, cell);
        const double outgoing = outgoing_mass_flux(
            input.mass_flux_accepted, cell);
        const double amount = outgoing / (input.bdf.a0 * volume);
        const double rho_n = input.density_accepted.unchecked(cell, 0U);
        const double base_rho =
            output.low_order_density_workspace.unchecked(cell, 0U);
        bool valid = std::isfinite(volume) && volume > 0.0 &&
                     std::isfinite(outgoing) && outgoing >= 0.0 &&
                     std::isfinite(amount) && amount >= 0.0 &&
                     std::isfinite(rho_n) && rho_n > 0.0;
        double factor = 1.0;
        const auto constrain_factor = [&](double base_margin,
                                          double full_margin,
                                          bool strict) noexcept {
          double candidate = 1.0;
          valid = valid && affine_admissibility_factor(
                               base_margin, full_margin,
                               std::max({1.0, std::abs(base_margin),
                                         std::abs(full_margin)}),
                               strict, candidate, nullptr);
          factor = std::min(factor, candidate);
        };
        constrain_factor(base_rho, base_rho - amount, true);
        double base_species_sum = 0.0;
        double full_species_sum = 0.0;
        double base_lower = base_rho * dependent_enthalpy_minimum_;
        double full_lower =
            (base_rho - amount) * dependent_enthalpy_minimum_;
        double base_upper = base_rho * dependent_enthalpy_maximum_;
        double full_upper =
            (base_rho - amount) * dependent_enthalpy_maximum_;
        double accepted_sum = 0.0;
        for (std::size_t index = 0U; index < species_count; ++index) {
          const double y_n =
              input.species_accepted.data[index].unchecked(cell, 0U);
          const double base_species =
              output.low_order_independent_species.data[index].unchecked(
                  cell, 0U);
          const double full_species = base_species - amount * y_n;
          valid = valid && std::isfinite(y_n) && y_n >= 0.0;
          accepted_sum += y_n;
          constrain_factor(base_species, full_species, false);
          base_species_sum += base_species;
          full_species_sum += full_species;
          const double lower_delta = species_enthalpy_minimum_[index] -
                                     dependent_enthalpy_minimum_;
          const double upper_delta = species_enthalpy_maximum_[index] -
                                     dependent_enthalpy_maximum_;
          base_lower += base_species * lower_delta;
          full_lower += full_species * lower_delta;
          base_upper += base_species * upper_delta;
          full_upper += full_species * upper_delta;
        }
        valid = valid && std::isfinite(accepted_sum) &&
                accepted_sum <= 1.0;
        constrain_factor(base_rho - base_species_sum,
                         (base_rho - amount) - full_species_sum, false);
        const double h_n = input.enthalpy_accepted.unchecked(cell, 0U);
        const double base_rho_h =
            output.low_order_enthalpy_workspace.unchecked(cell, 0U);
        const double full_rho_h = base_rho_h - amount * h_n;
        valid = valid && std::isfinite(h_n);
        constrain_factor(base_rho_h - base_lower,
                         full_rho_h - full_lower, false);
        constrain_factor(base_upper - base_rho_h,
                         full_upper - full_rho_h, false);
        for (std::size_t index = 0U; index < passive_count; ++index) {
          const double q_n = input.passive_scalars_accepted.data[index]
                                 .unchecked(cell, 0U);
          const double base = output.low_order_passive_scalars.data[index]
                                  .unchecked(cell, 0U);
          valid = valid && std::isfinite(q_n) && std::isfinite(base) &&
                  std::isfinite(base - amount * q_n);
          if (input.passive_intervals.size != 0U) {
            const auto interval=input.passive_intervals.data[index];
            constrain_factor(base-base_rho*interval.lower,
                base-amount*q_n-(base_rho-amount)*interval.lower,false);
            constrain_factor(base_rho*interval.upper-base,
                (base_rho-amount)*interval.upper-(base-amount*q_n),false);
          }
        }
        if (!valid || !std::isfinite(factor) || factor < 0.0 ||
            factor > 1.0) {
          mark_failure(
              failure,
              ThermophysicalPredictorFailureReason::low_tuple_admissibility,
              ThermophysicalPredictorFailureField::mass_flux, UINT32_MAX,
              ThermophysicalAdmissibilityConstraint::none, rank,
              {cell.x + patch_begin_.x, cell.y + patch_begin_.y,
               cell.z + patch_begin_.z},
              1U, true, true, false);
          local = {StatusCode::numerical_failure, kPredictorNumerical};
          break;
        }
        output.low_order_density_workspace.unchecked(cell, 0U) = factor;
        local_minimum_factor = std::min(local_minimum_factor, factor);
      }
    }
  }
  consensus = collective_status(communicator, local, rank, size, failure,
                                failure);
  if (!consensus) return publish_failure(consensus);
  ++blocking_collectives;
  if (slow_path.halo == nullptr || !slow_path.halo->ready() ||
      slow_path.halo_stage == 0U ||
      output.low_order_density_workspace.ghosts.x < 1 ||
      output.low_order_density_workspace.ghosts.y < 1 ||
      output.low_order_density_workspace.ghosts.z < 1) {
    return publish_failure(
        {StatusCode::invalid_plan, kPredictorPlan});
  }
  FieldView donor_factor = output.low_order_density_workspace;
  HaloTicket donor_ticket;
  local = slow_path.halo->begin(slow_path.halo_stage,
                                {&donor_factor, 1U}, donor_ticket);
  if (local)
    local = slow_path.halo->finish(donor_ticket, {&donor_factor, 1U});
  if (!local) return publish_failure(local);
  output.low_order_density_workspace = donor_factor;
  low_halo_exchanges = 1U;

  double global_minimum_factor = 1.0;
  if (MPI_Allreduce(&local_minimum_factor, &global_minimum_factor, 1,
                    MPI_DOUBLE, MPI_MIN, communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  ++blocking_collectives;
  if (!std::isfinite(global_minimum_factor) ||
      global_minimum_factor < 0.0 || global_minimum_factor > 1.0) {
    return publish_failure(
        {StatusCode::numerical_failure, kPredictorNumerical});
  }
  low_mass_flux_scale = global_minimum_factor;
  low_state = source_endpoint_alpha < 1.0
                  ? ThermophysicalLowStateKind::
                        bdf_local_donor_flux_source_limited
                  : ThermophysicalLowStateKind::bdf_local_donor_flux;
  bdf_endpoint_alpha = 1.0;

  const auto physical_boundary = [&](CartesianAxis axis,
                                     bool high) noexcept {
    const CartesianFace face =
        axis == CartesianAxis::x
            ? (high ? CartesianFace::x_max : CartesianFace::x_min)
            : (axis == CartesianAxis::y
                   ? (high ? CartesianFace::y_max : CartesianFace::y_min)
                   : (high ? CartesianFace::z_max
                           : CartesianFace::z_min));
    const BoundaryFacePlan* plan = nullptr;
    return boundary_->face(face, plan) && plan != nullptr &&
           plan->local_owner && !plan->periodic;
  };
  const ConstFaceFieldView accepted_fields[]{input.mass_flux_accepted.x,
                                              input.mass_flux_accepted.y,
                                              input.mass_flux_accepted.z};
  const FaceFieldView limited_fields[]{output.paired_mass_flux.x,
                                       output.paired_mass_flux.y,
                                       output.paired_mass_flux.z};
  for (std::size_t axis_index = 0U; axis_index < 3U && local;
       ++axis_index) {
    const auto axis = static_cast<CartesianAxis>(axis_index);
    const FaceFieldView limited = limited_fields[axis_index];
    for (std::int32_t z = 0; z < limited.extents.z && local; ++z) {
      for (std::int32_t y = 0; y < limited.extents.y && local; ++y) {
        for (std::int32_t x = 0; x < limited.extents.x; ++x) {
          const Int3 face{x, y, z};
          const std::int32_t normal =
              axis == CartesianAxis::x
                  ? x
                  : (axis == CartesianAxis::y ? y : z);
          const std::int32_t extent =
              axis == CartesianAxis::x
                  ? end.x
                  : (axis == CartesianAxis::y ? end.y : end.z);
          Int3 negative = face;
          if (axis == CartesianAxis::x)
            --negative.x;
          else if (axis == CartesianAxis::y)
            --negative.y;
          else
            --negative.z;
          const Int3 positive = face;
          const double accepted = accepted_fields[axis_index].unchecked(face);
          const bool donor_is_negative = accepted >= 0.0;
          const bool donor_outside =
              (normal == 0 && donor_is_negative) ||
              (normal == extent && !donor_is_negative);
          const bool physical =
              donor_outside &&
              physical_boundary(axis, normal == extent);
          const Int3 donor = donor_is_negative ? negative : positive;
          if (physical && !donor_intensive_admissible(donor)) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::low_tuple_admissibility,
                ThermophysicalPredictorFailureField::mass_flux,
                UINT32_MAX,
                ThermophysicalAdmissibilityConstraint::none, rank,
                {-1, -1, -1}, 1U, false, true, false);
            local = {StatusCode::numerical_failure, kPredictorNumerical};
            break;
          }
          const double factor =
              physical ? 1.0
                       : donor_factor.unchecked(donor, 0U);
          const double value = accepted * factor;
          if (!std::isfinite(accepted) || !std::isfinite(factor) ||
              factor < 0.0 || factor > 1.0 || !std::isfinite(value)) {
            mark_failure(
                failure,
                ThermophysicalPredictorFailureReason::low_divergence,
                ThermophysicalPredictorFailureField::mass_flux,
                UINT32_MAX, ThermophysicalAdmissibilityConstraint::none,
                rank, {-1, -1, -1}, 1U, false, true, false);
            local = {StatusCode::numerical_failure, kPredictorNumerical};
            break;
          }
          limited.unchecked(face) = value;
        }
      }
    }
  }
  if (local && slow_path.immersed_interface != nullptr)
    local = slow_path.immersed_interface->zero_interface_flux(
        output.paired_mass_flux);

  const ConstFaceFluxView low_flux = as_const(output.paired_mass_flux);
  for (std::int32_t z = 0; z < end.z && local; ++z) {
    for (std::int32_t y = 0; y < end.y && local; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        const double rho_n = input.density_accepted.unchecked(cell, 0U);
        if (!active_cell(cell)) {
          output.low_order_density_workspace.unchecked(cell, 0U) = rho_n;
          continue;
        }
        const double rho_nm1 =
            second_order ? input.density_previous.unchecked(cell, 0U) : 0.0;
        output.low_order_density_workspace.unchecked(cell, 0U) =
            (-input.bdf.a1 * rho_n - input.bdf.a2 * rho_nm1 -
             flux_divergence_density(*kernels_, low_flux, cell)) /
            input.bdf.a0;
      }
    }
  }
  const auto build_limited_quantity =
      [&](ConstFieldView accepted, ConstFieldView previous,
          PredictorRateHistory rate, FieldView destination) noexcept {
        for (std::int32_t z = 0; z < end.z; ++z) {
          for (std::int32_t y = 0; y < end.y; ++y) {
            for (std::int32_t x = 0; x < end.x; ++x) {
              const Int3 cell{x, y, z};
              const double rho_n =
                  input.density_accepted.unchecked(cell, 0U);
              if (!active_cell(cell)) {
                destination.unchecked(cell, 0U) = rho_n * accepted.unchecked(cell, 0U);
                continue;
              }
              const double rho_nm1 =
                  second_order
                      ? input.density_previous.unchecked(cell, 0U)
                      : 0.0;
              const double q_nm1 =
                  second_order ? previous.unchecked(cell, 0U) : 0.0;
              const double source = rate_is_zero(rate.accepted)
                                        ? 0.0
                                        : rate.accepted.unchecked(cell, 0U);
              const double limited_source =
                  source_endpoint_alpha == 1.0
                      ? source
                      : source_endpoint_alpha * source;
              destination.unchecked(cell, 0U) =
                  (-input.bdf.a1 * rho_n * accepted.unchecked(cell, 0U) -
                   input.bdf.a2 * rho_nm1 * q_nm1 -
                   first_order_upwind_divergence(*kernels_, *boundary_, low_flux,
                                                 accepted, cell) +
                   limited_source) /
                  input.bdf.a0;
            }
          }
        }
      };
  if (local) {
    build_limited_quantity(input.enthalpy_accepted,
                           input.enthalpy_previous,
                           input.enthalpy_nonadvective_rhs,
                           output.low_order_enthalpy_workspace);
    if (slow_path.immersed_interface != nullptr)
      local = slow_path.immersed_interface
                  ->add_source_first_order_upwind_correction(
                      {IbmInterfaceInletFieldKind::enthalpy, 0U},
                      input.enthalpy_accepted, -1.0 / input.bdf.a0,
                      output.low_order_enthalpy_workspace);
    for (std::size_t index = 0U; index < species_count && local; ++index) {
      build_limited_quantity(
          input.species_accepted.data[index],
          input.species_previous.data[index],
          input.species_nonadvective_rhs.data[index],
          output.low_order_independent_species.data[index]);
      if (slow_path.immersed_interface != nullptr)
        local = slow_path.immersed_interface
                    ->add_source_first_order_upwind_correction(
                        {IbmInterfaceInletFieldKind::independent_species,
                         index},
                        input.species_accepted.data[index],
                        -1.0 / input.bdf.a0,
                        output.low_order_independent_species.data[index]);
    }
    for (std::size_t index = 0U; index < passive_count && local; ++index) {
      build_limited_quantity(
          input.passive_scalars_accepted.data[index],
          input.passive_scalars_previous.data[index],
          input.passive_scalar_nonadvective_rhs.data[index],
          output.low_order_passive_scalars.data[index]);
      if (slow_path.immersed_interface != nullptr)
        local = slow_path.immersed_interface->add_source_first_order_upwind_correction(
            {IbmInterfaceInletFieldKind::passive_scalar, index},
            input.passive_scalars_accepted.data[index], -1.0 / input.bdf.a0,
            output.low_order_passive_scalars.data[index]);
    }
    if (!tuple_admissible(
            as_const(output.low_order_density_workspace),
            as_const(output.low_order_enthalpy_workspace),
            output.low_order_independent_species,
            output.low_order_passive_scalars, true)) {
      capture_tuple_failure(
          as_const(output.low_order_density_workspace),
          as_const(output.low_order_enthalpy_workspace),
          output.low_order_independent_species,
          output.low_order_passive_scalars,
          ThermophysicalPredictorFailureReason::low_tuple_admissibility,
          1U, true);
      local = {StatusCode::numerical_failure, kPredictorNumerical};
    } else {
      convert_bdf_to_intensive();
    }
  }
  return {};
}

}  // namespace hundun::prediction
