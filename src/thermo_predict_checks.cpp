// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun::prediction {

Status PredictorChecks::publish_failure(Status status) noexcept {
  diagnostics.enthalpy_endpoint = enthalpy_endpoint_result;
  diagnostics.enthalpy_endpoint_alpha = enthalpy_endpoint_alpha;
  diagnostics.bdf_endpoint_alpha = bdf_endpoint_alpha;
  diagnostics.source_endpoint_alpha = source_endpoint_alpha;
  diagnostics.enthalpy_solve_calls = enthalpy_solve_calls;
  diagnostics.blocking_collectives = blocking_collectives;
  if (!status && status.code == StatusCode::numerical_failure &&
      failure.valid) {
    diagnostics.failure = failure;
  }
  return status;
}

Status PredictorChecks::audit_paired_mass() noexcept {
  for (std::int32_t z = 0; z < cells_.z; ++z) {
    for (std::int32_t y = 0; y < cells_.y; ++y) {
      for (std::int32_t x = 0; x < cells_.x; ++x) {
        const Int3 cell{x, y, z};
        const std::size_t flat = std::size_t(x) + std::size_t(cells_.x) *
            (y + std::size_t(cells_.y) * z);
        if (input.cell_activity.size != 0U && input.cell_activity.data[flat] == 0U)
          continue;
        const double volume = detail::cell_volume(*kernels_, cell);
        const double rho_star =
            output.density_workspace.unchecked(cell, 0U);
        const double rho_n = input.density_accepted.unchecked(cell, 0U);
        const double rho_nm1 =
            input.bdf.order == 2U
                ? input.density_previous.unchecked(cell, 0U)
                : 0.0;
        const ConstFaceFluxView paired = as_const(output.paired_mass_flux);
        const double flux_x_positive =
            paired.x.unchecked({cell.x + 1, cell.y, cell.z});
        const double flux_x_negative = paired.x.unchecked(cell);
        const double flux_y_positive =
            paired.y.unchecked({cell.x, cell.y + 1, cell.z});
        const double flux_y_negative = paired.y.unchecked(cell);
        const double flux_z_positive =
            paired.z.unchecked({cell.x, cell.y, cell.z + 1});
        const double flux_z_negative = paired.z.unchecked(cell);
        const double integral =
            flux_x_positive - flux_x_negative + flux_y_positive -
            flux_y_negative + flux_z_positive - flux_z_negative;
        const double storage =
            volume * (input.bdf.a0 * rho_star + input.bdf.a1 * rho_n +
                      input.bdf.a2 * rho_nm1);
        const double source = volume * detail::mass_source_rate(input.mass_source, cell);
        const double residual = storage + integral - source;
        // The paired identity is a cancellation of three BDF storage
        // history terms and six oriented face terms.  Its backward-error
        // scale must retain those operands: using the already-cancelled
        // storage/integral makes an exact small-dt identity look O(1) while
        // its individual BDF terms are O(1/dt).
        const double storage_term_magnitude =
            std::abs(volume * input.bdf.a0 * rho_star) +
            std::abs(volume * input.bdf.a1 * rho_n) +
            std::abs(volume * input.bdf.a2 * rho_nm1);
        const double flux_term_magnitude =
            std::abs(flux_x_positive) + std::abs(flux_x_negative) +
            std::abs(flux_y_positive) + std::abs(flux_y_negative) +
            std::abs(flux_z_positive) + std::abs(flux_z_negative);
        const double scale =
            std::max(1.0, storage_term_magnitude + flux_term_magnitude + std::abs(source));
        if (!std::isfinite(volume) || !(volume > 0.0) ||
            !std::isfinite(residual) || !std::isfinite(scale) ||
            std::abs(residual) >
                2048.0 * std::numeric_limits<double>::epsilon() * scale) {
          mark_failure(
              failure,
              ThermophysicalPredictorFailureReason::blended_density,
              ThermophysicalPredictorFailureField::mass_flux, UINT32_MAX,
              ThermophysicalAdmissibilityConstraint::density, rank,
              {cell.x + patch_begin_.x, cell.y + patch_begin_.y,
               cell.z + patch_begin_.z},
              0U, true, false, false);
          if (failure.valid) {
            record_scalar(
                failure, ThermophysicalPredictorFailure::scalar_divergence,
                failure.divergence, integral / volume);
            record_scalar(
                failure,
                ThermophysicalPredictorFailure::scalar_observed_value,
                failure.observed_value, residual);
          }
          return Status{StatusCode::numerical_failure,
                        kPredictorNumerical};
        }
      }
    }
  }
  return Status{};
}

bool PredictorChecks::tuple_admissible(
    ConstFieldView density, ConstFieldView enthalpy,
    Span<FieldView> independent_species,
    Span<FieldView> passive_scalars,
    bool conserved_quantities) noexcept {
  if (independent_species.size != species_count ||
      passive_scalars.size != passive_count) {
    return false;
  }
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        const double rho = density.unchecked(cell, 0U);
        const double stored_h = enthalpy.unchecked(cell, 0U);
        const double h = conserved_quantities ? stored_h / rho
                                              : stored_h;
        if (!std::isfinite(rho) || !(rho > 0.0) ||
            !std::isfinite(h)) {
          return false;
        }
        // Match ThermodynamicsPlan's represented double-precision sum.
        // Subtracting species successively from rho falsely rejects a
        // pure major species followed by a positive sub-ulp trace.
        double independent_sum = 0.0;
        double lower = rho * dependent_enthalpy_minimum_;
        double upper = rho * dependent_enthalpy_maximum_;
        for (std::size_t index = 0U; index < species_count; ++index) {
          const double stored_value =
              independent_species.data[index].unchecked(cell, 0U);
          const double value = conserved_quantities
                                   ? stored_value / rho
                                   : stored_value;
          const double species_density =
              conserved_quantities ? stored_value : rho * value;
          if (!std::isfinite(value) ||
              !std::isfinite(species_density) ||
              species_density < 0.0) {
            return false;
          }
          independent_sum += conserved_quantities ? species_density : value;
          lower += species_density *
                   (species_enthalpy_minimum_[index] -
                    dependent_enthalpy_minimum_);
          upper += species_density *
                   (species_enthalpy_maximum_[index] -
                    dependent_enthalpy_maximum_);
        }
        const double dependent_density = conserved_quantities
            ? rho - independent_sum : rho * (1.0 - independent_sum);
        const double density_enthalpy =
            conserved_quantities ? stored_h : rho * h;
        if (!std::isfinite(dependent_density) ||
            dependent_density < 0.0 || !std::isfinite(lower) ||
            !std::isfinite(upper) ||
            !std::isfinite(density_enthalpy) ||
            density_enthalpy < lower || density_enthalpy > upper) {
          return false;
        }
        for (std::size_t index = 0U; index < passive_count; ++index) {
          const double stored_value =
              passive_scalars.data[index].unchecked(cell, 0U);
          const double value = conserved_quantities
                                   ? stored_value / rho
                                   : stored_value;
          if (!passive_admissible(index,value)) {
            return false;
          }
        }
      }
    }
  }
  return true;
}

bool PredictorChecks::tuple_nonenthalpy_admissible(
    ConstFieldView density, Span<FieldView> independent_species,
    Span<FieldView> passive_scalars) noexcept {
  if (independent_species.size != species_count ||
      passive_scalars.size != passive_count) {
    return false;
  }
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        const double rho = density.unchecked(cell, 0U);
        if (!std::isfinite(rho) || !(rho > 0.0)) return false;
        double fraction_sum = 0.0;
        for (std::size_t index = 0U; index < species_count; ++index) {
          const double value =
              independent_species.data[index].unchecked(cell, 0U);
          const double species_density = rho * value;
          if (!std::isfinite(value) ||
              !std::isfinite(species_density) ||
              species_density < 0.0) {
            return false;
          }
          fraction_sum += value;
        }
        const double dependent_density = rho * (1.0 - fraction_sum);
        if (!std::isfinite(dependent_density) ||
            dependent_density < 0.0) {
          return false;
        }
        for (std::size_t index = 0U; index < passive_count; ++index) {
          if (!passive_admissible(index,
                  passive_scalars.data[index].unchecked(cell, 0U))) {
            return false;
          }
        }
      }
    }
  }
  return true;
}

// This is deliberately a failure-only second pass.  The admissibility
// oracle above remains the sole normal-path check and keeps its original
// traversal and arithmetic.  On a rejected endpoint this pass identifies
// the first scalar/constraint in that same z/y/x, quantity order so that
// the fixed provenance record is useful without paying for a scan on
// successful calls.
void PredictorChecks::capture_tuple_failure(
    ConstFieldView density, ConstFieldView enthalpy,
    Span<FieldView> independent_species, Span<FieldView> passive_scalars,
    ThermophysicalPredictorFailureReason reason,
    std::uint32_t one_based_substep,
    bool conserved_quantities) noexcept {
  if (failure.valid) return;
  const bool has_substep = one_based_substep != 0U;
  if (independent_species.size != species_count ||
      passive_scalars.size != passive_count) {
    mark_failure(failure, reason,
                 ThermophysicalPredictorFailureField::none,
                 UINT32_MAX,
                 ThermophysicalAdmissibilityConstraint::none, rank,
                 {-1, -1, -1}, 0U, false, has_substep, false);
    return;
  }
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        const Int3 cell{x, y, z};
        const Int3 global_cell{cell.x + patch_begin_.x,
                               cell.y + patch_begin_.y,
                               cell.z + patch_begin_.z};
        const double rho = density.unchecked(cell, 0U);
        const double stored_h = enthalpy.unchecked(cell, 0U);
        const double h = conserved_quantities ? stored_h / rho : stored_h;
        if (!std::isfinite(rho) || !(rho > 0.0)) {
          mark_failure(
              failure, reason,
              ThermophysicalPredictorFailureField::density, 0U,
              ThermophysicalAdmissibilityConstraint::density, rank,
              global_cell, one_based_substep, true, has_substep,
              std::isfinite(rho), std::isfinite(rho) ? rho : 0.0,
              0.0);
          if (failure.valid && std::isfinite(rho)) {
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_observed_value,
                          failure.observed_value, rho);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_lower,
                          failure.allowed_lower, 0.0);
          }
          return;
        }
        if (!std::isfinite(h)) {
          mark_failure(
              failure, reason,
              ThermophysicalPredictorFailureField::enthalpy, 0U,
              ThermophysicalAdmissibilityConstraint::none, rank,
              global_cell, one_based_substep, true, has_substep, false);
          if (failure.valid) {
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_observed_value,
                          failure.observed_value, h);
          }
          return;
        }
        double independent_sum = 0.0;
        double lower = rho * dependent_enthalpy_minimum_;
        double upper = rho * dependent_enthalpy_maximum_;
        for (std::size_t index = 0U; index < species_count; ++index) {
          const double stored_value =
              independent_species.data[index].unchecked(cell, 0U);
          const double value = conserved_quantities
                                   ? stored_value / rho
                                   : stored_value;
          const double species_density =
              conserved_quantities ? stored_value : rho * value;
          if (!std::isfinite(value) ||
              !std::isfinite(species_density) ||
              species_density < 0.0) {
            mark_failure(
                failure, reason,
                ThermophysicalPredictorFailureField::independent_species,
                static_cast<std::uint32_t>(index),
                ThermophysicalAdmissibilityConstraint::
                    independent_species,
                rank, global_cell, one_based_substep, true, has_substep,
                false);
            if (failure.valid) {
              record_scalar(failure,
                            ThermophysicalPredictorFailure::
                                scalar_density_current,
                            failure.density_current, rho);
              record_scalar(failure,
                            ThermophysicalPredictorFailure::
                                scalar_observed_value,
                            failure.observed_value, value);
              record_scalar(failure,
                            ThermophysicalPredictorFailure::
                                scalar_allowed_lower,
                            failure.allowed_lower, 0.0);
            }
            return;
          }
          independent_sum += conserved_quantities ? species_density : value;
          lower += species_density *
                   (species_enthalpy_minimum_[index] -
                    dependent_enthalpy_minimum_);
          upper += species_density *
                   (species_enthalpy_maximum_[index] -
                    dependent_enthalpy_maximum_);
        }
        const double dependent_density = conserved_quantities
            ? rho - independent_sum : rho * (1.0 - independent_sum);
        if (!std::isfinite(dependent_density) ||
            dependent_density < 0.0) {
          mark_failure(
              failure, reason,
              ThermophysicalPredictorFailureField::none, UINT32_MAX,
              ThermophysicalAdmissibilityConstraint::dependent_species,
              rank, global_cell, one_based_substep, true, has_substep,
              std::isfinite(dependent_density),
              std::isfinite(dependent_density) ? dependent_density
                                                : 0.0,
              0.0);
          if (failure.valid && std::isfinite(dependent_density)) {
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_observed_value,
                          failure.observed_value, dependent_density);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_lower,
                          failure.allowed_lower, 0.0);
          }
          return;
        }
        const double density_enthalpy =
            conserved_quantities ? stored_h : rho * h;
        if (!std::isfinite(lower) || !std::isfinite(upper) ||
            !std::isfinite(density_enthalpy)) {
          mark_failure(
              failure, reason,
              ThermophysicalPredictorFailureField::enthalpy, 0U,
              ThermophysicalAdmissibilityConstraint::none, rank,
              global_cell, one_based_substep, true, has_substep, false);
          if (failure.valid) {
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_observed_value,
                          failure.observed_value, density_enthalpy);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_conserved_next,
                          failure.conserved_next, density_enthalpy);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_quantity_current,
                          failure.quantity_current, h);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_lower,
                          failure.allowed_lower, lower);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_upper,
                          failure.allowed_upper, upper);
          }
          return;
        }
        if (density_enthalpy < lower) {
          mark_failure(
              failure, reason,
              ThermophysicalPredictorFailureField::enthalpy, 0U,
              ThermophysicalAdmissibilityConstraint::enthalpy_lower,
              rank, global_cell, one_based_substep, true, has_substep,
              true, density_enthalpy - lower,
              upper - density_enthalpy);
          if (failure.valid) {
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_density_current,
                          failure.density_current, rho);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_observed_value,
                          failure.observed_value, density_enthalpy);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_conserved_next,
                          failure.conserved_next, density_enthalpy);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_quantity_current,
                          failure.quantity_current, h);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_lower,
                          failure.allowed_lower, lower);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_upper,
                          failure.allowed_upper, upper);
          }
          return;
        }
        if (density_enthalpy > upper) {
          mark_failure(
              failure, reason,
              ThermophysicalPredictorFailureField::enthalpy, 0U,
              ThermophysicalAdmissibilityConstraint::enthalpy_upper,
              rank, global_cell, one_based_substep, true, has_substep,
              true, density_enthalpy - lower,
              upper - density_enthalpy);
          if (failure.valid) {
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_density_current,
                          failure.density_current, rho);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_observed_value,
                          failure.observed_value, density_enthalpy);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_lower,
                          failure.allowed_lower, lower);
            record_scalar(failure,
                          ThermophysicalPredictorFailure::
                              scalar_allowed_upper,
                          failure.allowed_upper, upper);
          }
          return;
        }
        for (std::size_t index = 0U; index < passive_count; ++index) {
          const double stored_value =
              passive_scalars.data[index].unchecked(cell, 0U);
          const double value = conserved_quantities
                                   ? stored_value / rho
                                   : stored_value;
          if (!passive_admissible(index,value)) {
            mark_failure(
                failure, reason,
                ThermophysicalPredictorFailureField::passive_scalar,
                static_cast<std::uint32_t>(index),
                !std::isfinite(value) ? ThermophysicalAdmissibilityConstraint::none :
                value < input.passive_intervals.data[index].lower ?
                    ThermophysicalAdmissibilityConstraint::passive_lower :
                    ThermophysicalAdmissibilityConstraint::passive_upper, rank,
                global_cell, one_based_substep, true, has_substep, false);
            if (failure.valid) {
              record_scalar(failure,
                            ThermophysicalPredictorFailure::
                                scalar_observed_value,
                            failure.observed_value, value);
            }
            return;
          }
        }
      }
    }
  }
  mark_failure(failure, reason,
               ThermophysicalPredictorFailureField::none, UINT32_MAX,
               ThermophysicalAdmissibilityConstraint::none, rank,
               {-1, -1, -1}, 0U, false, has_substep, false);
}

}  // namespace hundun::prediction
