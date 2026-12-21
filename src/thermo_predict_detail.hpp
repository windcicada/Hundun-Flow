// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "flow.hpp"
#include "ibm.hpp"
#include "parallel.hpp"

#include "linsys_equation_detail.hpp"
#include "flow_mass_source_detail.hpp"
#include "bc_scalar_detail.hpp"
#include "thermo_predictor_detail.hpp"
#include "flow_mixture_enthalpy_convection_detail.hpp"
#include "flow_ibm_scalar_transport_detail.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace hundun::prediction {

inline constexpr std::uint32_t kPredictorPlan = 984U;
inline constexpr std::uint32_t kPredictorNumerical = 985U;
inline constexpr std::uint64_t kFnvOffset = UINT64_C(1469598103934665603);
inline constexpr std::uint64_t kFnvPrime = UINT64_C(1099511628211);

inline std::uint64_t hash_mix(std::uint64_t hash, std::uint64_t value) noexcept {
  hash ^= value;
  hash *= kFnvPrime;
  return hash;
}

inline std::uint64_t double_bits(double value) noexcept {
  std::uint64_t bits = 0U;
  static_assert(sizeof(bits) == sizeof(value),
                "pressure-reference identity requires binary64");
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

inline void record_scalar(ThermophysicalPredictorFailure& failure,
                   std::uint32_t bit, double& destination,
                   double value) noexcept {
  failure.scalar_mask |= bit;
  destination = value;
}

inline bool rate_is_zero(ConstFieldView view) noexcept { return view.base == nullptr; }

inline bool empty_field(ConstFieldView view) noexcept {
  return view.base == nullptr && view.field == 0U && view.revision == 0U &&
         view.storage_identity == 0U && view.revision_domain == 0U;
}

inline double flux_divergence_density(const CartesianKernelPlan& kernels,
                               ConstFaceFluxView flux, Int3 cell) noexcept {
  const double integral =
      flux.x.unchecked({cell.x + 1, cell.y, cell.z}) -
      flux.x.unchecked(cell) +
      flux.y.unchecked({cell.x, cell.y + 1, cell.z}) -
      flux.y.unchecked(cell) +
      flux.z.unchecked({cell.x, cell.y, cell.z + 1}) -
      flux.z.unchecked(cell);
  return integral / detail::cell_volume(kernels, cell);
}

inline double first_order_upwind_divergence(const CartesianKernelPlan& kernels,
                                     const BoundaryPlan& boundary,
                                     ConstFaceFluxView flux,
                                     ConstFieldView quantity,
                                     Int3 cell) noexcept {
  const auto face_value = [&](double mass_flux, Int3 negative,
                              Int3 positive) noexcept {
    return detail::scalar_upwind_donor(boundary,quantity,
                                       mass_flux>=0.0 ? negative : positive);
  };
  const Int3 xp{cell.x + 1, cell.y, cell.z};
  const Int3 xm{cell.x - 1, cell.y, cell.z};
  const Int3 yp{cell.x, cell.y + 1, cell.z};
  const Int3 ym{cell.x, cell.y - 1, cell.z};
  const Int3 zp{cell.x, cell.y, cell.z + 1};
  const Int3 zm{cell.x, cell.y, cell.z - 1};
  const double fxp = flux.x.unchecked(xp);
  const double fxm = flux.x.unchecked(cell);
  const double fyp = flux.y.unchecked(yp);
  const double fym = flux.y.unchecked(cell);
  const double fzp = flux.z.unchecked(zp);
  const double fzm = flux.z.unchecked(cell);
  const double integral =
      fxp * face_value(fxp, cell, xp) -
      fxm * face_value(fxm, xm, cell) +
      fyp * face_value(fyp, cell, yp) -
      fym * face_value(fym, ym, cell) +
      fzp * face_value(fzp, cell, zp) -
      fzm * face_value(fzm, zm, cell);
  return integral / detail::cell_volume(kernels, cell);
}

inline double outgoing_mass_flux(ConstFaceFluxView flux, Int3 cell) noexcept {
  const double right = flux.x.unchecked({cell.x + 1, cell.y, cell.z});
  const double left = flux.x.unchecked(cell);
  const double top = flux.y.unchecked({cell.x, cell.y + 1, cell.z});
  const double bottom = flux.y.unchecked(cell);
  const double front = flux.z.unchecked({cell.x, cell.y, cell.z + 1});
  const double back = flux.z.unchecked(cell);
  return std::max(right, 0.0) + std::max(-left, 0.0) +
         std::max(top, 0.0) + std::max(-bottom, 0.0) +
         std::max(front, 0.0) + std::max(-back, 0.0);
}

void mark_failure(
    ThermophysicalPredictorFailure& failure,
    ThermophysicalPredictorFailureReason reason,
    ThermophysicalPredictorFailureField field, std::uint32_t field_index,
    ThermophysicalAdmissibilityConstraint constraint, std::int32_t rank,
    Int3 global_index, std::uint32_t substep, bool has_cell,
    bool has_substep, bool has_margins, double low_margin = 0.0,
    double high_margin = 0.0) noexcept;

ThermophysicalPredictorFailureField failure_field_for_constraint(
    ThermophysicalAdmissibilityConstraint constraint) noexcept;

std::uint64_t predictor_state_hash(
    const ThermophysicalPredictorInput& input,
    ThermophysicalPredictorOutput output) noexcept;

bool valid_rate(ConstFieldView view, Int3 cells, bool required) noexcept;

bool output_aliases_flux(FieldView output, ConstFaceFluxView flux) noexcept;

bool output_aliases_input(FieldView output, ConstFieldView input) noexcept;

bool bdf_matches_dt(double dt, BdfCoefficients bdf,
                    double& extrapolate_accepted,
                    double& extrapolate_previous) noexcept;

bool valid_flux(ConstFaceFluxView flux, Int3 cells) noexcept;

bool ghost_authority_matches(ThermophysicalGhostAuthority authority,
                             ConstFieldView view, RevisionToken geometry,
                             RevisionToken boundary,
                             std::uint8_t required_reach) noexcept;

Status broadcast_failure(MPI_Comm communicator, int root, int rank,
                          ThermophysicalPredictorFailure& failure) noexcept;

Status collective_status(MPI_Comm communicator, Status local, int rank,
                         int size,
                         ThermophysicalPredictorFailure& local_failure,
                         ThermophysicalPredictorFailure& selected_failure) noexcept;

Status collective_high_state(
    MPI_Comm communicator, Status local, bool locally_admissible, int rank,
    int size, PlanFingerprint source_identity, RevisionToken source_time,
    RevisionToken mixture_time,
    bool &globally_admissible, ThermophysicalPredictorFailure &local_failure,
    ThermophysicalPredictorFailure &selected_failure) noexcept;

inline bool affine_admissibility_factor(
    double anchor_margin, double trial_margin, double scale, bool strict,
    double& factor, double* selected_target) noexcept {
  constexpr double kAffineRoundoffSafety =
      1.0 - 64.0 * std::numeric_limits<double>::epsilon();
  constexpr double kRepresentationGuardFactor = 512.0;
  constexpr double kInvariantInteriorFraction = 0.1;
  if (!std::isfinite(anchor_margin) ||
      !std::isfinite(trial_margin) || !std::isfinite(scale) ||
      scale < 0.0 ||
      (strict ? !(anchor_margin > 0.0) : anchor_margin < 0.0)) {
    return false;
  }
  const double guard =
      kRepresentationGuardFactor *
      std::numeric_limits<double>::epsilon() * std::max(1.0, scale);
  if (!std::isfinite(guard) || !(guard > 0.0)) return false;
  // A merely representable positive endpoint leaves no room for the
  // downstream pressure correction.  Keep the low tuple inside the
  // same ten-percent admissible reserve used by the application-level
  // density globalization.  Zero species margins remain exactly zero.
  const double interior_margin =
      kInvariantInteriorFraction * anchor_margin;
  const double target_margin =
      std::min(anchor_margin, std::max(guard, interior_margin));
  if (selected_target != nullptr) *selected_target = target_margin;
  if (trial_margin >= target_margin) {
    factor = 1.0;
    return true;
  }
  const double denominator = anchor_margin - trial_margin;
  if (!std::isfinite(denominator) || !(denominator > 0.0)) {
    return false;
  }
  double candidate =
      (anchor_margin - target_margin) / denominator;
  if (!std::isfinite(candidate)) return false;
  candidate = std::clamp(candidate, 0.0, 1.0);
  if (candidate < 1.0 || strict) {
    candidate =
        std::nextafter(candidate * kAffineRoundoffSafety, 0.0);
  }
  if (!std::isfinite(candidate) || candidate < 0.0 ||
      candidate > 1.0) {
    return false;
  }
  factor = candidate;
  return true;
}

// Borrowed for one call. Field storage, diagnostics and counters stay with predict().
struct PredictorChecks {
  const Int3& cells_;
  const Int3& patch_begin_;
  const Int3& end;
  const CartesianKernelPlan* const& kernels_;
  const std::vector<double>& species_enthalpy_minimum_;
  const std::vector<double>& species_enthalpy_maximum_;
  const double& dependent_enthalpy_minimum_;
  const double& dependent_enthalpy_maximum_;
  const std::size_t& species_count;
  const std::size_t& passive_count;
  ThermophysicalPredictorInput& input;
  ThermophysicalPredictorOutput& output;
  ThermophysicalPredictorFailure& failure;
  ThermophysicalPredictorDiagnostics& diagnostics;
  LinearSolveResult& enthalpy_endpoint_result;
  double& enthalpy_endpoint_alpha;
  double& bdf_endpoint_alpha;
  double& source_endpoint_alpha;
  std::uint8_t& enthalpy_solve_calls;
  std::uint32_t& blocking_collectives;
  const int& rank;

  Status publish_failure(Status status) noexcept;

  bool passive_admissible(std::size_t i, double value) {
    return std::isfinite(value) && (input.passive_intervals.size == 0U ||
        (value >= input.passive_intervals.data[i].lower &&
         value <= input.passive_intervals.data[i].upper));
  }

  bool active_cell(Int3 cell) noexcept {
    return input.cell_activity.size == 0U || input.cell_activity.data[
        std::size_t(cell.x) + std::size_t(cells_.x) *
        (std::size_t(cell.y) + std::size_t(cells_.y) * cell.z)] != 0U;
  }

  void hold_low_intensive(Int3 cell) noexcept {
    output.low_order_density_workspace.unchecked(cell, 0U) =
        input.density_accepted.unchecked(cell, 0U);
    output.low_order_enthalpy_workspace.unchecked(cell, 0U) =
        input.enthalpy_accepted.unchecked(cell, 0U);
    for (std::size_t i = 0U; i < input.species_accepted.size; ++i)
      output.low_order_independent_species.data[i].unchecked(cell, 0U) =
          input.species_accepted.data[i].unchecked(cell, 0U);
    for (std::size_t i = 0U; i < input.passive_scalars_accepted.size; ++i)
      output.low_order_passive_scalars.data[i].unchecked(cell, 0U) =
          input.passive_scalars_accepted.data[i].unchecked(cell, 0U);
  }

  Status audit_paired_mass() noexcept;

  bool tuple_admissible(
      ConstFieldView density, ConstFieldView enthalpy,
      Span<FieldView> independent_species,
      Span<FieldView> passive_scalars,
      bool conserved_quantities = false) noexcept;

  bool tuple_nonenthalpy_admissible(
      ConstFieldView density, Span<FieldView> independent_species,
      Span<FieldView> passive_scalars) noexcept;

  void capture_tuple_failure(
      ConstFieldView density, ConstFieldView enthalpy,
      Span<FieldView> independent_species, Span<FieldView> passive_scalars,
      ThermophysicalPredictorFailureReason reason,
      std::uint32_t one_based_substep,
      bool conserved_quantities = false) noexcept;
};

// Only created when the high-order endpoint requires a low-order counterpart.
struct PredictorFallback : PredictorChecks {
  const BoundaryPlan* const& boundary_;
  const ThermophysicalPredictorSlowPath& slow_path;
  ThermophysicalPredictorCertificate& high_certificate;
  ThermophysicalPredictorCertificate& certificate;
  MPI_Comm& communicator;
  const int& size;
  const bool& second_order;
  Status& local;
  Status& consensus;
  const int& global_high_nonenthalpy;
  const double& global_accepted_flux;
  const std::uint32_t& substeps;
  std::uint32_t& low_halo_exchanges;
  std::uint64_t& low_transport_passes;
  ThermophysicalLowStateKind& low_state;
  double& low_mass_flux_scale;
  bool& low_flux_is_high;
  bool& low_flux_is_accepted;

  void convert_bdf_to_intensive() noexcept;
  Status from_accepted_rate() noexcept;
  Status from_local_donor() noexcept;
  Status limit() noexcept;
};

}  // namespace hundun::prediction
