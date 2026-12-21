// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_predict_detail.hpp"

namespace hundun {

using namespace prediction;

namespace {

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
std::atomic<bool> g_low_bdf_source_base_failure_once{false};
#endif

}  // namespace

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
namespace detail {

void arm_low_bdf_source_base_failure_once_for_test() noexcept {
  g_low_bdf_source_base_failure_once.store(true, std::memory_order_relaxed);
}

void clear_low_bdf_source_base_failure_for_test() noexcept {
  g_low_bdf_source_base_failure_once.store(false, std::memory_order_relaxed);
}

}  // namespace detail
#endif

Status ThermophysicalPredictorPlan::predict(
    MPI_Comm communicator, Status prerequisite,
    const ThermophysicalPredictorInput& input_data,
    ThermophysicalPredictorOutput output,
    const ThermophysicalPredictorSlowPath& slow_path,
    ThermophysicalPredictorDiagnostics& diagnostics,
    ThermophysicalPredictorCertificate& certificate) const noexcept {
  ThermophysicalPredictorInput input = input_data;
  if (slow_path.immersed_interface != nullptr) {
    const auto activity = slow_path.immersed_interface->cell_activity();
    if (slow_path.immersed_interface->fingerprint() == 0U ||
        (input.cell_activity.size != 0U &&
         (input.cell_activity.data != activity.data || input.cell_activity.size != activity.size)))
      prerequisite = {StatusCode::invalid_plan, kPredictorPlan};
    input.cell_activity = activity;
  }
  int rank = -1;
  int size = 0;
  std::uint32_t blocking_collectives = 0U;
  if (communicator == MPI_COMM_NULL ||
      MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS ||
      MPI_Comm_size(communicator, &size) != MPI_SUCCESS || size <= 0) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }

  ThermophysicalPredictorFailure failure;
  LinearSolveResult enthalpy_endpoint_result;
  double enthalpy_endpoint_alpha = 1.0;
  double bdf_endpoint_alpha = 1.0;
  double source_endpoint_alpha = 1.0;
  std::uint8_t enthalpy_solve_calls = 0U;
  const bool second_order = input.bdf.order == 2U;
  Status local = prerequisite;
  const auto reject_plan = [&]() noexcept {
    if (local) local = {StatusCode::invalid_plan, kPredictorPlan};
  };
  const std::size_t species_count = species_.size();
  const std::size_t passive_count = passive_scalars_.size();
  if (input.passive_intervals.size != 0U &&
      (input.passive_intervals.size != passive_count ||
       input.passive_intervals.data == nullptr)) reject_plan();
  if (local)
    for (std::size_t i=0U; i<input.passive_intervals.size; ++i)
      if (!std::isfinite(input.passive_intervals.data[i].lower) ||
          !std::isfinite(input.passive_intervals.data[i].upper) ||
          input.passive_intervals.data[i].lower > input.passive_intervals.data[i].upper)
        reject_plan();
  if (boundary_ == nullptr || species_enthalpy_minimum_.size() != species_count ||
      species_enthalpy_maximum_.size() != species_count ||
      !std::isfinite(dependent_enthalpy_minimum_) ||
      !std::isfinite(dependent_enthalpy_maximum_) ||
      input.species_accepted.size != species_count ||
      input.species_previous.size != species_count ||
      input.passive_scalars_accepted.size != passive_count ||
      input.passive_scalars_previous.size != passive_count ||
      input.species_ghosts.size != species_count ||
      input.passive_scalar_ghosts.size != passive_count ||
      (species_count != 0U &&
       (input.species_accepted.data == nullptr ||
        input.species_previous.data == nullptr ||
        input.species_ghosts.data == nullptr)) ||
      (passive_count != 0U &&
       (input.passive_scalars_accepted.data == nullptr ||
        input.passive_scalars_previous.data == nullptr ||
        input.passive_scalar_ghosts.data == nullptr))) {
    reject_plan();
  }
  std::uintptr_t exchange_plan = 0U;
  if (local) {
    const ThermophysicalGhostHistory authority = input.enthalpy_ghosts;
    if (!ghost_authority_matches(authority.accepted,
                                 input.enthalpy_accepted, input.geometry,
                                 input.boundary, enthalpy_reach_) ||
        (second_order
             ? (!ghost_authority_matches(authority.previous,
                                         input.enthalpy_previous,
                                         input.geometry, input.boundary,
                                         enthalpy_reach_) ||
                authority.previous.exchange_plan !=
                    authority.accepted.exchange_plan)
             : false)) {
      reject_plan();
    } else {
      exchange_plan = authority.accepted.exchange_plan;
    }
  }
  for (std::size_t index = 0U; index < species_count && local; ++index) {
    const ThermophysicalGhostHistory authority =
        input.species_ghosts.data[index];
    if (!ghost_authority_matches(authority.accepted,
                                 input.species_accepted.data[index],
                                 input.geometry, input.boundary,
                                 species_reach_) ||
        authority.accepted.exchange_plan != exchange_plan ||
        (second_order
             ? (!ghost_authority_matches(
                    authority.previous, input.species_previous.data[index],
                    input.geometry, input.boundary, species_reach_) ||
                authority.previous.exchange_plan != exchange_plan)
             : false)) {
      reject_plan();
    }
  }
  for (std::size_t index = 0U; index < passive_count && local; ++index) {
    const ThermophysicalGhostHistory authority =
        input.passive_scalar_ghosts.data[index];
    if (!ghost_authority_matches(authority.accepted,
                                 input.passive_scalars_accepted.data[index],
                                 input.geometry, input.boundary,
                                 passive_scalar_reach_) ||
        authority.accepted.exchange_plan != exchange_plan ||
        (second_order
             ? (!ghost_authority_matches(
                    authority.previous,
                    input.passive_scalars_previous.data[index],
                    input.geometry, input.boundary,
                    passive_scalar_reach_) ||
                authority.previous.exchange_plan != exchange_plan)
             : false)) {
      reject_plan();
    }
  }

  if(local && mixture_enthalpy_!=nullptr) {
    const auto authority=input.temperature_ghosts;
    if(!ghost_authority_matches(authority.accepted,input.temperature_accepted,
        input.geometry,input.boundary,1U) ||
        authority.accepted.exchange_plan!=exchange_plan ||
        (second_order && (!ghost_authority_matches(authority.previous,input.temperature_previous,
            input.geometry,input.boundary,1U) || authority.previous.exchange_plan!=exchange_plan)))
      reject_plan();
  }

  ThermophysicalPredictorCertificate high_certificate;
  if (local && slow_path.immersed_interface != nullptr) {
    local = slow_path.immersed_interface->validate_interface_flux(
        input.mass_flux_accepted);
    if (local && second_order)
      local = slow_path.immersed_interface->validate_interface_flux(
          input.mass_flux_previous);
  }
  if (local) {
    local = predict_high_local(input, output,
                               slow_path.immersed_interface,
                               high_certificate, failure);
    if (failure.valid && failure.rank < 0) failure.rank = rank;
  }

  if (local && slow_path.immersed_interface != nullptr)
    local = slow_path.immersed_interface->zero_interface_flux(
        output.paired_mass_flux);
  const Int3 end{cells_.x, cells_.y, cells_.z};
  PredictorChecks checks{
      cells_, patch_begin_, end, kernels_, species_enthalpy_minimum_,
      species_enthalpy_maximum_, dependent_enthalpy_minimum_,
      dependent_enthalpy_maximum_, species_count, passive_count, input,
      output, failure, diagnostics, enthalpy_endpoint_result,
      enthalpy_endpoint_alpha, bdf_endpoint_alpha, source_endpoint_alpha,
      enthalpy_solve_calls, blocking_collectives, rank};
  if (local) local = checks.audit_paired_mass();

  bool locally_high_admissible = false;
  if (local) {
    locally_high_admissible = checks.tuple_admissible(
        as_const(output.density_workspace), as_const(output.enthalpy),
        output.independent_species, output.passive_scalars);
  }
  bool globally_high_admissible = false;
  Status consensus =
      collective_high_state(communicator, local, locally_high_admissible, rank,
                            size, input.post_source_transport.source_identity,
                            input.post_source_transport.time,
                            input.mixture_transport ? input.mixture_transport->linearization : 0U,
                            globally_high_admissible, failure, failure);
  if (!consensus) return checks.publish_failure(consensus);
  ++blocking_collectives;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (second_order && g_low_bdf_source_base_failure_once.exchange(
                          false, std::memory_order_relaxed)) {
    mark_failure(
        failure,
        ThermophysicalPredictorFailureReason::
            low_bdf_source_base_admissibility,
        ThermophysicalPredictorFailureField::enthalpy, UINT32_MAX,
        ThermophysicalAdmissibilityConstraint::enthalpy_lower, rank,
        patch_begin_, 1U, true, true, false);
    local = {StatusCode::numerical_failure, kPredictorNumerical};
    consensus = collective_status(communicator, local, rank, size, failure,
                                  failure);
    ++blocking_collectives;
    if (!consensus) return checks.publish_failure(consensus);
  }
#endif
  if (globally_high_admissible) {
    diagnostics = {};
    diagnostics.blocking_collectives = blocking_collectives;
    certificate = high_certificate;
    return {};
  }
  // Coupled sources are an indivisible exchange with another physical model.
  // Scaling/clipping only their gas-side endpoint would break that exchange.
  // Reject the attempt; the driver retries every model at the reduced dt.
  if (mass_source_identity_ != 0U) {
    if (!locally_high_admissible) {
      checks.capture_tuple_failure(as_const(output.density_workspace), as_const(output.enthalpy),
                            output.independent_species, output.passive_scalars,
                            ThermophysicalPredictorFailureReason::high_quantity_bdf, 0U);
      local = {StatusCode::numerical_failure, kPredictorNumerical};
    }
    consensus = collective_status(communicator, local, rank, size, failure, failure);
    ++blocking_collectives;
    return checks.publish_failure(consensus);
  }
  const int local_high_nonenthalpy =
      local && checks.tuple_nonenthalpy_admissible(
                   as_const(output.density_workspace),
                   output.independent_species, output.passive_scalars)
          ? 1
          : 0;
  int global_high_nonenthalpy = 0;
  if (MPI_Allreduce(&local_high_nonenthalpy, &global_high_nonenthalpy, 1,
                    MPI_INT, MPI_MIN, communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  ++blocking_collectives;
  double local_accepted_flux = 0.0;
  for (std::int32_t z = 0; z < end.z; ++z) {
    for (std::int32_t y = 0; y < end.y; ++y) {
      for (std::int32_t x = 0; x < end.x; ++x) {
        local_accepted_flux =
            std::max(local_accepted_flux,
                     outgoing_mass_flux(input.mass_flux_accepted,
                                        {x, y, z}));
      }
    }
  }
  double global_accepted_flux = 0.0;
  if (MPI_Allreduce(&local_accepted_flux, &global_accepted_flux, 1,
                    MPI_DOUBLE, MPI_MAX, communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPredictorPlan};
  }
  ++blocking_collectives;

  const auto valid_low_field = [&](FieldView view, FieldId field,
                                   std::uint8_t reach) noexcept {
    return view.field == field &&
           detail::valid_cell_view(as_const(view), cells_, 0U, 1U, reach);
  };
  if (!valid_low_field(output.low_order_density_workspace, density_, 0U) ||
      !valid_low_field(output.low_order_enthalpy_workspace, enthalpy_, 1U) ||
      output.low_order_independent_species.size != species_count ||
      output.low_order_passive_scalars.size != passive_count ||
      (species_count != 0U &&
       output.low_order_independent_species.data == nullptr) ||
      (passive_count != 0U && output.low_order_passive_scalars.data == nullptr)) {
    local = {StatusCode::invalid_plan, kPredictorPlan};
  }
  for (std::size_t index = 0U; index < species_count && local; ++index) {
    if (!valid_low_field(output.low_order_independent_species.data[index],
                         species_[index], 1U)) {
      local = {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  for (std::size_t index = 0U; index < passive_count && local; ++index) {
    if (!valid_low_field(output.low_order_passive_scalars.data[index],
                         passive_scalars_[index], 1U)) {
      local = {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  const auto low_aliases = [&](ConstFieldView low, ConstFieldView high) {
    return detail::field_views_overlap(low, high);
  };
  if (local &&
      (low_aliases(as_const(output.low_order_density_workspace),
                   as_const(output.density_workspace)) ||
       low_aliases(as_const(output.low_order_enthalpy_workspace),
                   as_const(output.enthalpy)))) {
    local = {StatusCode::invalid_plan, kPredictorPlan};
  }
  for (std::size_t index = 0U; index < species_count && local; ++index) {
    if (low_aliases(
            as_const(output.low_order_independent_species.data[index]),
            as_const(output.independent_species.data[index]))) {
      local = {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  for (std::size_t index = 0U; index < passive_count && local; ++index) {
    if (low_aliases(as_const(output.low_order_passive_scalars.data[index]),
                    as_const(output.passive_scalars.data[index]))) {
      local = {StatusCode::invalid_plan, kPredictorPlan};
    }
  }
  const std::size_t low_field_count = 2U + species_count + passive_count;
  const auto low_field = [&](std::size_t index) noexcept -> FieldView {
    if (index == 0U) return output.low_order_density_workspace;
    if (index == 1U) return output.low_order_enthalpy_workspace;
    index -= 2U;
    if (index < species_count)
      return output.low_order_independent_species.data[index];
    return output.low_order_passive_scalars.data[index - species_count];
  };
  for (std::size_t left = 0U; left < low_field_count && local; ++left) {
    const FieldView candidate = low_field(left);
    for (std::size_t right = left + 1U; right < low_field_count; ++right) {
      if (detail::field_views_overlap(as_const(candidate),
                                      as_const(low_field(right)))) {
        local = {StatusCode::invalid_plan, kPredictorPlan};
        break;
      }
    }
    const std::array<FieldView, 4U> primary_outputs{
        output.enthalpy, output.density_workspace,
        output.accepted_advection_workspace,
        output.previous_advection_workspace};
    for (FieldView high : primary_outputs) {
      if (detail::field_views_overlap(as_const(candidate), as_const(high))) {
        local = {StatusCode::invalid_plan, kPredictorPlan};
        break;
      }
    }
    if(mixture_enthalpy_!=nullptr &&
        (output_aliases_input(candidate,input.temperature_accepted) ||
         (second_order && output_aliases_input(candidate,input.temperature_previous))))
      local={StatusCode::invalid_plan,kPredictorPlan};
    for (std::size_t index = 0U; index < species_count && local; ++index) {
      if (detail::field_views_overlap(
              as_const(candidate),
              as_const(output.independent_species.data[index]))) {
        local = {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
    for (std::size_t index = 0U; index < passive_count && local; ++index) {
      if (detail::field_views_overlap(
              as_const(candidate), as_const(output.passive_scalars.data[index]))) {
        local = {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
    const auto aliases = [&](ConstFieldView input_view) noexcept {
      return output_aliases_input(candidate, input_view);
    };
    if (local &&
        (aliases(input.density_accepted) ||
         aliases(input.enthalpy_accepted) ||
         aliases(input.enthalpy_nonadvective_rhs.accepted) ||
         (second_order &&
          (aliases(input.density_previous) ||
           aliases(input.enthalpy_previous) ||
           aliases(input.enthalpy_nonadvective_rhs.previous))) ||
         output_aliases_flux(candidate, input.mass_flux_accepted) ||
         (second_order &&
          output_aliases_flux(candidate, input.mass_flux_previous)))) {
      local = {StatusCode::invalid_plan, kPredictorPlan};
    }
    for (std::size_t index = 0U; index < species_count && local; ++index) {
      const PredictorRateHistory rate =
          input.species_nonadvective_rhs.data[index];
      if (aliases(input.species_accepted.data[index]) ||
          aliases(rate.accepted) ||
          (second_order &&
           (aliases(input.species_previous.data[index]) ||
            aliases(rate.previous)))) {
        local = {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
    for (std::size_t index = 0U; index < passive_count && local; ++index) {
      const PredictorRateHistory rate =
          input.passive_scalar_nonadvective_rhs.data[index];
      if (aliases(input.passive_scalars_accepted.data[index]) ||
          aliases(rate.accepted) ||
          (second_order &&
           (aliases(input.passive_scalars_previous.data[index]) ||
            aliases(rate.previous)))) {
        local = {StatusCode::invalid_plan, kPredictorPlan};
      }
    }
  }
  consensus = collective_status(communicator, local, rank, size, failure,
                               failure);
  if (!consensus) return checks.publish_failure(consensus);
  ++blocking_collectives;

  const std::size_t exchange_count = 1U + species_count + passive_count;
  if (exchange_count >
      std::numeric_limits<std::uint64_t>::max()) {
    mark_failure(
        failure, ThermophysicalPredictorFailureReason::transport_pass_overflow,
        ThermophysicalPredictorFailureField::none, UINT32_MAX,
        ThermophysicalAdmissibilityConstraint::none, rank, {-1, -1, -1}, 0U,
        false, false, false);
    return checks.publish_failure(
        {StatusCode::numerical_failure, kPredictorNumerical});
  }
  const std::uint32_t substeps = 1U;
  std::uint32_t low_halo_exchanges = 0U;
  std::uint64_t low_transport_passes =
      static_cast<std::uint64_t>(exchange_count);
  ThermophysicalLowStateKind low_state =
      ThermophysicalLowStateKind::bdf_accepted_rate;
  double low_mass_flux_scale = 1.0;
  bool low_flux_is_high = false;
  bool low_flux_is_accepted = false;

  PredictorFallback fallback{
      checks, boundary_, slow_path, high_certificate, certificate,
      communicator, size, second_order, local, consensus,
      global_high_nonenthalpy, global_accepted_flux, substeps,
      low_halo_exchanges, low_transport_passes, low_state,
      low_mass_flux_scale, low_flux_is_high, low_flux_is_accepted};
  const Status endpoint = fallback.from_accepted_rate();
  if (!endpoint) return endpoint;
  consensus = collective_status(communicator, local, rank, size, failure,
                               failure);
  if (!consensus) return checks.publish_failure(consensus);
  ++blocking_collectives;

  return fallback.limit();
}

}  // namespace hundun
