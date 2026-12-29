// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::ProductFields;
using plan_detail::compile_graph;
using plan_detail::kProductAnalysis;

namespace plan_detail {

Status compile_graph(const ProductFields &fields, std::uint8_t ghosts,
                     const SchemeSpec &schemes, Int3 local_shape,
                     std::size_t local_cells,
                     RemoteDonorExchangeStats pressure_donors,
                     RemoteDonorExchangeStats candidate_pressure_donors,
                     RemoteDonorExchangeStats candidate_velocity_donors,
                     RemoteDonorExchangeStats candidate_rate_donors,
                     RemoteDonorExchangeStats gradient_donors,
                     RemoteDonorExchangeStats momentum_donors,
                     RemoteDonorExchangeStats rate_donors,
                     RemoteDonorExchangeStats force_donors,
                     RemoteDonorExchangeStats spray_donors,
                     RemoteDonorExchangeStats esf_donors,
                     ExecutionPlanGraph &graph) {
  std::size_t default_workspace = 0U;
  std::size_t momentum_workspace = 0U;
  std::size_t predictor_halo_bytes = 0U;
  std::size_t predictor_donor_halo_bytes = 0U;
  std::size_t thermo_halo_bytes = 0U;
  std::size_t turbulence_halo_bytes = 0U;
  std::size_t momentum_halo_bytes = 0U;
  std::size_t momentum_limiter_halo_bytes = 0U;
  std::size_t pressure_halo_bytes = 0U;
  std::size_t candidate_correction_halo_bytes = 0U;
  std::size_t candidate_state_full_halo_bytes = 0U;
  std::size_t candidate_state_face_halo_bytes = 0U;
  std::size_t candidate_state_halo_bytes = 0U;
  std::size_t thermal_halo_bytes = 0U;
  std::size_t candidate_finalizer_halo_bytes = 0U;
  std::size_t force_halo_bytes = 0U;
  if (!detail::product_field_bytes(local_cells, 8U, default_workspace) ||
      !detail::product_field_bytes(local_cells, 12U, momentum_workspace) ||
      !detail::product_halo_bytes(local_shape,
                                  2U + fields.scalars.size() +
                                      fields.esf_fields.size() *
                                          fields.esf_components +
                                      (fields.esf_fields.empty() ? 0U : detail::ProductEsf::transport_components),
                                  ghosts, predictor_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 1U, 1U,
                                  predictor_donor_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 1U + fields.scalars.size(),
                                  ghosts, thermo_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 6U, ghosts,
                                  turbulence_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 15U, ghosts,
                                  momentum_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 3U, 1U,
                                  momentum_limiter_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 8U, ghosts,
                                  pressure_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 1U, 1U,
                                  candidate_correction_halo_bytes) ||
      !detail::product_halo_bytes(
          local_shape, 6U + fields.pressure_energy_candidate_species.size(),
          ghosts, candidate_state_full_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 1U, 1U,
                                  candidate_state_face_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 13U, 1U,
                                  thermal_halo_bytes) ||
      !detail::product_halo_bytes(
          local_shape, 7U + fields.pressure_energy_candidate_species.size(), 1U,
          candidate_finalizer_halo_bytes) ||
      !detail::product_halo_bytes(local_shape, 15U + fields.scalars.size(),
                                  ghosts, force_halo_bytes)) {
    return {StatusCode::invalid_plan, kProductAnalysis};
  }
  if (!detail::product_checked_add(candidate_state_full_halo_bytes,
                                   candidate_state_face_halo_bytes,
                                   candidate_state_halo_bytes))
    return {StatusCode::invalid_plan, kProductAnalysis};
  if (predictor_donor_halo_bytes >
      std::numeric_limits<std::size_t>::max() - predictor_halo_bytes) {
    return {StatusCode::invalid_plan, kProductAnalysis};
  }
  const std::size_t predictor_route_halo_bytes =
      predictor_halo_bytes + predictor_donor_halo_bytes;
  if (pressure_donors.bytes_per_exchange >
          UINT64_MAX - static_cast<std::uint64_t>(pressure_halo_bytes) ||
      gradient_donors.bytes_per_exchange >
          UINT64_MAX - static_cast<std::uint64_t>(turbulence_halo_bytes) ||
      momentum_donors.bytes_per_exchange >
          UINT64_MAX - static_cast<std::uint64_t>(momentum_halo_bytes) ||
      force_donors.bytes_per_exchange >
          UINT64_MAX - static_cast<std::uint64_t>(force_halo_bytes) ||
      rate_donors.bytes_per_exchange >
          UINT64_MAX - static_cast<std::uint64_t>(force_halo_bytes) -
                           force_donors.bytes_per_exchange ||
      gradient_donors.bytes_per_exchange >
          UINT64_MAX - static_cast<std::uint64_t>(force_halo_bytes) -
                           force_donors.bytes_per_exchange -
                           rate_donors.bytes_per_exchange)
    return {StatusCode::invalid_plan, kProductAnalysis};
  constexpr std::uint64_t kCandidateEvaluationsPerCorrector =
      static_cast<std::uint64_t>(
          kPressureEnergyGlobalizationCandidateCount + 2U);
  std::uint64_t candidate_bytes_per_evaluation =
      static_cast<std::uint64_t>(candidate_correction_halo_bytes);
  const auto checked_add_u64 = [](std::uint64_t left, std::uint64_t right,
                                  std::uint64_t& out) noexcept {
    if (right > UINT64_MAX - left) return false;
    out = left + right;
    return true;
  };
  const auto checked_multiply_u64 = [](std::uint64_t left,
                                       std::uint64_t right,
                                       std::uint64_t& out) noexcept {
    if (left != 0U && right > UINT64_MAX / left) return false;
    out = left * right;
    return true;
  };
  const std::uint64_t thermal_halo_messages =
      static_cast<std::uint64_t>(thermal_halo_bytes / sizeof(double));
  const auto add_live_thermal_halo_budget =
      [&](StageResourceSpec& resources,
          std::uint64_t exchange_count) noexcept {
        std::uint64_t added_messages = 0U;
        std::uint64_t added_bytes = 0U;
        std::uint64_t total_messages = 0U;
        std::uint64_t total_bytes = 0U;
        if (!checked_multiply_u64(thermal_halo_messages, exchange_count,
                                  added_messages) ||
            !checked_multiply_u64(
                static_cast<std::uint64_t>(thermal_halo_bytes),
                exchange_count, added_bytes) ||
            !checked_add_u64(resources.merged_halo_messages, added_messages,
                             total_messages) ||
            !checked_add_u64(resources.merged_halo_bytes, added_bytes,
                             total_bytes))
          return false;
        resources.merged_halo_messages = total_messages;
        resources.merged_halo_bytes = total_bytes;
        return true;
      };
  // ResourceContract is deliberately an upper bound.  Reserve all four
  // independent candidate halo routes for every evaluation, even though the
  // finalizer route is inactive for a closed-periodic case.  A transport
  // chunk contains at least one double, so the total payload-double count is
  // also a conservative message cap independent of MPI chunking policy.
  std::uint64_t candidate_messages_per_evaluation = 0U;
  std::uint64_t candidate_halo_bytes = 0U;
  std::uint64_t candidate_halo_messages = 0U;
  if (!checked_add_u64(
          candidate_messages_per_evaluation,
          static_cast<std::uint64_t>(candidate_correction_halo_bytes /
                                     sizeof(double)),
          candidate_messages_per_evaluation) ||
      !checked_add_u64(
          candidate_messages_per_evaluation,
          static_cast<std::uint64_t>(candidate_state_halo_bytes /
                                     sizeof(double)),
          candidate_messages_per_evaluation) ||
      !checked_add_u64(
          candidate_messages_per_evaluation,
          thermal_halo_messages,
          candidate_messages_per_evaluation) ||
      !checked_add_u64(
          candidate_messages_per_evaluation,
          static_cast<std::uint64_t>(candidate_finalizer_halo_bytes /
                                     sizeof(double)),
          candidate_messages_per_evaluation) ||
      !checked_add_u64(candidate_bytes_per_evaluation,
                       static_cast<std::uint64_t>(candidate_state_halo_bytes),
                       candidate_bytes_per_evaluation) ||
      !checked_add_u64(candidate_bytes_per_evaluation,
                       static_cast<std::uint64_t>(thermal_halo_bytes),
                       candidate_bytes_per_evaluation) ||
      !checked_add_u64(
          candidate_bytes_per_evaluation,
          static_cast<std::uint64_t>(candidate_finalizer_halo_bytes),
          candidate_bytes_per_evaluation) ||
      !checked_add_u64(candidate_bytes_per_evaluation,
                       candidate_pressure_donors.bytes_per_exchange,
                       candidate_bytes_per_evaluation) ||
      !checked_add_u64(candidate_bytes_per_evaluation,
                       candidate_velocity_donors.bytes_per_exchange,
                       candidate_bytes_per_evaluation) ||
      !checked_add_u64(candidate_bytes_per_evaluation,
                       candidate_rate_donors.bytes_per_exchange,
                       candidate_bytes_per_evaluation) ||
      !checked_add_u64(candidate_messages_per_evaluation,
                       candidate_pressure_donors.peer_messages,
                       candidate_messages_per_evaluation) ||
      !checked_add_u64(candidate_messages_per_evaluation,
                       candidate_velocity_donors.peer_messages,
                       candidate_messages_per_evaluation) ||
      !checked_add_u64(candidate_messages_per_evaluation,
                       candidate_rate_donors.peer_messages,
                       candidate_messages_per_evaluation) ||
      !checked_multiply_u64(candidate_bytes_per_evaluation,
                            kCandidateEvaluationsPerCorrector,
                            candidate_halo_bytes) ||
      !checked_multiply_u64(candidate_messages_per_evaluation,
                            kCandidateEvaluationsPerCorrector,
                            candidate_halo_messages))
    return {StatusCode::invalid_plan, kProductAnalysis};
  const FieldAccessSpec trial_rho{fields.rho, StateVisibility::trial};
  const FieldAccessSpec trial_u{fields.velocity, StateVisibility::trial};
  const FieldAccessSpec trial_pi{fields.pressure, StateVisibility::trial};
  const FieldAccessSpec trial_h{fields.enthalpy, StateVisibility::trial};
  const FieldAccessSpec trial_t{fields.temperature, StateVisibility::trial};
  const FieldAccessSpec accepted_rho{fields.rho, StateVisibility::accepted};
  const FieldAccessSpec accepted_u{fields.velocity, StateVisibility::accepted};
  const FieldAccessSpec accepted_h{fields.enthalpy,
                                   StateVisibility::accepted};
  const FieldAccessSpec accepted_t{fields.temperature,StateVisibility::accepted};
  const FieldAccessSpec accepted_h_rate{
      fields.enthalpy_nonadvective_rate, StateVisibility::accepted};
  const FieldAccessSpec trial_h_rate{fields.enthalpy_nonadvective_rate,
                                     StateVisibility::trial};
  const FieldAccessSpec trial_mu{fields.molecular_viscosity,
                                 StateVisibility::workspace};
  const FieldAccessSpec trial_mu_eff{fields.effective_viscosity,
                                     StateVisibility::workspace};
  const FieldAccessSpec trial_grad{fields.velocity_gradient,
                                   StateVisibility::workspace};
  const FieldAccessSpec work_lambda{fields.thermal_conductivity,
                                    StateVisibility::workspace};
  const FieldAccessSpec work_cp{fields.heat_capacity,
                                StateVisibility::workspace};
  const FieldAccessSpec work_drho_dp{fields.compressibility,
                                     StateVisibility::workspace};
  const FieldAccessSpec work_drho_dh{fields.enthalpy_compressibility,
                                     StateVisibility::workspace};
  const FieldAccessSpec work_lambda_cp{fields.enthalpy_diffusivity,
                                       StateVisibility::workspace};
  const FieldAccessSpec work_predictor_rho{fields.predictor_density,
                                           StateVisibility::workspace};
  const FieldAccessSpec work_predictor_n{
      fields.predictor_accepted_advection, StateVisibility::workspace};
  const FieldAccessSpec work_predictor_nm1{
      fields.predictor_previous_advection, StateVisibility::workspace};
  const FieldAccessSpec work_predictor_low{
      fields.predictor_low_bundle, StateVisibility::workspace};
  const FieldAccessSpec work_scalar_diffusivity{
      fields.scalar_diffusivity, StateVisibility::workspace};
  const FieldAccessSpec work_r_au{fields.r_au, StateVisibility::workspace};
  const FieldAccessSpec work_h_by_a{fields.h_by_a,
                                    StateVisibility::workspace};
  const FieldAccessSpec work_pressure_gradient{
      fields.pressure_gradient, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_correction{
      fields.pressure_correction, StateVisibility::workspace};
  const FieldAccessSpec work_momentum_diagonal{
      fields.momentum_diagonal, StateVisibility::workspace};
  const FieldAccessSpec work_momentum_rhs{fields.momentum_rhs,
                                          StateVisibility::workspace};
  const FieldAccessSpec work_momentum_residual{
      fields.momentum_residual, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_diagonal{
      fields.pressure_diagonal, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_rhs{fields.pressure_rhs,
                                          StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_c_h{
      fields.pressure_energy_c_h, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_c_h_row_scale{
      fields.pressure_energy_c_h_row_scale, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_e_p{
      fields.pressure_energy_e_p, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_e_h{
      fields.pressure_energy_e_h, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_r_c{
      fields.pressure_energy_continuity_residual,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_r_e{
      fields.pressure_energy_energy_residual, StateVisibility::workspace};
  const FieldAccessSpec work_enthalpy_correction{
      fields.enthalpy_correction, StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_delta_temperature{
      fields.pressure_energy_delta_temperature,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_pi{
      fields.pressure_energy_candidate_pressure,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_delta_pi{
      fields.pressure_energy_candidate_pressure_correction,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_h{
      fields.pressure_energy_candidate_enthalpy,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_rho{
      fields.pressure_energy_candidate_density,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_t{
      fields.pressure_energy_candidate_temperature,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_u{
      fields.pressure_energy_candidate_velocity,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_mu{
      fields.pressure_energy_candidate_molecular_viscosity,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_mu_eff{
      fields.pressure_energy_candidate_effective_viscosity,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_grad_u{
      fields.pressure_energy_candidate_velocity_gradient,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_drho_dp{
      fields.pressure_energy_candidate_compressibility,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_drho_dh{
      fields.pressure_energy_candidate_enthalpy_compressibility,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_lambda{
      fields.pressure_energy_candidate_thermal_conductivity,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_cp{
      fields.pressure_energy_candidate_heat_capacity,
      StateVisibility::workspace};
  const FieldAccessSpec work_pressure_energy_candidate_lambda_cp{
      fields.pressure_energy_candidate_enthalpy_diffusivity,
      StateVisibility::workspace};
  const FieldAccessSpec work_schur_continuity_response{
      fields.schur_continuity_response, StateVisibility::workspace};
  const FieldAccessSpec work_schur_eliminated_enthalpy{
      fields.schur_eliminated_enthalpy, StateVisibility::workspace};
  const FieldAccessSpec work_schur_energy_response{
      fields.schur_energy_response, StateVisibility::workspace};
  std::vector<GraphFieldSpec> declarations{
      {trial_rho, ghosts, false}, {trial_u, ghosts, true},
      {trial_pi, ghosts, true},  {trial_h, ghosts, false},
      {trial_t, ghosts, false},   {accepted_rho, 0U, true},
      {accepted_u, 0U, true},     {accepted_h, ghosts, true},
      {accepted_t, ghosts, true},
      {accepted_h_rate, 0U, true},
      {trial_h_rate, 0U, false},
      {trial_mu, 1U, false},
      {trial_mu_eff, ghosts, false},
      {trial_grad, ghosts, false},
      {work_lambda, 1U, false},
      {work_cp, 0U, false},
      {work_drho_dp, 0U, false},
      {work_drho_dh, 0U, false},
      {work_lambda_cp, 1U, false},
      {work_predictor_rho, 0U, false},
      {work_predictor_n, 0U, false},
      {work_predictor_nm1, 1U, false},
      {work_predictor_low, ghosts, false},
      {work_scalar_diffusivity, 1U, false},
      {work_r_au, 1U, true},
      {work_h_by_a, ghosts, true},
      {work_pressure_gradient, 1U, true},
      {work_pressure_correction, ghosts, true},
      {work_momentum_diagonal, 0U, false},
      {work_momentum_rhs, 0U, false},
      {work_momentum_residual, 0U, false},
      {work_pressure_diagonal, 0U, false},
      {work_pressure_rhs, 0U, false},
      {work_pressure_energy_c_h, 0U, false},
      {work_pressure_energy_c_h_row_scale, 0U, false},
      {work_pressure_energy_e_p, 0U, true},
      {work_pressure_energy_e_h, 0U, true},
      {work_pressure_energy_r_c, 0U, false},
      {work_pressure_energy_r_e, 0U, false},
      {work_enthalpy_correction, 0U, false},
      {work_pressure_energy_delta_temperature, 1U, false},
      {work_pressure_energy_candidate_pi, ghosts, false},
      {work_pressure_energy_candidate_delta_pi, ghosts, false},
      {work_pressure_energy_candidate_h, ghosts, false},
      {work_pressure_energy_candidate_rho, ghosts, false},
      {work_pressure_energy_candidate_t, ghosts, false},
      {work_pressure_energy_candidate_u, ghosts, false},
      {work_pressure_energy_candidate_mu, ghosts, false},
      {work_pressure_energy_candidate_mu_eff, ghosts, false},
      {work_pressure_energy_candidate_grad_u, ghosts, false},
      {work_pressure_energy_candidate_drho_dp, ghosts, false},
      {work_pressure_energy_candidate_drho_dh, ghosts, false},
      {work_pressure_energy_candidate_lambda, ghosts, false},
      {work_pressure_energy_candidate_cp, ghosts, false},
      {work_pressure_energy_candidate_lambda_cp, ghosts, false},
      {work_schur_continuity_response, 0U, false},
      {work_schur_eliminated_enthalpy, 2U, false},
      {work_schur_energy_response, 0U, false},
      {{fields.velocity, StateVisibility::committed_snapshot}, 0U, true},
      {{fields.pressure, StateVisibility::committed_snapshot}, 0U, true},
      {{fields.enthalpy, StateVisibility::committed_snapshot}, 0U, true}};
  for (FieldId scalar : fields.scalars) {
    declarations.push_back(
        {{scalar, StateVisibility::trial}, ghosts, false});
    declarations.push_back(
        {{scalar, StateVisibility::accepted}, ghosts, true});
    declarations.push_back(
        {{scalar, StateVisibility::committed_snapshot}, 0U, true});
  }
  for (FieldId scalar : fields.pressure_energy_candidate_species)
    declarations.push_back(
        {{scalar, StateVisibility::workspace}, ghosts, false});
  for (FieldId rate : fields.scalar_nonadvective_rates) {
    declarations.push_back({{rate, StateVisibility::trial}, 0U, false});
    declarations.push_back({{rate, StateVisibility::accepted}, 0U, true});
  }
  for (FieldId source : fields.reaction_sources)
    declarations.push_back({{source, StateVisibility::workspace}, 0U, false});
  if (!fields.post_esf_fields.empty()) {
    for (auto id : {fields.post_density, fields.post_enthalpy_rate})
      declarations.push_back({{id, StateVisibility::workspace}, 0, false});
    for (auto id :
         {fields.post_enthalpy, fields.post_transport, fields.post_diffusivity})
      declarations.push_back({{id, StateVisibility::workspace}, ghosts, false});
    for (auto id : fields.post_esf_fields)
      declarations.push_back({{id, StateVisibility::workspace}, ghosts, false});
    for (auto id : fields.post_scalars)
      declarations.push_back({{id, StateVisibility::workspace}, ghosts, false});
    for (auto id : fields.post_scalar_rates)
      declarations.push_back({{id, StateVisibility::workspace}, 0, false});
  }
  for (FieldId field : fields.esf_fields) {
    declarations.push_back({{field, StateVisibility::accepted}, ghosts, true});
    declarations.push_back({{field, StateVisibility::trial}, ghosts, false});
  }
  if (!fields.esf_fields.empty()) {
    declarations.push_back({{fields.esf_auxiliary, StateVisibility::accepted}, 0U, true});
    declarations.push_back({{fields.esf_auxiliary, StateVisibility::trial}, 0U, false});
    declarations.push_back(
        {{fields.esf_transport, StateVisibility::accepted}, ghosts, true});
    declarations.push_back(
        {{fields.esf_transport, StateVisibility::trial}, ghosts, false});
  }
  if (fields.coupled_mass_source) {
    declarations.push_back(
        {{fields.coupled_mass_source, StateVisibility::workspace}, 0U, false});
    declarations.push_back(
        {{fields.coupled_enthalpy_source, StateVisibility::workspace},
         0U,
         false});
  }
  if (fields.coupled_momentum_source) {
    declarations.push_back(
        {{fields.coupled_momentum_source, StateVisibility::workspace},
         0U,
         false});
    declarations.push_back(
        {{fields.pressure, StateVisibility::accepted}, ghosts, true});
  }
  for (FieldId field : fields.coupled_species_sources)
    declarations.push_back({{field, StateVisibility::workspace}, 0U, false});
  for (FieldId field : fields.coupled_total_species_sources)
    declarations.push_back({{field, StateVisibility::workspace}, 0U, false});
  const FieldAccessSpec base_lambda{fields.molecular_conductivity.value_or(0U),
                                    StateVisibility::workspace};
  if (fields.molecular_conductivity)
    declarations.push_back({base_lambda, 0U, false});
  // A refresh replaces both live coefficients. Only the immutable
  // molecular value from the thermodynamics stage is carried through.
  const auto update_heat = [&](std::vector<FieldAccessSpec>& reads,
                               std::vector<FieldAccessSpec>& writes) {
    if (!fields.molecular_conductivity) return;
    reads.insert(reads.end(), {base_lambda, work_cp, work_lambda, work_lambda_cp});
    writes.insert(writes.end(), {work_lambda, work_lambda_cp});
  };
  ExecutionGraphCompiler compiler;
  Status status = compiler.configure({declarations.data(), declarations.size()});
  if (!status) return status;
  const auto register_mutating = [&](StageId id,
                                     std::vector<FieldAccessSpec> reads,
                                     std::vector<FieldAccessSpec> writes,
                                     std::vector<FieldAccessSpec> ghost_fields,
                                     StageResourceSpec resources,
                                     bool consensus) {
    std::vector<std::uint8_t> widths(ghost_fields.size(), ghosts);
    StageSpec stage;
    stage.id = id;
    stage.reads = {reads.data(), reads.size()};
    stage.writes = {writes.data(), writes.size()};
    stage.ghosts = {ghost_fields.data(), ghost_fields.size()};
    stage.ghost_widths = {widths.data(), widths.size()};
    std::vector<FieldAccessSpec> invalidates;
    for (FieldAccessSpec write : writes) {
      if (std::find(reads.begin(), reads.end(), write) != reads.end())
        invalidates.push_back(write);
    }
    stage.invalidates = {invalidates.data(), invalidates.size()};
    stage.workspace_bytes = default_workspace;
    stage.workspace_alignment = 64U;
    stage.resources = resources;
    stage.collective_consensus = consensus;
    return compiler.register_stage(stage);
  };
  std::vector<FieldAccessSpec> predictor_reads{
      accepted_rho, accepted_h, accepted_t, accepted_h_rate};
  std::vector<FieldAccessSpec> predictor_writes{
      trial_rho, trial_h, work_predictor_rho, work_predictor_n,
      work_predictor_nm1, work_predictor_low};
  std::vector<FieldAccessSpec> predictor_ghosts{accepted_h};
  for (std::size_t index = 0U; index < fields.scalars.size(); ++index) {
    predictor_reads.push_back(
        {fields.scalars[index], StateVisibility::accepted});
    predictor_reads.push_back(
        {fields.scalar_nonadvective_rates[index], StateVisibility::accepted});
    predictor_writes.push_back(
        {fields.scalars[index], StateVisibility::trial});
    predictor_ghosts.push_back(
        {fields.scalars[index], StateVisibility::accepted});
  }
  for (FieldId field : fields.esf_fields) {
    predictor_reads.push_back({field, StateVisibility::accepted});
    predictor_writes.push_back({field, StateVisibility::trial});
    predictor_ghosts.push_back({field, StateVisibility::accepted});
  }
  if (!fields.esf_fields.empty()) {
    predictor_writes.push_back({fields.esf_auxiliary, StateVisibility::trial});
    predictor_reads.push_back(
        {fields.esf_transport, StateVisibility::accepted});
    predictor_ghosts.push_back(
        {fields.esf_transport, StateVisibility::accepted});
  }
  if (fields.coupled_mass_source) {
    predictor_writes.push_back(
        {fields.coupled_mass_source, StateVisibility::workspace});
    predictor_writes.push_back(
        {fields.coupled_enthalpy_source, StateVisibility::workspace});
    if (!fields.esf_fields.empty())
      for (FieldId source : fields.reaction_sources)
        predictor_writes.push_back({source, StateVisibility::workspace});
  }
  if (fields.coupled_momentum_source) {
    predictor_reads.push_back({fields.velocity, StateVisibility::accepted});
    predictor_reads.push_back({fields.pressure, StateVisibility::accepted});
    // U/p sampling ghosts are supplied by the separately bound complete
    // donor fringe, rather than this stage's primary face Halo packet.
    predictor_writes.push_back(
        {fields.coupled_momentum_source, StateVisibility::workspace});
    for (FieldId field : fields.coupled_species_sources)
      predictor_writes.push_back({field, StateVisibility::workspace});
    for (FieldId field : fields.coupled_total_species_sources)
      predictor_writes.push_back({field, StateVisibility::workspace});
  }
  if (!fields.post_esf_fields.empty()) {
    for (auto id :
         {fields.post_density, fields.post_enthalpy, fields.post_enthalpy_rate,
          fields.post_transport, fields.post_diffusivity})
      predictor_writes.push_back({id, StateVisibility::workspace});
    for (auto id : fields.post_esf_fields)
      predictor_writes.push_back({id, StateVisibility::workspace});
    for (auto id : fields.post_scalars)
      predictor_writes.push_back({id, StateVisibility::workspace});
    for (auto id : fields.post_scalar_rates)
      predictor_writes.push_back({id, StateVisibility::workspace});
  }
  std::uint64_t predictor_messages = 0, predictor_bytes = 0;
  if (!checked_add_u64(12U, spray_donors.peer_messages, predictor_messages) ||
      !checked_add_u64(predictor_messages, esf_donors.peer_messages,
                       predictor_messages) ||
      !checked_add_u64(predictor_route_halo_bytes,
                       spray_donors.bytes_per_exchange, predictor_bytes) ||
      !checked_add_u64(predictor_bytes, esf_donors.bytes_per_exchange,
                       predictor_bytes))
    return {StatusCode::invalid_plan, kProductAnalysis};
  predictor_ghosts.push_back(accepted_t);
  status = register_mutating(
      10U, std::move(predictor_reads), std::move(predictor_writes),
      std::move(predictor_ghosts),
      {predictor_messages, predictor_bytes, 0U, 0U, 0U, 128U, 0U}, false);
  if (status) {
    StageSpec contribution_one;
    contribution_one.id = 12U;
    status = compiler.register_stage(contribution_one);
  }
  std::vector<FieldAccessSpec> thermo_reads{trial_rho, trial_h, trial_pi,
                                            trial_u};
  std::vector<FieldAccessSpec> thermo_ghosts{trial_h};
  for (FieldId scalar : fields.scalars) {
    thermo_reads.push_back({scalar, StateVisibility::trial});
    thermo_ghosts.push_back({scalar, StateVisibility::trial});
  }
  std::vector<FieldAccessSpec> thermo_writes{
      trial_rho, trial_pi, trial_t, trial_mu, trial_mu_eff, work_lambda,
      work_cp, work_drho_dp, work_drho_dh, work_lambda_cp};
  if (fields.molecular_conductivity) thermo_writes.push_back(base_lambda);
  if (status)
    status = register_mutating(
        15U, std::move(thermo_reads), std::move(thermo_writes),
        std::move(thermo_ghosts),
        {6U, thermo_halo_bytes, 0U, 0U, 0U, 0U, 0U}, true);
  if (status) {
    StageResourceSpec turbulence_resources{
        6U + gradient_donors.peer_messages,
        turbulence_halo_bytes + gradient_donors.bytes_per_exchange,
        0U, 0U, 1U, 0U, 0U};
    if (!add_live_thermal_halo_budget(turbulence_resources, 1U))
      return {StatusCode::invalid_plan, kProductAnalysis};
    std::vector<FieldAccessSpec> reads{trial_rho, trial_u, trial_mu, trial_mu_eff,
                                       accepted_rho, accepted_u, work_h_by_a};
    std::vector<FieldAccessSpec> writes{trial_grad, trial_mu_eff, work_h_by_a};
    update_heat(reads, writes);
    status = register_mutating(
        20U, std::move(reads), std::move(writes), {trial_u, work_h_by_a},
        turbulence_resources, false);
  }
  if (status) {
    StageSpec momentum;
    std::vector<FieldAccessSpec> reads{trial_rho,    trial_u,    trial_pi,
                                       trial_mu_eff, trial_grad, work_h_by_a};
    if (!fields.coupled_species_sources.empty())
      reads.push_back(
          {fields.coupled_momentum_source, StateVisibility::workspace});
    const std::array writes{trial_u, work_momentum_diagonal,
                            work_momentum_rhs, work_momentum_residual,
                            work_h_by_a};
    const std::array invalidates{trial_u, work_h_by_a};
    const std::array ghost_fields{trial_rho, trial_u, trial_pi,
                                  trial_mu_eff, trial_grad};
    const std::array<std::uint8_t, 5U> widths{ghosts, ghosts, ghosts, ghosts,
                                              ghosts};
    momentum.id = 30U;
    momentum.reads = {reads.data(), reads.size()};
    momentum.writes = {writes.data(), writes.size()};
    momentum.invalidates = {invalidates.data(), invalidates.size()};
    momentum.ghosts = {ghost_fields.data(), ghost_fields.size()};
    momentum.ghost_widths = {widths.data(), widths.size()};
    momentum.workspace_bytes = momentum_workspace;
    std::uint64_t limiter_messages = 0U;
    std::uint64_t limiter_bytes = 0U;
    std::uint64_t momentum_messages = 0U;
    std::uint64_t momentum_bytes = 0U;
    if (!checked_multiply_u64(6U, 4U, limiter_messages) ||
        !checked_multiply_u64(
            static_cast<std::uint64_t>(momentum_limiter_halo_bytes), 4U,
            limiter_bytes) ||
        !checked_add_u64(6U, momentum_donors.peer_messages,
                         momentum_messages) ||
        !checked_add_u64(momentum_messages, limiter_messages,
                         momentum_messages) ||
        !checked_add_u64(static_cast<std::uint64_t>(momentum_halo_bytes),
                         momentum_donors.bytes_per_exchange,
                         momentum_bytes) ||
        !checked_add_u64(momentum_bytes, limiter_bytes, momentum_bytes))
      return {StatusCode::invalid_plan, kProductAnalysis};
    momentum.resources.merged_halo_messages = momentum_messages;
    momentum.resources.merged_halo_bytes = momentum_bytes;
    momentum.resources.numeric_refills = 1U;
    momentum.resources.linear_iterations = 192U;
    status = compiler.register_stage(momentum);
  }
  StageResourceSpec pressure_resources;
  if (!checked_add_u64(6U + pressure_donors.peer_messages,
                       candidate_halo_messages,
                       pressure_resources.merged_halo_messages) ||
      !checked_add_u64(
          static_cast<std::uint64_t>(pressure_halo_bytes) +
              pressure_donors.bytes_per_exchange,
          candidate_halo_bytes,
          pressure_resources.merged_halo_bytes) ||
      !add_live_thermal_halo_budget(pressure_resources, 1U))
    return {StatusCode::invalid_plan, kProductAnalysis};
  pressure_resources.numeric_refills = 3U;
  pressure_resources.linear_iterations = 400U;
  const auto register_pressure = [&](StageId id,
                                     StageResourceSpec resources) {
    std::vector<FieldAccessSpec> reads{
        trial_rho, trial_u, trial_pi, trial_h, trial_t,
        work_momentum_diagonal, work_momentum_rhs, work_r_au, work_h_by_a,
        work_pressure_gradient, work_pressure_correction, work_drho_dp,
        work_drho_dh,
        work_pressure_energy_e_p, work_pressure_energy_e_h};
    if (!fields.coupled_species_sources.empty()) {
      reads.push_back({fields.coupled_mass_source, StateVisibility::workspace});
      reads.push_back(
          {fields.coupled_enthalpy_source, StateVisibility::workspace});
      reads.push_back(
          {fields.coupled_momentum_source, StateVisibility::workspace});
    }
    std::vector<FieldAccessSpec> writes{
        trial_rho, trial_u, trial_pi, trial_h, trial_t,
        work_r_au, work_h_by_a, work_drho_dp, work_drho_dh,
        work_pressure_gradient, work_pressure_diagonal, work_pressure_rhs,
        work_pressure_correction, work_pressure_energy_c_h,
        work_pressure_energy_c_h_row_scale, work_pressure_energy_e_p,
        work_pressure_energy_e_h, work_pressure_energy_r_c,
        work_pressure_energy_r_e, work_enthalpy_correction,
        work_pressure_energy_delta_temperature,
        work_pressure_energy_candidate_pi,
        work_pressure_energy_candidate_delta_pi,
        work_pressure_energy_candidate_h,
        work_pressure_energy_candidate_rho,
        work_pressure_energy_candidate_t,
        work_pressure_energy_candidate_u,
        work_pressure_energy_candidate_mu,
        work_pressure_energy_candidate_mu_eff,
        work_pressure_energy_candidate_grad_u,
        work_pressure_energy_candidate_drho_dp,
        work_pressure_energy_candidate_drho_dh,
        work_pressure_energy_candidate_lambda,
        work_pressure_energy_candidate_cp,
        work_pressure_energy_candidate_lambda_cp,
        work_schur_continuity_response, work_schur_eliminated_enthalpy,
        work_schur_energy_response};
    for (FieldId species : fields.pressure_energy_candidate_species)
      writes.push_back({species, StateVisibility::workspace});
    if (id == 50U) {
      reads.push_back(work_pressure_diagonal);
      reads.push_back(work_pressure_rhs);
      reads.push_back(work_pressure_energy_c_h);
      reads.push_back(work_pressure_energy_c_h_row_scale);
      reads.push_back(work_pressure_energy_r_c);
      reads.push_back(work_pressure_energy_r_e);
      reads.push_back(work_enthalpy_correction);
      reads.push_back(work_pressure_energy_delta_temperature);
      reads.push_back(work_pressure_energy_candidate_pi);
      reads.push_back(work_pressure_energy_candidate_delta_pi);
      reads.push_back(work_pressure_energy_candidate_h);
      reads.push_back(work_pressure_energy_candidate_rho);
      reads.push_back(work_pressure_energy_candidate_t);
      reads.push_back(work_pressure_energy_candidate_u);
      reads.push_back(work_pressure_energy_candidate_mu);
      reads.push_back(work_pressure_energy_candidate_mu_eff);
      reads.push_back(work_pressure_energy_candidate_grad_u);
      reads.push_back(work_pressure_energy_candidate_drho_dp);
      reads.push_back(work_pressure_energy_candidate_drho_dh);
      reads.push_back(work_pressure_energy_candidate_lambda);
      reads.push_back(work_pressure_energy_candidate_cp);
      reads.push_back(work_pressure_energy_candidate_lambda_cp);
      reads.push_back(work_schur_continuity_response);
      reads.push_back(work_schur_eliminated_enthalpy);
      reads.push_back(work_schur_energy_response);
      for (FieldId species : fields.pressure_energy_candidate_species)
        reads.push_back({species, StateVisibility::workspace});
    }
    update_heat(reads, writes);
    const std::array ghost_fields{trial_rho, work_r_au, work_h_by_a,
                                  work_pressure_gradient};
    // The pressure reconstruction consumes the Cartesian convection reach,
    // not the larger IBM donor-search capacity carried by state fields.
    // Exchanging all four IBM layers here both violated the coupler's sealed
    // halo contract and paid for unused communication on every corrector.
    const std::uint8_t equation_reach =
        schemes.momentum == ConvectionScheme::central2 &&
        schemes.enthalpy == ConvectionScheme::central2 &&
        schemes.species == ConvectionScheme::central2 &&
        schemes.passive_scalar == ConvectionScheme::central2 ? 1U : 2U;
    const std::array<std::uint8_t, 4U> widths{
        1U, 1U, equation_reach, 1U};
    StageSpec stage;
    stage.id = id;
    stage.reads = {reads.data(), reads.size()};
    stage.writes = {writes.data(), writes.size()};
    stage.ghosts = {ghost_fields.data(), ghost_fields.size()};
    stage.ghost_widths = {widths.data(), widths.size()};
    std::vector<FieldAccessSpec> invalidates{
        trial_rho, trial_u, trial_pi, trial_h, trial_t, work_r_au,
        work_h_by_a, work_pressure_gradient, work_pressure_correction,
        work_drho_dp, work_drho_dh,
        work_pressure_energy_e_p, work_pressure_energy_e_h};
    if (fields.molecular_conductivity)
      invalidates.insert(invalidates.end(), {work_lambda, work_lambda_cp});
    if (id == 50U) {
      invalidates.push_back(work_pressure_diagonal);
      invalidates.push_back(work_pressure_rhs);
      invalidates.push_back(work_pressure_energy_c_h);
      invalidates.push_back(work_pressure_energy_c_h_row_scale);
      invalidates.push_back(work_pressure_energy_r_c);
      invalidates.push_back(work_pressure_energy_r_e);
      invalidates.push_back(work_enthalpy_correction);
      invalidates.push_back(work_pressure_energy_delta_temperature);
      invalidates.push_back(work_pressure_energy_candidate_pi);
      invalidates.push_back(work_pressure_energy_candidate_delta_pi);
      invalidates.push_back(work_pressure_energy_candidate_h);
      invalidates.push_back(work_pressure_energy_candidate_rho);
      invalidates.push_back(work_pressure_energy_candidate_t);
      invalidates.push_back(work_pressure_energy_candidate_u);
      invalidates.push_back(work_pressure_energy_candidate_mu);
      invalidates.push_back(work_pressure_energy_candidate_mu_eff);
      invalidates.push_back(work_pressure_energy_candidate_grad_u);
      invalidates.push_back(work_pressure_energy_candidate_drho_dp);
      invalidates.push_back(work_pressure_energy_candidate_drho_dh);
      invalidates.push_back(work_pressure_energy_candidate_lambda);
      invalidates.push_back(work_pressure_energy_candidate_cp);
      invalidates.push_back(work_pressure_energy_candidate_lambda_cp);
      invalidates.push_back(work_schur_continuity_response);
      invalidates.push_back(work_schur_eliminated_enthalpy);
      invalidates.push_back(work_schur_energy_response);
      for (FieldId species : fields.pressure_energy_candidate_species)
        invalidates.push_back({species, StateVisibility::workspace});
    }
    stage.invalidates = {invalidates.data(), invalidates.size()};
    stage.workspace_bytes = default_workspace;
    stage.workspace_alignment = 64U;
    stage.resources = resources;
    stage.collective_consensus = true;
    return compiler.register_stage(stage);
  };
  if (status) status = register_pressure(40U, pressure_resources);
  if (status) {
    StageSpec contribution_two;
    contribution_two.id = 45U;
    if (!add_live_thermal_halo_budget(contribution_two.resources, 2U))
      return {StatusCode::invalid_plan, kProductAnalysis};
    status = compiler.register_stage(contribution_two);
  }
  if (status) {
    StageResourceSpec second = pressure_resources;
    // The inherited budget covers the initial C2 solve, its complete bounded
    // candidate-globalization loop, and the terminal coupled-state refresh.
    // Every bounded refinement may repeat both the complete candidate loop
    // and one live thermal refresh.
    constexpr std::uint64_t refinement_count =
        static_cast<std::uint64_t>(kPressureEnergyRefinementCapacity);
    std::uint64_t refinement_candidate_bytes = 0U;
    std::uint64_t refinement_candidate_messages = 0U;
    std::uint64_t second_bytes = 0U;
    std::uint64_t second_messages = 0U;
    if (!checked_multiply_u64(candidate_halo_bytes, refinement_count,
                              refinement_candidate_bytes) ||
        !checked_multiply_u64(candidate_halo_messages, refinement_count,
                              refinement_candidate_messages) ||
        !checked_add_u64(second.merged_halo_bytes,
                         refinement_candidate_bytes, second_bytes) ||
        !checked_add_u64(second.merged_halo_messages,
                         refinement_candidate_messages, second_messages))
      return {StatusCode::invalid_plan, kProductAnalysis};
    second.merged_halo_bytes = second_bytes;
    second.merged_halo_messages = second_messages;
    if (!add_live_thermal_halo_budget(second, refinement_count))
      return {StatusCode::invalid_plan, kProductAnalysis};
    second.cache_publishes = 1U;
    status = register_pressure(50U, second);
  }
  if (status) {
    StageSpec force;
    std::vector<FieldAccessSpec> reads{
        trial_u, trial_pi, trial_h, trial_t, trial_grad, trial_mu,
        trial_mu_eff, work_lambda, work_predictor_n};
    std::vector<FieldAccessSpec> writes{
        trial_h_rate, work_predictor_n, work_scalar_diffusivity};
    if (fields.molecular_conductivity) {
      reads.insert(reads.end(), {base_lambda, work_cp, work_lambda_cp});
      writes.insert(writes.end(), {work_lambda, work_lambda_cp});
    }
    if (!fields.coupled_species_sources.empty()) {
      reads.push_back({fields.coupled_mass_source, StateVisibility::workspace});
      reads.push_back(
          {fields.coupled_enthalpy_source, StateVisibility::workspace});
      reads.push_back(
          {fields.coupled_momentum_source, StateVisibility::workspace});
    }
    std::vector<FieldAccessSpec> ghosts_force{
        trial_pi, trial_h, trial_t, trial_grad, trial_mu, trial_mu_eff,
        work_lambda};
    for (std::size_t index = 0U; index < fields.scalars.size(); ++index) {
      reads.push_back({fields.scalars[index], StateVisibility::trial});
      writes.push_back({fields.scalar_nonadvective_rates[index],
                        StateVisibility::trial});
      ghosts_force.push_back(
          {fields.scalars[index], StateVisibility::trial});
    }
    if (!fields.reaction_sources.empty()) reads.push_back(trial_rho);
    if (fields.esf_fields.empty()) {
      for (FieldId source : fields.reaction_sources)
        writes.push_back({source, StateVisibility::workspace});
    } else {
      for (FieldId field : fields.esf_fields) {
        reads.push_back({field, StateVisibility::trial});
        writes.push_back({field, StateVisibility::trial});
      }
      writes.push_back({fields.esf_transport, StateVisibility::trial});
    }
    std::vector<std::uint8_t> widths(ghosts_force.size(), ghosts);
    widths[4U] = 1U;
    widths[6U] = 1U;
    force.id = 60U;
    force.reads = {reads.data(), reads.size()};
    force.writes = {writes.data(), writes.size()};
    force.ghosts = {ghosts_force.data(), ghosts_force.size()};
    force.ghost_widths = {widths.data(), widths.size()};
    std::vector<FieldAccessSpec> force_invalidates{work_predictor_n};
    if (fields.molecular_conductivity)
      force_invalidates.insert(force_invalidates.end(), {work_lambda, work_lambda_cp});
    for (FieldId field : fields.esf_fields)
      force_invalidates.push_back({field, StateVisibility::trial});
    force.invalidates = {force_invalidates.data(), force_invalidates.size()};
    force.resources.merged_halo_messages =
        6U + gradient_donors.peer_messages + force_donors.peer_messages +
        rate_donors.peer_messages;
    force.resources.merged_halo_bytes =
        force_halo_bytes + gradient_donors.bytes_per_exchange +
        force_donors.bytes_per_exchange + rate_donors.bytes_per_exchange;
    if (!add_live_thermal_halo_budget(force.resources, 1U))
      return {StatusCode::invalid_plan, kProductAnalysis};
    force.resources.cache_publishes = 1U;
    force.collective_consensus = true;
    status = compiler.register_stage(force);
  }
  if (status) {
    StageSpec commit;
    commit.id = 70U;
    commit.kind = StageKind::commit;
    status = compiler.register_stage(commit);
  }
  const std::array<FieldAccessSpec, 3U> base_snapshots{{
      {fields.velocity, StateVisibility::committed_snapshot},
      {fields.pressure, StateVisibility::committed_snapshot},
      {fields.enthalpy, StateVisibility::committed_snapshot}}};
  for (std::size_t service = 0U; service < 5U && status; ++service) {
    StageSpec stage;
    stage.id = static_cast<StageId>(200U + service);
    stage.kind = StageKind::service;
    stage.reads = {base_snapshots.data(), base_snapshots.size()};
    stage.collective_consensus = true;
    status = compiler.register_stage(stage);
  }
  return status ? compiler.bind_plan(graph) : status;
}

}  // namespace plan_detail

}  // namespace hundun
