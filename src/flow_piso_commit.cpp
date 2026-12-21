// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow.hpp"
#include "ibm.hpp"

#include "data_terminal_audit.h"
#include "data_view_interval_detail.hpp"
#include "discrete_cartesian_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "flow_piso_detail.hpp"
#include "flow_mass_source_detail.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <new>
#include <utility>

#include "flow_piso_identity_detail.hpp"
#include "flow_piso_state_detail.hpp"

namespace hundun {

using piso_detail::candidate_composition_numeric_local_provenance;
using piso_detail::double_bits;
using piso_detail::empty_closed_gauge_certificate;
using piso_detail::empty_field_view;
using piso_detail::exact_eos_closure_fingerprint;
using piso_detail::finite_positive;
using piso_detail::fixed_exact_base_state_local_provenance;
using piso_detail::fixed_exact_candidate_state_local_provenance;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::mix_candidate_field_values;
using piso_detail::mix_candidate_flux_values;
using piso_detail::mix_complete_view_identity;
using piso_detail::pressure_energy_refinement_flux_numeric;
using piso_detail::pressure_energy_refinement_state_numeric;
using piso_detail::refinement_state_flux_alias_free;
using piso_detail::same_candidate_flux_identity;
using piso_detail::same_intermediate_certificate;
using piso_detail::same_piso_field_revision_identity;
using piso_detail::same_pressure_certificate;
using piso_detail::semantic_composition_rank_local_binding;
using piso_detail::valid_pressure_energy_refinement_state_views;

Status PressureVelocityCoupler::certify_fixed_momentum_stationary(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate& baseline,
    double global_normalized_continuity, double global_normalized_energy,
    ReductionEngine& reductions,
    PressureEnergyStationaryCertificate& certificate) const noexcept {
  certificate = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const Int3 cells = impl.cells;
  Status local = reductions.validate_communicator(impl.communicator);
  const bool current =
      authority.valid() && authority.issuer_ == this && baseline.valid() &&
      baseline.issuer_ == this && baseline.alpha_ == 0.0 &&
      baseline.stage_lineage_ == authority.canonical_lineage_ &&
      baseline.corrector_ == authority.corrector_ &&
      baseline.target_time_ == authority.pressure_.time &&
      baseline.baseline_state_provenance_ ==
          baseline.candidate_state_provenance_ &&
      baseline.baseline_mass_flux_provenance_ ==
          baseline.candidate_mass_flux_provenance_ && impl.current.valid() &&
      baseline.exact_lineage_ == impl.current_fixed_exact_lineage &&
      baseline.scratch_binding_ == impl.current_fixed_exact_scratch &&
      impl.current_pressure_work.valid() &&
      same_intermediate_certificate(authority.intermediate_, impl.current) &&
      same_pressure_certificate(authority.pressure_,
                                impl.current_pressure_work) &&
      authority.baseline_ == impl.fixed_candidate_baseline &&
      impl.fixed_candidate_numeric_fingerprint() ==
          impl.fixed_candidate_numeric;
  if (local &&
      (!current || !std::isfinite(global_normalized_continuity) ||
       global_normalized_continuity < 0.0 ||
       !std::isfinite(global_normalized_energy) ||
       global_normalized_energy < 0.0 ||
       !std::isfinite(impl.continuity_tolerance) ||
       !(impl.continuity_tolerance > 0.0) ||
       !std::isfinite(impl.energy_tolerance) ||
       !(impl.energy_tolerance > 0.0))) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }

  std::uint64_t contract =
      hash_mix(kFnvOffset, UINT64_C(0x73746174696f6e63));
  contract = hash_mix(contract, baseline.target_time_);
  contract = hash_mix(contract, baseline.corrector_);
  contract = hash_mix(contract, baseline.correction_direction_);
  contract = hash_mix(contract, baseline.base_state_provenance_);
  contract = hash_mix(contract, baseline.baseline_state_provenance_);
  contract = hash_mix(contract, baseline.baseline_mass_flux_provenance_);
  contract = hash_mix(contract, baseline.candidate_state_provenance_);
  contract = hash_mix(contract, baseline.candidate_mass_flux_provenance_);
  contract = hash_mix(contract, double_bits(global_normalized_continuity));
  contract = hash_mix(contract, double_bits(global_normalized_energy));
  contract = hash_mix(contract, double_bits(impl.continuity_tolerance));
  contract = hash_mix(contract, double_bits(impl.energy_tolerance));
  double local_maximum[2]{};
  if (local) {
    for (std::int32_t z = 0; z < cells.z && local; ++z) {
      for (std::int32_t y = 0; y < cells.y && local; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          const double dp = baseline.scaled_pressure_correction_view_.unchecked(
              cell, 0U);
          const double dh = baseline.enthalpy_correction_view_.unchecked(
              cell, 0U);
          local_maximum[0U] = std::max(local_maximum[0U], std::abs(dp));
          local_maximum[1U] = std::max(local_maximum[1U], std::abs(dh));
          const double base_absolute_pressure =
              impl.current_absolute_pressure_reference +
              baseline.base_pressure_view_.unchecked(cell, 0U);
          const double candidate_absolute_pressure =
              (baseline.flux_stage_.scope_ ==
                       PisoFixedMomentumStageScope::cartesian_open_boundary_ibm
                   ? impl.current_absolute_pressure_reference
                   : baseline.thermodynamic_candidate_.closed_gauge
                         .next_pressure_reference) +
              baseline.candidate_pressure_view_.unchecked(cell, 0U);
          const double absolute_pressure_scale =
              std::max({1.0, std::abs(base_absolute_pressure),
                        std::abs(candidate_absolute_pressure)});
          bool same_baseline_state =
              std::isfinite(base_absolute_pressure) &&
              std::isfinite(candidate_absolute_pressure) &&
              std::abs(candidate_absolute_pressure - base_absolute_pressure) <=
                  16.0 * std::numeric_limits<double>::epsilon() *
                      absolute_pressure_scale &&
              double_bits(baseline.thermodynamic_candidate_
                              .enthalpy.unchecked(cell, 0U)) ==
                  double_bits(baseline.base_enthalpy_view_.unchecked(cell,
                                                                      0U)) &&
              double_bits(baseline.thermodynamic_candidate_
                              .density.unchecked(cell, 0U)) ==
                  double_bits(baseline.base_density_view_.unchecked(cell,
                                                                     0U)) &&
              double_bits(baseline.thermodynamic_candidate_
                              .temperature.unchecked(cell, 0U)) ==
                  double_bits(baseline.base_temperature_view_.unchecked(
                      cell, 0U));
          for (std::uint8_t component = 0U; component < 3U; ++component)
            same_baseline_state =
                same_baseline_state &&
                double_bits(baseline.candidate_velocity_view_.unchecked(
                    cell, component)) ==
                    double_bits(baseline.base_velocity_view_.unchecked(
                        cell, component));
          if (double_bits(dp) != 0U || double_bits(dh) != 0U ||
              !same_baseline_state) {
            local = {StatusCode::invalid_plan, kPisoCoupler};
            break;
          }
        }
      }
    }
  }
  double global_maximum[2]{};
  Status status = reductions.checked_max(
      {local_maximum, 2U}, {global_maximum, 2U}, local);
  if (!status) return status;
  status = reductions.consensus_contract(contract);
  if (!status) return status;
  if (double_bits(global_maximum[0U]) != 0U ||
      double_bits(global_maximum[1U]) != 0U ||
      global_normalized_continuity > impl.continuity_tolerance ||
      global_normalized_energy > impl.energy_tolerance) {
    return {StatusCode::rejected_step, kPisoCoupler};
  }

  if (baseline.flux_stage_.scope_ ==
      PisoFixedMomentumStageScope::cartesian_periodic) {
    const std::array<ConstFaceFieldView, 3U> stationary_candidate_faces{
        baseline.candidate_flux_view_.x, baseline.candidate_flux_view_.y,
        baseline.candidate_flux_view_.z};
    const std::array<ConstFaceFieldView, 3U> stationary_base_faces{
        as_const(impl.workspace.phi_h_by_a.x),
        as_const(impl.workspace.phi_h_by_a.y),
        as_const(impl.workspace.phi_h_by_a.z)};
    for (std::size_t axis = 0U;
         axis < stationary_candidate_faces.size() && local; ++axis) {
      const ConstFaceFieldView candidate_face =
          stationary_candidate_faces[axis];
      const ConstFaceFieldView base_face = stationary_base_faces[axis];
      for (std::int32_t z = 0; z < candidate_face.extents.z && local; ++z)
        for (std::int32_t y = 0; y < candidate_face.extents.y && local; ++y)
          for (std::int32_t x = 0; x < candidate_face.extents.x; ++x)
            if (double_bits(candidate_face.unchecked({x, y, z})) !=
                double_bits(base_face.unchecked({x, y, z}))) {
              local = {StatusCode::invalid_plan, kPisoCoupler};
              break;
            }
    }
  }
  status = reductions.checked_max(
      {local_maximum, 1U}, {global_maximum, 1U}, local);
  if (!status) return status;

  const std::uint64_t local_base_state =
      fixed_exact_base_state_local_provenance(
          baseline.base_pressure_view_, baseline.base_enthalpy_view_,
          baseline.base_density_view_, baseline.base_temperature_view_,
          baseline.base_velocity_view_, cells,
          impl.current_absolute_pressure_reference);
  PlanFingerprint replay_base_state = 0U;
  status = impl.collective_candidate_provenance(
      local_base_state, UINT64_C(0x6578616362617367), replay_base_state);
  if (!status) return status;

  std::uint64_t local_direction =
      hash_mix(kFnvOffset, UINT64_C(0x7068646972656374));
  local_direction = hash_mix(local_direction, authority.pressure_.state);
  local_direction = hash_mix(local_direction, authority.pressure_.time);
  local_direction = mix_candidate_field_values(
      local_direction, baseline.raw_pressure_direction_view_, cells, 1U, 0);
  local_direction = mix_candidate_field_values(
      local_direction, baseline.raw_enthalpy_direction_view_, cells, 1U, 0);
  PlanFingerprint replay_direction = 0U;
  status = impl.collective_candidate_provenance(
      local_direction, UINT64_C(0x7068646972676c62), replay_direction);
  if (!status) return status;
  std::uint64_t local_state = fixed_exact_candidate_state_local_provenance(
      baseline.candidate_pressure_view_,
      baseline.thermodynamic_candidate_.enthalpy,
      baseline.thermodynamic_candidate_.density,
      baseline.thermodynamic_candidate_.temperature,
      baseline.candidate_velocity_view_, cells,
      baseline.thermodynamic_candidate_);
  local_state = hash_mix(local_state,
                         baseline.composition_numeric_provenance_);
  local_state = hash_mix(local_state, replay_direction);
  local_state = hash_mix(local_state, double_bits(0.0));
  PlanFingerprint replay_state = 0U;
  status = impl.collective_candidate_provenance(
      local_state, UINT64_C(0x6578616374737467), replay_state);
  if (!status) return status;
  std::uint64_t local_flux =
      hash_mix(kFnvOffset, UINT64_C(0x6578616374666c78));
  local_flux = mix_candidate_flux_values(local_flux,
                                         baseline.candidate_flux_view_);
  local_flux = hash_mix(local_flux, replay_direction);
  local_flux = hash_mix(local_flux, double_bits(0.0));
  PlanFingerprint replay_flux = 0U;
  status = impl.collective_candidate_provenance(
      local_flux, UINT64_C(0x6578616374666c67), replay_flux);
  if (!status) return status;
  local = replay_direction == baseline.correction_direction_ &&
                  replay_base_state == baseline.base_state_provenance_ &&
                  replay_state == baseline.candidate_state_provenance_ &&
                  replay_flux == baseline.candidate_mass_flux_provenance_
              ? Status{}
              : Status{StatusCode::invalid_plan, kPisoCoupler};
  status = reductions.checked_max(
      {local_maximum, 1U}, {global_maximum, 1U}, local);
  if (!status) return status;

  std::uint64_t lineage =
      hash_mix(baseline.exact_lineage_, UINT64_C(0x73746174696f6e79));
  lineage = hash_mix(lineage, double_bits(global_normalized_continuity));
  lineage = hash_mix(lineage, double_bits(global_normalized_energy));
  lineage = hash_mix(lineage, double_bits(impl.continuity_tolerance));
  lineage = hash_mix(lineage, double_bits(impl.energy_tolerance));
  PressureEnergyStationaryCertificate issued;
  issued.issuer_ = this;
  issued.exact_lineage_ = baseline.exact_lineage_;
  issued.target_time_ = baseline.target_time_;
  issued.correction_direction_ = baseline.correction_direction_;
  issued.state_provenance_ = baseline.candidate_state_provenance_;
  issued.mass_flux_provenance_ =
      baseline.candidate_mass_flux_provenance_;
  issued.maximum_pressure_correction_ = global_maximum[0U];
  issued.maximum_enthalpy_correction_ = global_maximum[1U];
  issued.normalized_continuity_ = global_normalized_continuity;
  issued.normalized_energy_ = global_normalized_energy;
  issued.continuity_limit_ = impl.continuity_tolerance;
  issued.energy_limit_ = impl.energy_tolerance;
  issued.stationary_lineage_ = lineage == 0U ? 1U : lineage;
  issued.corrector_ = baseline.corrector_;
  Status issuance = reductions.consensus(
      issued.valid() ? Status{}
                     : Status{StatusCode::invalid_plan, kPisoCoupler});
  if (!issuance) return issuance;
  certificate = issued;
  return {};
}

Status PressureVelocityCoupler::commit_fixed_momentum_exact_state_impl(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate& exact,
    const PressureEnergyGlobalizationSelectionCertificate* selection,
    const PressureEnergyStationaryCertificate* stationary,
    PisoCoupledStateView state, FaceFluxView output_flux,
    std::uint8_t corrector, ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  certificate = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  const Int3 cells = impl.cells;
  const ConstFieldView base_velocity = as_const(state.velocity);
  const ConstFieldView base_pressure = as_const(state.pressure_perturbation);
  const ConstFieldView base_enthalpy = as_const(state.enthalpy);
  const ConstFieldView base_density = as_const(state.density);
  const ConstFieldView base_temperature = as_const(state.temperature);
  const ConstFaceFluxView candidate_flux = exact.candidate_flux_view_;
  const ConstFaceFluxView output_read = as_const(output_flux);
  const PisoExactThermodynamicCandidateView& thermodynamic =
      exact.thermodynamic_candidate_;
  const PisoExactEosClosureIdentity& closure = thermodynamic.closure;
  const PressureReferenceCertificate& reference =
      impl.current_pressure_reference;
  const bool selected_publication = selection != nullptr;
  const bool stationary_publication = stationary != nullptr;
  bool composition_views_valid =
      exact.independent_species_count_ ==
          exact.independent_species_views_.size &&
      thermodynamic.independent_species.size ==
          exact.independent_species_count_ &&
      (exact.independent_species_count_ == 0U ||
       (exact.independent_species_views_.data != nullptr &&
        thermodynamic.independent_species.data != nullptr));
  for (std::size_t species = 0U;
       species < exact.independent_species_views_.size &&
       composition_views_valid;
       ++species) {
    composition_views_valid =
        detail::valid_cell_view(exact.independent_species_views_.data[species],
                                cells, 0U, 1U, 0U) &&
        detail::valid_cell_view(thermodynamic.independent_species.data[species],
                                cells, 0U, 1U, 0U) &&
        impl.independent_species_semantic_fields != nullptr &&
        thermodynamic.independent_species.data[species].field ==
            impl.independent_species_semantic_fields[species];
  }
  const PlanFingerprint composition_numeric_provenance =
      composition_views_valid
          ? candidate_composition_numeric_local_provenance(
                exact.independent_species_views_, cells)
          : PlanFingerprint{};
  const PlanFingerprint semantic_composition_numeric_provenance =
      composition_views_valid
          ? candidate_composition_numeric_local_provenance(
                thermodynamic.independent_species, cells)
          : PlanFingerprint{};
  const PlanFingerprint semantic_composition_binding =
      composition_views_valid
          ? semantic_composition_rank_local_binding(
                thermodynamic.independent_species)
          : PlanFingerprint{};
  composition_views_valid =
      composition_views_valid && composition_numeric_provenance != 0U &&
      composition_numeric_provenance ==
          semantic_composition_numeric_provenance &&
      semantic_composition_binding != 0U;
  std::uint64_t composition_binding =
      hash_mix(kFnvOffset, UINT64_C(0x636f6d7062696e64));
  if (composition_views_valid)
    for (std::size_t species = 0U;
         species < exact.independent_species_views_.size; ++species) {
      composition_binding = mix_complete_view_identity(
          composition_binding,
          exact.independent_species_views_.data[species]);
      composition_binding = mix_complete_view_identity(
          composition_binding,
          thermodynamic.independent_species.data[species]);
    }
  if (composition_binding == 0U) composition_binding = 1U;

  Status local = reductions.validate_communicator(impl.communicator);
  const bool current =
      authority.valid() && authority.issuer_ == this && exact.valid() &&
      exact.issuer_ == this && exact.stage_lineage_ == authority.canonical_lineage_ &&
      exact.corrector_ == corrector && authority.corrector_ == corrector &&
      exact.target_time_ == authority.pressure_.time && impl.current.valid() &&
      exact.exact_lineage_ == impl.current_fixed_exact_lineage &&
      exact.scratch_binding_ == impl.current_fixed_exact_scratch &&
      impl.current_pressure_work.valid() &&
      same_intermediate_certificate(authority.intermediate_, impl.current) &&
      same_pressure_certificate(authority.pressure_,
                                impl.current_pressure_work) &&
      authority.baseline_ == impl.fixed_candidate_baseline &&
      impl.fixed_candidate_cartesian &&
      impl.fixed_candidate_numeric_fingerprint() ==
          impl.fixed_candidate_numeric;
  const bool selected =
      selected_publication && !stationary_publication && selection->valid() &&
      exact.alpha_ > 0.0 && selection->alpha == exact.alpha_ &&
      selection->corrector == corrector &&
      selection->target_time == exact.target_time_ &&
      selection->correction_direction == exact.correction_direction_ &&
      selection->baseline_state_provenance ==
          exact.baseline_state_provenance_ &&
      selection->baseline_mass_flux_provenance ==
          exact.baseline_mass_flux_provenance_ &&
      selection->candidate_state_provenance ==
          exact.candidate_state_provenance_ &&
      selection->candidate_mass_flux_provenance ==
          exact.candidate_mass_flux_provenance_;
  const bool stationary_selected =
      stationary_publication && !selected_publication && stationary->valid() &&
      stationary->issuer_ == this && exact.alpha_ == 0.0 &&
      stationary->exact_lineage_ == exact.exact_lineage_ &&
      stationary->corrector_ == corrector &&
      stationary->target_time_ == exact.target_time_ &&
      stationary->correction_direction_ == exact.correction_direction_ &&
      stationary->state_provenance_ == exact.candidate_state_provenance_ &&
      stationary->mass_flux_provenance_ ==
          exact.candidate_mass_flux_provenance_ &&
      exact.baseline_state_provenance_ ==
          exact.candidate_state_provenance_ &&
      exact.baseline_mass_flux_provenance_ ==
          exact.candidate_mass_flux_provenance_;
  const bool matching_base =
      same_piso_field_revision_identity(exact.base_velocity_, base_velocity) &&
      same_piso_field_revision_identity(exact.base_pressure_, base_pressure) &&
      same_piso_field_revision_identity(exact.base_enthalpy_, base_enthalpy) &&
      same_piso_field_revision_identity(exact.base_density_, base_density) &&
      same_piso_field_revision_identity(exact.base_temperature_,
                                        base_temperature);
  const bool matching_composition =
      composition_views_valid && composition_numeric_provenance != 0U &&
      composition_numeric_provenance ==
          exact.composition_numeric_provenance_ &&
      composition_binding == exact.composition_binding_ &&
      (!exact.final_boundary_flux_.valid() ||
       (exact.final_boundary_flux_.composition_numeric_provenance_ ==
            composition_numeric_provenance &&
        exact.final_boundary_flux_.independent_species_count_ ==
            exact.independent_species_count_));
  const bool valid_output =
      detail::valid_flux_view(output_read, cells, output_flux.revision) &&
      !output_flux.certificate.valid();
  if (local &&
      (!current || (!selected && !stationary_selected) || !matching_base ||
       !matching_composition ||
       !valid_output || corrector < 1U || corrector > 2U)) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }

  const PisoFixedMomentumPressureStageCertificate& pressure_stage =
      exact.pressure_stage_;
  const PisoFixedMomentumVelocityStageCertificate& velocity_stage =
      exact.velocity_stage_;
  const PisoFixedMomentumFluxStageCertificate& flux_stage = exact.flux_stage_;
  std::uint64_t direction_numeric =
      hash_mix(kFnvOffset, UINT64_C(0x76303466726f7a64));
  if (local)
    direction_numeric = mix_candidate_field_values(
        direction_numeric, exact.raw_pressure_direction_view_, cells, 1U, 0);
  std::uint64_t pressure_replay = hash_mix(
      authority.canonical_lineage_, UINT64_C(0x7363616c65646470));
  pressure_replay = hash_mix(pressure_replay, double_bits(exact.alpha_));
  pressure_replay = hash_mix(pressure_replay, direction_numeric);
  if (local)
    pressure_replay = mix_candidate_field_values(
        pressure_replay, exact.scaled_pressure_correction_view_, cells, 1U,
        0);
  std::uint64_t velocity_replay = hash_mix(
      pressure_stage.canonical_lineage_, UINT64_C(0x76656c6f63697479));
  if (authority.scope_ ==
          PisoFixedMomentumStageScope::cartesian_open_boundary_ibm ||
      impl.immersed_interface != nullptr) {
    velocity_replay = hash_mix(
        velocity_replay,
        impl.candidate_pressure_correction_donor_fingerprint);
    velocity_replay = hash_mix(
        velocity_replay, impl.candidate_pressure_correction_donor_stage);
    velocity_replay = hash_mix(
        velocity_replay, impl.candidate_pressure_correction_donor_reach);
    velocity_replay = hash_mix(
        velocity_replay, impl.immersed_interface == nullptr
                             ? PlanFingerprint{0U}
                             : impl.immersed_interface->fingerprint());
    velocity_replay = hash_mix(
        velocity_replay, impl.continuity_activity.collective_fingerprint);
  }
  if (local) {
    velocity_replay = mix_candidate_field_values(
        velocity_replay, exact.scaled_pressure_correction_view_, cells, 1U,
        1);
    velocity_replay = mix_candidate_field_values(
        velocity_replay, exact.candidate_velocity_view_, cells, 3U, 0);
  }
  std::uint64_t flux_replay = hash_mix(
      velocity_stage.canonical_lineage_, UINT64_C(0x6d617373666c7578));
  if (local) {
    flux_replay = mix_candidate_field_values(
        flux_replay, thermodynamic.density, cells, 1U, 1);
    if (authority.scope_ ==
        PisoFixedMomentumStageScope::cartesian_open_boundary_ibm) {
      flux_replay = hash_mix(
          flux_replay, flux_stage.nonphysical_flux_provenance_);
      flux_replay = hash_mix(
          flux_replay,
          flux_stage.pressure_outlet_provisional_provenance_);
      flux_replay = hash_mix(
          flux_replay, flux_stage.ibm_interface_provenance_);
    } else {
      flux_replay = mix_candidate_flux_values(flux_replay, candidate_flux);
    }
  }
  const std::array<HaloFieldSpec, 1U> candidate_halo_contract{{
      {velocity_stage.scaled_pressure_correction_view_.field, 1U, 1U}}};
  const HaloEngine* const candidate_halo = velocity_stage.correction_halo_;
  const bool matching_halo_authority =
      candidate_halo != nullptr && candidate_halo->ready() &&
      candidate_halo->instance_identity() == velocity_stage.halo_instance_ &&
      candidate_halo->ghost_revision(
          velocity_stage.scaled_pressure_correction_view_.field) ==
          velocity_stage.halo_ghost_revision_ &&
      velocity_stage.halo_ghost_revision_ ==
          velocity_stage.scaled_pressure_correction_view_.revision &&
      static_cast<bool>(candidate_halo->validate_contract(
          impl.communicator, impl.patch,
          {candidate_halo_contract.data(), candidate_halo_contract.size()},
          impl.boundary->halo_topology()));
  if (local &&
      (!matching_halo_authority ||
       (pressure_replay == 0U ? PlanFingerprint{1U} : pressure_replay) !=
           pressure_stage.canonical_lineage_ ||
       (velocity_replay == 0U ? PlanFingerprint{1U} : velocity_replay) !=
           velocity_stage.canonical_lineage_ ||
       (flux_replay == 0U ? PlanFingerprint{1U} : flux_replay) !=
           flux_stage.canonical_lineage_)) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }

  const PressureEnergyCellActivity gauge_activity{
      impl.continuity_activity.cells,
      impl.continuity_activity.local_fingerprint,
      impl.continuity_activity.collective_fingerprint};
  const ClosedGaugeCorrectionPrepareInput gauge_input{
      reference,
      impl.current_absolute_pressure_reference,
      corrector,
      authority.pressure_.time,
      authority.pressure_.geometry,
      authority.pressure_.state,
      closure.closure,
      base_pressure,
      exact.scaled_pressure_correction_view_,
      thermodynamic.pressure_compressibility,
      gauge_activity};
  const bool closed =
      impl.pressure_reference_kind == PressureReferenceKind::closed_mass;
  const bool matching_gauge =
      closed ? impl.pressure_reference != nullptr &&
                   impl.pressure_reference->matches_closed_gauge_correction(
                       gauge_input, thermodynamic.closed_gauge)
             : empty_closed_gauge_certificate(
                   thermodynamic.closed_gauge);
  if (local && !matching_gauge)
    local = {StatusCode::invalid_plan, kPisoCoupler};

  const double gauge_shift =
      closed ? thermodynamic.closed_gauge.shift : 0.0;
  const double next_pressure_reference =
      closed ? thermodynamic.closed_gauge.next_pressure_reference
             : impl.current_absolute_pressure_reference;
  for (std::int32_t z = 0; z < cells.z && local; ++z) {
    for (std::int32_t y = 0; y < cells.y && local; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double dp =
            exact.scaled_pressure_correction_view_.unchecked(cell, 0U);
        const double raw_dh =
            exact.raw_enthalpy_direction_view_.unchecked(cell, 0U);
        const double dh = exact.enthalpy_correction_view_.unchecked(cell, 0U);
        const double expected_dh =
            exact.alpha_ == 0.0 ? 0.0 : exact.alpha_ * raw_dh;
        const double expected_pressure =
            (base_pressure.unchecked(cell, 0U) + dp) - gauge_shift;
        const double candidate_pressure =
            exact.candidate_pressure_view_.unchecked(cell, 0U);
        const double expected_enthalpy =
            base_enthalpy.unchecked(cell, 0U) + dh;
        const double candidate_enthalpy =
            thermodynamic.enthalpy.unchecked(cell, 0U);
        const double pressure_scale =
            std::max({1.0, std::abs(expected_pressure),
                      std::abs(candidate_pressure)});
        const double enthalpy_scale =
            std::max({1.0, std::abs(expected_enthalpy),
                      std::abs(candidate_enthalpy)});
        const double dh_scale =
            std::max({1.0, std::abs(expected_dh), std::abs(dh)});
        bool finite_velocity = true;
        for (std::uint8_t component = 0U; component < 3U; ++component)
          finite_velocity = finite_velocity && std::isfinite(
              exact.candidate_velocity_view_.unchecked(cell, component));
        if (!std::isfinite(raw_dh) || !std::isfinite(dh) ||
            !std::isfinite(expected_dh) ||
            std::abs(dh - expected_dh) >
                16.0 * std::numeric_limits<double>::epsilon() * dh_scale ||
            !std::isfinite(candidate_pressure) ||
            std::abs(candidate_pressure - expected_pressure) >
                16.0 * std::numeric_limits<double>::epsilon() *
                    pressure_scale ||
            !finite_positive(next_pressure_reference + candidate_pressure) ||
            !std::isfinite(candidate_enthalpy) ||
            std::abs(candidate_enthalpy - expected_enthalpy) >
                16.0 * std::numeric_limits<double>::epsilon() *
                    enthalpy_scale ||
            !finite_positive(thermodynamic.density.unchecked(cell, 0U)) ||
            !finite_positive(thermodynamic.temperature.unchecked(cell, 0U)) ||
            !finite_velocity) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          break;
        }
      }
    }
  }

  const std::array<ConstFaceFieldView, 3U> candidate_faces{
      candidate_flux.x, candidate_flux.y, candidate_flux.z};
  const std::array<ConstFaceFieldView, 3U> output_faces{
      output_read.x, output_read.y, output_read.z};
  const bool same_flux =
      same_candidate_flux_identity(candidate_flux, output_read);
  bool aliases = false;
  for (std::size_t axis = 0U; local && axis < output_faces.size(); ++axis) {
    for (std::size_t other = axis + 1U; other < output_faces.size(); ++other)
      aliases = aliases || detail::face_views_overlap(output_faces[axis],
                                                      output_faces[other]);
    if (!same_flux)
      for (ConstFaceFieldView candidate_face : candidate_faces)
        aliases = aliases || detail::face_views_overlap(output_faces[axis],
                                                        candidate_face);
    for (ConstFieldView field :
         {base_velocity, base_pressure, base_enthalpy, base_density,
          base_temperature, exact.raw_pressure_direction_view_,
          exact.scaled_pressure_correction_view_,
          exact.raw_enthalpy_direction_view_,
          exact.enthalpy_correction_view_, exact.candidate_pressure_view_,
          thermodynamic.enthalpy, thermodynamic.density,
          thermodynamic.temperature, exact.candidate_velocity_view_})
      aliases = aliases || detail::cell_face_views_overlap(field,
                                                           output_faces[axis]);
    if (closed) {
      aliases = aliases || detail::cell_face_views_overlap(
                               thermodynamic.pressure_compressibility,
                               output_faces[axis]);
    }
  }
  const std::array<ConstFieldView, 14U> commit_cells{
      base_velocity,
      base_pressure,
      base_enthalpy,
      base_density,
      base_temperature,
      exact.raw_pressure_direction_view_,
      exact.scaled_pressure_correction_view_,
      exact.raw_enthalpy_direction_view_,
      exact.enthalpy_correction_view_,
      exact.candidate_pressure_view_,
      thermodynamic.enthalpy,
      thermodynamic.density,
      thermodynamic.temperature,
      exact.candidate_velocity_view_};
  if (closed) {
    for (ConstFieldView field : commit_cells) {
      aliases = aliases || detail::field_views_overlap(
                               field,
                               thermodynamic.pressure_compressibility);
    }
  }
  for (std::size_t species = 0U;
       local && species < exact.independent_species_views_.size; ++species) {
    const ConstFieldView raw = exact.independent_species_views_.data[species];
    const ConstFieldView semantic =
        thermodynamic.independent_species.data[species];
    aliases = aliases || detail::field_views_overlap(raw, semantic);
    for (ConstFieldView field : commit_cells) {
      aliases = aliases || detail::field_views_overlap(raw, field) ||
                detail::field_views_overlap(semantic, field);
    }
    if (closed) {
      aliases = aliases || detail::field_views_overlap(
                               raw,
                               thermodynamic.pressure_compressibility) ||
                detail::field_views_overlap(
                    semantic,
                    thermodynamic.pressure_compressibility);
    }
    if (!empty_field_view(thermodynamic.pressure_compressibility)) {
      aliases = aliases || detail::field_views_overlap(
                               raw,
                               thermodynamic.pressure_compressibility) ||
                detail::field_views_overlap(
                    semantic, thermodynamic.pressure_compressibility);
    }
    for (ConstFaceFieldView face : candidate_faces) {
      aliases = aliases || detail::cell_face_views_overlap(raw, face) ||
                detail::cell_face_views_overlap(semantic, face);
    }
    for (ConstFaceFieldView face : output_faces) {
      aliases = aliases || detail::cell_face_views_overlap(raw, face) ||
                detail::cell_face_views_overlap(semantic, face);
    }
    for (std::size_t prior = 0U; prior < species; ++prior) {
      const ConstFieldView prior_raw =
          exact.independent_species_views_.data[prior];
      const ConstFieldView prior_semantic =
          thermodynamic.independent_species.data[prior];
      aliases = aliases || detail::field_views_overlap(raw, prior_raw) ||
                detail::field_views_overlap(raw, prior_semantic) ||
                detail::field_views_overlap(semantic, prior_raw) ||
                detail::field_views_overlap(semantic, prior_semantic);
    }
  }
  if (!empty_field_view(thermodynamic.pressure_compressibility)) {
    for (ConstFieldView field : commit_cells)
      aliases = aliases || detail::field_views_overlap(
                               thermodynamic.pressure_compressibility, field);
    for (ConstFaceFieldView face : candidate_faces)
      aliases = aliases || detail::cell_face_views_overlap(
                               thermodynamic.pressure_compressibility, face);
    for (ConstFaceFieldView face : output_faces)
      aliases = aliases || detail::cell_face_views_overlap(
                               thermodynamic.pressure_compressibility, face);
  }
  if (local && aliases)
    local = {StatusCode::invalid_plan, kPisoCoupler};

  double local_guard = 0.0;
  double global_guard = 0.0;
  Status status = reductions.checked_max(
      {&local_guard, 1U}, {&global_guard, 1U}, local);
  if (!status) return status;

  const std::uint64_t local_base_state =
      fixed_exact_base_state_local_provenance(
          base_pressure, base_enthalpy, base_density, base_temperature,
          base_velocity, cells, impl.current_absolute_pressure_reference);
  PlanFingerprint replay_base_state = 0U;
  status = impl.collective_candidate_provenance(
      local_base_state, UINT64_C(0x6578616362617367), replay_base_state);
  if (!status) return status;

  std::uint64_t local_direction =
      hash_mix(kFnvOffset, UINT64_C(0x7068646972656374));
  local_direction = hash_mix(local_direction, authority.pressure_.state);
  local_direction = hash_mix(local_direction, authority.pressure_.time);
  local_direction = mix_candidate_field_values(
      local_direction, exact.raw_pressure_direction_view_, cells, 1U, 0);
  local_direction = mix_candidate_field_values(
      local_direction, exact.raw_enthalpy_direction_view_, cells, 1U, 0);
  PlanFingerprint replay_direction = 0U;
  status = impl.collective_candidate_provenance(
      local_direction, UINT64_C(0x7068646972676c62), replay_direction);
  if (!status) return status;
  std::uint64_t local_state = fixed_exact_candidate_state_local_provenance(
      exact.candidate_pressure_view_, thermodynamic.enthalpy,
      thermodynamic.density, thermodynamic.temperature,
      exact.candidate_velocity_view_, cells, thermodynamic);
  local_state = hash_mix(local_state, composition_numeric_provenance);
  local_state = hash_mix(local_state, replay_direction);
  local_state = hash_mix(local_state, double_bits(exact.alpha_));
  PlanFingerprint replay_state = 0U;
  status = impl.collective_candidate_provenance(
      local_state, UINT64_C(0x6578616374737467), replay_state);
  if (!status) return status;
  std::uint64_t local_flux =
      hash_mix(kFnvOffset, UINT64_C(0x6578616374666c78));
  local_flux = mix_candidate_flux_values(local_flux, candidate_flux);
  local_flux = hash_mix(local_flux, replay_direction);
  local_flux = hash_mix(local_flux, double_bits(exact.alpha_));
  PlanFingerprint replay_flux = 0U;
  status = impl.collective_candidate_provenance(
      local_flux, UINT64_C(0x6578616374666c67), replay_flux);
  if (!status) return status;
  local = replay_base_state == exact.base_state_provenance_ &&
                  replay_direction == exact.correction_direction_ &&
                  replay_state == exact.candidate_state_provenance_ &&
                  replay_flux == exact.candidate_mass_flux_provenance_
              ? Status{}
              : Status{StatusCode::invalid_plan, kPisoCoupler};
  status = reductions.checked_max(
      {&local_guard, 1U}, {&global_guard, 1U}, local);
  if (!status) return status;

  // All collective and numerical failure points precede this no-fail copy.
  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        state.pressure_perturbation.unchecked(cell, 0U) =
            exact.candidate_pressure_view_.unchecked(cell, 0U);
        state.enthalpy.unchecked(cell, 0U) =
            thermodynamic.enthalpy.unchecked(cell, 0U);
        state.density.unchecked(cell, 0U) =
            thermodynamic.density.unchecked(cell, 0U);
        state.temperature.unchecked(cell, 0U) =
            thermodynamic.temperature.unchecked(cell, 0U);
        for (std::uint8_t component = 0U; component < 3U; ++component)
          state.velocity.unchecked(cell, component) =
              exact.candidate_velocity_view_.unchecked(cell, component);
      }
    }
  }
  const std::array<FaceFieldView, 3U> output_writes{
      output_flux.x, output_flux.y, output_flux.z};
  for (std::size_t axis = 0U; axis < output_writes.size(); ++axis) {
    const FaceFieldView output = output_writes[axis];
    const ConstFaceFieldView source = candidate_faces[axis];
    for (std::int32_t z = 0; z < output.extents.z; ++z)
      for (std::int32_t y = 0; y < output.extents.y; ++y)
        for (std::int32_t x = 0; x < output.extents.x; ++x)
          output.unchecked({x, y, z}) = source.unchecked({x, y, z});
  }

  const PressureReferenceCertificate& output_reference =
      closed ? thermodynamic.closed_gauge.output_pressure_reference
             : reference;
  const PlanFingerprint closure_fingerprint =
      exact_eos_closure_fingerprint(closure);
  std::uint64_t state_hash =
      hash_mix(exact.exact_lineage_, UINT64_C(0x7075626c69736865));
  state_hash = hash_mix(
      state_hash,
      selected_publication ? selection->selection_provenance
                           : stationary->stationary_lineage_);
  state_hash = hash_mix(state_hash, output_flux.revision);
  PisoStateCorrectionCertificate committed;
  committed.plan = impl.fingerprint;
  committed.pressure_system = authority.pressure_.state;
  committed.correction = exact.scaled_pressure_correction_view_.revision;
  committed.enthalpy_correction = exact.enthalpy_correction_view_.revision;
  committed.velocity = state.velocity.revision;
  committed.pressure = state.pressure_perturbation.revision;
  committed.enthalpy = state.enthalpy.revision;
  committed.density = state.density.revision;
  committed.temperature = state.temperature.revision;
  committed.face_flux = output_flux.revision;
  committed.exact_eos_closure = closure_fingerprint;
  committed.state = state_hash == 0U ? 1U : state_hash;
  committed.corrector = corrector;
  committed.closure = PisoStateClosure::exact_eos;
  // These tokens authorize the live terminal refresh and therefore retain
  // the C2 live-storage lineage.  The open-boundary candidate scratch and its
  // complete physical closure remain independently sealed by
  // exact.final_boundary_flux_; substituting that scratch-local lineage here
  // would make a valid no-fail copy impossible to audit in the live fields.
  committed.thermophysical_boundary_semantics =
      authority.pressure_.thermophysical_boundary_semantics;
  committed.thermophysical_boundary_target =
      authority.pressure_.thermophysical_boundary_target;
  committed.thermophysical_boundary_rank_local_binding =
      authority.pressure_.thermophysical_boundary_rank_local_binding;
  committed.thermophysical_boundary_collective_lineage =
      authority.pressure_.thermophysical_boundary_collective_lineage;
  committed.thermophysical_boundary_rank_local_lineage =
      authority.pressure_.thermophysical_boundary_rank_local_lineage;
  committed.input_pressure_reference = reference;
  committed.output_pressure_reference = output_reference;
  committed.closed_gauge_collective_transaction =
      closed ? thermodynamic.closed_gauge.collective_transaction : 0U;
  committed.closed_gauge_rank_local_transaction =
      closed ? thermodynamic.closed_gauge.rank_local_transaction : 0U;
  committed.composition_numeric_provenance =
      composition_numeric_provenance;
  committed.composition_rank_local_binding =
      semantic_composition_binding;
  committed.independent_species_count = exact.independent_species_count_;
  if (corrector == 1U) {
    impl.predecessor_c1.valid = true;
    impl.predecessor_c1.alpha = exact.alpha_;
    impl.predecessor_c1.maximum_depletion = 0.0;
    impl.corrected_c1 = committed;
  }
  impl.current_pressure_work = {};
  impl.current = {};
  impl.current_pressure_reference = {};
  impl.current_absolute_pressure_reference = 0.0;
  impl.sealed = {};
  certificate = committed;
  return {};
}

Status PressureVelocityCoupler::commit_fixed_momentum_coupled_trial_state(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate& candidate,
    const PressureEnergyGlobalizationSelectionCertificate& selection,
    PisoCoupledStateView state, FaceFluxView trial_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  certificate = {};
  if (authority.corrector() != 1U)
    return {StatusCode::invalid_plan, kPisoCoupler};
  return commit_fixed_momentum_exact_state_impl(
      authority, candidate, &selection, nullptr, state, trial_flux, 1U,
      reductions, certificate);
}

Status PressureVelocityCoupler::
    commit_fixed_momentum_coupled_refinement_trial_state(
        const PisoFixedMomentumStageAuthority& authority,
        const PisoFixedMomentumExactCandidateCertificate& candidate,
        const PressureEnergyGlobalizationSelectionCertificate& selection,
        PisoCoupledStateView state, FaceFluxView trial_flux,
        std::uint8_t refinement_iteration, ReductionEngine& reductions,
        PisoStateCorrectionCertificate& correction,
        PisoPressureEnergyRefinementStateCertificate& refinement) noexcept {
  correction = {};
  refinement = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  const ConstFaceFluxView trial_flux_read = as_const(trial_flux);
  Status local = reductions.validate_communicator(impl.communicator);
  const bool predecessor_refinement_valid =
      (authority.pressure_.pressure_energy_refinement == 0U &&
       authority.pressure_
               .pressure_energy_refinement_collective_lineage == 0U &&
       authority.pressure_.pressure_energy_refinement_lineage == 0U) ||
      (authority.pressure_.pressure_energy_refinement != 0U &&
       authority.pressure_.pressure_energy_refinement <
           kPressureEnergyRefinementCapacity &&
       authority.pressure_
               .pressure_energy_refinement_collective_lineage != 0U &&
       authority.pressure_.pressure_energy_refinement_lineage != 0U);
  if (local &&
      (authority.corrector() != 2U || refinement_iteration == 0U ||
       refinement_iteration > kPressureEnergyRefinementCapacity ||
       authority.pressure_.pressure_energy_refinement + 1U !=
           refinement_iteration ||
       !predecessor_refinement_valid ||
       !valid_pressure_energy_refinement_state_views(state, impl.cells) ||
       !detail::valid_flux_view(trial_flux_read, impl.cells,
                                trial_flux.revision) ||
       trial_flux.certificate.valid() ||
       !refinement_state_flux_alias_free(state, trial_flux_read) ||
       candidate.target_time_ == 0U ||
       candidate.candidate_state_provenance_ == 0U ||
       candidate.candidate_mass_flux_provenance_ == 0U)) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Status preflight = reductions.consensus(local);
  if (!preflight) return preflight;

  impl.refinement_authority = {};
  impl.refinement_predecessor = {};
  PisoStateCorrectionCertificate committed;
  Status status = commit_fixed_momentum_exact_state_impl(
      authority, candidate, &selection, nullptr, state, trial_flux, 2U,
      reductions, committed);
  if (!status) return status;

  PisoPressureEnergyRefinementStateCertificate issued;
  issued.issuer_ = this;
  issued.predecessor_ = committed;
  issued.velocity_ =
      make_piso_field_revision_identity(as_const(state.velocity));
  issued.pressure_ = make_piso_field_revision_identity(
      as_const(state.pressure_perturbation));
  issued.enthalpy_ =
      make_piso_field_revision_identity(as_const(state.enthalpy));
  issued.density_ =
      make_piso_field_revision_identity(as_const(state.density));
  issued.temperature_ =
      make_piso_field_revision_identity(as_const(state.temperature));
  issued.flux_ = as_const(trial_flux);
  issued.target_time_ = candidate.target_time_;
  issued.state_provenance_ = candidate.candidate_state_provenance_;
  issued.mass_flux_provenance_ = candidate.candidate_mass_flux_provenance_;
  issued.rank_local_state_numeric_ =
      pressure_energy_refinement_state_numeric(state, impl.cells);
  issued.rank_local_flux_numeric_ =
      pressure_energy_refinement_flux_numeric(as_const(trial_flux));
  issued.iteration_ = refinement_iteration;
  // candidate_state_provenance_ and candidate_mass_flux_provenance_ were
  // already agreed collectively while certifying/replaying the exact
  // candidate.  Deriving this public lineage is therefore rank invariant and
  // requires no additional collective on the post-publication hot path.
  std::uint64_t collective_lineage =
      hash_mix(kFnvOffset, UINT64_C(0x707266636f6c6c31));
  collective_lineage = hash_mix(collective_lineage, 1U);
  collective_lineage = hash_mix(collective_lineage, issued.target_time_);
  collective_lineage = hash_mix(collective_lineage, issued.iteration_);
  collective_lineage =
      hash_mix(collective_lineage, issued.state_provenance_);
  collective_lineage =
      hash_mix(collective_lineage, issued.mass_flux_provenance_);
  issued.collective_lineage_ =
      collective_lineage == 0U ? PlanFingerprint{1U} : collective_lineage;
  std::uint64_t lineage =
      hash_mix(kFnvOffset, UINT64_C(0x7065726566696e65));
  lineage = hash_mix(lineage, impl.fingerprint);
  lineage = hash_mix(lineage, issued.target_time_);
  lineage = hash_mix(lineage, issued.iteration_);
  lineage = hash_mix(lineage, issued.predecessor_.state);
  lineage = hash_mix(lineage, issued.state_provenance_);
  lineage = hash_mix(lineage, issued.mass_flux_provenance_);
  issued.lineage_ = lineage == 0U ? PlanFingerprint{1U} : lineage;
  // The exact commit above crossed the no-fail live-state publication
  // boundary.  Every field/flux identity and issuance input was collectively
  // preflighted before that copy; certificate construction is now an
  // invariant-only operation and must not introduce a post-publication error
  // path.
  assert(issued.valid());
  impl.refinement_predecessor = committed;
  impl.refinement_authority = issued;
  correction = committed;
  refinement = issued;
  return {};
}

Status PressureVelocityCoupler::commit_fixed_momentum_stationary_trial_state(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate& baseline,
    const PressureEnergyStationaryCertificate& stationary,
    PisoCoupledStateView state, FaceFluxView trial_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  certificate = {};
  if (authority.corrector() != 1U)
    return {StatusCode::invalid_plan, kPisoCoupler};
  return commit_fixed_momentum_exact_state_impl(
      authority, baseline, nullptr, &stationary, state, trial_flux, 1U,
      reductions, certificate);
}

Status PressureVelocityCoupler::commit_fixed_momentum_coupled_pending_state(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate& candidate,
    const PressureEnergyGlobalizationSelectionCertificate& selection,
    PisoCoupledStateView state, PendingFaceFluxView& pending_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  certificate = {};
  if (implementation_ != nullptr) {
    Impl& impl = *implementation_;
    impl.corrected_pending = {};
    impl.terminal = {};
    impl.sealed = {};
    impl.refinement_authority = {};
    impl.refinement_predecessor = {};
    impl.refinement_root_c1 = {};
  }
  if (implementation_ == nullptr || authority.corrector() != 2U ||
      !pending_flux.valid() || pending_flux.writer_ == nullptr ||
      pending_flux.storage_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  FaceFluxView output{pending_flux.x_, pending_flux.y_, pending_flux.z_,
                      pending_flux.revision_, {}};
  const Status status = commit_fixed_momentum_exact_state_impl(
      authority, candidate, &selection, nullptr, state, output, 2U,
      reductions, certificate);
  if (status) {
    Impl& impl = *implementation_;
    impl.terminal = {};
    impl.corrected_pending = {certificate,
                              &pending_flux,
                              pending_flux.writer_,
                              pending_flux.storage_,
                              pending_flux.revision_,
                              pending_flux.writer_identity_,
                              pending_flux.attempt_identity_};
    impl.corrected_pending.pressure_compressibility =
        make_piso_field_revision_identity(
            candidate.thermodynamic_candidate_.pressure_compressibility);
    impl.corrected_pending.active_cells = impl.continuity_activity.cells;
    impl.corrected_pending.activity_local_fingerprint =
        impl.continuity_activity.local_fingerprint;
    impl.corrected_pending.activity_collective_fingerprint =
        impl.continuity_activity.collective_fingerprint;
  }
  return status;
}

Status PressureVelocityCoupler::commit_fixed_momentum_stationary_pending_state(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate& baseline,
    const PressureEnergyStationaryCertificate& stationary,
    PisoCoupledStateView state, PendingFaceFluxView& pending_flux,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  certificate = {};
  if (implementation_ != nullptr) {
    Impl& impl = *implementation_;
    impl.corrected_pending = {};
    impl.terminal = {};
    impl.sealed = {};
    impl.refinement_authority = {};
    impl.refinement_predecessor = {};
    impl.refinement_root_c1 = {};
  }
  if (implementation_ == nullptr || authority.corrector() != 2U ||
      !pending_flux.valid() || pending_flux.writer_ == nullptr ||
      pending_flux.storage_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  FaceFluxView output{pending_flux.x_, pending_flux.y_, pending_flux.z_,
                      pending_flux.revision_, {}};
  const Status status = commit_fixed_momentum_exact_state_impl(
      authority, baseline, nullptr, &stationary, state, output, 2U,
      reductions, certificate);
  if (status) {
    Impl& impl = *implementation_;
    impl.terminal = {};
    impl.corrected_pending = {certificate,
                              &pending_flux,
                              pending_flux.writer_,
                              pending_flux.storage_,
                              pending_flux.revision_,
                              pending_flux.writer_identity_,
                              pending_flux.attempt_identity_};
    impl.corrected_pending.pressure_compressibility =
        make_piso_field_revision_identity(
            baseline.thermodynamic_candidate_.pressure_compressibility);
    impl.corrected_pending.active_cells = impl.continuity_activity.cells;
    impl.corrected_pending.activity_local_fingerprint =
        impl.continuity_activity.local_fingerprint;
    impl.corrected_pending.activity_collective_fingerprint =
        impl.continuity_activity.collective_fingerprint;
  }
  return status;
}

}  // namespace hundun
