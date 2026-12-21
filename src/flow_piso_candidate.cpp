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
using piso_detail::collective_status;
using piso_detail::double_bits;
using piso_detail::empty_closed_gauge_certificate;
using piso_detail::empty_field_view;
using piso_detail::exact_composition_identity_local;
using piso_detail::exact_eos_closure_fingerprint;
using piso_detail::finite_positive;
using piso_detail::fixed_exact_base_state_local_provenance;
using piso_detail::fixed_exact_candidate_state_local_provenance;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::mix_candidate_field_values;
using piso_detail::mix_candidate_flux_binding;
using piso_detail::mix_candidate_flux_values;
using piso_detail::mix_complete_view_identity;
using piso_detail::mix_piso_field_revision_identity;
using piso_detail::same_candidate_flux_identity;
using piso_detail::same_field_identity;
using piso_detail::same_intermediate_certificate;
using piso_detail::same_piso_field_revision_identity;
using piso_detail::same_pressure_certificate;
using piso_detail::same_pressure_reference_certificate;

namespace {

void mix_candidate_field_values_pair(std::uint64_t& first,
                                     std::uint64_t& second,
                                     ConstFieldView field, Int3 cells,
                                     std::uint8_t components,
                                     std::int32_t ghost_reach) noexcept {
  for (std::uint8_t component = 0U; component < components; ++component) {
    for (std::int32_t z = -ghost_reach; z < cells.z + ghost_reach; ++z) {
      for (std::int32_t y = -ghost_reach; y < cells.y + ghost_reach; ++y) {
        for (std::int32_t x = -ghost_reach; x < cells.x + ghost_reach; ++x) {
          const unsigned outside =
              static_cast<unsigned>(x < 0 || x >= cells.x) +
              static_cast<unsigned>(y < 0 || y >= cells.y) +
              static_cast<unsigned>(z < 0 || z >= cells.z);
          if (outside > 1U) continue;
          const std::uint64_t bits =
              double_bits(field.unchecked({x, y, z}, component));
          first = hash_mix(first, bits);
          second = hash_mix(second, bits);
        }
      }
    }
  }
}

std::uint64_t final_boundary_state_local_provenance(
    ConstFieldView pressure, ConstFieldView enthalpy, ConstFieldView density,
    ConstFieldView temperature, ConstFieldView velocity, Int3 cells,
    PlanFingerprint thermodynamics, RevisionToken pressure_reference,
    PlanFingerprint composition, double absolute_pressure_reference,
    PlanFingerprint composition_numeric_provenance) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x7065636266737461));
  hash = hash_mix(hash, thermodynamics);
  hash = hash_mix(hash, pressure_reference);
  hash = hash_mix(hash, composition);
  hash = hash_mix(hash, composition_numeric_provenance);
  hash = hash_mix(hash, double_bits(absolute_pressure_reference));
  const auto mix_with_coordinates =
      [&](std::uint64_t value, ConstFieldView field,
          std::uint8_t components) noexcept {
        for (std::int32_t z = 0; z < cells.z; ++z)
          for (std::int32_t y = 0; y < cells.y; ++y)
            for (std::int32_t x = 0; x < cells.x; ++x) {
              value = hash_mix(value, static_cast<std::uint32_t>(x));
              value = hash_mix(value, static_cast<std::uint32_t>(y));
              value = hash_mix(value, static_cast<std::uint32_t>(z));
              for (std::uint8_t component = 0U; component < components;
                   ++component)
                value = hash_mix(
                    value,
                    double_bits(field.unchecked({x, y, z}, component)));
            }
        return value;
      };
  hash = mix_with_coordinates(hash, pressure, 1U);
  hash = mix_with_coordinates(hash, enthalpy, 1U);
  hash = mix_with_coordinates(hash, density, 1U);
  hash = mix_with_coordinates(hash, temperature, 1U);
  return mix_with_coordinates(hash, velocity, 3U);
}

struct ExactCandidateFluxLocalAudit {
  std::uint64_t final_boundary_provenance{};
  std::uint64_t exact_candidate_provenance{};
  bool finite{};
};

ExactCandidateFluxLocalAudit exact_candidate_flux_local_audit(
    ConstFaceFluxView flux) noexcept {
  std::uint64_t final_boundary =
      hash_mix(kFnvOffset, UINT64_C(0x7065636266666c78));
  std::uint64_t exact_candidate =
      hash_mix(kFnvOffset, UINT64_C(0x6578616374666c78));
  bool finite = true;
  for (ConstFaceFieldView face :
       {flux.x, flux.y, flux.z}) {
    final_boundary =
        hash_mix(final_boundary, static_cast<std::uint8_t>(face.axis));
    for (std::int32_t z = 0; z < face.extents.z; ++z)
      for (std::int32_t y = 0; y < face.extents.y; ++y)
        for (std::int32_t x = 0; x < face.extents.x; ++x) {
          const double value = face.unchecked({x, y, z});
          const std::uint64_t bits = double_bits(value);
          final_boundary = hash_mix(final_boundary, bits);
          exact_candidate = hash_mix(exact_candidate, bits);
          finite = finite && std::isfinite(value);
        }
  }
  return {final_boundary, exact_candidate, finite};
}

}  // namespace

Status PressureVelocityCoupler::certify_fixed_momentum_exact_baseline(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumPressureStageCertificate& pressure_stage,
    const PisoFixedMomentumVelocityStageCertificate& velocity_stage,
    const PisoFixedMomentumFluxStageCertificate& flux_stage,
    PisoFixedMomentumExactCandidateInput input, ReductionEngine& reductions,
    PisoFixedMomentumExactCandidateCertificate& certificate) const noexcept {
  return certify_fixed_momentum_exact_candidate_impl(
      authority, nullptr, pressure_stage, velocity_stage, flux_stage, input,
      reductions, certificate);
}

Status PressureVelocityCoupler::certify_fixed_momentum_exact_candidate(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate& baseline,
    const PisoFixedMomentumPressureStageCertificate& pressure_stage,
    const PisoFixedMomentumVelocityStageCertificate& velocity_stage,
    const PisoFixedMomentumFluxStageCertificate& flux_stage,
    PisoFixedMomentumExactCandidateInput input, ReductionEngine& reductions,
    PisoFixedMomentumExactCandidateCertificate& certificate) const noexcept {
  return certify_fixed_momentum_exact_candidate_impl(
      authority, &baseline, pressure_stage, velocity_stage, flux_stage, input,
      reductions, certificate);
}

Status PressureVelocityCoupler::certify_fixed_momentum_exact_candidate_impl(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumExactCandidateCertificate* baseline,
    const PisoFixedMomentumPressureStageCertificate& pressure_stage,
    const PisoFixedMomentumVelocityStageCertificate& velocity_stage,
    const PisoFixedMomentumFluxStageCertificate& flux_stage,
    PisoFixedMomentumExactCandidateInput input, ReductionEngine& reductions,
    PisoFixedMomentumExactCandidateCertificate& certificate) const noexcept {
  certificate = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const Int3 cells = impl.cells;
  const bool open_scope =
      authority.scope_ ==
      PisoFixedMomentumStageScope::cartesian_open_boundary_ibm;
  bool independent_species_valid =
      impl.thermodynamics_plan != nullptr &&
      input.independent_species.size == impl.independent_species_count &&
      input.thermodynamic.independent_species.size ==
          impl.independent_species_count &&
      (input.independent_species.size == 0U ||
       (input.independent_species.data != nullptr &&
        input.thermodynamic.independent_species.data != nullptr));
  for (std::size_t species = 0U;
       species < input.independent_species.size && independent_species_valid;
       ++species) {
    const ConstFieldView scratch = input.independent_species.data[species];
    const ConstFieldView semantic =
        input.thermodynamic.independent_species.data[species];
    independent_species_valid =
        detail::valid_cell_view(scratch, cells, 0U, 1U, 0U) &&
        detail::valid_cell_view(semantic, cells, 0U, 1U, 0U) &&
        impl.independent_species_semantic_fields != nullptr &&
        semantic.field == impl.independent_species_semantic_fields[species];
  }
  const PlanFingerprint composition_numeric_provenance =
      independent_species_valid
          ? candidate_composition_numeric_local_provenance(
                input.independent_species, cells)
          : PlanFingerprint{};
  const PlanFingerprint semantic_composition_numeric_provenance =
      independent_species_valid
          ? candidate_composition_numeric_local_provenance(
                input.thermodynamic.independent_species, cells)
          : PlanFingerprint{};
  const PlanFingerprint expected_composition_identity =
      independent_species_valid
          ? exact_composition_identity_local(
                impl.thermodynamics, input.independent_species, cells)
          : PlanFingerprint{};
  independent_species_valid =
      independent_species_valid && composition_numeric_provenance != 0U &&
      composition_numeric_provenance ==
          semantic_composition_numeric_provenance &&
      expected_composition_identity != 0U &&
      input.thermodynamic.closure.composition ==
          expected_composition_identity;
  std::uint64_t composition_binding =
      hash_mix(kFnvOffset, UINT64_C(0x636f6d7062696e64));
  if (independent_species_valid)
    for (std::size_t species = 0U; species < input.independent_species.size;
         ++species) {
      composition_binding = mix_complete_view_identity(
          composition_binding, input.independent_species.data[species]);
      composition_binding = mix_complete_view_identity(
          composition_binding,
          input.thermodynamic.independent_species.data[species]);
    }
  if (composition_binding == 0U) composition_binding = 1U;
  int species_lowest = -1;
  Status species_status = collective_status(
      impl.communicator,
      independent_species_valid
          ? Status{}
          : Status{StatusCode::invalid_plan, kPisoCoupler},
      impl.rank, impl.size, species_lowest);
  if (!species_status) return species_status;
  ExactCandidateFluxLocalAudit candidate_flux_audit{};
  bool candidate_flux_audit_valid = false;
  if (open_scope) {
    const FinalBoundaryFluxCertificate& final_boundary =
        input.final_boundary_flux;
    bool matching_species = independent_species_valid &&
                            final_boundary.independent_species_count_ ==
                                input.independent_species.size &&
                            final_boundary.independent_species_views_.size ==
                                input.independent_species.size &&
                            (input.independent_species.size == 0U ||
                             final_boundary.independent_species_views_.data !=
                                 nullptr);
    for (std::size_t species = 0U;
         species < input.independent_species.size && matching_species;
         ++species)
      matching_species = same_field_identity(
          input.independent_species.data[species],
          final_boundary.independent_species_views_.data[species]);
    std::uint64_t final_state_binding =
        hash_mix(kFnvOffset, UINT64_C(0x7065636266736372));
    for (ConstFieldView field :
         {input.candidate_pressure, input.thermodynamic.enthalpy,
          input.thermodynamic.density, input.thermodynamic.temperature,
          input.candidate_velocity})
      final_state_binding = mix_piso_field_revision_identity(
          final_state_binding, make_piso_field_revision_identity(field));
    for (std::size_t species = 0U;
         species < input.independent_species.size; ++species)
      final_state_binding = mix_piso_field_revision_identity(
          final_state_binding,
          make_piso_field_revision_identity(
              input.independent_species.data[species]));
    if (final_state_binding == 0U) final_state_binding = 1U;
    const bool matching_final_boundary =
        final_boundary.valid() && final_boundary.coupler_ == this &&
        final_boundary.scope_ == authority.scope_ &&
        final_boundary.stage_lineage_ == authority.canonical_lineage_ &&
        final_boundary.velocity_lineage_ ==
            velocity_stage.canonical_lineage_ &&
        final_boundary.mechanical_flux_lineage_ ==
            flux_stage.canonical_lineage_ &&
        final_boundary.nonphysical_flux_provenance_ ==
            flux_stage.nonphysical_flux_provenance_ &&
        final_boundary.pressure_outlet_provisional_provenance_ ==
            flux_stage.pressure_outlet_provisional_provenance_ &&
        final_boundary.boundary_semantic_ ==
            impl.boundary->semantic_fingerprint() &&
        final_boundary.boundary_layout_ ==
            impl.boundary->local_layout_fingerprint() &&
        same_pressure_reference_certificate(
            final_boundary.pressure_reference_,
            impl.current_pressure_reference) &&
        double_bits(final_boundary.absolute_pressure_reference_) ==
            double_bits(impl.current_absolute_pressure_reference) &&
        final_boundary.target_time_ == authority.pressure_.time &&
        final_boundary.corrector_ == authority.corrector_ &&
        final_boundary.alpha_ == pressure_stage.alpha_ &&
        same_piso_field_revision_identity(
            final_boundary.candidate_pressure_, input.candidate_pressure) &&
        same_piso_field_revision_identity(
            final_boundary.candidate_enthalpy_,
            input.thermodynamic.enthalpy) &&
        same_piso_field_revision_identity(
            final_boundary.candidate_density_,
            input.thermodynamic.density) &&
        same_piso_field_revision_identity(
            final_boundary.candidate_temperature_,
            input.thermodynamic.temperature) &&
        same_piso_field_revision_identity(
            final_boundary.candidate_velocity_, input.candidate_velocity) &&
        input.thermodynamic.closure.valid() &&
        final_boundary.composition_identity_ ==
            input.thermodynamic.closure.composition &&
        final_boundary.composition_numeric_provenance_ ==
            composition_numeric_provenance &&
        final_boundary.candidate_state_binding_ == final_state_binding &&
        matching_species &&
        same_candidate_flux_identity(
            final_boundary.final_flux_view_, input.candidate_flux);
    Status final_boundary_local =
        matching_final_boundary
            ? Status{}
            : Status{StatusCode::invalid_plan, kPisoCoupler};
    int lowest = -1;
    const Status final_boundary_consensus = collective_status(
        impl.communicator, final_boundary_local, impl.rank, impl.size,
        lowest);
    if (!final_boundary_consensus) return final_boundary_consensus;
    const std::uint64_t local_final_state =
        final_boundary_state_local_provenance(
            input.candidate_pressure, input.thermodynamic.enthalpy,
            input.thermodynamic.density,
            input.thermodynamic.temperature, input.candidate_velocity,
            cells, input.thermodynamic.closure.thermodynamics,
            final_boundary.pressure_reference_.pressure_reference,
            input.thermodynamic.closure.composition,
            final_boundary.absolute_pressure_reference_,
            composition_numeric_provenance);
    candidate_flux_audit =
        exact_candidate_flux_local_audit(input.candidate_flux);
    candidate_flux_audit_valid = true;
    const std::array<Impl::CandidateProvenanceBatchEntry, 2U> replay_entries{{
        {local_final_state, UINT64_C(0x7065636266636f6c)},
        {candidate_flux_audit.final_boundary_provenance,
         UINT64_C(0x7065636266636f6d)},
    }};
    std::array<PlanFingerprint, 2U> replayed{};
    const Status replay_status = impl.collective_candidate_provenance_batch(
        replay_entries.data(), replay_entries.size(), replayed.data());
    if (!replay_status) return replay_status;
    final_boundary_local =
        replayed[0U] ==
                final_boundary.candidate_state_provenance_ &&
            replayed[1U] == final_boundary.final_flux_provenance_
            ? Status{}
            : Status{StatusCode::invalid_plan, kPisoCoupler};
    const Status replay_consensus = collective_status(
        impl.communicator, final_boundary_local, impl.rank, impl.size,
        lowest);
    if (!replay_consensus) return replay_consensus;
  } else {
    const Status scope_status = collective_status(
        impl.communicator,
        input.final_boundary_flux.valid()
            ? Status{StatusCode::invalid_plan, kPisoCoupler}
            : Status{},
        impl.rank, impl.size, species_lowest);
    if (!scope_status) return scope_status;
  }
  const ConstFieldView scaled_pressure_correction =
      input.scaled_pressure_correction;
  const ConstFieldView raw_enthalpy_direction = input.raw_enthalpy_direction;
  const ConstFieldView enthalpy_correction =
      input.scaled_enthalpy_correction;
  const PisoCoupledStateView state = input.base_state;
  const ConstFieldView candidate_pressure = input.candidate_pressure;
  const PisoExactThermodynamicCandidateView thermodynamic_candidate =
      input.thermodynamic;
  const ConstFieldView candidate_velocity = input.candidate_velocity;
  const ConstFaceFluxView candidate_flux = input.candidate_flux;
  const bool baseline_request = baseline == nullptr;
  const ConstFieldView base_velocity = as_const(state.velocity);
  const ConstFieldView base_pressure = as_const(state.pressure_perturbation);
  const ConstFieldView base_enthalpy = as_const(state.enthalpy);
  const ConstFieldView base_density = as_const(state.density);
  const ConstFieldView base_temperature = as_const(state.temperature);
  const PisoExactEosClosureIdentity& closure =
      thermodynamic_candidate.closure;
  const PressureReferenceCertificate& reference =
      impl.current_pressure_reference;
  const bool closed =
      impl.pressure_reference_kind == PressureReferenceKind::closed_mass;
  const PressureEnergyCellActivity gauge_activity{
      impl.continuity_activity.cells,
      impl.continuity_activity.local_fingerprint,
      impl.continuity_activity.collective_fingerprint};
  const ClosedGaugeCorrectionPrepareInput gauge_input{
      reference,
      impl.current_absolute_pressure_reference,
      authority.corrector_,
      authority.pressure_.time,
      authority.pressure_.geometry,
      authority.pressure_.state,
      closure.closure,
      base_pressure,
      scaled_pressure_correction,
      thermodynamic_candidate.pressure_compressibility,
      gauge_activity};
  const bool matching_gauge =
      closed
          ? impl.pressure_reference != nullptr &&
                impl.pressure_reference->matches_closed_gauge_correction(
                    gauge_input, thermodynamic_candidate.closed_gauge)
          : empty_closed_gauge_certificate(
                thermodynamic_candidate.closed_gauge);
  const double gauge_shift =
      closed ? thermodynamic_candidate.closed_gauge.shift : 0.0;
  const double next_absolute_pressure_reference =
      closed ? thermodynamic_candidate.closed_gauge.next_pressure_reference
             : impl.current_absolute_pressure_reference;

  std::uint64_t direction_numeric =
      hash_mix(kFnvOffset, UINT64_C(0x76303466726f7a64));
  std::uint64_t local_direction =
      hash_mix(kFnvOffset, UINT64_C(0x7068646972656374));
  local_direction = hash_mix(local_direction, authority.pressure_.state);
  local_direction = hash_mix(local_direction, authority.pressure_.time);
  mix_candidate_field_values_pair(
      direction_numeric, local_direction,
      pressure_stage.pressure_direction_view_, cells, 1U, 0);
  std::uint64_t pressure_replay = hash_mix(
      authority.canonical_lineage_, UINT64_C(0x7363616c65646470));
  pressure_replay =
      hash_mix(pressure_replay, double_bits(pressure_stage.alpha_));
  pressure_replay = hash_mix(pressure_replay, direction_numeric);
  pressure_replay = mix_candidate_field_values(
      pressure_replay, scaled_pressure_correction, cells, 1U, 0);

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
  velocity_replay = mix_candidate_field_values(
      velocity_replay, scaled_pressure_correction, cells, 1U, 1);
  velocity_replay = mix_candidate_field_values(
      velocity_replay, candidate_velocity, cells, 3U, 0);

  std::uint64_t flux_replay = hash_mix(
      velocity_stage.canonical_lineage_, UINT64_C(0x6d617373666c7578));
  flux_replay = mix_candidate_field_values(
      flux_replay, thermodynamic_candidate.density, cells, 1U, 1);
  if (open_scope) {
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

  const bool current_authority =
      authority.valid() && authority.issuer_ == this &&
      pressure_stage.valid() && pressure_stage.issuer_ == this &&
      velocity_stage.valid() && velocity_stage.issuer_ == this &&
      flux_stage.valid() && flux_stage.issuer_ == this &&
      pressure_stage.stage_lineage_ == authority.canonical_lineage_ &&
      velocity_stage.stage_lineage_ == authority.canonical_lineage_ &&
      flux_stage.stage_lineage_ == authority.canonical_lineage_ &&
      velocity_stage.pressure_stage_lineage_ ==
          pressure_stage.canonical_lineage_ &&
      flux_stage.velocity_lineage_ == velocity_stage.canonical_lineage_ &&
      pressure_stage.corrector_ == authority.corrector_ &&
      velocity_stage.corrector_ == authority.corrector_ &&
      flux_stage.corrector_ == authority.corrector_ &&
      pressure_stage.alpha_ == velocity_stage.alpha_ &&
      pressure_stage.alpha_ == flux_stage.alpha_ && impl.current.valid() &&
      impl.current_pressure_work.valid() &&
      same_intermediate_certificate(authority.intermediate_, impl.current) &&
      same_pressure_certificate(authority.pressure_,
                                impl.current_pressure_work) &&
      authority.baseline_ == impl.fixed_candidate_baseline &&
      impl.fixed_candidate_cartesian &&
      impl.fixed_candidate_numeric_fingerprint() ==
          impl.fixed_candidate_numeric &&
      matching_halo_authority &&
      (pressure_replay == 0U ? PlanFingerprint{1U} : pressure_replay) ==
          pressure_stage.canonical_lineage_ &&
      (velocity_replay == 0U ? PlanFingerprint{1U} : velocity_replay) ==
          velocity_stage.canonical_lineage_ &&
      (flux_replay == 0U ? PlanFingerprint{1U} : flux_replay) ==
          flux_stage.canonical_lineage_;

  const bool matching_views =
      same_field_identity(scaled_pressure_correction,
                          pressure_stage.scaled_pressure_correction_view_) &&
      same_field_identity(scaled_pressure_correction,
                          velocity_stage.scaled_pressure_correction_view_) &&
      same_field_identity(candidate_velocity,
                          velocity_stage.candidate_velocity_view_) &&
      same_field_identity(thermodynamic_candidate.density,
                          flux_stage.candidate_density_view_) &&
      (open_scope ||
       same_candidate_flux_identity(candidate_flux,
                                    flux_stage.candidate_flux_view_));
  const bool matching_closure =
      closure.valid() && reference.valid() &&
      closure.thermodynamics == reference.thermodynamics &&
      closure.pressure_reference == reference.pressure_reference &&
      same_piso_field_revision_identity(closure.pressure_state,
                                        base_pressure) &&
      same_piso_field_revision_identity(closure.pressure_correction,
                                        scaled_pressure_correction) &&
      same_piso_field_revision_identity(closure.enthalpy_state,
                                        base_enthalpy) &&
      same_piso_field_revision_identity(closure.enthalpy_correction,
                                        enthalpy_correction) &&
      same_piso_field_revision_identity(closure.candidate_enthalpy,
                                        thermodynamic_candidate.enthalpy) &&
      same_piso_field_revision_identity(closure.candidate_density,
                                        thermodynamic_candidate.density) &&
      same_piso_field_revision_identity(closure.candidate_temperature,
                                        thermodynamic_candidate.temperature);
  const bool matching_c1_output =
      authority.corrector_ == 1U ||
      (impl.current_corrected_c1.valid() &&
       (impl.current_corrected_c1.corrector == 1U ||
        impl.current_corrected_c1.corrector == 2U) &&
       same_pressure_reference_certificate(
           reference,
           impl.current_corrected_c1.output_pressure_reference));

  Status local = reductions.validate_communicator(impl.communicator);
  if (local &&
      (!current_authority || !matching_views || !matching_closure ||
       !matching_gauge || !matching_c1_output ||
       !detail::valid_cell_view(base_velocity, cells, 0U, 3U, 0U) ||
       !detail::valid_cell_view(base_pressure, cells, 0U, 1U, 0U) ||
       !detail::valid_cell_view(base_enthalpy, cells, 0U, 1U, 0U) ||
       !detail::valid_cell_view(base_density, cells, 0U, 1U, 0U) ||
       !detail::valid_cell_view(base_temperature, cells, 0U, 1U, 0U) ||
       !detail::valid_cell_view(scaled_pressure_correction, cells, 0U, 1U,
                               1U) ||
       !detail::valid_cell_view(raw_enthalpy_direction, cells, 0U, 1U, 0U) ||
       !detail::valid_cell_view(enthalpy_correction, cells, 0U, 1U, 0U) ||
       !detail::valid_cell_view(candidate_pressure, cells, 0U, 1U, 0U) ||
       !detail::valid_cell_view(thermodynamic_candidate.enthalpy, cells, 0U,
                               1U, 0U) ||
       !detail::valid_cell_view(thermodynamic_candidate.density, cells, 0U,
                               1U, 1U) ||
       !detail::valid_cell_view(thermodynamic_candidate.temperature, cells,
                               0U, 1U, 0U) ||
       !detail::valid_cell_view(candidate_velocity, cells, 0U, 3U, 0U) ||
       !(closed
             ? detail::valid_cell_view(
                   thermodynamic_candidate.pressure_compressibility, cells,
                   0U, 1U, 0U)
             : empty_field_view(
                   thermodynamic_candidate.pressure_compressibility)) ||
       !detail::valid_flux_view(candidate_flux, cells,
                                candidate_flux.revision))) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }

  const std::array<ConstFieldView, 5U> base_fields{
      base_velocity, base_pressure, base_enthalpy, base_density,
      base_temperature};
  std::array<ConstFieldView, 9U> candidate_fields{
      scaled_pressure_correction,
      raw_enthalpy_direction,
      enthalpy_correction,
      candidate_pressure,
      thermodynamic_candidate.enthalpy,
      thermodynamic_candidate.density,
      thermodynamic_candidate.temperature,
      candidate_velocity,
      {}};
  std::size_t candidate_field_count = 8U;
  if (closed) {
    candidate_fields[candidate_field_count++] =
        thermodynamic_candidate.pressure_compressibility;
  }
  bool aliases = false;
  for (std::size_t left = 0U; local && left < base_fields.size(); ++left) {
    for (std::size_t right = left + 1U; right < base_fields.size(); ++right)
      aliases = aliases || detail::field_views_overlap(base_fields[left],
                                                       base_fields[right]);
    for (std::size_t candidate = 0U; candidate < candidate_field_count;
         ++candidate) {
      aliases = aliases || detail::field_views_overlap(base_fields[left],
                                                       candidate_fields[candidate]);
    }
  }
  for (std::size_t left = 0U; local && left < candidate_field_count; ++left)
    for (std::size_t right = left + 1U; right < candidate_field_count;
         ++right)
      aliases = aliases || detail::field_views_overlap(candidate_fields[left],
                                                       candidate_fields[right]);
  const std::array<ConstFaceFieldView, 3U> candidate_faces{
      candidate_flux.x, candidate_flux.y, candidate_flux.z};
  for (ConstFieldView field : base_fields)
    for (ConstFaceFieldView face : candidate_faces)
      aliases = aliases || detail::cell_face_views_overlap(field, face);
  for (std::size_t candidate = 0U; candidate < candidate_field_count;
       ++candidate) {
    const ConstFieldView field = candidate_fields[candidate];
    for (ConstFaceFieldView face : candidate_faces)
      aliases = aliases || detail::cell_face_views_overlap(field, face);
  }
  for (std::size_t left = 0U; local && left < candidate_faces.size(); ++left)
    for (std::size_t right = left + 1U; right < candidate_faces.size();
         ++right)
      aliases = aliases || detail::face_views_overlap(candidate_faces[left],
                                                      candidate_faces[right]);
  for (std::size_t species = 0U;
       local && species < input.independent_species.size; ++species) {
    const ConstFieldView raw = input.independent_species.data[species];
    const ConstFieldView semantic =
        thermodynamic_candidate.independent_species.data[species];
    aliases = aliases || detail::field_views_overlap(raw, semantic);
    for (ConstFieldView base : base_fields) {
      aliases = aliases || detail::field_views_overlap(raw, base) ||
                detail::field_views_overlap(semantic, base);
    }
    for (std::size_t candidate_index = 0U;
         candidate_index < candidate_field_count; ++candidate_index) {
      const ConstFieldView candidate = candidate_fields[candidate_index];
      aliases = aliases || detail::field_views_overlap(raw, candidate) ||
                detail::field_views_overlap(semantic, candidate);
    }
    for (ConstFaceFieldView face : candidate_faces) {
      aliases = aliases || detail::cell_face_views_overlap(raw, face) ||
                detail::cell_face_views_overlap(semantic, face);
    }
    for (std::size_t prior = 0U; prior < species; ++prior) {
      const ConstFieldView prior_raw =
          input.independent_species.data[prior];
      const ConstFieldView prior_semantic =
          thermodynamic_candidate.independent_species.data[prior];
      aliases = aliases || detail::field_views_overlap(raw, prior_raw) ||
                detail::field_views_overlap(raw, prior_semantic) ||
                detail::field_views_overlap(semantic, prior_raw) ||
                detail::field_views_overlap(semantic, prior_semantic);
    }
  }
  if (local && aliases)
    local = {StatusCode::invalid_plan, kPisoCoupler};

  for (std::int32_t z = 0; z < cells.z && local; ++z) {
    for (std::int32_t y = 0; y < cells.y && local; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        const double old_pressure = base_pressure.unchecked(cell, 0U);
        const double delta_pressure =
            scaled_pressure_correction.unchecked(cell, 0U);
        const double expected_pressure =
            (old_pressure + delta_pressure) - gauge_shift;
        const double selected_pressure =
            candidate_pressure.unchecked(cell, 0U);
        const double pressure_scale =
            std::max({1.0, std::abs(old_pressure),
                      std::abs(delta_pressure), std::abs(expected_pressure),
                      std::abs(selected_pressure)});
        const double pressure_error =
            std::abs(selected_pressure - expected_pressure);
        const double absolute_pressure =
            next_absolute_pressure_reference + selected_pressure;
        const double old_enthalpy = base_enthalpy.unchecked(cell, 0U);
        const double delta_enthalpy =
            enthalpy_correction.unchecked(cell, 0U);
        const double raw_delta_enthalpy =
            raw_enthalpy_direction.unchecked(cell, 0U);
        const double expected_delta_enthalpy =
            pressure_stage.alpha_ == 0.0
                ? 0.0
                : pressure_stage.alpha_ * raw_delta_enthalpy;
        const double delta_enthalpy_scale =
            std::max({1.0, std::abs(delta_enthalpy),
                      std::abs(raw_delta_enthalpy),
                      std::abs(expected_delta_enthalpy)});
        const double delta_enthalpy_error =
            std::abs(delta_enthalpy - expected_delta_enthalpy);
        const double selected_enthalpy =
            thermodynamic_candidate.enthalpy.unchecked(cell, 0U);
        const double enthalpy_scale =
            std::max({1.0, std::abs(old_enthalpy),
                      std::abs(delta_enthalpy),
                      std::abs(selected_enthalpy)});
        const double enthalpy_error =
            std::abs(selected_enthalpy -
                     (old_enthalpy + delta_enthalpy));
        const double selected_density =
            thermodynamic_candidate.density.unchecked(cell, 0U);
        const double selected_temperature =
            thermodynamic_candidate.temperature.unchecked(cell, 0U);
        bool finite_velocity = true;
        for (std::uint8_t component = 0U; component < 3U; ++component)
          finite_velocity =
              finite_velocity &&
              std::isfinite(candidate_velocity.unchecked(cell, component));
        if (!std::isfinite(old_pressure) ||
            !std::isfinite(delta_pressure) ||
            !std::isfinite(expected_pressure) ||
            !std::isfinite(selected_pressure) ||
            !std::isfinite(pressure_error) ||
            pressure_error > 16.0 * std::numeric_limits<double>::epsilon() *
                                 pressure_scale ||
            !std::isfinite(absolute_pressure) ||
            !(absolute_pressure > 0.0) || !std::isfinite(old_enthalpy) ||
            !std::isfinite(raw_delta_enthalpy) ||
            !std::isfinite(delta_enthalpy) ||
            !std::isfinite(expected_delta_enthalpy) ||
            !std::isfinite(delta_enthalpy_error) ||
            delta_enthalpy_error >
                16.0 * std::numeric_limits<double>::epsilon() *
                    delta_enthalpy_scale ||
            !std::isfinite(selected_enthalpy) ||
            !std::isfinite(enthalpy_error) ||
            enthalpy_error > 16.0 * std::numeric_limits<double>::epsilon() *
                                 enthalpy_scale ||
            !finite_positive(selected_density) ||
            !finite_positive(selected_temperature) ||
            !finite_positive(base_density.unchecked(cell, 0U)) ||
            !finite_positive(base_temperature.unchecked(cell, 0U)) ||
            !finite_velocity) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          break;
        }
        if (!open_scope) {
          for (std::size_t species = 0U;
               species < input.independent_species.size; ++species)
            impl.fixed_candidate_composition_values[species] =
                input.independent_species.data[species].unchecked(cell, 0U);
          const Real3 selected_velocity{
              candidate_velocity.unchecked(cell, 0U),
              candidate_velocity.unchecked(cell, 1U),
              candidate_velocity.unchecked(cell, 2U)};
          ThermoState replayed_thermo;
          const Status replayed =
              impl.thermodynamics_plan->evaluate_from_reference_pressure(
                  next_absolute_pressure_reference, selected_pressure,
                  selected_enthalpy,
                  {impl.fixed_candidate_composition_values.get(),
                   impl.independent_species_count},
                  selected_velocity, replayed_thermo,
                  selected_temperature);
          const double density_scale =
              std::max({1.0, std::abs(selected_density),
                        std::abs(replayed_thermo.rho)});
          const double temperature_scale =
              std::max({1.0, std::abs(selected_temperature),
                        std::abs(replayed_thermo.temperature)});
          const double selected_compressibility =
              thermodynamic_candidate.pressure_compressibility.unchecked(
                  cell, 0U);
          const double compressibility_scale =
              std::max({1.0, std::abs(selected_compressibility),
                        std::abs(replayed_thermo.drho_dp_hY)});
          constexpr double exact_eos_factor =
              64.0 * std::numeric_limits<double>::epsilon();
          if (!replayed || !finite_positive(replayed_thermo.rho) ||
              !finite_positive(replayed_thermo.temperature) ||
              !finite_positive(replayed_thermo.drho_dp_hY) ||
              std::abs(selected_density - replayed_thermo.rho) >
                  exact_eos_factor * density_scale ||
              std::abs(selected_temperature - replayed_thermo.temperature) >
                  exact_eos_factor * temperature_scale ||
              !finite_positive(selected_compressibility) ||
              std::abs(selected_compressibility -
                       replayed_thermo.drho_dp_hY) >
                  exact_eos_factor * compressibility_scale) {
            local = {StatusCode::invalid_plan, kPisoCoupler};
            break;
          }
        }
        if (baseline_request) {
          const double base_absolute_pressure =
              impl.current_absolute_pressure_reference + old_pressure;
          const double candidate_absolute_pressure =
              next_absolute_pressure_reference + selected_pressure;
          const double absolute_pressure_scale =
              std::max({1.0, std::abs(base_absolute_pressure),
                        std::abs(candidate_absolute_pressure)});
          bool exact_base =
              pressure_stage.alpha_ == 0.0 &&
              double_bits(delta_pressure) == 0U &&
              double_bits(delta_enthalpy) == 0U &&
              std::abs(candidate_absolute_pressure - base_absolute_pressure) <=
                  16.0 * std::numeric_limits<double>::epsilon() *
                      absolute_pressure_scale &&
              double_bits(selected_enthalpy) == double_bits(old_enthalpy) &&
              double_bits(selected_density) ==
                  double_bits(base_density.unchecked(cell, 0U)) &&
              double_bits(selected_temperature) ==
                  double_bits(base_temperature.unchecked(cell, 0U));
          for (std::uint8_t component = 0U; component < 3U; ++component)
            exact_base =
                exact_base &&
                double_bits(candidate_velocity.unchecked(cell, component)) ==
                    double_bits(base_velocity.unchecked(cell, component));
          if (!exact_base) {
            local = {StatusCode::invalid_plan, kPisoCoupler};
            break;
          }
        }
      }
    }
  }
  if (local && !candidate_flux_audit_valid) {
    candidate_flux_audit = exact_candidate_flux_local_audit(candidate_flux);
    candidate_flux_audit_valid = true;
  }
  if (local && !candidate_flux_audit.finite)
    local = {StatusCode::numerical_failure, kPisoNumerical};
  if (baseline_request && !open_scope) {
    const std::array<ConstFaceFieldView, 3U> base_faces{
        as_const(impl.workspace.phi_h_by_a.x),
        as_const(impl.workspace.phi_h_by_a.y),
        as_const(impl.workspace.phi_h_by_a.z)};
    for (std::size_t axis = 0U; axis < candidate_faces.size() && local;
         ++axis) {
      const ConstFaceFieldView candidate_face = candidate_faces[axis];
      const ConstFaceFieldView base_face = base_faces[axis];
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

  double local_guard = 0.0;
  double global_guard = 0.0;
  Status status = reductions.checked_max(
      {&local_guard, 1U}, {&global_guard, 1U}, local);
  if (!status) return status;

  const std::uint64_t local_base_state =
      fixed_exact_base_state_local_provenance(
          base_pressure, base_enthalpy, base_density, base_temperature,
          base_velocity, cells, impl.current_absolute_pressure_reference);

  local_direction = mix_candidate_field_values(
      local_direction, raw_enthalpy_direction, cells, 1U, 0);

  std::uint64_t local_state = fixed_exact_candidate_state_local_provenance(
      candidate_pressure, thermodynamic_candidate.enthalpy,
      thermodynamic_candidate.density,
      thermodynamic_candidate.temperature, candidate_velocity, cells,
      thermodynamic_candidate);
  local_state = hash_mix(local_state, composition_numeric_provenance);
  const std::uint64_t local_flux =
      candidate_flux_audit.exact_candidate_provenance;
  const std::uint64_t alpha_bits = double_bits(pressure_stage.alpha_);
  const std::array<Impl::CandidateProvenanceBatchEntry, 4U>
      provenance_entries{{
          {local_base_state, UINT64_C(0x6578616362617367)},
          {local_direction, UINT64_C(0x7068646972676c62)},
          {local_state, UINT64_C(0x6578616374737467), 1U, alpha_bits},
          {local_flux, UINT64_C(0x6578616374666c67), 1U, alpha_bits},
      }};
  std::array<PlanFingerprint, 4U> provenances{};
  status = impl.collective_candidate_provenance_batch(
      provenance_entries.data(), provenance_entries.size(),
      provenances.data());
  if (!status) return status;
  const PlanFingerprint base_state_provenance = provenances[0U];
  const PlanFingerprint correction_direction = provenances[1U];
  const PlanFingerprint candidate_state_provenance = provenances[2U];
  const PlanFingerprint candidate_flux_provenance = provenances[3U];

  const bool baseline_certificate = baseline_request;
  const bool matching_baseline =
      baseline_certificate
          ? pressure_stage.alpha_ == 0.0
          : baseline->valid() && baseline->issuer_ == this &&
                baseline->stage_lineage_ == authority.canonical_lineage_ &&
                baseline->corrector_ == authority.corrector_ &&
                baseline->target_time_ == authority.pressure_.time &&
                baseline->alpha_ == 0.0 && pressure_stage.alpha_ > 0.0 &&
                same_piso_field_revision_identity(baseline->base_velocity_,
                                                  base_velocity) &&
                same_piso_field_revision_identity(baseline->base_pressure_,
                                                  base_pressure) &&
                same_piso_field_revision_identity(baseline->base_enthalpy_,
                                                  base_enthalpy) &&
                same_piso_field_revision_identity(baseline->base_density_,
                                                  base_density) &&
                same_piso_field_revision_identity(baseline->base_temperature_,
                                                  base_temperature) &&
                baseline->base_state_provenance_ == base_state_provenance &&
                baseline->composition_numeric_provenance_ ==
                    composition_numeric_provenance &&
                baseline->independent_species_count_ ==
                    input.independent_species.size &&
                baseline->correction_direction_ == correction_direction &&
                baseline->baseline_state_provenance_ ==
                    baseline->candidate_state_provenance_ &&
                baseline->baseline_mass_flux_provenance_ ==
                    baseline->candidate_mass_flux_provenance_;
  local = matching_baseline
              ? Status{}
              : Status{StatusCode::invalid_plan, kPisoCoupler};
  status = reductions.checked_max(
      {&local_guard, 1U}, {&global_guard, 1U}, local);
  if (!status) return status;
  const PlanFingerprint baseline_state_provenance =
      baseline_certificate ? candidate_state_provenance
                           : baseline->candidate_state_provenance_;
  const PlanFingerprint baseline_flux_provenance =
      baseline_certificate ? candidate_flux_provenance
                           : baseline->candidate_mass_flux_provenance_;

  std::uint64_t exact_lineage = hash_mix(
      authority.canonical_lineage_, UINT64_C(0x657861637463616e));
  exact_lineage = hash_mix(exact_lineage, authority.pressure_.time);
  exact_lineage = hash_mix(exact_lineage, authority.corrector_);
  exact_lineage = hash_mix(exact_lineage, correction_direction);
  exact_lineage = hash_mix(exact_lineage,
                           double_bits(pressure_stage.alpha_));
  exact_lineage = hash_mix(exact_lineage, baseline_state_provenance);
  exact_lineage = hash_mix(exact_lineage, baseline_flux_provenance);
  exact_lineage = hash_mix(exact_lineage, candidate_state_provenance);
  exact_lineage = hash_mix(exact_lineage, candidate_flux_provenance);
  exact_lineage = hash_mix(exact_lineage, base_state_provenance);
  exact_lineage = hash_mix(exact_lineage,
                           composition_numeric_provenance);
  if (open_scope)
    exact_lineage = hash_mix(
        exact_lineage, input.final_boundary_flux.canonical_lineage_);
  std::uint64_t scratch =
      hash_mix(kFnvOffset, UINT64_C(0x6578616374736372));
  for (ConstFieldView field : base_fields)
    scratch = mix_complete_view_identity(scratch, field);
  for (ConstFieldView field : candidate_fields)
    scratch = mix_complete_view_identity(scratch, field);
  scratch = mix_complete_view_identity(
      scratch, pressure_stage.pressure_direction_view_);
  scratch = mix_complete_view_identity(
      scratch, thermodynamic_candidate.pressure_compressibility);
  scratch = mix_candidate_flux_binding(scratch, candidate_flux);
  scratch = hash_mix(scratch, exact_eos_closure_fingerprint(closure));
  for (std::size_t species = 0U; species < input.independent_species.size;
       ++species) {
    scratch = mix_complete_view_identity(
        scratch, input.independent_species.data[species]);
    scratch = mix_complete_view_identity(
        scratch, thermodynamic_candidate.independent_species.data[species]);
  }
  scratch = hash_mix(
      scratch, thermodynamic_candidate.closed_gauge.rank_local_transaction);
  if (open_scope)
    scratch = hash_mix(scratch,
                       input.final_boundary_flux.scratch_binding_);

  PisoFixedMomentumExactCandidateCertificate issued;
  issued.issuer_ = this;
  issued.stage_lineage_ = authority.canonical_lineage_;
  issued.pressure_lineage_ = pressure_stage.canonical_lineage_;
  issued.velocity_lineage_ = velocity_stage.canonical_lineage_;
  issued.flux_lineage_ = flux_stage.canonical_lineage_;
  issued.pressure_stage_ = pressure_stage;
  issued.velocity_stage_ = velocity_stage;
  issued.flux_stage_ = flux_stage;
  issued.final_boundary_flux_ = input.final_boundary_flux;
  issued.base_velocity_ = make_piso_field_revision_identity(base_velocity);
  issued.base_pressure_ = make_piso_field_revision_identity(base_pressure);
  issued.base_enthalpy_ = make_piso_field_revision_identity(base_enthalpy);
  issued.base_density_ = make_piso_field_revision_identity(base_density);
  issued.base_temperature_ =
      make_piso_field_revision_identity(base_temperature);
  issued.raw_pressure_direction_ = make_piso_field_revision_identity(
      pressure_stage.pressure_direction_view_);
  issued.scaled_pressure_correction_ =
      make_piso_field_revision_identity(scaled_pressure_correction);
  issued.raw_enthalpy_direction_ =
      make_piso_field_revision_identity(raw_enthalpy_direction);
  issued.enthalpy_correction_ =
      make_piso_field_revision_identity(enthalpy_correction);
  issued.candidate_pressure_ =
      make_piso_field_revision_identity(candidate_pressure);
  issued.candidate_velocity_ =
      make_piso_field_revision_identity(candidate_velocity);
  issued.base_velocity_view_ = base_velocity;
  issued.base_pressure_view_ = base_pressure;
  issued.base_enthalpy_view_ = base_enthalpy;
  issued.base_density_view_ = base_density;
  issued.base_temperature_view_ = base_temperature;
  issued.raw_pressure_direction_view_ =
      pressure_stage.pressure_direction_view_;
  issued.scaled_pressure_correction_view_ = scaled_pressure_correction;
  issued.raw_enthalpy_direction_view_ = raw_enthalpy_direction;
  issued.enthalpy_correction_view_ = enthalpy_correction;
  issued.candidate_pressure_view_ = candidate_pressure;
  issued.candidate_velocity_view_ = candidate_velocity;
  issued.thermodynamic_candidate_ = thermodynamic_candidate;
  issued.candidate_flux_view_ = candidate_flux;
  issued.independent_species_views_ = input.independent_species;
  issued.alpha_ = pressure_stage.alpha_;
  issued.target_time_ = authority.pressure_.time;
  issued.correction_direction_ = correction_direction;
  issued.baseline_state_provenance_ = baseline_state_provenance;
  issued.baseline_mass_flux_provenance_ = baseline_flux_provenance;
  issued.candidate_state_provenance_ = candidate_state_provenance;
  issued.candidate_mass_flux_provenance_ = candidate_flux_provenance;
  issued.base_state_provenance_ = base_state_provenance;
  issued.composition_numeric_provenance_ =
      composition_numeric_provenance;
  issued.composition_binding_ = composition_binding;
  issued.independent_species_count_ = input.independent_species.size;
  issued.exact_lineage_ = exact_lineage == 0U ? 1U : exact_lineage;
  issued.scratch_binding_ = scratch == 0U ? 1U : scratch;
  issued.corrector_ = authority.corrector_;
  Status issuance = reductions.consensus(
      issued.valid() ? Status{}
                     : Status{StatusCode::invalid_plan, kPisoCoupler});
  if (!issuance) return issuance;
  impl.current_fixed_exact_lineage = issued.exact_lineage_;
  impl.current_fixed_exact_scratch = issued.scratch_binding_;
  certificate = issued;
  return {};
}

}  // namespace hundun
