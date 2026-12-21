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

using piso_detail::collective_status;
using piso_detail::double_bits;
using piso_detail::entirely_periodic;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::mix_candidate_field_values;
using piso_detail::mix_complete_view_identity;
using piso_detail::same_field_identity;
using piso_detail::same_intermediate_certificate;
using piso_detail::same_pressure_certificate;

namespace {

bool supported_fixed_open_boundary(const BoundaryPlan& boundary) noexcept {
  for (std::size_t index = 0U; index < 6U; ++index) {
    const BoundaryFacePlan* face = nullptr;
    if (!boundary.face(static_cast<CartesianFace>(index), face) ||
        face == nullptr) {
      return false;
    }
    switch (face->flow_kind) {
      case BoundaryKind::velocity_inlet:
      case BoundaryKind::mass_flow_inlet:
      case BoundaryKind::pressure_outlet:
      case BoundaryKind::zero_gradient_mass_outlet:
      case BoundaryKind::no_slip_wall:
      case BoundaryKind::moving_wall:
      case BoundaryKind::slip:
      case BoundaryKind::symmetry:
      case BoundaryKind::periodic:
        break;
      default:
        return false;
    }
  }
  return true;
}

}  // namespace

Status PressureVelocityCoupler::make_fixed_momentum_stage_authority(
    const PisoIntermediateCertificate& intermediate,
    const PressureCorrectionCertificate& pressure,
    PisoFixedMomentumStageAuthority& authority) const noexcept {
  authority = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const bool periodic_scope = entirely_periodic(*impl.boundary);
  const bool supported_scope =
      periodic_scope || supported_fixed_open_boundary(*impl.boundary);
  Status local;
  if (!supported_scope || !impl.fixed_candidate_cartesian ||
      impl.fixed_candidate_baseline == 0U ||
      impl.fixed_candidate_numeric == 0U || !impl.current.valid() ||
      !impl.current_pressure_work.valid() || !intermediate.valid() ||
      !pressure.valid() ||
      !same_intermediate_certificate(intermediate, impl.current) ||
      !same_pressure_certificate(pressure, impl.current_pressure_work) ||
      pressure.intermediate != intermediate.dependency ||
      impl.fixed_candidate_numeric_fingerprint() !=
          impl.fixed_candidate_numeric) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }
  int lowest = -1;
  const Status consensus = collective_status(
      impl.communicator, local, impl.rank, impl.size, lowest);
  if (!consensus) return consensus;

  PisoFixedMomentumStageAuthority candidate;
  candidate.issuer_ = this;
  candidate.intermediate_ = intermediate;
  candidate.pressure_ = pressure;
  candidate.baseline_ = impl.fixed_candidate_baseline;
  candidate.scope_ = periodic_scope
                         ? PisoFixedMomentumStageScope::cartesian_periodic
                         : PisoFixedMomentumStageScope::
                               cartesian_open_boundary_ibm;
  candidate.corrector_ = intermediate.corrector;
  std::uint64_t lineage =
      hash_mix(kFnvOffset, UINT64_C(0x76303466726f7a61));
  lineage = hash_mix(lineage, intermediate.dependency);
  lineage = hash_mix(lineage, pressure.state);
  lineage = hash_mix(lineage, impl.fixed_candidate_baseline);
  lineage = hash_mix(lineage, impl.fixed_candidate_numeric);
  if (candidate.scope_ ==
          PisoFixedMomentumStageScope::cartesian_open_boundary_ibm ||
      impl.immersed_interface != nullptr) {
    lineage = hash_mix(lineage, static_cast<std::uint8_t>(candidate.scope_));
    lineage = hash_mix(
        lineage, impl.pressure_boundary.certificate().semantic);
    lineage = hash_mix(
        lineage, impl.pressure_boundary.certificate().rank_local_layout);
    lineage = hash_mix(
        lineage, static_cast<std::uint8_t>(impl.pressure_reference_kind));
    lineage = hash_mix(
        lineage, double_bits(impl.current_absolute_pressure_reference));
    lineage = hash_mix(
        lineage, impl.candidate_pressure_correction_donor_fingerprint);
    lineage = hash_mix(
        lineage, impl.continuity_activity.collective_fingerprint);
    lineage = hash_mix(
        lineage, impl.immersed_interface == nullptr
                     ? PlanFingerprint{0U}
                     : impl.immersed_interface->fingerprint());
  }
  lineage = hash_mix(lineage, intermediate.corrector);
  candidate.canonical_lineage_ = lineage == 0U ? 1U : lineage;
  Status issuance = candidate.valid()
                        ? Status{}
                        : Status{StatusCode::invalid_plan, kPisoCoupler};
  int issuance_lowest = -1;
  issuance = collective_status(impl.communicator, issuance, impl.rank,
                               impl.size, issuance_lowest);
  if (!issuance) return issuance;
  authority = candidate;
  return {};
}

Status PressureVelocityCoupler::form_fixed_momentum_scaled_pressure(
    const PisoFixedMomentumStageAuthority& authority,
    ConstFieldView pressure_direction,
    const HaloEngine& candidate_correction_halo,
    double alpha, FieldView& scaled_pressure_correction,
    PisoFixedMomentumPressureStageCertificate& certificate) const noexcept {
  certificate = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const Int3 cells = impl.cells;
  const bool current_authority =
      authority.valid() && authority.issuer_ == this && impl.current.valid() &&
      impl.current_pressure_work.valid() &&
      same_intermediate_certificate(authority.intermediate_, impl.current) &&
      same_pressure_certificate(authority.pressure_,
                                impl.current_pressure_work) &&
      authority.baseline_ == impl.fixed_candidate_baseline &&
      authority.canonical_lineage_ != 0U && impl.fixed_candidate_cartesian &&
      impl.fixed_candidate_numeric_fingerprint() ==
          impl.fixed_candidate_numeric;
  const std::array<HaloFieldSpec, 1U> candidate_halo_contract{{
      {scaled_pressure_correction.field, 1U, 1U}}};
  const bool valid_views =
      detail::valid_cell_view(pressure_direction, cells, 0U, 1U, 0U) &&
      pressure_direction.field == impl.correction_field &&
      detail::valid_cell_view(as_const(scaled_pressure_correction), cells, 0U,
                              1U, 1U) &&
      scaled_pressure_correction.field != impl.correction_field &&
      pressure_direction.revision != 0U &&
      !detail::field_views_overlap(pressure_direction,
                                   as_const(scaled_pressure_correction)) &&
      !detail::field_views_overlap(as_const(scaled_pressure_correction),
                                   as_const(impl.workspace.h_by_a)) &&
      !detail::field_views_overlap(as_const(scaled_pressure_correction),
                                   as_const(impl.workspace.r_au)) &&
      candidate_correction_halo.ready() &&
      candidate_correction_halo.instance_identity() != 0U &&
      candidate_correction_halo.instance_identity() !=
          impl.correction_halo->instance_identity() &&
      candidate_correction_halo.ghost_revision(
          scaled_pressure_correction.field) !=
          scaled_pressure_correction.revision &&
      static_cast<bool>(candidate_correction_halo.validate_contract(
          impl.communicator, impl.patch,
          {candidate_halo_contract.data(), candidate_halo_contract.size()},
          impl.boundary->halo_topology()));
  Status local;
  if (!current_authority || !valid_views || !std::isfinite(alpha) ||
      alpha < 0.0 || alpha > kPressureEnergyAitkenMaximumAlpha) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }
  if (local) {
    for (std::int32_t z = 0; z < cells.z && local; ++z)
      for (std::int32_t y = 0; y < cells.y && local; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x)
          if (!std::isfinite(
                  pressure_direction.unchecked({x, y, z}, 0U))) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
  }
  int lowest = -1;
  Status consensus = collective_status(
      impl.communicator, local, impl.rank, impl.size, lowest);
  if (!consensus) return consensus;

  for (std::int32_t z = 0; z < cells.z; ++z)
    for (std::int32_t y = 0; y < cells.y; ++y)
      for (std::int32_t x = 0; x < cells.x; ++x)
        scaled_pressure_correction.unchecked({x, y, z}, 0U) =
            alpha == 0.0
                ? 0.0
                : alpha * pressure_direction.unchecked({x, y, z}, 0U);

  std::uint64_t direction_numeric =
      hash_mix(kFnvOffset, UINT64_C(0x76303466726f7a64));
  direction_numeric = mix_candidate_field_values(
      direction_numeric, pressure_direction, cells, 1U, 0);
  std::uint64_t correction_direction = hash_mix(
      authority.canonical_lineage_, UINT64_C(0x636f727264697265));
  correction_direction = hash_mix(correction_direction,
                                  pressure_direction.field);
  correction_direction = hash_mix(correction_direction, direction_numeric);
  PlanFingerprint collective_correction_direction = 0U;
  const Status direction_status = impl.collective_candidate_provenance(
      correction_direction, UINT64_C(0x636f727264697267),
      collective_correction_direction);
  if (!direction_status) return direction_status;
  std::uint64_t canonical = hash_mix(
      authority.canonical_lineage_, UINT64_C(0x7363616c65646470));
  canonical = hash_mix(canonical, double_bits(alpha));
  canonical = hash_mix(canonical, direction_numeric);
  canonical = mix_candidate_field_values(
      canonical, as_const(scaled_pressure_correction), cells, 1U, 0);
  std::uint64_t scratch =
      hash_mix(kFnvOffset, UINT64_C(0x7630347363616c65));
  scratch = mix_complete_view_identity(scratch, pressure_direction);
  scratch = mix_complete_view_identity(
      scratch, as_const(scaled_pressure_correction));
  scratch = hash_mix(scratch,
                     candidate_correction_halo.instance_identity());

  PisoFixedMomentumPressureStageCertificate candidate;
  candidate.issuer_ = this;
  candidate.stage_lineage_ = authority.canonical_lineage_;
  candidate.pressure_direction_ =
      make_piso_field_revision_identity(pressure_direction);
  candidate.scaled_pressure_correction_ = make_piso_field_revision_identity(
      as_const(scaled_pressure_correction));
  candidate.pressure_direction_view_ = pressure_direction;
  candidate.scaled_pressure_correction_view_ =
      as_const(scaled_pressure_correction);
  candidate.halo_instance_ = candidate_correction_halo.instance_identity();
  candidate.alpha_ = alpha;
  candidate.correction_direction_ = collective_correction_direction;
  candidate.canonical_lineage_ = canonical == 0U ? 1U : canonical;
  candidate.scratch_binding_ = scratch == 0U ? 1U : scratch;
  candidate.corrector_ = authority.corrector_;
  Status issuance = candidate.valid()
                        ? Status{}
                        : Status{StatusCode::invalid_plan, kPisoCoupler};
  int issuance_lowest = -1;
  issuance = collective_status(impl.communicator, issuance, impl.rank,
                               impl.size, issuance_lowest);
  if (!issuance) return issuance;
  certificate = candidate;
  return {};
}

Status PressureVelocityCoupler::stage_fixed_momentum_velocity(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumPressureStageCertificate& pressure_stage,
    const HaloEngine& candidate_correction_halo,
    ConstFieldView scaled_pressure_correction, FieldView candidate_velocity,
    PisoFixedMomentumVelocityStageCertificate& certificate) const noexcept {
  return stage_fixed_momentum_velocity_impl(
      authority, pressure_stage, candidate_correction_halo,
      scaled_pressure_correction, nullptr, candidate_velocity, certificate);
}

Status PressureVelocityCoupler::stage_fixed_momentum_velocity(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumPressureStageCertificate& pressure_stage,
    const HaloEngine& candidate_correction_halo,
    FieldView& scaled_pressure_correction, FieldView candidate_velocity,
    PisoFixedMomentumVelocityStageCertificate& certificate) const noexcept {
  return stage_fixed_momentum_velocity_impl(
      authority, pressure_stage, candidate_correction_halo,
      as_const(scaled_pressure_correction), &scaled_pressure_correction,
      candidate_velocity, certificate);
}

Status PressureVelocityCoupler::stage_fixed_momentum_velocity_impl(
    const PisoFixedMomentumStageAuthority& authority,
    const PisoFixedMomentumPressureStageCertificate& pressure_stage,
    const HaloEngine& candidate_correction_halo,
    ConstFieldView scaled_pressure_correction,
    FieldView* mutable_scaled_pressure_correction,
    FieldView candidate_velocity,
    PisoFixedMomentumVelocityStageCertificate& certificate) const noexcept {
  certificate = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const Int3 cells = impl.cells;
  std::uint64_t direction_numeric =
      hash_mix(kFnvOffset, UINT64_C(0x76303466726f7a64));
  direction_numeric = mix_candidate_field_values(
      direction_numeric, pressure_stage.pressure_direction_view_, cells, 1U,
      0);
  std::uint64_t pressure_replay = hash_mix(
      authority.canonical_lineage_, UINT64_C(0x7363616c65646470));
  pressure_replay = hash_mix(pressure_replay,
                             double_bits(pressure_stage.alpha_));
  pressure_replay = hash_mix(pressure_replay, direction_numeric);
  pressure_replay = mix_candidate_field_values(
      pressure_replay, scaled_pressure_correction, cells, 1U, 0);
  const bool current_authority =
      authority.valid() && authority.issuer_ == this &&
      pressure_stage.valid() && pressure_stage.issuer_ == this &&
      pressure_stage.stage_lineage_ == authority.canonical_lineage_ &&
      pressure_stage.corrector_ == authority.corrector_ &&
      pressure_stage.halo_instance_ ==
          candidate_correction_halo.instance_identity() &&
      same_field_identity(scaled_pressure_correction,
                          pressure_stage.scaled_pressure_correction_view_) &&
      (pressure_replay == 0U ? PlanFingerprint{1U} : pressure_replay) ==
          pressure_stage.canonical_lineage_ &&
      impl.current.valid() && impl.current_pressure_work.valid() &&
      same_intermediate_certificate(authority.intermediate_, impl.current) &&
      same_pressure_certificate(authority.pressure_,
                                impl.current_pressure_work) &&
      authority.baseline_ == impl.fixed_candidate_baseline &&
      impl.fixed_candidate_cartesian &&
      impl.fixed_candidate_numeric_fingerprint() ==
          impl.fixed_candidate_numeric;
  const bool open_scope =
      authority.scope_ ==
      PisoFixedMomentumStageScope::cartesian_open_boundary_ibm;
  const bool ibm_scope = impl.immersed_interface != nullptr;
  const std::array<HaloFieldSpec, 1U> candidate_halo_contract{{
      {scaled_pressure_correction.field, 1U, 1U}}};
  bool valid_views =
      detail::valid_cell_view(scaled_pressure_correction, cells, 0U, 1U, 1U) &&
      scaled_pressure_correction.field != impl.correction_field &&
      detail::valid_cell_view(as_const(candidate_velocity), cells, 0U, 3U,
                              0U) &&
      candidate_velocity.field != impl.boundary->velocity_field() &&
      candidate_velocity.revision != 0U &&
      candidate_correction_halo.ready() &&
      candidate_correction_halo.instance_identity() != 0U &&
      candidate_correction_halo.instance_identity() !=
          impl.correction_halo->instance_identity() &&
      static_cast<bool>(candidate_correction_halo.validate_contract(
          impl.communicator, impl.patch,
          {candidate_halo_contract.data(), candidate_halo_contract.size()},
          impl.boundary->halo_topology())) &&
      candidate_correction_halo.ghost_revision(
          scaled_pressure_correction.field) ==
          scaled_pressure_correction.revision &&
      !detail::field_views_overlap(scaled_pressure_correction,
                                   as_const(candidate_velocity)) &&
      !detail::field_views_overlap(as_const(candidate_velocity),
                                   as_const(impl.workspace.h_by_a)) &&
      !detail::field_views_overlap(as_const(candidate_velocity),
                                   as_const(impl.workspace.r_au));
  if (open_scope || ibm_scope) {
    valid_views =
        valid_views && mutable_scaled_pressure_correction != nullptr &&
        same_field_identity(
            scaled_pressure_correction,
            as_const(*mutable_scaled_pressure_correction));
  }
  if (ibm_scope) {
    valid_views =
        valid_views &&
        impl.candidate_pressure_correction_donors != nullptr &&
        impl.candidate_pressure_correction_donors->ready() &&
        impl.candidate_pressure_correction_donors !=
            impl.pressure_correction_donors &&
        impl.candidate_pressure_correction_donor_stage != 0U &&
        impl.candidate_pressure_correction_field != 0U &&
        scaled_pressure_correction.field ==
            impl.candidate_pressure_correction_field &&
        scaled_pressure_correction.ghosts.x >=
            impl.candidate_pressure_correction_donor_reach &&
        scaled_pressure_correction.ghosts.y >=
            impl.candidate_pressure_correction_donor_reach &&
        scaled_pressure_correction.ghosts.z >=
            impl.candidate_pressure_correction_donor_reach &&
        impl.candidate_pressure_correction_donor_fingerprint != 0U &&
        impl.candidate_pressure_correction_donor_fingerprint ==
            impl.candidate_pressure_correction_donors->fingerprint();
  }
  Status local;
  if (!current_authority || !valid_views)
    local = {StatusCode::invalid_plan, kPisoCoupler};
  int lowest = -1;
  Status consensus = collective_status(
      impl.communicator, local, impl.rank, impl.size, lowest);
  if (!consensus) return consensus;

  if (open_scope) {
    local = impl.pressure_boundary.fill_ghosts(
        *mutable_scaled_pressure_correction);
    consensus = collective_status(
        impl.communicator, local, impl.rank, impl.size, lowest);
    if (!consensus) return consensus;
    scaled_pressure_correction =
        as_const(*mutable_scaled_pressure_correction);
  }

  if (ibm_scope) {
    std::array<FieldView, 1U> donor_views{
        *mutable_scaled_pressure_correction};
    local = impl.candidate_pressure_correction_donors->preflight_exchange(
        impl.candidate_pressure_correction_donor_stage,
        {donor_views.data(), donor_views.size()});
    consensus = collective_status(
        impl.communicator, local, impl.rank, impl.size, lowest);
    if (!consensus) return consensus;
    local = impl.candidate_pressure_correction_donors->exchange(
        impl.candidate_pressure_correction_donor_stage,
        {donor_views.data(), donor_views.size()});
    consensus = collective_status(
        impl.communicator, local, impl.rank, impl.size, lowest);
    if (!consensus) return consensus;
    *mutable_scaled_pressure_correction = donor_views[0U];
    scaled_pressure_correction = as_const(donor_views[0U]);
  }

  if (local) {
    for (std::int32_t z = -1; z <= cells.z && local; ++z)
      for (std::int32_t y = -1; y <= cells.y && local; ++y)
        for (std::int32_t x = -1; x <= cells.x; ++x) {
          const unsigned outside =
              static_cast<unsigned>(x < 0 || x >= cells.x) +
              static_cast<unsigned>(y < 0 || y >= cells.y) +
              static_cast<unsigned>(z < 0 || z >= cells.z);
          if (outside > 1U) continue;
          if (!std::isfinite(
                  scaled_pressure_correction.unchecked({x, y, z}, 0U))) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
        }
  }
  consensus = collective_status(
      impl.communicator, local, impl.rank, impl.size, lowest);
  if (!consensus) return consensus;

  if (!open_scope && pressure_stage.alpha_ == 0.0) {
    for (std::int32_t z = 0; z < cells.z && local; ++z)
      for (std::int32_t y = 0; y < cells.y && local; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          for (std::uint8_t component = 0U; component < 3U; ++component)
            candidate_velocity.unchecked(cell, component) =
                impl.workspace.h_by_a.unchecked(cell, component);
        }
  } else {
    const std::array<ConstFieldView, 1U> reads{scaled_pressure_correction};
    const std::array<FieldView, 1U> writes{candidate_velocity};
    const KernelInvocation invocation{{reads.data(), reads.size()},
                                      {writes.data(), writes.size()},
                                      {{0, 0, 0}, cells},
                                      0U,
                                      0U,
                                      1U,
                                      0U,
                                      nullptr};
    local = cartesian_gradient(*impl.kernels, invocation);
    if (local && ibm_scope)
      local = impl.immersed_interface->correct_pressure_gradient(
          scaled_pressure_correction, candidate_velocity);
    if (local) {
      for (std::int32_t z = 0; z < cells.z && local; ++z)
        for (std::int32_t y = 0; y < cells.y && local; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x) {
            const Int3 cell{x, y, z};
            const std::size_t activity_offset =
                static_cast<std::size_t>(x) +
                static_cast<std::size_t>(cells.x) *
                    (static_cast<std::size_t>(y) +
                     static_cast<std::size_t>(cells.y) *
                         static_cast<std::size_t>(z));
            const bool active = !ibm_scope ||
                                impl.continuity_activity.cells
                                        .data[activity_offset] != 0U;
            for (std::uint8_t component = 0U; component < 3U; ++component) {
              const double value =
                  !active
                      ? 0.0
                      : (pressure_stage.alpha_ == 0.0
                             ? impl.workspace.h_by_a.unchecked(cell,
                                                               component)
                             : impl.workspace.h_by_a.unchecked(
                                   cell, component) -
                                   impl.workspace.r_au.unchecked(
                                       cell, component) *
                                       candidate_velocity.unchecked(
                                           cell, component));
              if (!std::isfinite(value)) {
                local = {StatusCode::numerical_failure, kPisoNumerical};
                break;
              }
              candidate_velocity.unchecked(cell, component) = value;
            }
            if (!local) break;
          }
    }
  }
  consensus = collective_status(
      impl.communicator, local, impl.rank, impl.size, lowest);
  if (!consensus) return consensus;

  std::uint64_t canonical = hash_mix(
      pressure_stage.canonical_lineage_, UINT64_C(0x76656c6f63697479));
  if (open_scope || ibm_scope) {
    canonical = hash_mix(
        canonical, impl.candidate_pressure_correction_donor_fingerprint);
    canonical = hash_mix(
        canonical, impl.candidate_pressure_correction_donor_stage);
    canonical = hash_mix(
        canonical, impl.candidate_pressure_correction_donor_reach);
    canonical = hash_mix(canonical,
                         ibm_scope ? impl.immersed_interface->fingerprint()
                                   : PlanFingerprint{0U});
    canonical = hash_mix(
        canonical, impl.continuity_activity.collective_fingerprint);
  }
  canonical = mix_candidate_field_values(
      canonical, scaled_pressure_correction, cells, 1U, 1);
  canonical = mix_candidate_field_values(
      canonical, as_const(candidate_velocity), cells, 3U, 0);
  std::uint64_t candidate_velocity_numeric =
      hash_mix(kFnvOffset, UINT64_C(0x63616e6476656c6e));
  candidate_velocity_numeric = mix_candidate_field_values(
      candidate_velocity_numeric, as_const(candidate_velocity), cells, 3U,
      0);
  std::uint64_t scratch =
      hash_mix(kFnvOffset, UINT64_C(0x76303466726f7a73));
  scratch = mix_complete_view_identity(scratch, scaled_pressure_correction);
  scratch = hash_mix(scratch,
                     candidate_correction_halo.instance_identity());
  if (open_scope || ibm_scope)
    scratch = hash_mix(
        scratch, impl.candidate_pressure_correction_donor_fingerprint);
  scratch =
      mix_complete_view_identity(scratch, as_const(candidate_velocity));

  PisoFixedMomentumVelocityStageCertificate candidate;
  candidate.issuer_ = this;
  candidate.stage_lineage_ = authority.canonical_lineage_;
  candidate.pressure_stage_lineage_ = pressure_stage.canonical_lineage_;
  candidate.scaled_pressure_correction_ =
      make_piso_field_revision_identity(scaled_pressure_correction);
  candidate.candidate_velocity_ =
      make_piso_field_revision_identity(as_const(candidate_velocity));
  candidate.scaled_pressure_correction_view_ = scaled_pressure_correction;
  candidate.candidate_velocity_view_ = as_const(candidate_velocity);
  candidate.correction_halo_ = &candidate_correction_halo;
  candidate.halo_instance_ = candidate_correction_halo.instance_identity();
  candidate.halo_ghost_revision_ = candidate_correction_halo.ghost_revision(
      scaled_pressure_correction.field);
  candidate.candidate_donor_fingerprint_ =
      open_scope ? impl.candidate_pressure_correction_donor_fingerprint : 0U;
  candidate.candidate_donor_stage_ =
      open_scope ? impl.candidate_pressure_correction_donor_stage : 0U;
  candidate.candidate_donor_field_ =
      open_scope ? impl.candidate_pressure_correction_field : 0U;
  candidate.candidate_donor_reach_ =
      open_scope ? impl.candidate_pressure_correction_donor_reach : 0U;
  candidate.ibm_geometry_fingerprint_ =
      open_scope && impl.immersed_interface != nullptr
          ? impl.immersed_interface->fingerprint()
          : 0U;
  candidate.candidate_velocity_numeric_ =
      candidate_velocity_numeric == 0U ? 1U : candidate_velocity_numeric;
  candidate.alpha_ = pressure_stage.alpha_;
  candidate.canonical_lineage_ = canonical == 0U ? 1U : canonical;
  candidate.scratch_binding_ = scratch == 0U ? 1U : scratch;
  candidate.corrector_ = authority.corrector_;
  Status issuance = candidate.valid()
                        ? Status{}
                        : Status{StatusCode::invalid_plan, kPisoCoupler};
  int issuance_lowest = -1;
  issuance = collective_status(impl.communicator, issuance, impl.rank,
                               impl.size, issuance_lowest);
  if (!issuance) return issuance;
  certificate = candidate;
  return {};
}

}  // namespace hundun
