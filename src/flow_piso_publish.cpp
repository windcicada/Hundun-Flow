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

using piso_detail::ThermophysicalBoundaryTokens;
using piso_detail::candidate_composition_numeric_local_provenance;
using piso_detail::collective_status;
using piso_detail::double_bits;
using piso_detail::entirely_periodic;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCollective;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::kPisoSolve;
using piso_detail::same_bdf_coefficients;
using piso_detail::same_field_identity;
using piso_detail::same_piso_field_revision_identity;
using piso_detail::same_pressure_reference_certificate;
using piso_detail::same_state_correction_certificate;
using piso_detail::semantic_composition_rank_local_binding;
using piso_detail::thermophysical_boundary_tokens;

Status PressureVelocityCoupler::inspect_corrected_pending(
    const PisoStateCorrectionCertificate& correction,
    const PendingFaceFluxView& pending_flux,
    ConstFaceFluxView& view) const noexcept {
  view = {};
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const Impl::CorrectedPendingAuthority& authority = impl.corrected_pending;
  const PisoStateCorrectionCertificate& expected = authority.correction;
  const bool same_correction =
      correction.valid() && correction.corrector == 2U &&
      same_state_correction_certificate(correction, expected);
  const bool valid =
      same_correction && authority.view == &pending_flux &&
      pending_flux.valid() && pending_flux.writer_ != nullptr &&
      pending_flux.storage_ != nullptr &&
      pending_flux.writer_ == authority.writer &&
      pending_flux.storage_ == authority.storage &&
      pending_flux.revision_ == authority.revision &&
      pending_flux.revision_ == correction.face_flux &&
      pending_flux.writer_identity_ == authority.writer_identity &&
      pending_flux.attempt_identity_ == authority.attempt_identity;
  if (!valid) return {StatusCode::invalid_plan, kPisoCoupler};

  ConstFaceFluxView candidate{as_const(pending_flux.x_),
                              as_const(pending_flux.y_),
                              as_const(pending_flux.z_),
                              pending_flux.revision_, {}};
  FaceFluxCertificate& flux_certificate = candidate.certificate;
  flux_certificate.revision_ = pending_flux.revision_;
  flux_certificate.authority_ = pending_flux.writer_identity_;
  flux_certificate.storage_ = candidate.x.storage_identity;
  flux_certificate.revision_domain_ = candidate.x.revision_domain;
  flux_certificate.x_base_ = candidate.x.base;
  flux_certificate.y_base_ = candidate.y.base;
  flux_certificate.z_base_ = candidate.z.base;
  flux_certificate.x_stride_y_ = candidate.x.stride_y;
  flux_certificate.x_stride_z_ = candidate.x.stride_z;
  flux_certificate.y_stride_y_ = candidate.y.stride_y;
  flux_certificate.y_stride_z_ = candidate.y.stride_z;
  flux_certificate.z_stride_y_ = candidate.z.stride_y;
  flux_certificate.z_stride_z_ = candidate.z.stride_z;
  flux_certificate.cells_ = impl.cells;
  if (!flux_certificate.matches(candidate))
    return {StatusCode::invalid_plan, kPisoCoupler};
  view = candidate;
  return {};
}

Status PressureVelocityCoupler::audit_pending_final(
    const PisoTerminalAuditInput& input,
    const PendingFaceFluxView& pending_flux,
    ReductionEngine& reductions,
    PisoAttemptReport& report,
    PisoTerminalCertificate& certificate,
    Status prerequisite) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  impl.terminal = {};
  Status reduction_binding =
      reductions.validate_communicator(impl.communicator);
  int reduction_binding_lowest = -1;
  reduction_binding = collective_status(
      impl.communicator, reduction_binding, impl.rank, impl.size,
      reduction_binding_lowest);
  if (!reduction_binding) return reduction_binding;
  const Int3 cells = impl.cells;
  ConstFaceFluxView flux;
  flux.x = as_const(pending_flux.x_);
  flux.y = as_const(pending_flux.y_);
  flux.z = as_const(pending_flux.z_);
  flux.revision = pending_flux.revision_;
  const bool bdf2 = input.bdf.order == 2U;
  const bool empty_previous =
      input.density_previous.base == nullptr &&
      input.density_previous.revision == 0U &&
      input.density_previous.storage_identity == 0U &&
      input.density_previous.revision_domain == 0U;
  const bool closed = input.pressure_reference.kind ==
                      PressureReferenceKind::closed_mass;
  const std::size_t local_cell_count =
      static_cast<std::size_t>(cells.x) * cells.y * cells.z;
  const bool valid_active =
      input.active.size == 0U ||
      (input.active.data != nullptr && input.active.size == local_cell_count);
  const BoundaryThermophysicalGhostContext thermophysical_context{
      input.pressure_reference.time,
      impl.pressure_boundary.certificate().geometry_fingerprint,
      input.pressure_reference.pressure_reference,
      impl.pressure_boundary.certificate().source_revision,
      BoundaryThermophysicalGhostPhase::terminal};
  ThermophysicalBoundaryTokens thermophysical_boundary;
  const bool valid_source_lineage =
      impl.terminal_lineage_source.valid() &&
      impl.terminal_lineage_source.corrector == 2U &&
      input.correction.thermophysical_boundary_semantics ==
          impl.terminal_lineage_source.thermophysical_boundary_semantics &&
      input.correction.thermophysical_boundary_target ==
          impl.terminal_lineage_source.thermophysical_boundary_target &&
      input.correction.thermophysical_boundary_rank_local_binding ==
          impl.terminal_lineage_source
              .thermophysical_boundary_rank_local_binding &&
      input.correction.thermophysical_boundary_collective_lineage ==
          impl.terminal_lineage_source
              .thermophysical_boundary_collective_lineage &&
      input.correction.thermophysical_boundary_rank_local_lineage ==
          impl.terminal_lineage_source
              .thermophysical_boundary_rank_local_lineage;
  const bool valid_thermophysical_boundary =
      thermophysical_boundary_tokens(
          *impl.boundary, thermophysical_context,
          input.thermophysical_boundary, input.density,
          impl.thermodynamics, impl.transport,
          impl.kernels->physical_inlet_material_enabled(),
          thermophysical_boundary) &&
      (entirely_periodic(*impl.boundary) ||
       same_field_identity(
           input.thermophysical_boundary.binding.pressure_perturbation,
           input.pressure_perturbation)) &&
      thermophysical_boundary.semantics ==
          input.correction.thermophysical_boundary_semantics &&
      (closed ||
       (thermophysical_boundary.collective_lineage ==
            input.correction.thermophysical_boundary_collective_lineage &&
        thermophysical_boundary.rank_local_lineage ==
            input.correction.thermophysical_boundary_rank_local_lineage)) &&
      valid_source_lineage;
  const Span<const ConstFieldView> terminal_species =
      input.thermophysical_boundary.binding.independent_species;
  const bool correction_has_composition =
      input.correction.composition_numeric_provenance != 0U;
  bool valid_terminal_species =
      (terminal_species.size == 0U || terminal_species.data != nullptr);
  if (correction_has_composition)
    valid_terminal_species =
        valid_terminal_species &&
        input.correction.independent_species_count == terminal_species.size &&
        terminal_species.size == impl.independent_species_count &&
        (terminal_species.size == 0U ||
         impl.independent_species_semantic_fields != nullptr);
  for (std::size_t species = 0U;
       species < terminal_species.size && valid_terminal_species; ++species)
    valid_terminal_species =
        detail::valid_cell_view(terminal_species.data[species], cells, 0U,
                                1U, 0U) &&
        (!correction_has_composition ||
         terminal_species.data[species].field ==
             impl.independent_species_semantic_fields[species]);
  const PlanFingerprint terminal_composition_numeric =
      valid_terminal_species
          ? candidate_composition_numeric_local_provenance(terminal_species,
                                                           cells)
          : PlanFingerprint{};
  const PlanFingerprint terminal_composition_binding =
      valid_terminal_species
          ? semantic_composition_rank_local_binding(terminal_species)
          : PlanFingerprint{};
  const bool valid_terminal_composition =
      valid_terminal_species &&
      (!correction_has_composition ||
       terminal_composition_numeric ==
               input.correction.composition_numeric_provenance) &&
      (!correction_has_composition ||
       terminal_composition_binding ==
           input.correction.composition_rank_local_binding);
  const Impl::CorrectedPendingAuthority& corrected_pending =
      impl.corrected_pending;
  const bool valid_corrected_pending =
      same_state_correction_certificate(
          input.correction, corrected_pending.correction) &&
      corrected_pending.view == &pending_flux && pending_flux.valid() &&
      pending_flux.writer_ != nullptr && pending_flux.storage_ != nullptr &&
      pending_flux.writer_ == corrected_pending.writer &&
      pending_flux.storage_ == corrected_pending.storage &&
      pending_flux.revision_ == corrected_pending.revision &&
      pending_flux.writer_identity_ == corrected_pending.writer_identity &&
      pending_flux.attempt_identity_ == corrected_pending.attempt_identity &&
      input.active.data == corrected_pending.active_cells.data &&
      input.active.size == corrected_pending.active_cells.size &&
      corrected_pending.activity_local_fingerprint ==
          impl.continuity_activity.local_fingerprint &&
      corrected_pending.activity_collective_fingerprint ==
          impl.continuity_activity.collective_fingerprint &&
      (input.correction.closure != PisoStateClosure::exact_eos ||
       input.pressure_reference.kind != PressureReferenceKind::closed_mass ||
       same_piso_field_revision_identity(
           corrected_pending.pressure_compressibility,
           input.drho_dp_h_y));
  const bool valid =
      detail::valid_mass_source(input.mass_source, impl.mass_source_identity,
                                input.pressure_reference.time, cells) &&
      detail::same_mass_source(input.mass_source, impl.current_mass_source) &&
      input.correction.valid() && input.correction.corrector == 2U &&
      input.correction.plan == impl.fingerprint &&
      input.correction.face_flux == pending_flux.revision_ &&
      input.pressure_reference.valid() &&
      input.pressure_reference.plan == impl.pressure_reference_plan &&
      input.pressure_reference.kind == impl.pressure_reference_kind &&
      same_pressure_reference_certificate(
          input.pressure_reference,
          input.correction.output_pressure_reference) &&
      ((closed && impl.pressure_gauge ==
                       PressureGauge::compressibility_weighted_zero_mean) ||
       (!closed && impl.pressure_gauge ==
                        PressureGauge::absolute_boundary_dirichlet)) &&
      pending_flux.valid() && pending_flux.writer_ != nullptr &&
      pending_flux.storage_ != nullptr &&
      detail::valid_flux_view(flux, cells, pending_flux.revision_) &&
      detail::valid_bdf_coefficients(input.bdf) && input.bdf.a0 > 0.0 &&
      valid_corrected_pending &&
      detail::valid_cell_view(input.density, cells, 0U, 1U, 0U) &&
      detail::valid_cell_view(input.eos_density, cells, 0U, 1U, 0U) &&
      detail::valid_cell_view(input.density_accepted, cells, 0U, 1U, 0U) &&
      (bdf2
           ? detail::valid_cell_view(input.density_previous, cells, 0U, 1U,
                                     0U)
           : empty_previous) &&
      detail::valid_cell_view(input.pressure_perturbation, cells, 0U, 1U,
                              0U) &&
      (!closed || detail::valid_cell_view(input.drho_dp_h_y, cells, 0U, 1U,
                                          0U)) &&
      input.density.revision == input.correction.density &&
      input.pressure_perturbation.revision == input.correction.pressure &&
      std::isfinite(input.boundary_closure_residual) &&
      input.boundary_closure_residual >= 0.0 &&
      std::isfinite(input.energy_residual) && input.energy_residual >= 0.0 &&
      std::isfinite(input.step_dt) && input.step_dt > 0.0 &&
      same_bdf_coefficients(input.bdf, impl.fixed_candidate_bdf) &&
      detail::bdf_matches_time_step(input.bdf, input.step_dt) &&
      std::isfinite(input.convective_cfl_limit) &&
      input.convective_cfl_limit > 0.0 && valid_cfl_definition(input.convective_cfl_definition) &&
      valid_active &&
      valid_thermophysical_boundary &&
      valid_terminal_composition &&
      (!closed || (std::isfinite(input.closed_mass_target) &&
                   input.closed_mass_target > 0.0));
  const auto face_offset = [](Int3 shape, Int3 face) noexcept {
    return static_cast<std::size_t>(face.x) +
           static_cast<std::size_t>(shape.x) *
               (static_cast<std::size_t>(face.y) +
                static_cast<std::size_t>(shape.y) *
                    static_cast<std::size_t>(face.z));
  };
  double local_max[7]{};
  double local_sum[5]{};
  std::array<ReductionMaximumLocation, 3U> local_cfl_winners{};
  Int3 local_continuity_cell{};
  bool local_continuity_location_valid = false;
  local_max[3U] = input.boundary_closure_residual;
  local_max[4U] = input.energy_residual;
  local_sum[4U] = static_cast<double>(input.boundary_closure_samples);
  Status local = prerequisite;
  if (local && !valid)
    local = {StatusCode::invalid_plan, kPisoCoupler};
  if (local) {
    for (std::int32_t iz = 0; iz < cells.z; ++iz) {
      for (std::int32_t iy = 0; iy < cells.y; ++iy) {
        for (std::int32_t ix = 0; ix < cells.x; ++ix) {
          const Int3 cell{ix, iy, iz};
          const std::size_t flat =
              static_cast<std::size_t>(ix) +
              static_cast<std::size_t>(cells.x) *
                  (static_cast<std::size_t>(iy) +
                   static_cast<std::size_t>(cells.y) * iz);
          if (input.active.size != 0U) {
            if (input.active.data[flat] > 1U) {
              local = {StatusCode::invalid_plan, kPisoCoupler};
              continue;
            }
            if (input.active.data[flat] == 0U) continue;
          }
          const double rho = input.density.unchecked(cell, 0U);
          const double eos = input.eos_density.unchecked(cell, 0U);
          const double rho_n = input.density_accepted.unchecked(cell, 0U);
          const double rho_nm1 =
              bdf2 ? input.density_previous.unchecked(cell, 0U) : 0.0;
          const double pi = input.pressure_perturbation.unchecked(cell, 0U);
          const double volume = detail::cell_volume(*impl.kernels, cell);
          const double fxm = flux.x.unchecked(cell);
          const double fxp = flux.x.unchecked({ix + 1, iy, iz});
          const double fym = flux.y.unchecked(cell);
          const double fyp = flux.y.unchecked({ix, iy + 1, iz});
          const double fzm = flux.z.unchecked(cell);
          const double fzp = flux.z.unchecked({ix, iy, iz + 1});
          const auto fixed_source = [&](CartesianAxis axis, Int3 face,
                                        double value) noexcept {
            double expected = 0.0;
            return impl.immersed_interface != nullptr &&
                impl.immersed_interface->prescribed_face_flux(axis, face, expected) &&
                value == expected;
          };
          const double compressibility =
              closed ? input.drho_dp_h_y.unchecked(cell, 0U) : 0.0;
          double eos_residual = 0.0;
          double continuity_residual = 0.0;
          double mass_contribution = 0.0;
          double volume_contribution = 0.0;
          double absolute_pi = 0.0;
          double compressibility_moment = 0.0;
          double compressibility_weight = 0.0;
          const bool inactive_xm =
              impl.continuity_activity.x_faces.size != 0U &&
              impl.continuity_activity.x_faces
                      .data[face_offset(flux.x.extents, cell)] == 0U;
          const bool inactive_xp =
              impl.continuity_activity.x_faces.size != 0U &&
              impl.continuity_activity.x_faces
                      .data[face_offset(flux.x.extents,
                                        {ix + 1, iy, iz})] == 0U;
          const bool inactive_ym =
              impl.continuity_activity.y_faces.size != 0U &&
              impl.continuity_activity.y_faces
                      .data[face_offset(flux.y.extents, cell)] == 0U;
          const bool inactive_yp =
              impl.continuity_activity.y_faces.size != 0U &&
              impl.continuity_activity.y_faces
                      .data[face_offset(flux.y.extents,
                                        {ix, iy + 1, iz})] == 0U;
          const bool inactive_zm =
              impl.continuity_activity.z_faces.size != 0U &&
              impl.continuity_activity.z_faces
                      .data[face_offset(flux.z.extents, cell)] == 0U;
          const bool inactive_zp =
              impl.continuity_activity.z_faces.size != 0U &&
              impl.continuity_activity.z_faces
                      .data[face_offset(flux.z.extents,
                                        {ix, iy, iz + 1})] == 0U;
          const bool source_xm = inactive_xm && fixed_source(CartesianAxis::x, cell, fxm);
          const bool source_xp = inactive_xp && fixed_source(CartesianAxis::x, {ix + 1, iy, iz}, fxp);
          const bool source_ym = inactive_ym && fixed_source(CartesianAxis::y, cell, fym);
          const bool source_yp = inactive_yp && fixed_source(CartesianAxis::y, {ix, iy + 1, iz}, fyp);
          const bool source_zm = inactive_zm && fixed_source(CartesianAxis::z, cell, fzm);
          const bool source_zp = inactive_zp && fixed_source(CartesianAxis::z, {ix, iy, iz + 1}, fzp);
          if (!std::isfinite(rho) || !(rho > 0.0) ||
              !std::isfinite(volume) || !(volume > 0.0) ||
              !std::isfinite(fxm) || !std::isfinite(fxp) ||
              !std::isfinite(fym) || !std::isfinite(fyp) ||
              !std::isfinite(fzm) || !std::isfinite(fzp)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            continue;
          }
          // A prescribed inlet carries physical mass across a pressure-graph
          // cut. Only its exact prescribed source value may be nonzero there; the
          // cut remains inactive for pressure correction but counts in CFL.
          if ((inactive_xm && fxm != 0.0 && !source_xm) ||
              (inactive_xp && fxp != 0.0 && !source_xp) ||
              (inactive_ym && fym != 0.0 && !source_ym) ||
              (inactive_yp && fyp != 0.0 && !source_yp) ||
              (inactive_zm && fzm != 0.0 && !source_zm) ||
              (inactive_zp && fzp != 0.0 && !source_zp)) {
            local = {StatusCode::invalid_plan, kPisoCoupler};
            continue;
          }
          const std::array<double, 6U> cell_flux{{
              fxm, fxp, fym, fyp, fzm, fzp}};
          const std::array<std::uint8_t, 6U> cell_active{{
              static_cast<std::uint8_t>(!inactive_xm || source_xm),
              static_cast<std::uint8_t>(!inactive_xp || source_xp),
              static_cast<std::uint8_t>(!inactive_ym || source_ym),
              static_cast<std::uint8_t>(!inactive_yp || source_yp),
              static_cast<std::uint8_t>(!inactive_zm || source_zm),
              static_cast<std::uint8_t>(!inactive_zp || source_zp),
          }};
          detail::CellConvectiveCflResult cell_cfl;
          const detail::CellConvectiveCflStatus cell_cfl_status =
              detail::evaluate_cell_convective_cfl(
                  rho, volume, cell_flux, cell_active, input.step_dt,
                  cell_cfl);
          if (cell_cfl_status != detail::CellConvectiveCflStatus::success) {
            const bool authority_failure =
                cell_cfl_status == detail::CellConvectiveCflStatus::
                                       inactive_nonzero_flux ||
                cell_cfl_status ==
                    detail::CellConvectiveCflStatus::invalid_activity;
            local = {authority_failure ? StatusCode::invalid_plan
                                       : StatusCode::numerical_failure,
                     authority_failure ? kPisoCoupler : kPisoNumerical};
            continue;
          }
          if (hf_reference_common_terminal_cell_v2(
                  rho, eos, rho_n, rho_nm1, volume, input.bdf.a0,
                  input.bdf.a1, input.bdf.a2, fxm, fxp, fym, fyp, fzm, fzp,
                  detail::mass_source_rate(input.mass_source, cell),
                  pi, closed ? 1 : 0, compressibility, &eos_residual,
                  &continuity_residual, &mass_contribution,
                  &volume_contribution, &absolute_pi,
                  &compressibility_moment, &compressibility_weight) != 0) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            continue;
          }
          // Record only the local location during the normal audit pass.
          // The detailed continuity witness is reconstructed from this one
          // cell only after the global continuity gate has failed.
          if (!local_continuity_location_valid ||
              continuity_residual > local_max[1U]) {
            local_continuity_cell = cell;
            local_continuity_location_valid = true;
          }
          local_max[0U] = std::max(local_max[0U], eos_residual);
          local_max[1U] = std::max(local_max[1U], continuity_residual);
          local_max[2U] = std::max(local_max[2U], absolute_pi);
          local_max[5U] = std::max(local_max[5U], cell_cfl.out);
          local_max[6U] =
              std::max(local_max[6U], cell_cfl.absolute);
          const Int3 global_cell{impl.patch.begin.x + cell.x,
                                 impl.patch.begin.y + cell.y,
                                 impl.patch.begin.z + cell.z};
          const Int3 global_cells = impl.geometry->global_cells();
          const std::uint64_t global_linear =
              static_cast<std::uint64_t>(global_cell.x) +
              static_cast<std::uint64_t>(global_cells.x) *
                  (static_cast<std::uint64_t>(global_cell.y) +
                   static_cast<std::uint64_t>(global_cells.y) *
                       static_cast<std::uint64_t>(global_cell.z));
          const std::array<double, 7U> payload{{
              cell_cfl.out, cell_cfl.absolute, cell_cfl.density_volume,
              cell_cfl.outgoing_mass_flow, cell_cfl.absolute_mass_flow,
              cell_cfl.directional_max, cell_cfl.maximum_face_mass_flow}};
          const auto select_winner = [&](std::size_t index,
                                         double value) noexcept {
            ReductionMaximumLocation& winner = local_cfl_winners[index];
            if (!winner.valid || value > winner.value ||
                (value == winner.value &&
                 global_linear < winner.global_location)) {
              winner.valid = true;
              winner.value = value;
              winner.global_location = global_linear;
              winner.rank = impl.rank;
              winner.payload = payload;
            }
          };
          select_winner(0U, cell_cfl.out);
          select_winner(1U, cell_cfl.absolute);
          select_winner(2U, cell_cfl.directional_max);
          local_sum[0U] += mass_contribution;
          local_sum[1U] += volume_contribution;
          local_sum[2U] += compressibility_moment;
          local_sum[3U] += compressibility_weight;
        }
      }
    }
  }
  double global_max[7]{};
  Status status = reductions.checked_max({local_max, 7U},
                                         {global_max, 7U}, local);
  if (!status) {
    return status;
  }
  std::array<ReductionMaximumLocation, 3U> global_cfl_winners{};
  status = reductions.checked_max_locations(
      {local_cfl_winners.data(), local_cfl_winners.size()},
      {global_cfl_winners.data(), global_cfl_winners.size()});
  if (!status) return status;
  if (global_cfl_winners[0U].value != global_max[5U] ||
      global_cfl_winners[1U].value != global_max[6U]) {
    return {StatusCode::numerical_failure, kPisoNumerical};
  }
  double global_sum[5]{};
  status = reductions.checked_sum({local_sum, 5U}, {global_sum, 5U});
  if (!status) {
    return status;
  }
  if (!closed && (!(global_sum[4U] >= 1.0) ||
                  !std::isfinite(global_sum[4U]))) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  double mass_residual = 0.0;
  double gauge_residual = 0.0;
  if (hf_reference_common_terminal_finalize_v1(
          closed ? 1 : 0, global_sum[0U], global_sum[1U],
          input.closed_mass_target, global_sum[2U], global_sum[3U],
          global_max[2U], global_max[3U], &mass_residual,
          &gauge_residual) != 0) {
    return {StatusCode::numerical_failure, kPisoNumerical};
  }
  PisoContinuityWitness global_continuity_witness;
  if (global_max[1U] > impl.continuity_tolerance) {
    PisoContinuityWitness local_continuity_witness;
    if (local_continuity_location_valid) {
      const Int3 cell = local_continuity_cell;
      const double rho = input.density.unchecked(cell, 0U);
      const double rho_n = input.density_accepted.unchecked(cell, 0U);
      const double rho_nm1 =
          bdf2 ? input.density_previous.unchecked(cell, 0U) : 0.0;
      const double volume = detail::cell_volume(*impl.kernels, cell);
      const double fxm = flux.x.unchecked(cell);
      const double fxp = flux.x.unchecked({cell.x + 1, cell.y, cell.z});
      const double fym = flux.y.unchecked(cell);
      const double fyp = flux.y.unchecked({cell.x, cell.y + 1, cell.z});
      const double fzm = flux.z.unchecked(cell);
      const double fzp = flux.z.unchecked({cell.x, cell.y, cell.z + 1});
      const double unsteady =
          volume * (input.bdf.a0 * rho + input.bdf.a1 * rho_n +
                    input.bdf.a2 * rho_nm1 - detail::mass_source_rate(input.mass_source, cell));
      const double divergence =
          (fxp - fxm) + (fyp - fym) + (fzp - fzm);
      const double scale =
          std::abs(volume * input.bdf.a0 * rho) +
          std::abs(volume * input.bdf.a1 * rho_n) +
          std::abs(volume * input.bdf.a2 * rho_nm1) + std::abs(fxm) +
          std::abs(fxp) + std::abs(fym) + std::abs(fyp) + std::abs(fzm) +
          std::abs(fzp) + std::abs(volume * detail::mass_source_rate(input.mass_source, cell));
      const Int3 global{impl.patch.begin.x + cell.x,
                        impl.patch.begin.y + cell.y,
                        impl.patch.begin.z + cell.z};
      const Int3 global_cells = impl.geometry->global_cells();
      const std::uint64_t global_cell =
          static_cast<std::uint64_t>(global.x) +
          static_cast<std::uint64_t>(global_cells.x) *
              (static_cast<std::uint64_t>(global.y) +
               static_cast<std::uint64_t>(global_cells.y) *
                   static_cast<std::uint64_t>(global.z));
      local_continuity_witness = {
          true,
          global_cell,
          global,
          impl.rank,
          local_max[1U],
          unsteady + divergence,
          unsteady,
          divergence,
          scale,
          rho,
          rho_n,
          rho_nm1,
          {fxm, fxp, fym, fyp, fzm, fzp},
          global.x == 0 || global.y == 0 || global.z == 0 ||
              global.x + 1 == global_cells.x ||
              global.y + 1 == global_cells.y ||
              global.z + 1 == global_cells.z};
    }
    struct MaxLocation {
      double value;
      int rank;
    } local_location{local_continuity_witness.valid
                         ? local_continuity_witness.normalized_residual
                         : -1.0,
                     impl.rank},
        global_location{};
    if (MPI_Allreduce(&local_location, &global_location, 1, MPI_DOUBLE_INT,
                      MPI_MAXLOC, impl.communicator) != MPI_SUCCESS ||
        global_location.rank < 0 || global_location.rank >= impl.size) {
      return {StatusCode::mpi_failure, kPisoCollective};
    }
    if (impl.rank == global_location.rank)
      global_continuity_witness = local_continuity_witness;
    if (MPI_Bcast(&global_continuity_witness,
                  static_cast<int>(sizeof(global_continuity_witness)),
                  MPI_BYTE, global_location.rank,
                  impl.communicator) != MPI_SUCCESS) {
      return {StatusCode::mpi_failure, kPisoCollective};
    }
  }
  const Int3 global_cells = impl.geometry->global_cells();
  const auto cfl_witness = [&](const ReductionMaximumLocation& winner) {
    ConvectiveCflFailureWitness witness;
    if (!winner.valid || global_cells.x <= 0 || global_cells.y <= 0 ||
        global_cells.z <= 0)
      return witness;
    std::uint64_t remainder = winner.global_location;
    const std::uint64_t plane =
        static_cast<std::uint64_t>(global_cells.x) *
        static_cast<std::uint64_t>(global_cells.y);
    const std::uint64_t z = remainder / plane;
    remainder -= z * plane;
    const std::uint64_t y =
        remainder / static_cast<std::uint64_t>(global_cells.x);
    const std::uint64_t x =
        remainder - y * static_cast<std::uint64_t>(global_cells.x);
    if (x >= static_cast<std::uint64_t>(global_cells.x) ||
        y >= static_cast<std::uint64_t>(global_cells.y) ||
        z >= static_cast<std::uint64_t>(global_cells.z))
      return witness;
    witness.valid = true;
    witness.global_cell = {static_cast<std::int32_t>(x),
                           static_cast<std::int32_t>(y),
                           static_cast<std::int32_t>(z)};
    witness.rank = winner.rank;
    witness.out = winner.payload[0U];
    witness.absolute = winner.payload[1U];
    witness.density_volume = winner.payload[2U];
    witness.outgoing_mass_flow = winner.payload[3U];
    witness.absolute_mass_flow = winner.payload[4U];
    witness.directional = winner.payload[5U];
    witness.maximum_face_mass_flow = winner.payload[6U];
    return witness;
  };
  CommittedConvectiveCflCertificate committed_cfl;
  committed_cfl.plan = impl.fingerprint;
  committed_cfl.correction_state = input.correction.state;
  committed_cfl.density = input.density.revision;
  committed_cfl.final_flux = pending_flux.revision_;
  committed_cfl.density_storage = input.density.storage_identity;
  committed_cfl.density_revision_domain = input.density.revision_domain;
  committed_cfl.face_flux_storage = flux.x.storage_identity;
  committed_cfl.face_flux_revision_domain = flux.x.revision_domain;
  committed_cfl.density_view_identity = {input.density};
  committed_cfl.face_flux_view_identity = {flux};
  committed_cfl.activity_collective =
      impl.continuity_activity.collective_fingerprint;
  committed_cfl.dt = input.step_dt;
  committed_cfl.out_max = global_max[5U];
  committed_cfl.absolute_max = global_max[6U];
  committed_cfl.limit = input.convective_cfl_limit;
  committed_cfl.definition = input.convective_cfl_definition;
  committed_cfl.directional_max = global_cfl_winners[2U].value;
  committed_cfl.directional_winner = cfl_witness(global_cfl_winners[2U]);
  committed_cfl.out_winner = cfl_witness(global_cfl_winners[0U]);
  committed_cfl.absolute_winner = cfl_witness(global_cfl_winners[1U]);
  constexpr double kCommittedCflRoundoffSlack =
      64.0 * std::numeric_limits<double>::epsilon();
  if (committed_cfl.out_max >
      committed_cfl.limit * (1.0 + kCommittedCflRoundoffSlack)) {
    committed_cfl.failure_witness.valid = true;
    committed_cfl.failure_witness.out_winner = committed_cfl.out_winner;
    committed_cfl.failure_witness.absolute_winner =
        committed_cfl.absolute_winner;
  }
  if (!committed_cfl.valid())
    return {StatusCode::numerical_failure, kPisoNumerical};
  PisoAttemptReport candidate_report = report;
  candidate_report.eos_residual = global_max[0U];
  candidate_report.continuity_residual = global_max[1U];
  candidate_report.energy_residual = global_max[4U];
  candidate_report.closed_mass_residual = mass_residual;
  candidate_report.gauge_residual = gauge_residual;
  candidate_report.committed_convective_cfl_out_max = global_max[5U];
  candidate_report.committed_convective_cfl_abs_max = global_max[6U];
  candidate_report.committed_convective_cfl_limit =
      input.convective_cfl_limit;
  candidate_report.committed_convective_cfl = committed_cfl;
  candidate_report.final_flux_revision = pending_flux.revision_;
  candidate_report.continuity_witness = global_continuity_witness;
  report = candidate_report;
  int accepted = hf_reference_common_terminal_accept_v1(
      global_max[0U], global_max[1U], mass_residual, gauge_residual,
      impl.eos_tolerance, impl.continuity_tolerance,
      impl.closed_mass_tolerance, impl.gauge_tolerance);
  if (accepted > 0 && impl.energy_tolerance > 0.0 &&
      global_max[4U] > impl.energy_tolerance)
    accepted = 0;
  if (accepted < 0) {
    return {StatusCode::numerical_failure, kPisoNumerical};
  }
  if (accepted == 0) {
    return {StatusCode::rejected_step, kPisoSolve};
  }
  std::uint64_t audit = kFnvOffset;
  audit = hash_mix(audit, input.correction.state);
  audit = hash_mix(audit, pending_flux.revision_);
  audit = hash_mix(audit, double_bits(global_max[0U]));
  audit = hash_mix(audit, double_bits(global_max[1U]));
  audit = hash_mix(audit, double_bits(global_max[4U]));
  audit = hash_mix(audit, double_bits(mass_residual));
  audit = hash_mix(audit, double_bits(gauge_residual));
  audit = hash_mix(audit, double_bits(input.step_dt));
  audit = hash_mix(audit, double_bits(global_max[5U]));
  audit = hash_mix(audit, double_bits(global_max[6U]));
  audit = hash_mix(audit, double_bits(input.convective_cfl_limit));
  if (input.convective_cfl_definition != ConvectiveCflDefinition::outgoing_sum) {
    audit = hash_mix(audit, UINT64_C(0x43464c4445463031));
    audit = hash_mix(audit, static_cast<std::uint8_t>(input.convective_cfl_definition));
    audit = hash_mix(audit, double_bits(committed_cfl.directional_max));
  }
  audit = hash_mix(audit, committed_cfl.density);
  audit = hash_mix(audit, committed_cfl.final_flux);
  audit = hash_mix(audit, committed_cfl.density_storage);
  audit = hash_mix(audit, committed_cfl.density_revision_domain);
  audit = hash_mix(audit, committed_cfl.face_flux_storage);
  audit = hash_mix(audit, committed_cfl.face_flux_revision_domain);
  audit = hash_mix(audit, committed_cfl.activity_collective);
  audit = hash_mix(audit, global_cfl_winners[0U].global_location);
  audit = hash_mix(audit, global_cfl_winners[1U].global_location);
  audit = hash_mix(
      audit, static_cast<std::uint64_t>(committed_cfl.out_winner.rank));
  audit = hash_mix(
      audit, static_cast<std::uint64_t>(committed_cfl.absolute_winner.rank));
  audit = hash_mix(audit,
                   double_bits(committed_cfl.out_winner.density_volume));
  audit = hash_mix(
      audit, double_bits(committed_cfl.out_winner.outgoing_mass_flow));
  audit = hash_mix(
      audit, double_bits(committed_cfl.out_winner.absolute_mass_flow));
  audit = hash_mix(
      audit, double_bits(committed_cfl.absolute_winner.density_volume));
  audit = hash_mix(
      audit,
      double_bits(committed_cfl.absolute_winner.outgoing_mass_flow));
  audit = hash_mix(
      audit,
      double_bits(committed_cfl.absolute_winner.absolute_mass_flow));
  audit = hash_mix(audit, thermophysical_boundary.semantics);
  audit = hash_mix(audit, thermophysical_boundary.target);
  audit = hash_mix(audit, thermophysical_boundary.rank_local_binding);
  audit = hash_mix(audit, thermophysical_boundary.collective_lineage);
  audit = hash_mix(audit, thermophysical_boundary.rank_local_lineage);
  audit = hash_mix(audit, input.pressure_reference.pressure_reference);
  audit = hash_mix(
      audit, input.correction.closed_gauge_collective_transaction);
  audit = hash_mix(audit, terminal_composition_numeric);
  audit = hash_mix(audit, terminal_composition_binding);
  audit = hash_mix(
      audit,
      static_cast<std::uint64_t>(terminal_species.size));
  PisoTerminalCertificate candidate;
  candidate.plan = impl.fingerprint;
  candidate.correction_state = input.correction.state;
  candidate.final_flux = pending_flux.revision_;
  candidate.audit_state = audit == 0U ? 1U : audit;
  candidate.thermophysical_boundary_semantics =
      thermophysical_boundary.semantics;
  candidate.thermophysical_boundary_target = thermophysical_boundary.target;
  candidate.thermophysical_boundary_rank_local_binding =
      thermophysical_boundary.rank_local_binding;
  candidate.thermophysical_boundary_collective_lineage =
      thermophysical_boundary.collective_lineage;
  candidate.thermophysical_boundary_rank_local_lineage =
      thermophysical_boundary.rank_local_lineage;
  candidate.pressure_reference = input.pressure_reference;
  candidate.closed_gauge_collective_transaction =
      input.correction.closed_gauge_collective_transaction;
  candidate.composition_numeric_provenance =
      correction_has_composition
          ? input.correction.composition_numeric_provenance
          : terminal_composition_numeric;
  candidate.composition_rank_local_binding =
      correction_has_composition
          ? input.correction.composition_rank_local_binding
          : terminal_composition_binding;
  candidate.independent_species_count =
      correction_has_composition
          ? input.correction.independent_species_count
          : terminal_species.size;
  impl.terminal = candidate;
  certificate = candidate;
  return {};
}

Status PressureVelocityCoupler::publish_pending_final(
    const PisoTerminalCertificate& terminal,
    Span<const RevisionDependency> dependencies,
    Span<const ConstFieldView> independent_species,
    ReductionEngine& reductions,
    FinalFaceFluxWriter& writer,
    PendingFaceFluxView& pending_flux) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  Status local = reductions.validate_communicator(impl.communicator);
  bool composition_views_valid =
      terminal.independent_species_count == independent_species.size &&
      independent_species.size == impl.independent_species_count &&
      (independent_species.size == 0U ||
       (independent_species.data != nullptr &&
        impl.independent_species_semantic_fields != nullptr));
  for (std::size_t species = 0U;
       species < independent_species.size && composition_views_valid;
       ++species)
    composition_views_valid =
        detail::valid_cell_view(independent_species.data[species], impl.cells,
                                0U, 1U, 0U) &&
        independent_species.data[species].field ==
            impl.independent_species_semantic_fields[species];
  const PlanFingerprint replayed_composition =
      composition_views_valid
          ? candidate_composition_numeric_local_provenance(
                independent_species, impl.cells)
          : PlanFingerprint{};
  const PlanFingerprint replayed_composition_binding =
      composition_views_valid
          ? semantic_composition_rank_local_binding(independent_species)
          : PlanFingerprint{};
  const bool composition_matches =
      terminal.composition_numeric_provenance == 0U
          ? independent_species.size == 0U &&
                terminal.independent_species_count == 0U
          : composition_views_valid &&
                replayed_composition ==
                    terminal.composition_numeric_provenance &&
                replayed_composition_binding ==
                    terminal.composition_rank_local_binding;
  const bool dependencies_valid =
      dependencies.size == 0U || dependencies.data != nullptr;
  bool composition_dependencies_complete = dependencies_valid;
  for (std::size_t species = 0U;
       species < independent_species.size &&
       composition_dependencies_complete;
       ++species) {
    const ConstFieldView field = independent_species.data[species];
    const RevisionSourceId expected_source =
        AttemptTransaction::field_revision_source(field.field);
    std::size_t matches = 0U;
    for (std::size_t dependency = 0U; dependency < dependencies.size;
         ++dependency)
      if (dependencies.data[dependency].source == expected_source &&
          dependencies.data[dependency].revision == field.revision)
        ++matches;
    composition_dependencies_complete = matches == 1U;
  }
  const bool valid = terminal.valid() && impl.terminal.valid() &&
                     terminal.plan == impl.terminal.plan &&
                     terminal.correction_state ==
                         impl.terminal.correction_state &&
                     terminal.final_flux == impl.terminal.final_flux &&
                     terminal.audit_state == impl.terminal.audit_state &&
                     terminal.thermophysical_boundary_semantics ==
                         impl.terminal.thermophysical_boundary_semantics &&
                     terminal.thermophysical_boundary_target ==
                         impl.terminal.thermophysical_boundary_target &&
                     terminal.thermophysical_boundary_rank_local_binding ==
                         impl.terminal
                             .thermophysical_boundary_rank_local_binding &&
                     terminal.thermophysical_boundary_collective_lineage ==
                         impl.terminal
                             .thermophysical_boundary_collective_lineage &&
                     terminal.thermophysical_boundary_rank_local_lineage ==
                         impl.terminal
                             .thermophysical_boundary_rank_local_lineage &&
                     same_pressure_reference_certificate(
                         terminal.pressure_reference,
                         impl.terminal.pressure_reference) &&
                     terminal.closed_gauge_collective_transaction ==
                         impl.terminal.closed_gauge_collective_transaction &&
                     terminal.composition_numeric_provenance ==
                         impl.terminal.composition_numeric_provenance &&
                     terminal.composition_rank_local_binding ==
                         impl.terminal.composition_rank_local_binding &&
                     terminal.independent_species_count ==
                         impl.terminal.independent_species_count &&
                     composition_matches &&
                     composition_dependencies_complete &&
                     pending_flux.valid() &&
                     pending_flux.revision_ == terminal.final_flux &&
                     pending_flux.writer_ == &writer;
  if (local && !valid)
    local = {StatusCode::invalid_plan, kPisoCoupler};
  local = reductions.consensus(local);
  if (!local) {
    impl.terminal = {};
    return local;
  }
  Status preflight =
      writer.preflight_publish_pending(dependencies, pending_flux);
  preflight = reductions.consensus(preflight);
  if (!preflight) {
    impl.terminal = {};
    return preflight;
  }
  const Status published = writer.publish_pending(dependencies, pending_flux);
  const Status status = reductions.consensus(published);
  impl.terminal = {};
  return status;
}

Status PressureVelocityCoupler::inspect_pending_final(
    const PisoTerminalCertificate& terminal,
    const PendingFaceFluxView& pending_flux,
    ConstFaceFluxView& view) const noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Impl& impl = *implementation_;
  const bool valid = terminal.valid() && impl.terminal.valid() &&
                     terminal.plan == impl.terminal.plan &&
                     terminal.correction_state ==
                         impl.terminal.correction_state &&
                     terminal.final_flux == impl.terminal.final_flux &&
                     terminal.audit_state == impl.terminal.audit_state &&
                     terminal.thermophysical_boundary_semantics ==
                         impl.terminal.thermophysical_boundary_semantics &&
                     terminal.thermophysical_boundary_target ==
                         impl.terminal.thermophysical_boundary_target &&
                     terminal.thermophysical_boundary_rank_local_binding ==
                         impl.terminal
                             .thermophysical_boundary_rank_local_binding &&
                     terminal.thermophysical_boundary_collective_lineage ==
                         impl.terminal
                             .thermophysical_boundary_collective_lineage &&
                     terminal.thermophysical_boundary_rank_local_lineage ==
                         impl.terminal
                             .thermophysical_boundary_rank_local_lineage &&
                     same_pressure_reference_certificate(
                         terminal.pressure_reference,
                         impl.terminal.pressure_reference) &&
                     terminal.closed_gauge_collective_transaction ==
                         impl.terminal.closed_gauge_collective_transaction &&
                     terminal.composition_numeric_provenance ==
                         impl.terminal.composition_numeric_provenance &&
                     terminal.composition_rank_local_binding ==
                         impl.terminal.composition_rank_local_binding &&
                     terminal.independent_species_count ==
                         impl.terminal.independent_species_count &&
                     pending_flux.valid() &&
                     pending_flux.revision_ == terminal.final_flux &&
                     pending_flux.writer_ != nullptr &&
                     pending_flux.storage_ != nullptr;
  if (!valid) return {StatusCode::invalid_plan, kPisoCoupler};
  ConstFaceFluxView candidate{as_const(pending_flux.x_),
                              as_const(pending_flux.y_),
                              as_const(pending_flux.z_),
                              pending_flux.revision_, {}};
  FaceFluxCertificate& certificate = candidate.certificate;
  certificate.revision_ = pending_flux.revision_;
  certificate.authority_ = pending_flux.writer_identity_;
  certificate.storage_ = candidate.x.storage_identity;
  certificate.revision_domain_ = candidate.x.revision_domain;
  certificate.x_base_ = candidate.x.base;
  certificate.y_base_ = candidate.y.base;
  certificate.z_base_ = candidate.z.base;
  certificate.x_stride_y_ = candidate.x.stride_y;
  certificate.x_stride_z_ = candidate.x.stride_z;
  certificate.y_stride_y_ = candidate.y.stride_y;
  certificate.y_stride_z_ = candidate.y.stride_z;
  certificate.z_stride_y_ = candidate.z.stride_y;
  certificate.z_stride_z_ = candidate.z.stride_z;
  certificate.cells_ = impl.cells;
  if (!certificate.matches(candidate))
    return {StatusCode::invalid_plan, kPisoCoupler};
  view = candidate;
  return {};
}

}  // namespace hundun
