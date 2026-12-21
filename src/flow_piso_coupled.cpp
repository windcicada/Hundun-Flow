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
using piso_detail::exact_composition_identity_local;
using piso_detail::exact_eos_closure_fingerprint;
using piso_detail::finite_positive;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::mix_face;
using piso_detail::mix_view;
using piso_detail::same_piso_field_revision_identity;
using piso_detail::same_pressure_reference_certificate;
using piso_detail::semantic_composition_rank_local_binding;

Status PressureVelocityCoupler::correct_exact_coupled_state_impl(
    const PressureCorrectionCertificate& pressure,
    FieldView pressure_correction,
    ConstFieldView enthalpy_correction,
    PisoCoupledStateView state,
    PisoExactThermodynamicCandidateView exact_candidate,
    FaceFluxView output_flux,
    std::uint8_t corrector,
    ReductionEngine& reductions,
    PisoStateCorrectionCertificate& certificate) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  impl.current_pressure_work = {};
  if (corrector == 2U) {
    impl.terminal = {};
    impl.corrected_pending = {};
  }
  const Int3 cells = impl.cells;
  const ConstFieldView dp = as_const(pressure_correction);
  const ConstFieldView velocity = as_const(state.velocity);
  const ConstFieldView perturbation = as_const(state.pressure_perturbation);
  const ConstFieldView enthalpy = as_const(state.enthalpy);
  const ConstFieldView density = as_const(state.density);
  const ConstFieldView temperature = as_const(state.temperature);
  const ConstFaceFluxView phi_h_by_a = as_const(impl.workspace.phi_h_by_a);
  const ConstFaceFluxView output_read = as_const(output_flux);
  const PisoExactEosClosureIdentity& closure = exact_candidate.closure;
  const PressureReferenceCertificate& reference =
      impl.current_pressure_reference;
  const bool closed = impl.pressure_reference_kind ==
                      PressureReferenceKind::closed_mass;
  const PressureEnergyCellActivity gauge_activity{
      impl.continuity_activity.cells,
      impl.continuity_activity.local_fingerprint,
      impl.continuity_activity.collective_fingerprint};
  const ClosedGaugeCorrectionPrepareInput gauge_input{
      reference,
      impl.current_absolute_pressure_reference,
      corrector,
      pressure.time,
      pressure.geometry,
      pressure.state,
      closure.closure,
      perturbation,
      dp,
      exact_candidate.pressure_compressibility,
      gauge_activity};
  const bool matching_gauge =
      closed
          ? impl.pressure_reference != nullptr &&
                impl.pressure_reference->matches_closed_gauge_correction(
                    gauge_input, exact_candidate.closed_gauge)
          : empty_field_view(exact_candidate.pressure_compressibility) &&
                empty_closed_gauge_certificate(exact_candidate.closed_gauge);
  const double gauge_shift =
      closed ? exact_candidate.closed_gauge.shift : 0.0;
  const double next_absolute_pressure_reference =
      closed ? exact_candidate.closed_gauge.next_pressure_reference
             : impl.current_absolute_pressure_reference;
  const PressureReferenceCertificate& output_reference =
      closed ? exact_candidate.closed_gauge.output_pressure_reference
             : reference;

  bool composition_valid =
      impl.thermodynamics_plan != nullptr &&
      exact_candidate.independent_species.size ==
          impl.independent_species_count &&
      (exact_candidate.independent_species.size == 0U ||
       exact_candidate.independent_species.data != nullptr);
  for (std::size_t species = 0U;
       species < exact_candidate.independent_species.size && composition_valid;
       ++species) {
    composition_valid =
        detail::valid_cell_view(
            exact_candidate.independent_species.data[species], cells, 0U, 1U,
            0U) &&
        impl.independent_species_semantic_fields != nullptr &&
        exact_candidate.independent_species.data[species].field ==
            impl.independent_species_semantic_fields[species];
  }
  const PlanFingerprint composition_numeric =
      composition_valid
          ? candidate_composition_numeric_local_provenance(
                exact_candidate.independent_species, cells)
          : PlanFingerprint{};
  const PlanFingerprint composition_binding =
      composition_valid
          ? semantic_composition_rank_local_binding(
                exact_candidate.independent_species)
          : PlanFingerprint{};
  const PlanFingerprint expected_composition_identity =
      composition_valid
          ? exact_composition_identity_local(
                impl.thermodynamics,
                exact_candidate.independent_species, cells)
          : PlanFingerprint{};

  const bool matching_closure =
      closure.valid() && reference.valid() &&
      closure.thermodynamics == reference.thermodynamics &&
      closure.pressure_reference == reference.pressure_reference &&
      closure.composition == expected_composition_identity &&
      same_piso_field_revision_identity(closure.pressure_state,
                                        perturbation) &&
      same_piso_field_revision_identity(closure.pressure_correction, dp) &&
      same_piso_field_revision_identity(closure.enthalpy_state, enthalpy) &&
      same_piso_field_revision_identity(closure.enthalpy_correction,
                                        enthalpy_correction) &&
      same_piso_field_revision_identity(closure.candidate_enthalpy,
                                        exact_candidate.enthalpy) &&
      same_piso_field_revision_identity(closure.candidate_density,
                                        exact_candidate.density) &&
      same_piso_field_revision_identity(closure.candidate_temperature,
                                        exact_candidate.temperature);
  const bool matching_c1_output =
      corrector == 1U ||
      (impl.current_corrected_c1.valid() &&
       (impl.current_corrected_c1.corrector == 1U ||
        impl.current_corrected_c1.corrector == 2U) &&
       same_pressure_reference_certificate(
           reference,
           impl.current_corrected_c1.output_pressure_reference));
  const bool valid =
      impl.pressure_boundary.current() && pressure.valid() &&
      pressure.plan == impl.fingerprint &&
      (corrector == 1U || corrector == 2U) &&
      pressure.corrector == corrector && impl.current.valid() &&
      impl.current.corrector == corrector &&
      pressure.intermediate == impl.current.dependency &&
      pressure.thermophysical_boundary_semantics ==
          impl.current.thermophysical_boundary_semantics &&
      pressure.thermophysical_boundary_target ==
          impl.current.thermophysical_boundary_target &&
      pressure.thermophysical_boundary_rank_local_binding ==
          impl.current.thermophysical_boundary_rank_local_binding &&
      pressure.thermophysical_boundary_collective_lineage ==
          impl.current.thermophysical_boundary_collective_lineage &&
      pressure.thermophysical_boundary_rank_local_lineage ==
          impl.current.thermophysical_boundary_rank_local_lineage &&
      pressure_correction.field == impl.correction_field &&
      detail::valid_cell_view(dp, cells, 0U, 1U, 1U) &&
      detail::valid_cell_view(enthalpy_correction, cells, 0U, 1U, 0U) &&
      detail::valid_cell_view(state.velocity, cells, 0U, 3U) &&
      detail::valid_cell_view(state.pressure_perturbation, cells, 0U, 1U) &&
      detail::valid_cell_view(state.enthalpy, cells, 0U, 1U) &&
      detail::valid_cell_view(state.density, cells, 0U, 1U) &&
      detail::valid_cell_view(state.temperature, cells, 0U, 1U) &&
      detail::valid_cell_view(exact_candidate.enthalpy, cells, 0U, 1U, 0U) &&
      detail::valid_cell_view(exact_candidate.density, cells, 0U, 1U, 0U) &&
      detail::valid_cell_view(exact_candidate.temperature, cells, 0U, 1U,
                              0U) &&
      (closed
           ? detail::valid_cell_view(
                 exact_candidate.pressure_compressibility, cells, 0U, 1U,
                 0U)
           : empty_field_view(exact_candidate.pressure_compressibility)) &&
      detail::valid_flux_view(output_flux, cells) &&
      !output_flux.certificate.valid() && matching_closure && matching_gauge &&
      matching_c1_output && composition_valid && composition_numeric != 0U &&
      composition_binding != 0U;
  Status local = valid ? Status{}
                       : Status{StatusCode::invalid_plan, kPisoCoupler};

  const std::array<ConstFieldView, 5U> writable_cells{
      velocity, perturbation, enthalpy, density, temperature};
  const std::array<ConstFieldView, 6U> immutable_cells{
      dp, enthalpy_correction, exact_candidate.enthalpy,
      exact_candidate.density, exact_candidate.temperature,
      exact_candidate.pressure_compressibility};
  const std::array<ConstFieldView, 3U> internal_cells{
      as_const(impl.workspace.r_au), as_const(impl.workspace.h_by_a),
      as_const(impl.workspace.pressure_gradient)};
  bool aliases = false;
  for (std::size_t left = 0U; local && left < writable_cells.size(); ++left) {
    for (std::size_t right = left + 1U; right < writable_cells.size();
         ++right) {
      aliases = aliases || detail::field_views_overlap(
                               writable_cells[left], writable_cells[right]);
    }
  }
  for (std::size_t left = 0U; local && left < immutable_cells.size(); ++left) {
    if (empty_field_view(immutable_cells[left])) continue;
    for (std::size_t right = left + 1U; right < immutable_cells.size();
         ++right) {
      if (empty_field_view(immutable_cells[right])) continue;
      aliases = aliases || detail::field_views_overlap(
                               immutable_cells[left], immutable_cells[right]);
    }
  }
  for (ConstFieldView writable : writable_cells) {
    if (!local) break;
    for (ConstFieldView immutable : immutable_cells) {
      if (empty_field_view(immutable)) continue;
      aliases = aliases ||
                detail::field_views_overlap(writable, immutable);
    }
    for (ConstFieldView internal : internal_cells) {
      aliases = aliases || detail::field_views_overlap(writable, internal);
    }
  }
  for (std::size_t species = 0U;
       local && species < exact_candidate.independent_species.size;
       ++species) {
    const ConstFieldView composition =
        exact_candidate.independent_species.data[species];
    for (ConstFieldView writable : writable_cells)
      aliases = aliases || detail::field_views_overlap(composition, writable);
    for (ConstFieldView immutable : immutable_cells) {
      if (!empty_field_view(immutable))
        aliases = aliases ||
                  detail::field_views_overlap(composition, immutable);
    }
    for (std::size_t prior = 0U; prior < species; ++prior)
      aliases = aliases || detail::field_views_overlap(
                               composition,
                               exact_candidate.independent_species
                                   .data[prior]);
  }
  for (ConstFieldView immutable : immutable_cells) {
    if (empty_field_view(immutable)) continue;
    if (!local) break;
    for (ConstFieldView internal : internal_cells) {
      aliases = aliases || detail::field_views_overlap(immutable, internal);
    }
  }
  const std::array<ConstFaceFieldView, 3U> output_faces{
      output_read.x, output_read.y, output_read.z};
  for (ConstFieldView cell : writable_cells) {
    if (!local) break;
    for (ConstFaceFieldView face : output_faces) {
      aliases = aliases || detail::cell_face_views_overlap(cell, face);
    }
  }
  for (ConstFieldView cell : immutable_cells) {
    if (empty_field_view(cell)) continue;
    if (!local) break;
    for (ConstFaceFieldView face : output_faces) {
      aliases = aliases || detail::cell_face_views_overlap(cell, face);
    }
  }
  for (std::size_t left = 0U; local && left < output_faces.size(); ++left) {
    for (std::size_t right = left + 1U; right < output_faces.size(); ++right) {
      aliases = aliases ||
                detail::face_views_overlap(output_faces[left],
                                           output_faces[right]);
    }
  }
  const std::array<ConstFaceFieldView, 6U> internal_faces{
      phi_h_by_a.x, phi_h_by_a.y, phi_h_by_a.z,
      as_const(impl.workspace.x_pressure_coefficient),
      as_const(impl.workspace.y_pressure_coefficient),
      as_const(impl.workspace.z_pressure_coefficient)};
  for (ConstFieldView cell : writable_cells) {
    if (!local) break;
    for (ConstFaceFieldView internal : internal_faces) {
      aliases = aliases ||
                detail::cell_face_views_overlap(cell, internal);
    }
  }
  for (ConstFieldView cell : immutable_cells) {
    if (empty_field_view(cell)) continue;
    if (!local) break;
    for (ConstFaceFieldView internal : internal_faces) {
      aliases = aliases ||
                detail::cell_face_views_overlap(cell, internal);
    }
  }
  for (ConstFaceFieldView output : output_faces) {
    if (!local) break;
    for (ConstFieldView internal : internal_cells) {
      aliases = aliases ||
                detail::cell_face_views_overlap(internal, output);
    }
    for (ConstFaceFieldView internal : internal_faces) {
      aliases = aliases || detail::face_views_overlap(output, internal);
    }
  }
  if (local && aliases)
    local = {StatusCode::invalid_plan, kPisoCoupler};

  // Validate the caller's complete thermodynamic candidate collectively
  // before pressure-correction halo/ghost storage or any state/flux output is
  // touched.  In particular, no affine rho+rho_p*dp positivity decision is
  // made on this exact-EOS path.
  for (std::int32_t iz = 0; iz < cells.z && local; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y && local; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        const double old_pressure = perturbation.unchecked(cell, 0U);
        const double delta_pressure = dp.unchecked(cell, 0U);
        const double old_enthalpy = enthalpy.unchecked(cell, 0U);
        const double delta_enthalpy =
            enthalpy_correction.unchecked(cell, 0U);
        const double candidate_enthalpy =
            exact_candidate.enthalpy.unchecked(cell, 0U);
        const double candidate_density =
            exact_candidate.density.unchecked(cell, 0U);
        const double candidate_temperature =
            exact_candidate.temperature.unchecked(cell, 0U);
        const double expected_enthalpy = old_enthalpy + delta_enthalpy;
        const double enthalpy_scale =
            std::max({1.0, std::abs(old_enthalpy),
                      std::abs(delta_enthalpy),
                      std::abs(candidate_enthalpy)});
        const double closure_error =
            std::abs(candidate_enthalpy - expected_enthalpy);
        const double next_pressure = old_pressure + delta_pressure;
        const double next_absolute_pressure =
            impl.current_absolute_pressure_reference + next_pressure;
        const double represented_pressure = next_pressure - gauge_shift;
        const double represented_absolute_pressure =
            next_absolute_pressure_reference + represented_pressure;
        const double pressure_scale =
            std::max({1.0, std::abs(next_absolute_pressure),
                      std::abs(represented_absolute_pressure)});
        const double representation_error =
            std::abs(represented_absolute_pressure - next_absolute_pressure);
        if (!std::isfinite(old_pressure) ||
            !std::isfinite(delta_pressure) ||
            !std::isfinite(next_pressure) ||
            !std::isfinite(next_absolute_pressure) ||
            !(next_absolute_pressure > 0.0) ||
            !std::isfinite(represented_pressure) ||
            !std::isfinite(represented_absolute_pressure) ||
            !(represented_absolute_pressure > 0.0) ||
            !std::isfinite(representation_error) ||
            representation_error >
                16.0 * std::numeric_limits<double>::epsilon() *
                    pressure_scale ||
            !std::isfinite(old_enthalpy) ||
            !std::isfinite(delta_enthalpy) ||
            !std::isfinite(candidate_enthalpy) ||
            !std::isfinite(candidate_density) ||
            !(candidate_density > 0.0) ||
            !std::isfinite(candidate_temperature) ||
            !(candidate_temperature > 0.0) ||
            !std::isfinite(closure_error) ||
            closure_error >
                16.0 * std::numeric_limits<double>::epsilon() *
                    enthalpy_scale ||
            !std::isfinite(density.unchecked(cell, 0U)) ||
            !(density.unchecked(cell, 0U) > 0.0) ||
            !std::isfinite(temperature.unchecked(cell, 0U)) ||
            !(temperature.unchecked(cell, 0U) > 0.0)) {
          local = {StatusCode::numerical_failure, kPisoNumerical};
          break;
        }
      }
    }
  }
  double local_guard = 0.0;
  double global_guard = 0.0;
  Status status = reductions.checked_max(
      {&local_guard, 1U}, {&global_guard, 1U}, local);
  if (!status) {
    impl.current = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return status;
  }

  std::array<FieldView, 1U> correction_views{pressure_correction};
  HaloTicket ticket;
  status = impl.correction_halo->begin(
      impl.correction_halo_stage,
      {correction_views.data(), correction_views.size()}, ticket);
  if (status) {
    status = impl.correction_halo->finish(
        ticket, {correction_views.data(), correction_views.size()});
  }
  if (!status) {
    impl.current = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return status;
  }
  pressure_correction = correction_views[0U];
  status = impl.pressure_boundary.fill_ghosts(pressure_correction);
  status = reductions.consensus(status);
  if (!status) {
    impl.current = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return status;
  }
  if (impl.immersed_interface != nullptr &&
      impl.pressure_correction_donors != nullptr) {
    std::array<FieldView, 1U> donor_views{pressure_correction};
    status = impl.pressure_correction_donors->preflight_exchange(
        impl.pressure_correction_donor_stage,
        {donor_views.data(), donor_views.size()});
    status = reductions.consensus(status);
    if (status) {
      status = impl.pressure_correction_donors->exchange(
          impl.pressure_correction_donor_stage,
          {donor_views.data(), donor_views.size()});
    }
    status = reductions.consensus(status);
    if (!status) {
      impl.current = {};
      impl.current_pressure_reference = {};
      impl.current_absolute_pressure_reference = 0.0;
      return status;
    }
    pressure_correction = donor_views[0U];
  }
  const ConstFieldView corrected_dp = as_const(pressure_correction);
  const std::array<ConstFieldView, 1U> gradient_reads{corrected_dp};
  const std::array<FieldView, 1U> gradient_writes{
      impl.workspace.pressure_gradient};
  const KernelInvocation gradient_invocation{
      {gradient_reads.data(), gradient_reads.size()},
      {gradient_writes.data(), gradient_writes.size()},
      {{0, 0, 0}, cells}, 0U, 0U, 1U, 0U, nullptr};
  status = cartesian_gradient(*impl.kernels, gradient_invocation);
  if (status && impl.immersed_interface != nullptr) {
    status = impl.immersed_interface->correct_pressure_gradient(
        corrected_dp, impl.workspace.pressure_gradient);
  }
  status = reductions.consensus(status);
  if (!status) {
    impl.current = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return status;
  }

  local = {};
  for (std::int32_t iz = 0; iz < cells.z && local; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y && local; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          const double next_velocity =
              impl.workspace.h_by_a.unchecked(cell, component) -
              impl.workspace.r_au.unchecked(cell, component) *
                  impl.workspace.pressure_gradient.unchecked(cell,
                                                              component);
          if (!std::isfinite(next_velocity)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
        }
        if (!local) break;
      }
    }
  }
  const CartesianAxis axes[]{CartesianAxis::x, CartesianAxis::y,
                             CartesianAxis::z};
  for (CartesianAxis axis : axes) {
    if (!local) break;
    const ConstFaceFieldView source = detail::select(phi_h_by_a, axis);
    const ConstFaceFieldView coefficient =
        axis == CartesianAxis::x
            ? as_const(impl.workspace.x_pressure_coefficient)
            : (axis == CartesianAxis::y
                   ? as_const(impl.workspace.y_pressure_coefficient)
                   : as_const(impl.workspace.z_pressure_coefficient));
    const FaceFieldView output = detail::select(output_flux, axis);
    for (std::int32_t iz = 0; iz < output.extents.z && local; ++iz) {
      for (std::int32_t iy = 0; iy < output.extents.y && local; ++iy) {
        for (std::int32_t ix = 0; ix < output.extents.x; ++ix) {
          const Int3 face{ix, iy, iz};
          const double next =
              source.unchecked(face) +
              impl.pressure_boundary.mass_flux_response_unchecked(
                  corrected_dp, axis, face, coefficient.unchecked(face));
          if (!std::isfinite(next)) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
        }
      }
    }
  }
  status = reductions.checked_max(
      {&local_guard, 1U}, {&global_guard, 1U}, local);
  if (!status) {
    impl.current = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return status;
  }

  const bool staged_ibm = impl.immersed_interface != nullptr;
  if (staged_ibm) {
    // The IBM candidate is staged in coupler-owned storage so a failed mask
    // cannot expose a partial caller state.  Cartesian keeps its predictor
    // workspace immutable and needs no additional collective.
    for (std::int32_t iz = 0; iz < cells.z; ++iz) {
      for (std::int32_t iy = 0; iy < cells.y; ++iy) {
        for (std::int32_t ix = 0; ix < cells.x; ++ix) {
          const Int3 cell{ix, iy, iz};
          for (std::uint8_t component = 0U; component < 3U; ++component) {
            impl.workspace.h_by_a.unchecked(cell, component) =
                impl.workspace.h_by_a.unchecked(cell, component) -
                impl.workspace.r_au.unchecked(cell, component) *
                    impl.workspace.pressure_gradient.unchecked(cell,
                                                                component);
          }
        }
      }
    }
    for (CartesianAxis axis : axes) {
      const ConstFaceFieldView source = detail::select(phi_h_by_a, axis);
      const ConstFaceFieldView coefficient =
          axis == CartesianAxis::x
              ? as_const(impl.workspace.x_pressure_coefficient)
              : (axis == CartesianAxis::y
                     ? as_const(impl.workspace.y_pressure_coefficient)
                     : as_const(impl.workspace.z_pressure_coefficient));
      const FaceFieldView staged =
          detail::select(impl.workspace.phi_h_by_a, axis);
      for (std::int32_t iz = 0; iz < staged.extents.z; ++iz) {
        for (std::int32_t iy = 0; iy < staged.extents.y; ++iy) {
          for (std::int32_t ix = 0; ix < staged.extents.x; ++ix) {
            const Int3 face{ix, iy, iz};
            staged.unchecked(face) =
                source.unchecked(face) +
                impl.pressure_boundary.mass_flux_response_unchecked(
                    corrected_dp, axis, face, coefficient.unchecked(face));
          }
        }
      }
    }
    const Status staged_local =
        impl.immersed_interface->constrain_corrected_state(
            impl.workspace.h_by_a, impl.workspace.phi_h_by_a);
    status = reductions.checked_max(
        {&local_guard, 1U}, {&global_guard, 1U}, staged_local);
    if (!status) {
      impl.current = {};
      impl.current_corrected_c1 = {};
      impl.current_pressure_reference = {};
      impl.current_absolute_pressure_reference = 0.0;
      return status;
    }
  }

  // EOS closure belongs to the same target layer as the mechanical
  // correction.  Replay it only after correction ghosts, donor exchange,
  // Cartesian gradient, and IBM constraints have formed the candidate U.
  // The earlier validation intentionally checks only caller scratch and
  // positivity, so a base-layer velocity can never stand in for this U.
  local = {};
  for (std::int32_t iz = 0; iz < cells.z && local; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y && local; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        const double represented_pressure =
            perturbation.unchecked(cell, 0U) +
            corrected_dp.unchecked(cell, 0U) - gauge_shift;
        const double candidate_enthalpy =
            exact_candidate.enthalpy.unchecked(cell, 0U);
        const double candidate_density =
            exact_candidate.density.unchecked(cell, 0U);
        const double candidate_temperature =
            exact_candidate.temperature.unchecked(cell, 0U);
        for (std::size_t species = 0U;
             species < exact_candidate.independent_species.size; ++species) {
          impl.fixed_candidate_composition_values[species] =
              exact_candidate.independent_species.data[species].unchecked(
                  cell, 0U);
        }
        Real3 replay_velocity;
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          const double corrected_velocity =
              staged_ibm
                  ? impl.workspace.h_by_a.unchecked(cell, component)
                  : impl.workspace.h_by_a.unchecked(cell, component) -
                        impl.workspace.r_au.unchecked(cell, component) *
                            impl.workspace.pressure_gradient.unchecked(
                                cell, component);
          if (component == 0U)
            replay_velocity.x = corrected_velocity;
          else if (component == 1U)
            replay_velocity.y = corrected_velocity;
          else
            replay_velocity.z = corrected_velocity;
        }
        ThermoState replayed_thermo;
        const Status replayed =
            impl.thermodynamics_plan->evaluate_from_reference_pressure(
                next_absolute_pressure_reference, represented_pressure,
                candidate_enthalpy,
                {impl.fixed_candidate_composition_values.get(),
                 impl.independent_species_count},
                replay_velocity, replayed_thermo, candidate_temperature);
        const double density_scale =
            std::max({1.0, std::abs(candidate_density),
                      std::abs(replayed_thermo.rho)});
        const double temperature_scale =
            std::max({1.0, std::abs(candidate_temperature),
                      std::abs(replayed_thermo.temperature)});
        constexpr double exact_eos_factor =
            64.0 * std::numeric_limits<double>::epsilon();
        bool exact_eos =
            replayed && finite_positive(replayed_thermo.rho) &&
            finite_positive(replayed_thermo.temperature) &&
            finite_positive(replayed_thermo.drho_dp_hY) &&
            std::abs(candidate_density - replayed_thermo.rho) <=
                exact_eos_factor * density_scale &&
            std::abs(candidate_temperature - replayed_thermo.temperature) <=
                exact_eos_factor * temperature_scale;
        if (closed) {
          const double selected_compressibility =
              exact_candidate.pressure_compressibility.unchecked(cell, 0U);
          const double compressibility_scale =
              std::max({1.0, std::abs(selected_compressibility),
                        std::abs(replayed_thermo.drho_dp_hY)});
          exact_eos =
              exact_eos && finite_positive(selected_compressibility) &&
              std::abs(selected_compressibility -
                       replayed_thermo.drho_dp_hY) <=
                  exact_eos_factor * compressibility_scale;
        }
        if (!exact_eos) {
          local = {StatusCode::invalid_plan, kPisoCoupler};
          break;
        }
      }
    }
  }
  status = reductions.checked_max(
      {&local_guard, 1U}, {&global_guard, 1U}, local);
  if (!status) {
    impl.current = {};
    impl.current_corrected_c1 = {};
    impl.current_pressure_reference = {};
    impl.current_absolute_pressure_reference = 0.0;
    return status;
  }

  // Every possibly failing operation has passed a collective gate.  The
  // following caller-visible commit only copies the staged U/flux candidate
  // alongside p/h/rho/T and cannot fail.
  for (std::int32_t iz = 0; iz < cells.z; ++iz) {
    for (std::int32_t iy = 0; iy < cells.y; ++iy) {
      for (std::int32_t ix = 0; ix < cells.x; ++ix) {
        const Int3 cell{ix, iy, iz};
        state.pressure_perturbation.unchecked(cell, 0U) =
            (state.pressure_perturbation.unchecked(cell, 0U) +
             corrected_dp.unchecked(cell, 0U)) -
            gauge_shift;
        state.enthalpy.unchecked(cell, 0U) =
            exact_candidate.enthalpy.unchecked(cell, 0U);
        state.density.unchecked(cell, 0U) =
            exact_candidate.density.unchecked(cell, 0U);
        state.temperature.unchecked(cell, 0U) =
            exact_candidate.temperature.unchecked(cell, 0U);
        for (std::uint8_t component = 0U; component < 3U; ++component) {
          state.velocity.unchecked(cell, component) =
              staged_ibm
                  ? impl.workspace.h_by_a.unchecked(cell, component)
                  : impl.workspace.h_by_a.unchecked(cell, component) -
                        impl.workspace.r_au.unchecked(cell, component) *
                            impl.workspace.pressure_gradient.unchecked(
                                cell, component);
        }
      }
    }
  }
  for (CartesianAxis axis : axes) {
    const ConstFaceFieldView source = detail::select(phi_h_by_a, axis);
    const ConstFaceFieldView coefficient =
        axis == CartesianAxis::x
            ? as_const(impl.workspace.x_pressure_coefficient)
            : (axis == CartesianAxis::y
                   ? as_const(impl.workspace.y_pressure_coefficient)
                   : as_const(impl.workspace.z_pressure_coefficient));
    const FaceFieldView output = detail::select(output_flux, axis);
    for (std::int32_t iz = 0; iz < output.extents.z; ++iz) {
      for (std::int32_t iy = 0; iy < output.extents.y; ++iy) {
        for (std::int32_t ix = 0; ix < output.extents.x; ++ix) {
          const Int3 face{ix, iy, iz};
          output.unchecked(face) =
              staged_ibm
                  ? source.unchecked(face)
                  : source.unchecked(face) +
                        impl.pressure_boundary.mass_flux_response_unchecked(
                            corrected_dp, axis, face,
                            coefficient.unchecked(face));
        }
      }
    }
  }

  const PlanFingerprint closure_fingerprint =
      exact_eos_closure_fingerprint(closure);
  std::uint64_t state_hash = kFnvOffset;
  state_hash = hash_mix(state_hash, pressure.state);
  state_hash = mix_view(state_hash, corrected_dp);
  state_hash = mix_view(state_hash, enthalpy_correction);
  state_hash = mix_view(state_hash, as_const(state.velocity));
  state_hash = mix_view(state_hash, as_const(state.pressure_perturbation));
  state_hash = mix_view(state_hash, as_const(state.enthalpy));
  state_hash = mix_view(state_hash, as_const(state.density));
  state_hash = mix_view(state_hash, as_const(state.temperature));
  state_hash = hash_mix(state_hash, closure_fingerprint);
  state_hash = mix_face(state_hash, output_read.x);
  state_hash = mix_face(state_hash, output_read.y);
  state_hash = mix_face(state_hash, output_read.z);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_semantics);
  state_hash =
      hash_mix(state_hash, pressure.thermophysical_boundary_target);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_rank_local_binding);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_collective_lineage);
  state_hash = hash_mix(
      state_hash, pressure.thermophysical_boundary_rank_local_lineage);
  state_hash = hash_mix(state_hash, reference.pressure_reference);
  state_hash = hash_mix(state_hash, output_reference.pressure_reference);
  state_hash = hash_mix(
      state_hash, exact_candidate.closed_gauge.collective_transaction);
  state_hash = hash_mix(
      state_hash, exact_candidate.closed_gauge.rank_local_transaction);
  state_hash = hash_mix(state_hash, double_bits(gauge_shift));
  state_hash = hash_mix(state_hash,
                        double_bits(next_absolute_pressure_reference));
  state_hash = hash_mix(state_hash, composition_numeric);
  state_hash = hash_mix(
      state_hash,
      static_cast<std::uint64_t>(exact_candidate.independent_species.size));
  PisoStateCorrectionCertificate committed;
  committed.plan = impl.fingerprint;
  committed.pressure_system = pressure.state;
  committed.correction = corrected_dp.revision;
  committed.enthalpy_correction = enthalpy_correction.revision;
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
  committed.thermophysical_boundary_semantics =
      pressure.thermophysical_boundary_semantics;
  committed.thermophysical_boundary_target =
      pressure.thermophysical_boundary_target;
  committed.thermophysical_boundary_rank_local_binding =
      pressure.thermophysical_boundary_rank_local_binding;
  committed.thermophysical_boundary_collective_lineage =
      pressure.thermophysical_boundary_collective_lineage;
  committed.thermophysical_boundary_rank_local_lineage =
      pressure.thermophysical_boundary_rank_local_lineage;
  committed.input_pressure_reference = reference;
  committed.output_pressure_reference = output_reference;
  committed.closed_gauge_collective_transaction =
      exact_candidate.closed_gauge.collective_transaction;
  committed.closed_gauge_rank_local_transaction =
      exact_candidate.closed_gauge.rank_local_transaction;
  committed.composition_numeric_provenance = composition_numeric;
  committed.composition_rank_local_binding = composition_binding;
  committed.independent_species_count =
      exact_candidate.independent_species.size;
  if (corrector == 1U) {
    impl.predecessor_c1.valid = true;
    impl.predecessor_c1.alpha = 1.0;
    impl.predecessor_c1.maximum_depletion = 0.0;
    impl.corrected_c1 = committed;
  }
  impl.current = {};
  impl.current_pressure_reference = {};
  impl.current_absolute_pressure_reference = 0.0;
  certificate = committed;
  return {};
}

}  // namespace hundun
