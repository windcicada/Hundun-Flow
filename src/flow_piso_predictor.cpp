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
using piso_detail::axis_value;
using piso_detail::cartesian_face;
using piso_detail::collective_status;
using piso_detail::double_bits;
using piso_detail::empty_field_view;
using piso_detail::entirely_periodic;
using piso_detail::face_pressure_coefficient;
using piso_detail::finite_positive;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCoupler;
using piso_detail::kPisoNumerical;
using piso_detail::kPisoPressureBoundary;
using piso_detail::mix_face;
using piso_detail::mix_view;
using piso_detail::pressure_energy_refinement_flux_numeric;
using piso_detail::pressure_energy_refinement_state_numeric;
using piso_detail::refinement_state_flux_alias_free;
using piso_detail::same_bdf_coefficients;
using piso_detail::same_candidate_flux_identity;
using piso_detail::same_field_identity;
using piso_detail::same_piso_field_revision_identity;
using piso_detail::same_pressure_reference_certificate;
using piso_detail::same_state_correction_certificate;
using piso_detail::scalar_reach_one_numeric_fingerprint;
using piso_detail::thermophysical_boundary_tokens;
using piso_detail::valid_pressure_energy_refinement_state_views;

namespace {

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
std::atomic<int> g_post_halo_revalidation_failure_rank{-1};
#endif

template <CartesianAxis Axis>
Status fill_pressure_coefficients(const CartesianKernelPlan& kernels,
                                  ConstFieldView density,
                                  ConstFieldView r_au,
                                  const CartesianGeometryPlan& geometry,
                                  const MeshPatch& patch,
                                  const PressureCorrectionBoundaryPlan&
                                      pressure_boundary,
                                  FaceFieldView output) noexcept {
  const Int3 extents = output.extents;
  for (std::int32_t z = 0; z < extents.z; ++z) {
    for (std::int32_t y = 0; y < extents.y; ++y) {
      for (std::int32_t x = 0; x < extents.x; ++x) {
        const Int3 face{x, y, z};
        const double coefficient = face_pressure_coefficient(
            kernels, density, r_au, geometry, patch, pressure_boundary, Axis,
            face);
        if (!std::isfinite(coefficient) || coefficient < 0.0) {
          return {StatusCode::numerical_failure, kPisoNumerical};
        }
        output.unchecked(face) = coefficient;
      }
    }
  }
  return {};
}

void fill_physical_zero_gradient(FieldView field, Int3 cells,
                                 std::uint8_t components,
                                 std::uint8_t reach,
                                 const BoundaryPlan& boundary) noexcept {
  for (std::uint8_t layer = 1U; layer <= reach; ++layer) {
    const std::int32_t offset = static_cast<std::int32_t>(layer);
    for (std::size_t face_index = 0U; face_index < 6U; ++face_index) {
      const auto selected = static_cast<CartesianFace>(face_index);
      const BoundaryFacePlan* plan = nullptr;
      if (!boundary.face(selected, plan) || plan == nullptr ||
          !plan->local_owner || plan->periodic) {
        continue;
      }
      const bool high = (face_index & 1U) != 0U;
      const CartesianAxis axis =
          face_index < 2U ? CartesianAxis::x
                          : (face_index < 4U ? CartesianAxis::y
                                             : CartesianAxis::z);
      const std::int32_t inner_count =
          axis == CartesianAxis::x ? cells.y : cells.x;
      const std::int32_t outer_count =
          axis == CartesianAxis::z ? cells.y : cells.z;
      for (std::int32_t outer = 0; outer < outer_count; ++outer) {
        for (std::int32_t inner = 0; inner < inner_count; ++inner) {
          Int3 source{};
          Int3 destination{};
          if (axis == CartesianAxis::x) {
            source = {high ? cells.x - 1 : 0, inner, outer};
            destination = {high ? cells.x - 1 + offset : -offset, inner,
                           outer};
          } else if (axis == CartesianAxis::y) {
            source = {inner, high ? cells.y - 1 : 0, outer};
            destination = {inner, high ? cells.y - 1 + offset : -offset,
                           outer};
          } else {
            source = {inner, outer, high ? cells.z - 1 : 0};
            destination = {inner, outer,
                           high ? cells.z - 1 + offset : -offset};
          }
          for (std::uint8_t component = 0U; component < components;
               ++component) {
            field.unchecked(destination, component) =
                field.unchecked(source, component);
          }
        }
      }
    }
  }
}

}  // namespace

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
namespace detail {

void arm_piso_post_halo_revalidation_failure_once_for_test(
    int failing_rank) noexcept {
  g_post_halo_revalidation_failure_rank.store(failing_rank,
                                               std::memory_order_relaxed);
}

void clear_piso_post_halo_revalidation_failure_for_test() noexcept {
  g_post_halo_revalidation_failure_rank.store(-1,
                                               std::memory_order_relaxed);
}

}  // namespace detail

FinalBoundaryFluxCertificate
FinalBoundaryFluxCertificateTestAccess::make_foreign(
    const PressureVelocityCoupler* claimed_coupler,
    ConstFaceFluxView final_flux) noexcept {
  FinalBoundaryFluxCertificate candidate;
  candidate.issuer_ =
      reinterpret_cast<const PressureEnergyCandidateBoundaryFinalizer*>(
          std::uintptr_t{1U});
  candidate.coupler_ = claimed_coupler;
  candidate.scope_ =
      PisoFixedMomentumStageScope::cartesian_open_boundary_ibm;
  candidate.stage_lineage_ = 1U;
  candidate.velocity_lineage_ = 1U;
  candidate.mechanical_flux_lineage_ = 1U;
  candidate.nonphysical_flux_provenance_ = 1U;
  candidate.pressure_outlet_provisional_provenance_ = 1U;
  candidate.boundary_semantic_ = 1U;
  candidate.boundary_layout_ = 1U;
  candidate.pressure_reference_ =
      {1U, 1U, 1U, 1U, 1U, 1U,
       PressureReferenceKind::boundary_absolute};
  candidate.absolute_pressure_reference_ = 101325.0;
  candidate.target_time_ = 1U;
  candidate.alpha_ = 0.5;
  const PisoFieldRevisionIdentity field_identity{
      final_flux.x.base, 0U, 1U, 1U, 1U, 1U};
  candidate.candidate_pressure_ = field_identity;
  candidate.candidate_enthalpy_ = field_identity;
  candidate.candidate_density_ = field_identity;
  candidate.candidate_temperature_ = field_identity;
  candidate.candidate_velocity_ = field_identity;
  candidate.composition_identity_ = 1U;
  candidate.composition_numeric_provenance_ = 1U;
  candidate.independent_species_views_ = {};
  candidate.independent_species_count_ = 0U;
  candidate.candidate_state_provenance_ = 1U;
  candidate.candidate_state_binding_ = 1U;
  candidate.state_halo_instance_ = 1U;
  candidate.state_halo_lineage_ = 1U;
  candidate.thermophysical_boundary_semantics_ = 1U;
  candidate.thermophysical_boundary_target_ = 1U;
  candidate.thermophysical_boundary_collective_lineage_ = 1U;
  candidate.thermophysical_boundary_rank_local_lineage_ = 1U;
  candidate.thermophysical_boundary_rank_local_binding_ = 1U;
  candidate.physical_state_halo_lineage_ = 1U;
  candidate.face_closure_lineage_ = 1U;
  candidate.inlet_flux_provenance_ = 1U;
  candidate.outlet_backflow_provenance_ = 1U;
  candidate.ibm_donor_lineage_ = 1U;
  candidate.ibm_geometry_lineage_ = 1U;
  candidate.ibm_zero_interface_lineage_ = 1U;
  candidate.final_flux_view_ = final_flux;
  candidate.final_flux_revision_ = final_flux.revision;
  candidate.final_flux_storage_ = final_flux.x.storage_identity;
  candidate.final_flux_revision_domain_ = final_flux.x.revision_domain;
  candidate.final_flux_provenance_ = 1U;
  candidate.canonical_lineage_ = 1U;
  candidate.scratch_binding_ = 1U;
  candidate.corrector_ = 1U;
  return candidate;
}
#endif

Status PressureVelocityCoupler::refresh(
    const PisoIntermediateInput& input,
    PisoIntermediateCertificate& certificate,
    Status prerequisite) noexcept {
  return refresh_impl(nullptr, input, nullptr, certificate, prerequisite);
}

Status PressureVelocityCoupler::refresh_pressure_energy_refinement(
    const PisoPressureEnergyRefinementStateCertificate& refinement,
    const PisoIntermediateInput& input, PisoCoupledStateView state,
    PisoIntermediateCertificate& certificate,
    Status prerequisite) noexcept {
  return refresh_impl(&refinement, input, &state, certificate, prerequisite);
}

Status PressureVelocityCoupler::refresh_impl(
    const PisoPressureEnergyRefinementStateCertificate* refinement,
    const PisoIntermediateInput& input, const PisoCoupledStateView* state,
    PisoIntermediateCertificate& certificate,
    Status prerequisite) noexcept {
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  Impl& impl = *implementation_;
  impl.current = {};
  impl.current_trial_velocity = {};
  impl.current_pressure_perturbation = {};
  impl.current_pressure_perturbation_numeric_fingerprint = 0U;
  impl.current_pressure_work = {};
  impl.candidate_mass_input = {};
  impl.current_thermophysical_context = {};
  impl.current_pressure_reference = {};
  impl.current_absolute_pressure_reference = 0.0;
  impl.current_corrected_c1 = {};
  impl.sealed = {};
  impl.corrected_pending = {};
  impl.fixed_candidate_bdf = {};
  impl.fixed_candidate_baseline = 0U;
  impl.fixed_candidate_numeric = 0U;
  impl.current_fixed_exact_lineage = 0U;
  impl.current_fixed_exact_scratch = 0U;
  impl.fixed_candidate_cartesian = false;
  Status local = prerequisite;
  PisoIntermediateCertificate corrector_one_authorization{};
  PisoStateCorrectionCertificate corrected_c1_authorization{};
  const bool refinement_entry = refinement != nullptr;
  const bool refresh_momentum_flux =
      input.corrector == 2U && !refinement_entry &&
      impl.coupling == CouplingKind::simple;
  std::uint8_t refinement_iteration = 0U;
  PlanFingerprint refinement_collective_lineage = 0U;
  PlanFingerprint refinement_lineage = 0U;
  bool paired_flux_consumed = false;
  if (input.corrector == 1U) {
    impl.c1_temporal_bdf = {};
    impl.c1_temporal_time = 0U;
    impl.corrector_one = {};
    impl.corrected_c1 = {};
    impl.refinement_root_c1 = {};
    impl.refinement_predecessor = {};
    impl.refinement_authority = {};
    impl.terminal_lineage_source = {};
    impl.predecessor_c1 = {};
    if (local &&
        (refinement_entry ||
         input.immersed_interface != impl.immersed_interface))
      local = {StatusCode::invalid_plan, kPisoCoupler};
  } else if (input.corrector == 2U) {
    if (refinement_entry) {
      const bool state_views_valid =
          state != nullptr &&
          valid_pressure_energy_refinement_state_views(*state, impl.cells) &&
          same_piso_field_revision_identity(refinement->velocity_,
                                            as_const(state->velocity)) &&
          same_piso_field_revision_identity(
              refinement->pressure_, as_const(state->pressure_perturbation)) &&
          same_piso_field_revision_identity(refinement->enthalpy_,
                                            as_const(state->enthalpy)) &&
          same_piso_field_revision_identity(refinement->density_,
                                            as_const(state->density)) &&
          same_piso_field_revision_identity(refinement->temperature_,
                                            as_const(state->temperature)) &&
          same_field_identity(as_const(state->velocity),
                              input.trial_velocity) &&
          same_field_identity(as_const(state->density),
                              as_const(input.density)) &&
          same_field_identity(
              as_const(state->pressure_perturbation),
              input.thermophysical_boundary.binding.pressure_perturbation) &&
          same_field_identity(
              as_const(state->enthalpy),
              input.thermophysical_boundary.binding.enthalpy) &&
          same_field_identity(
              as_const(state->density),
              input.thermophysical_boundary.binding.density);
      const bool flux_views_valid =
          detail::valid_flux_view(refinement->flux_, impl.cells,
                                  refinement->flux_.revision) &&
          detail::valid_flux_view(input.trial_flux, impl.cells,
                                  input.trial_flux.revision) &&
          same_candidate_flux_identity(refinement->flux_, input.trial_flux) &&
          state_views_valid &&
          refinement_state_flux_alias_free(*state, input.trial_flux);
      const PlanFingerprint local_state_numeric =
          local && state_views_valid
              ? pressure_energy_refinement_state_numeric(*state, impl.cells)
              : PlanFingerprint{};
      const PlanFingerprint local_flux_numeric =
          local && flux_views_valid
              ? pressure_energy_refinement_flux_numeric(input.trial_flux)
              : PlanFingerprint{};
      const bool authority_matches =
          refinement->valid() && refinement->issuer_ == this &&
          impl.refinement_authority.valid() &&
          impl.refinement_authority.collective_lineage_ ==
              refinement->collective_lineage_ &&
          impl.refinement_authority.lineage_ == refinement->lineage_ &&
          same_state_correction_certificate(
              impl.refinement_authority.predecessor_,
              refinement->predecessor_) &&
          same_state_correction_certificate(impl.refinement_predecessor,
                                            refinement->predecessor_) &&
          state_views_valid &&
          flux_views_valid &&
          input.prior_corrector == refinement->predecessor_.state &&
          input.pressure_reference.pressure_reference ==
              refinement->predecessor_.output_pressure_reference
                  .pressure_reference &&
          local_state_numeric == refinement->rank_local_state_numeric_ &&
          local_flux_numeric == refinement->rank_local_flux_numeric_;
      corrector_one_authorization = impl.refinement_root_c1;
      corrected_c1_authorization = refinement->predecessor_;
      refinement_iteration = refinement->iteration_;
      refinement_collective_lineage = refinement->collective_lineage_;
      refinement_lineage = refinement->lineage_;
      impl.refinement_authority = {};
      impl.refinement_predecessor = {};
      if (local && !authority_matches)
        local = {StatusCode::invalid_plan, kPisoCoupler};
    } else {
      // The ordinary corrector-one authorization remains single-use.  Only a
      // typed provisional C2 commit may authorize a later refinement entry.
      corrector_one_authorization = impl.corrector_one;
      corrected_c1_authorization = impl.corrected_c1;
      impl.refinement_root_c1 = corrector_one_authorization;
    }
    impl.corrector_one = {};
    impl.corrected_c1 = {};
    impl.terminal_lineage_source = {};
    if (local &&
        (!corrector_one_authorization.valid() ||
         input.prior_corrector !=
             (corrected_c1_authorization.valid()
                  ? corrected_c1_authorization.state
                  : corrector_one_authorization.dependency) ||
         input.immersed_interface != impl.immersed_interface))
      local = {StatusCode::invalid_plan, kPisoCoupler};
  } else if (local || refinement_entry) {
    local = {StatusCode::invalid_plan, kPisoCoupler};
  }
  const Int3 cells = impl.cells;
  const bool valid_certificates =
      impl.pressure_boundary.current() &&
      input.momentum.valid() &&
      input.momentum.plan == impl.momentum_plan &&
      input.momentum.scope == EquationAssemblyScope::momentum_predictor &&
      input.predictor.valid() && input.predictor.plan == impl.predictor_plan &&
      input.pressure_reference.valid() &&
      input.pressure_reference.plan == impl.pressure_reference_plan &&
      input.pressure_reference.kind == impl.pressure_reference_kind &&
      input.momentum.time == input.predictor.time &&
      input.momentum.time == input.pressure_reference.time &&
      input.momentum.geometry == input.predictor.geometry &&
      input.momentum.geometry ==
          impl.pressure_boundary.certificate().geometry;
  const auto empty_flux = [](ConstFaceFluxView flux) noexcept {
    return flux.x.base == nullptr && flux.y.base == nullptr &&
           flux.z.base == nullptr && flux.revision == 0U &&
           !flux.certificate.valid();
  };
  const ConstFaceFluxView phi_output = as_const(impl.workspace.phi_h_by_a);
  const bool valid_temporal_reference =
      input.corrector == 1U
          ? detail::valid_flux_view(input.temporal_reference, cells,
                                    input.temporal_reference.revision) &&
                !input.temporal_reference.certificate.valid() &&
                input.temporal_reference.revision !=
                    input.trial_flux.revision &&
                input.temporal_reference.x.base == phi_output.x.base &&
                input.temporal_reference.y.base == phi_output.y.base &&
                input.temporal_reference.z.base == phi_output.z.base &&
                input.temporal_reference.x.storage_identity ==
                    phi_output.x.storage_identity &&
                input.temporal_reference.x.revision_domain ==
                    phi_output.x.revision_domain
          : empty_flux(input.temporal_reference);
  const auto valid_committed_flux = [&](ConstFaceFluxView flux,
                                        RevisionToken revision) noexcept {
    return revision != 0U && flux.revision == revision &&
           detail::valid_flux_view(flux, cells, revision) &&
           flux.certificate.valid() && flux.certificate.matches(flux);
  };
  const ConstFaceFluxView accepted_history =
      input.committed_face_history.accepted;
  const ConstFaceFluxView previous_history =
      input.committed_face_history.previous;
  const bool valid_committed_face_history =
      input.corrector == 1U
          ? valid_committed_flux(accepted_history,
                                 input.predictor.accepted_face_flux) &&
                accepted_history.certificate.authority() ==
                    input.predictor.committed_face_flux_authority &&
                accepted_history.certificate.storage() ==
                    input.predictor.committed_face_flux_storage &&
                accepted_history.certificate.revision_domain() ==
                    input.predictor.committed_face_flux_revision_domain &&
                (input.bdf.order == 2U
                     ? valid_committed_flux(
                           previous_history,
                           input.predictor.previous_face_flux) &&
                           accepted_history.revision !=
                               previous_history.revision &&
                           accepted_history.certificate.authority() ==
                               previous_history.certificate.authority() &&
                           accepted_history.certificate.storage() ==
                               previous_history.certificate.storage() &&
                           accepted_history.certificate.revision_domain() ==
                               previous_history.certificate.revision_domain()
                     : empty_flux(previous_history))
          : empty_flux(accepted_history) && empty_flux(previous_history);
  const bool same_density_lineage =
      input.density.storage_identity ==
          input.predictor.predicted_density_storage &&
      input.density.revision_domain ==
          input.predictor.predicted_density_revision_domain;
  const bool valid_density_authority =
      input.corrector != 1U ||
      (same_density_lineage &&
       ((impl.pressure_reference_kind == PressureReferenceKind::closed_mass &&
         input.density.revision == input.predictor.predicted_density) ||
        (impl.pressure_reference_kind ==
             PressureReferenceKind::boundary_absolute &&
         input.density.revision != input.predictor.predicted_density)));
  const BoundaryThermophysicalGhostPhase thermophysical_phase =
      input.corrector == 1U
          ? BoundaryThermophysicalGhostPhase::corrector_one
          : (input.corrector == 2U
                 ? BoundaryThermophysicalGhostPhase::corrector_two
                 : BoundaryThermophysicalGhostPhase::invalid);
  const BoundaryThermophysicalGhostContext thermophysical_context{
      input.momentum.time, impl.geometry->fingerprint(),
      input.pressure_reference.pressure_reference, input.numeric_boundary,
      thermophysical_phase};
  ThermophysicalBoundaryTokens thermophysical_boundary;
  const bool valid_thermophysical_boundary =
      thermophysical_boundary_tokens(
          *impl.boundary, thermophysical_context,
          input.thermophysical_boundary, as_const(input.density),
          impl.thermodynamics, impl.transport,
          impl.kernels->physical_inlet_material_enabled(),
          thermophysical_boundary);
  const bool closed_reference =
      impl.pressure_reference_kind == PressureReferenceKind::closed_mass;
  const bool valid_c2_pressure_reference =
      input.corrector == 1U || !corrected_c1_authorization.valid() ||
      (closed_reference
           ? same_pressure_reference_certificate(
                 input.pressure_reference,
                 corrected_c1_authorization.output_pressure_reference)
           : same_pressure_reference_certificate(
                 input.pressure_reference,
                 corrected_c1_authorization.input_pressure_reference));
  const bool valid_thermophysical_lineage =
      input.corrector == 1U ||
      (closed_reference && corrected_c1_authorization.valid()
           ? thermophysical_boundary.semantics ==
                 corrected_c1_authorization
                     .thermophysical_boundary_semantics
           : thermophysical_boundary.collective_lineage ==
                     corrector_one_authorization
                         .thermophysical_boundary_collective_lineage &&
                 thermophysical_boundary.rank_local_lineage ==
                     corrector_one_authorization
                         .thermophysical_boundary_rank_local_lineage);
  const ConstFieldView thermophysical_pressure =
      input.thermophysical_boundary.binding.pressure_perturbation;
  const bool has_thermophysical_pressure =
      !empty_field_view(thermophysical_pressure);
  const bool valid_thermophysical_pressure =
      has_thermophysical_pressure &&
      thermophysical_pressure.field == impl.boundary->pressure_field() &&
      detail::valid_cell_view(thermophysical_pressure, cells, 0U, 1U, 1U);
  const bool valid_inputs =
      detail::valid_bdf_coefficients(input.bdf) &&
      input.bdf.order == input.predictor.order &&
      input.numeric_boundary != 0U &&
      (input.corrector == 1U || input.corrector == 2U) &&
      (input.corrector == 1U ? input.prior_corrector == 0U : true) &&
      input.density.field == impl.density_field &&
      detail::valid_cell_view(as_const(input.density), cells, 0U, 1U, 1U) &&
      detail::valid_cell_view(input.trial_velocity, cells, 0U, 3U, 0U) &&
      detail::valid_flux_view(input.trial_flux, cells,
                              input.trial_flux.revision) &&
      !input.trial_flux.certificate.valid() &&
      valid_temporal_reference &&
      valid_committed_face_history &&
      (!refresh_momentum_flux ||
       (impl.c1_temporal_time == input.momentum.time &&
        same_bdf_coefficients(impl.c1_temporal_bdf, input.bdf))) &&
      valid_density_authority &&
      valid_thermophysical_boundary &&
      valid_thermophysical_pressure &&
      valid_c2_pressure_reference &&
      valid_thermophysical_lineage &&
      (input.corrector == 1U
           ? input.trial_flux.revision == input.momentum.face_flux &&
                 input.trial_flux.revision ==
                     input.predictor.paired_face_flux &&
                 input.trial_flux.x.storage_identity ==
                     input.predictor.paired_face_flux_storage &&
                 input.trial_flux.x.revision_domain ==
                     input.predictor.paired_face_flux_revision_domain
           : input.trial_flux.revision !=
                 corrector_one_authorization.trial_face_flux) &&
      detail::valid_cell_view(input.momentum_system.diagonal, cells, 0U, 3U) &&
      detail::valid_cell_view(input.momentum_system.rhs, cells, 0U, 3U);
  const ConstFieldView cell_inputs[]{
      as_const(input.density), input.trial_velocity, thermophysical_pressure,
      as_const(input.momentum_system.diagonal),
      as_const(input.momentum_system.rhs)};
  bool aliases = false;
  const ConstFaceFieldView trial_faces[]{input.trial_flux.x,
                                         input.trial_flux.y,
                                         input.trial_flux.z};
  const ConstFaceFieldView output_faces[]{phi_output.x, phi_output.y,
                                          phi_output.z};
  const FaceFieldView pressure_faces[]{
      impl.workspace.x_pressure_coefficient,
      impl.workspace.y_pressure_coefficient,
      impl.workspace.z_pressure_coefficient};
  if (local && (!valid_certificates || !valid_inputs))
    local = {StatusCode::invalid_plan, kPisoCoupler};
  if (local) {
    for (ConstFieldView view : cell_inputs) {
      aliases = aliases ||
                detail::field_views_overlap(view,
                                            as_const(impl.workspace.r_au)) ||
                detail::field_views_overlap(view,
                                            as_const(impl.workspace.h_by_a));
      const FaceFieldView pressure_faces[]{
          impl.workspace.x_pressure_coefficient,
          impl.workspace.y_pressure_coefficient,
          impl.workspace.z_pressure_coefficient};
      for (FaceFieldView face : pressure_faces) {
        aliases = aliases || detail::cell_face_views_overlap(view, face);
      }
      const ConstFaceFluxView phi = as_const(impl.workspace.phi_h_by_a);
      aliases = aliases || detail::cell_face_views_overlap(view, phi.x) ||
                detail::cell_face_views_overlap(view, phi.y) ||
                detail::cell_face_views_overlap(view, phi.z);
    }
    for (ConstFaceFieldView trial_face : trial_faces) {
      for (ConstFaceFieldView output_face : output_faces) {
        aliases = aliases ||
                  detail::face_views_overlap(trial_face, output_face);
      }
      for (FaceFieldView pressure_face : pressure_faces) {
        aliases = aliases || detail::face_views_overlap(trial_face,
                                                        pressure_face);
      }
    }
    if (input.corrector == 1U) {
      const ConstFaceFieldView accepted_faces[]{accepted_history.x,
                                                accepted_history.y,
                                                accepted_history.z};
      const ConstFaceFieldView previous_faces[]{previous_history.x,
                                                previous_history.y,
                                                previous_history.z};
      const ConstFaceFieldView history_faces[]{
          accepted_faces[0U], accepted_faces[1U], accepted_faces[2U],
          previous_faces[0U], previous_faces[1U], previous_faces[2U]};
      const std::size_t history_count = input.bdf.order == 2U ? 6U : 3U;
      for (std::size_t history_index = 0U;
           history_index < history_count; ++history_index) {
        const ConstFaceFieldView history = history_faces[history_index];
        for (ConstFieldView cell : cell_inputs) {
          aliases = aliases ||
                    detail::cell_face_views_overlap(cell, history);
        }
        aliases = aliases || detail::cell_face_views_overlap(
                                 as_const(impl.workspace.r_au), history) ||
                  detail::cell_face_views_overlap(
                      as_const(impl.workspace.h_by_a), history) ||
                  detail::cell_face_views_overlap(
                      as_const(impl.workspace.pressure_gradient), history);
        for (ConstFaceFieldView output_face : output_faces) {
          aliases = aliases ||
                    detail::face_views_overlap(history, output_face);
        }
        for (ConstFaceFieldView trial_face : trial_faces) {
          aliases = aliases ||
                    detail::face_views_overlap(history, trial_face);
        }
        for (FaceFieldView pressure_face : pressure_faces) {
          aliases = aliases ||
                    detail::face_views_overlap(history, pressure_face);
        }
      }
      if (input.bdf.order == 2U) {
        for (ConstFaceFieldView accepted_face : accepted_faces) {
          for (ConstFaceFieldView previous_face : previous_faces) {
            aliases = aliases || detail::face_views_overlap(
                                     accepted_face, previous_face);
          }
        }
      }
    }
  }
  if (local && aliases)
    local = {StatusCode::invalid_plan, kPisoCoupler};

  const KernelBox box{{0, 0, 0}, cells};
  if (local &&
      (!detail::finite_field_box(as_const(input.density), box, 0U, 1U) ||
       !detail::finite_field_box(input.trial_velocity, box, 0U, 3U) ||
       !detail::finite_field_box(as_const(input.momentum_system.diagonal), box,
                                 0U, 3U) ||
       !detail::finite_field_box(as_const(input.momentum_system.rhs), box, 0U,
                                 3U))) {
    local = {StatusCode::numerical_failure, kPisoNumerical};
  }
  if (local) {
    for (std::int32_t z = -1; z <= cells.z && local; ++z)
      for (std::int32_t y = -1; y <= cells.y && local; ++y)
        for (std::int32_t x = -1; x <= cells.x; ++x) {
          const unsigned outside =
              static_cast<unsigned>(x < 0 || x >= cells.x) +
              static_cast<unsigned>(y < 0 || y >= cells.y) +
              static_cast<unsigned>(z < 0 || z >= cells.z);
          if (outside <= 1U &&
              !std::isfinite(
                  thermophysical_pressure.unchecked({x, y, z}, 0U))) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
        }
  }
  if (local) {
    for (std::int32_t z = 0; z < cells.z && local; ++z) {
      for (std::int32_t y = 0; y < cells.y && local; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          if (!finite_positive(input.density.unchecked(cell, 0U))) {
            local = {StatusCode::numerical_failure, kPisoNumerical};
            break;
          }
          for (std::uint8_t component = 0U; component < 3U; ++component) {
            const double diagonal =
                input.momentum_system.diagonal.unchecked(cell, component);
            const double rhs =
                input.momentum_system.rhs.unchecked(cell, component);
            const double volume = detail::cell_volume(*impl.kernels, cell);
            const double r_au = volume / diagonal;
            const double h_by_a = rhs / diagonal;
            if (!finite_positive(diagonal) || !finite_positive(volume) ||
                !finite_positive(r_au) || !std::isfinite(h_by_a)) {
              local = {StatusCode::numerical_failure, kPisoNumerical};
              break;
            }
          }
        }
      }
    }
  }
  if (local) {
    for (std::int32_t z = 0; z < cells.z; ++z) {
      for (std::int32_t y = 0; y < cells.y; ++y) {
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const Int3 cell{x, y, z};
          const double volume = detail::cell_volume(*impl.kernels, cell);
          for (std::uint8_t component = 0U; component < 3U; ++component) {
            const double diagonal =
                input.momentum_system.diagonal.unchecked(cell, component);
            impl.workspace.r_au.unchecked(cell, component) = volume / diagonal;
            // The momentum stage now publishes a true converged predictor.
            // Consume the supplied velocity and diagonal together. SIMPLE
            // supplies a new momentum solve for C2; PISO and pressure-only
            // refinements supply the preceding corrected velocity instead.
            impl.workspace.h_by_a.unchecked(cell, component) =
                input.trial_velocity.unchecked(cell, component);
          }
        }
      }
    }
  }
  if (local) {
    const std::array<ConstFieldView, 1U> pressure_reads{
        thermophysical_pressure};
    const std::array<FieldView, 1U> gradient_writes{
        impl.workspace.pressure_gradient};
    const KernelInvocation gradient_invocation{
        {pressure_reads.data(), pressure_reads.size()},
        {gradient_writes.data(), gradient_writes.size()}, box, 0U, 0U, 1U,
        0U, nullptr};
    local = cartesian_gradient(*impl.kernels, gradient_invocation);
    if (local && input.immersed_interface != nullptr) {
      local = input.immersed_interface->correct_pressure_gradient(
          thermophysical_pressure, impl.workspace.pressure_gradient);
    }
  }
  std::array<FieldView, 4U> halo_views{
      input.density, impl.workspace.r_au, impl.workspace.h_by_a,
      impl.workspace.pressure_gradient};
  HaloTicket ticket;
  Status status = impl.halo->begin(
      impl.halo_stage, {halo_views.data(), halo_views.size()}, local, ticket);
  if (status) {
    status = impl.halo->finish(ticket,
                               {halo_views.data(), halo_views.size()});
  }
  if (!status) {
    return status;
  }
  const FieldView density_with_ghosts = halo_views[0U];
  impl.workspace.r_au = halo_views[1U];
  impl.workspace.h_by_a = halo_views[2U];
  impl.workspace.pressure_gradient = halo_views[3U];
  const RevisionToken density_ghost_revision =
      impl.halo->ghost_revision(density_with_ghosts.field);
  ThermophysicalBoundaryTokens revalidated_thermophysical_boundary;
  Status post_halo_local;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const bool injected_post_halo_failure =
      g_post_halo_revalidation_failure_rank.exchange(
          -1, std::memory_order_relaxed) == impl.rank;
#else
  constexpr bool injected_post_halo_failure = false;
#endif
  if (density_ghost_revision != density_with_ghosts.revision ||
      injected_post_halo_failure ||
      !thermophysical_boundary_tokens(
          *impl.boundary, thermophysical_context,
          input.thermophysical_boundary, as_const(density_with_ghosts),
          impl.thermodynamics, impl.transport,
          impl.kernels->physical_inlet_material_enabled(),
          revalidated_thermophysical_boundary) ||
      revalidated_thermophysical_boundary.semantics !=
          thermophysical_boundary.semantics ||
      revalidated_thermophysical_boundary.collective_lineage !=
          thermophysical_boundary.collective_lineage ||
      revalidated_thermophysical_boundary.target !=
          thermophysical_boundary.target ||
      revalidated_thermophysical_boundary.rank_local_lineage !=
          thermophysical_boundary.rank_local_lineage ||
      revalidated_thermophysical_boundary.rank_local_binding !=
          thermophysical_boundary.rank_local_binding) {
    post_halo_local = {StatusCode::invalid_plan, kPisoCoupler};
  }
  int post_halo_lowest = -1;
  const Status post_halo_consensus =
      collective_status(impl.communicator, post_halo_local, impl.rank,
                        impl.size, post_halo_lowest);
  if (!post_halo_consensus) return post_halo_consensus;
  // MPI exchange owns inter-rank ghosts only.  Physical rho ghosts arrive
  // already closed by the thermophysical boundary authority from the same
  // p/h/Y revision.  Replacing them with owner rho here breaks EOS closure
  // and changes the pressure-face coefficient at Dirichlet thermodynamic
  // boundaries.  rAU is algebraic and retains its zero-normal-gradient
  // closure below.
  fill_physical_zero_gradient(impl.workspace.r_au, cells, 3U, 1U,
                              *impl.boundary);
  fill_physical_zero_gradient(impl.workspace.pressure_gradient, cells, 3U,
                              1U, *impl.boundary);
  FieldView constrained_h_by_a = impl.workspace.h_by_a;
  constrained_h_by_a.field = impl.boundary->velocity_field();
  status = apply_boundary_ghosts(
      BoundaryStage::momentum, *impl.boundary,
      {&constrained_h_by_a, 1U}, input.boundary_values);
  if (!status) {
    return status;
  }
  status = fill_pressure_coefficients<CartesianAxis::x>(
      *impl.kernels, as_const(density_with_ghosts),
      as_const(impl.workspace.r_au),
      *impl.geometry, impl.patch, impl.pressure_boundary,
      impl.workspace.x_pressure_coefficient);
  if (status) {
    status = fill_pressure_coefficients<CartesianAxis::y>(
        *impl.kernels, as_const(density_with_ghosts),
        as_const(impl.workspace.r_au),
        *impl.geometry, impl.patch, impl.pressure_boundary,
        impl.workspace.y_pressure_coefficient);
  }
  if (status) {
    status = fill_pressure_coefficients<CartesianAxis::z>(
        *impl.kernels, as_const(density_with_ghosts),
        as_const(impl.workspace.r_au),
        *impl.geometry, impl.patch, impl.pressure_boundary,
        impl.workspace.z_pressure_coefficient);
  }
  if (!status) {
    return status;
  }
  if (input.corrector == 1U || refresh_momentum_flux) {
    const ConstFaceFieldView temporal_faces[]{
        input.temporal_reference.x, input.temporal_reference.y,
        input.temporal_reference.z};
    const ConstFaceFieldView paired_faces[]{input.trial_flux.x,
                                            input.trial_flux.y,
                                            input.trial_flux.z};
    const ConstFaceFieldView accepted_faces[]{accepted_history.x,
                                              accepted_history.y,
                                              accepted_history.z};
    const ConstFaceFieldView previous_faces[]{previous_history.x,
                                              previous_history.y,
                                              previous_history.z};
    const FaceFieldView output_faces[]{impl.workspace.phi_h_by_a.x,
                                       impl.workspace.phi_h_by_a.y,
                                       impl.workspace.phi_h_by_a.z};
    const FaceFieldView auxiliary_faces[]{impl.fixed_candidate_face_aux.x,
                                          impl.fixed_candidate_face_aux.y,
                                          impl.fixed_candidate_face_aux.z};
    const ConstFaceFieldView coefficient_faces[]{
        as_const(impl.workspace.x_pressure_coefficient),
        as_const(impl.workspace.y_pressure_coefficient),
        as_const(impl.workspace.z_pressure_coefficient)};
    for (std::size_t axis_index = 0U; axis_index < 3U && status;
         ++axis_index) {
      const auto axis = static_cast<CartesianAxis>(axis_index);
      const FaceFieldView output = output_faces[axis_index];
      for (std::int32_t z = 0; z < output.extents.z && status; ++z) {
        for (std::int32_t y = 0; y < output.extents.y && status; ++y) {
          for (std::int32_t x = 0; x < output.extents.x; ++x) {
            const Int3 face{x, y, z};
            const std::int32_t normal = axis_value(face, axis);
            const std::int32_t extent = axis_value(cells, axis);
            const bool boundary_face = normal == 0 || normal == extent;
            bool fixed_flux = false;
            if (boundary_face) {
              PressureCorrectionFaceRule rule;
              status =
                  impl.pressure_boundary.face_rule_unchecked(axis, face, rule);
              if (!status) {
                break;
              }
              fixed_flux =
                  rule.kind ==
                  PressureCorrectionFaceKind::homogeneous_neumann;
              if (fixed_flux) {
                const BoundaryFacePlan* plan = nullptr;
                status = impl.boundary->face(cartesian_face(axis, rule.high), plan);
                if (!status || plan == nullptr) {
                  status = {StatusCode::invalid_plan, kPisoPressureBoundary};
                  break;
                }
                // Neumann pressure does not prescribe mass flux at this
                // explicitly adjustable outlet. Retain its momentum predictor.
                fixed_flux = plan->flow_kind != BoundaryKind::zero_gradient_mass_outlet;
              }
            }
            if (fixed_flux) {
              const double paired =
                  paired_faces[axis_index].unchecked(face);
              if (!std::isfinite(paired)) {
                status = {StatusCode::numerical_failure, kPisoNumerical};
                break;
              }
              paired_flux_consumed = true;
              output.unchecked(face) = paired;
              auxiliary_faces[axis_index].unchecked(face) = 0.0;
              continue;
            }
            Int3 left = face;
            if (axis == CartesianAxis::x)
              --left.x;
            else if (axis == CartesianAxis::y)
              --left.y;
            else
              --left.z;
            const std::uint8_t component =
                static_cast<std::uint8_t>(axis_index);
            const double left_rho = density_with_ghosts.unchecked(left, 0U);
            const double right_rho = density_with_ghosts.unchecked(face, 0U);
            const double current =
                detail::interpolate_face(
                    *impl.kernels, axis, normal,
                    left_rho * impl.workspace.h_by_a.unchecked(left,
                                                               component),
                    right_rho * impl.workspace.h_by_a.unchecked(face,
                                                                component)) *
                detail::face_area(*impl.kernels, axis, face);
            const double rho_r_au = detail::interpolate_face(
                *impl.kernels, axis, normal,
                left_rho * impl.workspace.r_au.unchecked(left, component),
                right_rho * impl.workspace.r_au.unchecked(face, component));
            const double weight = input.bdf.a0 * rho_r_au;
            const double temporal =
                input.corrector == 1U
                    ? temporal_faces[axis_index].unchecked(face)
                    : 0.0;
            const double accepted =
                input.corrector == 1U
                    ? accepted_faces[axis_index].unchecked(face)
                    : 0.0;
            const double previous =
                input.corrector == 1U && input.bdf.order == 2U
                    ? previous_faces[axis_index].unchecked(face)
                    : 0.0;
            const double normalized_history =
                input.bdf.order == 2U
                    ? (-input.bdf.a1 * accepted -
                       input.bdf.a2 * previous) /
                          input.bdf.a0
                    : accepted;
            const double history_offset =
                refresh_momentum_flux
                    ? auxiliary_faces[axis_index].unchecked(face)
                    : normalized_history - temporal;
            const double pressure_gradient_flux =
                detail::interpolate_face(
                    *impl.kernels, axis, normal,
                    left_rho *
                        impl.workspace.r_au.unchecked(left, component) *
                        impl.workspace.pressure_gradient.unchecked(
                            left, component),
                    right_rho *
                        impl.workspace.r_au.unchecked(face, component) *
                        impl.workspace.pressure_gradient.unchecked(
                            face, component)) *
                detail::face_area(*impl.kernels, axis, face);
            const double pressure_jump_flux =
                impl.pressure_boundary.mass_flux_response_unchecked(
                    thermophysical_pressure, axis, face,
                    coefficient_faces[axis_index].unchecked(face));
            const double value =
                current + weight * history_offset +
                pressure_gradient_flux + pressure_jump_flux;
            if (!std::isfinite(current) || !std::isfinite(rho_r_au) ||
                !std::isfinite(weight) || weight < 0.0 ||
                !std::isfinite(temporal) ||
                !std::isfinite(accepted) || !std::isfinite(previous) ||
                !std::isfinite(normalized_history) ||
                !std::isfinite(history_offset) ||
                !std::isfinite(pressure_gradient_flux) ||
                !std::isfinite(pressure_jump_flux) ||
                !std::isfinite(value)) {
              status = {StatusCode::numerical_failure, kPisoNumerical};
              break;
            }
            output.unchecked(face) = value;
            // C1 candidates use the BDF/history offset. A fresh SIMPLE C2
            // has rebuilt the flux from its new U and rAU; subsequent C2
            // candidates are increments around that new momentum baseline.
            auxiliary_faces[axis_index].unchecked(face) =
                refresh_momentum_flux ? value - current : history_offset;
          }
        }
      }
    }
    if (status) {
      RevisionToken corrected_revision = kFnvOffset;
      corrected_revision =
          hash_mix(corrected_revision,
                   refresh_momentum_flux
                       ? corrector_one_authorization.temporal_face_flux
                       : input.temporal_reference.revision);
      corrected_revision =
          hash_mix(corrected_revision,
                   refresh_momentum_flux
                       ? corrector_one_authorization.committed_face_history
                       : accepted_history.revision);
      corrected_revision =
          hash_mix(corrected_revision, previous_history.revision);
      if (paired_flux_consumed || refresh_momentum_flux) {
        corrected_revision =
            hash_mix(corrected_revision, input.trial_flux.revision);
      }
      corrected_revision = hash_mix(corrected_revision, input.momentum.state);
      corrected_revision =
          hash_mix(corrected_revision, thermophysical_pressure.revision);
      impl.workspace.phi_h_by_a.revision =
          corrected_revision == 0U ? RevisionToken{1U}
                                   : corrected_revision;
    }
  } else {
    // A pressure-only PISO corrector or typed pressure/enthalpy refinement
    // uses its predecessor flux as the incremental base. A fresh SIMPLE
    // momentum sweep is handled above and must not enter this path.
    const ConstFaceFieldView input_faces[]{
        input.trial_flux.x, input.trial_flux.y, input.trial_flux.z};
    const FaceFieldView output_faces[]{
        impl.workspace.phi_h_by_a.x, impl.workspace.phi_h_by_a.y,
        impl.workspace.phi_h_by_a.z};
    impl.workspace.phi_h_by_a.revision = input.trial_flux.revision;
    for (std::uint8_t axis = 0U; axis < 3U && status; ++axis) {
      const Int3 extents = output_faces[axis].extents;
      for (std::int32_t z = 0; z < extents.z && status; ++z) {
        for (std::int32_t y = 0; y < extents.y && status; ++y) {
          for (std::int32_t x = 0; x < extents.x; ++x) {
            const double value = input_faces[axis].unchecked({x, y, z});
            if (!std::isfinite(value)) {
              status = {StatusCode::numerical_failure, kPisoNumerical};
              break;
            }
            output_faces[axis].unchecked({x, y, z}) = value;
          }
        }
      }
    }
    // C2 starts from the already corrected C1 total flux, but its candidate
    // density response must not be lost by a byte-copy base.  Retain the
    // explicit offset Phi0-Q(rho0), with Q=A I(rho HbyA), so replay can
    // refresh Q(rho_alpha) while preserving the exact C1 base at alpha zero.
    const FaceFieldView auxiliary_faces[]{impl.fixed_candidate_face_aux.x,
                                          impl.fixed_candidate_face_aux.y,
                                          impl.fixed_candidate_face_aux.z};
    for (std::uint8_t axis_index = 0U; axis_index < 3U && status;
         ++axis_index) {
      const auto axis = static_cast<CartesianAxis>(axis_index);
      const ConstFaceFieldView base = input_faces[axis_index];
      const FaceFieldView auxiliary = auxiliary_faces[axis_index];
      for (std::int32_t z = 0; z < auxiliary.extents.z && status; ++z) {
        for (std::int32_t y = 0; y < auxiliary.extents.y && status; ++y) {
          for (std::int32_t x = 0; x < auxiliary.extents.x; ++x) {
            const Int3 face{x, y, z};
            Int3 left = face;
            if (axis == CartesianAxis::x)
              --left.x;
            else if (axis == CartesianAxis::y)
              --left.y;
            else
              --left.z;
            const std::uint8_t component = axis_index;
            const double q =
                detail::interpolate_face(
                    *impl.kernels, axis, axis_value(face, axis),
                    density_with_ghosts.unchecked(left, 0U) *
                        impl.workspace.h_by_a.unchecked(left, component),
                    density_with_ghosts.unchecked(face, 0U) *
                        impl.workspace.h_by_a.unchecked(face, component)) *
                detail::face_area(*impl.kernels, axis, face);
            const double offset = base.unchecked(face) - q;
            if (!std::isfinite(q) || !std::isfinite(offset)) {
              status = {StatusCode::numerical_failure, kPisoNumerical};
              break;
            }
            auxiliary.unchecked(face) = offset;
          }
        }
      }
    }
  }
  if (!status) {
    return status;
  }
  if (impl.has_pressure_outlet_boundary) {
    status = impl.close_fixed_backflow_predictor(input.trial_velocity);
    int backflow_lowest = -1;
    status = collective_status(impl.communicator, status, impl.rank, impl.size,
                               backflow_lowest);
    if (!status) return status;
  }
  if (input.immersed_interface != nullptr) {
    status = input.immersed_interface->constrain_pressure_predictor(
        impl.workspace.h_by_a, impl.workspace.phi_h_by_a);
    if (!status) return status;
  }

  std::uint64_t r_au_dependency = kFnvOffset;
  r_au_dependency = hash_mix(r_au_dependency, input.momentum.state);
  r_au_dependency = mix_view(
      r_au_dependency, as_const(input.momentum_system.diagonal));
  // Density is intentionally explicit rather than assumed to be represented
  // by the diagonal certificate: source/constraint implementations may keep
  // the same matrix storage while changing its thermophysical authority.
  r_au_dependency = mix_view(r_au_dependency, as_const(input.density));
  r_au_dependency = hash_mix(r_au_dependency, double_bits(input.bdf.a0));
  r_au_dependency = hash_mix(r_au_dependency, input.bdf.order);

  std::uint64_t h_by_a_dependency = kFnvOffset;
  h_by_a_dependency = hash_mix(h_by_a_dependency, r_au_dependency);
  h_by_a_dependency = mix_view(
      h_by_a_dependency, as_const(input.momentum_system.rhs));
  h_by_a_dependency = mix_view(h_by_a_dependency, input.trial_velocity);

  std::uint64_t pressure_face_dependency = kFnvOffset;
  pressure_face_dependency =
      hash_mix(pressure_face_dependency, r_au_dependency);
  pressure_face_dependency =
      mix_view(pressure_face_dependency, as_const(input.density));
  pressure_face_dependency = hash_mix(
      pressure_face_dependency,
      input.pressure_reference.pressure_reference);
  pressure_face_dependency =
      hash_mix(pressure_face_dependency, input.numeric_boundary);
  pressure_face_dependency =
      hash_mix(pressure_face_dependency, density_ghost_revision);
  pressure_face_dependency = hash_mix(
      pressure_face_dependency, thermophysical_boundary.semantics);
  pressure_face_dependency = hash_mix(
      pressure_face_dependency, thermophysical_boundary.collective_lineage);
  pressure_face_dependency =
      hash_mix(pressure_face_dependency, thermophysical_boundary.target);
  pressure_face_dependency = hash_mix(
      pressure_face_dependency, thermophysical_boundary.rank_local_binding);
  pressure_face_dependency = hash_mix(
      pressure_face_dependency, thermophysical_boundary.rank_local_lineage);

  RevisionToken committed_face_history_dependency = 0U;
  if (input.corrector == 1U) {
    const auto mix_committed_flux = [&](std::uint64_t hash,
                                        ConstFaceFluxView flux) noexcept {
      hash = mix_face(hash, flux.x);
      hash = mix_face(hash, flux.y);
      hash = mix_face(hash, flux.z);
      hash = hash_mix(hash, flux.revision);
      hash = hash_mix(hash, flux.certificate.revision());
      hash = hash_mix(hash, flux.certificate.authority());
      hash = hash_mix(hash, flux.certificate.storage());
      return hash_mix(hash, flux.certificate.revision_domain());
    };
    std::uint64_t history_dependency = kFnvOffset;
    history_dependency =
        mix_committed_flux(history_dependency, accepted_history);
    if (input.bdf.order == 2U) {
      history_dependency =
          mix_committed_flux(history_dependency, previous_history);
    }
    committed_face_history_dependency =
        history_dependency == 0U ? RevisionToken{1U} : history_dependency;
  }

  std::uint64_t phi_h_by_a_dependency = kFnvOffset;
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, h_by_a_dependency);
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, pressure_face_dependency);
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, input.predictor.state);
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, input.momentum.face_flux);
  if (input.corrector == 2U || paired_flux_consumed) {
    phi_h_by_a_dependency =
        mix_face(phi_h_by_a_dependency, input.trial_flux.x);
    phi_h_by_a_dependency =
        mix_face(phi_h_by_a_dependency, input.trial_flux.y);
    phi_h_by_a_dependency =
        mix_face(phi_h_by_a_dependency, input.trial_flux.z);
    phi_h_by_a_dependency =
        hash_mix(phi_h_by_a_dependency, input.trial_flux.revision);
  }
  if (input.corrector == 1U) {
    phi_h_by_a_dependency =
        mix_view(phi_h_by_a_dependency, thermophysical_pressure);
    phi_h_by_a_dependency = hash_mix(
        phi_h_by_a_dependency, committed_face_history_dependency);
    phi_h_by_a_dependency = mix_face(phi_h_by_a_dependency,
                                     input.temporal_reference.x);
    phi_h_by_a_dependency = mix_face(phi_h_by_a_dependency,
                                     input.temporal_reference.y);
    phi_h_by_a_dependency = mix_face(phi_h_by_a_dependency,
                                     input.temporal_reference.z);
    phi_h_by_a_dependency = hash_mix(
        phi_h_by_a_dependency, input.temporal_reference.revision);
  }
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, input.numeric_boundary);
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, double_bits(input.bdf.a0));
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, double_bits(input.bdf.a1));
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, double_bits(input.bdf.a2));
  phi_h_by_a_dependency =
      hash_mix(phi_h_by_a_dependency, input.bdf.order);
  if (input.immersed_interface != nullptr)
    phi_h_by_a_dependency = hash_mix(
        phi_h_by_a_dependency, input.immersed_interface->fingerprint());

  std::uint64_t dependency = kFnvOffset;
  dependency = hash_mix(dependency, phi_h_by_a_dependency);
  dependency = hash_mix(dependency, input.prior_corrector);
  dependency = hash_mix(dependency, input.corrector);
  dependency = hash_mix(dependency, thermophysical_boundary.semantics);
  dependency =
      hash_mix(dependency, thermophysical_boundary.collective_lineage);
  dependency = hash_mix(dependency, thermophysical_boundary.target);
  dependency =
      hash_mix(dependency, thermophysical_boundary.rank_local_binding);
  dependency =
      hash_mix(dependency, thermophysical_boundary.rank_local_lineage);
  dependency = hash_mix(dependency, refinement_iteration);
  dependency = hash_mix(dependency, refinement_collective_lineage);
  dependency = hash_mix(dependency, refinement_lineage);
  dependency = dependency == 0U ? 1U : dependency;
  PisoIntermediateCertificate candidate;
  candidate.plan = impl.fingerprint;
  candidate.r_au =
      hash_mix(r_au_dependency, impl.workspace.r_au.revision);
  candidate.h_by_a =
      hash_mix(h_by_a_dependency, impl.workspace.h_by_a.revision);
  candidate.pressure_face_coefficient = hash_mix(
      pressure_face_dependency,
      impl.workspace.x_pressure_coefficient.storage_identity ^
          impl.workspace.y_pressure_coefficient.storage_identity ^
          impl.workspace.z_pressure_coefficient.storage_identity);
  candidate.phi_h_by_a = hash_mix(
      phi_h_by_a_dependency, impl.workspace.phi_h_by_a.revision);
  candidate.trial_face_flux = input.trial_flux.revision;
  candidate.temporal_face_flux =
      input.corrector == 1U ? input.temporal_reference.revision : 0U;
  candidate.committed_face_history =
      input.corrector == 1U ? committed_face_history_dependency : 0U;
  candidate.dependency = dependency;
  candidate.corrector = input.corrector;
  candidate.thermophysical_boundary_semantics =
      thermophysical_boundary.semantics;
  candidate.thermophysical_boundary_target = thermophysical_boundary.target;
  candidate.thermophysical_boundary_rank_local_binding =
      thermophysical_boundary.rank_local_binding;
  candidate.thermophysical_boundary_collective_lineage =
      thermophysical_boundary.collective_lineage;
  candidate.thermophysical_boundary_rank_local_lineage =
      thermophysical_boundary.rank_local_lineage;
  candidate.pressure_energy_refinement = refinement_iteration;
  candidate.pressure_energy_refinement_collective_lineage =
      refinement_collective_lineage;
  candidate.pressure_energy_refinement_lineage = refinement_lineage;
  if (input.corrector == 1U) {
    impl.corrector_one = candidate;
    impl.c1_temporal_bdf = input.bdf;
    impl.c1_temporal_time = input.momentum.time;
  } else {
    impl.terminal_lineage_source = candidate;
    impl.current_corrected_c1 = corrected_c1_authorization;
  }
  impl.current = candidate;
  impl.current_trial_velocity = input.trial_velocity;
  if (has_thermophysical_pressure) {
    impl.current_pressure_perturbation = thermophysical_pressure;
    impl.current_pressure_perturbation_numeric_fingerprint =
        scalar_reach_one_numeric_fingerprint(thermophysical_pressure, cells);
  }
  impl.current_thermophysical_context = thermophysical_context;
  impl.current_absolute_pressure_reference =
      input.thermophysical_boundary.binding.pressure_reference;
  for (std::int32_t z = -1; z <= cells.z; ++z)
    for (std::int32_t y = -1; y <= cells.y; ++y)
      for (std::int32_t x = -1; x <= cells.x; ++x) {
        const unsigned outside =
            static_cast<unsigned>(x < 0 || x >= cells.x) +
            static_cast<unsigned>(y < 0 || y >= cells.y) +
            static_cast<unsigned>(z < 0 || z >= cells.z);
        if (outside > 1U) continue;
        impl.fixed_candidate_density.unchecked({x, y, z}, 0U) =
            density_with_ghosts.unchecked({x, y, z}, 0U);
      }
  RevisionToken fixed_revision = hash_mix(
      hash_mix(candidate.dependency, input.density.revision),
      density_ghost_revision);
  if (fixed_revision == 0U) fixed_revision = 1U;
  impl.fixed_candidate_density.revision = fixed_revision;
  impl.fixed_candidate_face_aux.revision =
      hash_mix(fixed_revision, candidate.phi_h_by_a);
  if (impl.fixed_candidate_face_aux.revision == 0U)
    impl.fixed_candidate_face_aux.revision = 1U;
  impl.fixed_candidate_bdf = input.bdf;
  impl.fixed_candidate_baseline =
      hash_mix(candidate.dependency, UINT64_C(0x66726f7a656e6261));
  if (impl.fixed_candidate_baseline == 0U)
    impl.fixed_candidate_baseline = 1U;
  const bool empty_activity =
      impl.continuity_activity.cells.data == nullptr &&
      impl.continuity_activity.cells.size == 0U &&
      impl.continuity_activity.x_faces.data == nullptr &&
      impl.continuity_activity.x_faces.size == 0U &&
      impl.continuity_activity.y_faces.data == nullptr &&
      impl.continuity_activity.y_faces.size == 0U &&
      impl.continuity_activity.z_faces.data == nullptr &&
      impl.continuity_activity.z_faces.size == 0U &&
      impl.continuity_activity.local_fingerprint == 0U &&
      impl.continuity_activity.collective_fingerprint == 0U;
  const bool complete_activity =
      impl.continuity_activity.cells.data != nullptr &&
      impl.continuity_activity.cells.size != 0U &&
      impl.continuity_activity.x_faces.data != nullptr &&
      impl.continuity_activity.x_faces.size != 0U &&
      impl.continuity_activity.y_faces.data != nullptr &&
      impl.continuity_activity.y_faces.size != 0U &&
      impl.continuity_activity.z_faces.data != nullptr &&
      impl.continuity_activity.z_faces.size != 0U &&
      impl.continuity_activity.local_fingerprint != 0U &&
      impl.continuity_activity.collective_fingerprint != 0U;
  const bool periodic_candidate_scope =
      entirely_periodic(*impl.boundary) &&
      impl.pressure_reference_kind == PressureReferenceKind::closed_mass &&
      ((input.immersed_interface == nullptr &&
        impl.pressure_correction_donors == nullptr &&
        impl.candidate_pressure_correction_donors == nullptr &&
        empty_activity) ||
       (input.immersed_interface != nullptr &&
        impl.pressure_correction_donors != nullptr &&
        impl.candidate_pressure_correction_donors != nullptr &&
        impl.candidate_pressure_correction_donor_fingerprint ==
            impl.candidate_pressure_correction_donors->fingerprint() &&
        complete_activity));
  const bool open_candidate_scope =
      !entirely_periodic(*impl.boundary) &&
      impl.pressure_reference_kind ==
          PressureReferenceKind::boundary_absolute &&
      input.immersed_interface == nullptr &&
      impl.pressure_correction_donors == nullptr &&
      impl.candidate_pressure_correction_donors == nullptr && empty_activity;
  const bool open_ibm_candidate_scope =
      !entirely_periodic(*impl.boundary) &&
      impl.pressure_reference_kind ==
          PressureReferenceKind::boundary_absolute &&
      input.immersed_interface != nullptr &&
      impl.pressure_correction_donors != nullptr &&
      impl.candidate_pressure_correction_donors != nullptr &&
      impl.candidate_pressure_correction_donor_fingerprint ==
          impl.candidate_pressure_correction_donors->fingerprint() &&
      complete_activity;
  impl.fixed_candidate_cartesian =
      periodic_candidate_scope || open_candidate_scope ||
      open_ibm_candidate_scope;
  impl.fixed_candidate_numeric =
      impl.fixed_candidate_numeric_fingerprint();
  if (impl.fixed_candidate_numeric == 0U) {
    impl.fixed_candidate_baseline = 0U;
    impl.fixed_candidate_cartesian = false;
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  impl.fixed_candidate_baseline = hash_mix(
      impl.fixed_candidate_baseline, impl.fixed_candidate_numeric);
  if (impl.fixed_candidate_baseline == 0U)
    impl.fixed_candidate_baseline = 1U;
  certificate = candidate;
  return {};
}

}  // namespace hundun
