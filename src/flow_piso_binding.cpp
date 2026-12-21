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

using piso_detail::double_bits;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCollective;
using piso_detail::kPisoCoupler;
using piso_detail::mix_candidate_field_values;
using piso_detail::mix_candidate_flux_binding;
using piso_detail::mix_candidate_flux_values;
using piso_detail::mix_complete_view_identity;
using piso_detail::mix_face;
using piso_detail::mix_view;
using piso_detail::same_cells;
using piso_detail::scalar_reach_one_numeric_fingerprint;

namespace {

bool valid_face_workspace(FaceFieldView view, CartesianAxis axis,
                          Int3 cells) noexcept {
  return detail::valid_equation_face_view(view, axis, cells);
}

bool cell_aliases_face(ConstFieldView cell, FaceFieldView face) noexcept {
  return detail::cell_face_views_overlap(cell, face);
}

}  // namespace

Status PressureVelocityCoupler::Impl::close_fixed_backflow_predictor(ConstFieldView velocity) noexcept {
    if (boundary->pressure_driven_backflow()) return {};
    const FaceFieldView fluxes[]{workspace.phi_h_by_a.x,
        workspace.phi_h_by_a.y, workspace.phi_h_by_a.z};
    const FaceFieldView coefficients[]{workspace.x_pressure_coefficient,
        workspace.y_pressure_coefficient, workspace.z_pressure_coefficient};
    for (std::size_t f = 0U; f < 6U; ++f) {
      const auto face = static_cast<CartesianFace>(f);
      const BoundaryFacePlan* plan = nullptr;
      if (!boundary->face(face, plan) || plan == nullptr)
        return {StatusCode::invalid_plan, kPisoCoupler};
      if (!plan->local_owner || plan->periodic ||
          plan->flow_kind != BoundaryKind::pressure_outlet ||
          boundary->allow_backflow().data[plan->flow_parameter] == 0U)
        continue;
      const bool high = f % 2U != 0U;
      const int inner_count = f < 2U ? cells.y : cells.x;
      const int outer_count = f < 4U ? cells.z : cells.y;
      bool has_inflow = false;
      for (int outer = 0; outer < outer_count; ++outer)
        for (int inner = 0; inner < inner_count; ++inner) {
          const Int3 owner = f < 2U ? Int3{high ? cells.x-1 : 0, inner, outer}
              : f < 4U ? Int3{inner, high ? cells.y-1 : 0, outer}
                        : Int3{inner, outer, high ? cells.z-1 : 0};
          has_inflow = has_inflow ||
              (high ? 1.0 : -1.0) * velocity.unchecked(owner, f / 2U) < 0.0;
        }
      if (!has_inflow) continue;
      if (thermodynamics_plan == nullptr)
        return {StatusCode::invalid_plan, kPisoCoupler};
      for (std::size_t s = 0U; s < independent_species_count; ++s) {
        bool found = false;
        const auto spans = boundary->spans();
        for (std::size_t j = 0U; j < spans.size; ++j) {
          const BoundaryIndexSpan& span = spans.data[j];
          if (span.stage == BoundaryStage::scalar && span.face == face &&
              span.field == independent_species_semantic_fields[s]) {
            fixed_candidate_composition_values[s] =
                boundary->scalar_backflow_targets().data[span.parameter];
            found = true;
            break;
          }
        }
        if (!found) return {StatusCode::invalid_plan, kPisoCoupler};
      }
      const auto p = plan->flow_parameter;
      const double temperature = boundary->backflow_temperature_targets().data[p];
      const Span<const double> composition{fixed_candidate_composition_values.get(),
                                           independent_species_count};
      double h = 0.0, cp = 0.0, gas = 0.0;
      Status status = thermodynamics_plan->mixture_enthalpy(temperature, composition, h, cp, gas);
      const Real3 prescribed{boundary->backflow_velocity_x().data[p],
          boundary->backflow_velocity_y().data[p], boundary->backflow_velocity_z().data[p]};
      ThermoState thermo;
      if (status) status = thermodynamics_plan->evaluate(
          boundary->pressure_targets().data[p], h, composition, prescribed, thermo, temperature);
      if (!status) return status;
      const auto axis = static_cast<CartesianAxis>(f / 2U);
      for (int outer = 0; outer < outer_count; ++outer)
        for (int inner = 0; inner < inner_count; ++inner) {
          Int3 index = f < 2U ? Int3{high ? cells.x : 0, inner, outer}
              : f < 4U ? Int3{inner, high ? cells.y : 0, outer}
                        : Int3{inner, outer, high ? cells.z : 0};
          Int3 owner = index;
          if (high) (f < 2U ? owner.x : f < 4U ? owner.y : owner.z)--;
          if ((high ? 1.0 : -1.0) * velocity.unchecked(owner, f / 2U) >= 0.0)
            continue;
          const double speed = f < 2U ? prescribed.x : f < 4U ? prescribed.y : prescribed.z;
          fluxes[f / 2U].unchecked(index) =
              thermo.rho * speed * detail::face_area(*kernels, axis, index);
          coefficients[f / 2U].unchecked(index) = 0.0;
        }
    }
    return {};
  }

Status PressureVelocityCoupler::Impl::collective_candidate_provenance_batch(
      const CandidateProvenanceBatchEntry* entries, std::size_t entry_count,
      PlanFingerprint* provenances) const noexcept {
    if (communicator == MPI_COMM_NULL || size <= 0 || entries == nullptr ||
        provenances == nullptr || entry_count == 0U ||
        entry_count > kCandidateProvenanceBatchCapacity ||
        !fixed_candidate_collective_hashes) {
      return {StatusCode::invalid_plan, kPisoCoupler};
    }
    for (std::size_t entry = 0U; entry < entry_count; ++entry)
      provenances[entry] = 0U;
    bool has_dependencies = false;
    std::array<std::uint64_t, 2U * kCandidateProvenanceBatchCapacity>
        local_payload{};
    for (std::size_t entry = 0U; entry < entry_count; ++entry) {
      if (entries[entry].dependency != kCandidateProvenanceNoDependency &&
          entries[entry].dependency >= entry) {
        return {StatusCode::invalid_plan, kPisoCoupler};
      }
      has_dependencies =
          has_dependencies ||
          entries[entry].dependency != kCandidateProvenanceNoDependency;
    }
    // A dependent rank-local fingerprint is mixed in the original order:
    // raw local bytes, the already-folded collective dependency, then that
    // rank's suffix.  Gather the suffix beside the raw hash so even a rejected
    // rank-divergent alpha produces exactly the same fold as the scalar route.
    const std::size_t payload_stride = has_dependencies ? 2U : 1U;
    for (std::size_t entry = 0U; entry < entry_count; ++entry) {
      local_payload[payload_stride * entry] = entries[entry].local;
      if (has_dependencies)
        local_payload[payload_stride * entry + 1U] = entries[entry].suffix;
    }
    const std::size_t payload_count = payload_stride * entry_count;
    const int batch_count = static_cast<int>(payload_count);
    const int gather_result = MPI_Allgather(
        local_payload.data(), batch_count, MPI_UINT64_T,
        fixed_candidate_collective_hashes.get(), batch_count, MPI_UINT64_T,
        communicator);
    const int local_failure = gather_result == MPI_SUCCESS ? 0 : 1;
    int global_failure = 0;
    const int consensus_result = MPI_Allreduce(
        &local_failure, &global_failure, 1, MPI_INT, MPI_MAX, communicator);
    if (consensus_result != MPI_SUCCESS || global_failure != 0) {
      return {StatusCode::mpi_failure, kPisoCollective};
    }
    for (std::size_t entry = 0U; entry < entry_count; ++entry) {
      std::uint64_t collective = hash_mix(kFnvOffset, entries[entry].domain);
      collective = hash_mix(collective, static_cast<std::uint64_t>(size));
      for (int rank_index = 0; rank_index < size; ++rank_index) {
        const std::size_t rank_offset =
            static_cast<std::size_t>(rank_index) * payload_count;
        const std::size_t entry_offset = payload_stride * entry;
        std::uint64_t rank_local = fixed_candidate_collective_hashes[
            rank_offset + entry_offset];
        if (entries[entry].dependency !=
            kCandidateProvenanceNoDependency) {
          rank_local = hash_mix(
              rank_local, provenances[entries[entry].dependency]);
          rank_local = hash_mix(
              rank_local, fixed_candidate_collective_hashes[
                              rank_offset + entry_offset + 1U]);
        }
        collective = hash_mix(collective, rank_local);
      }
      provenances[entry] = collective == 0U ? 1U : collective;
    }
    return {};
  }

Status PressureVelocityCoupler::Impl::collective_candidate_provenance(
      std::uint64_t local, std::uint64_t domain,
      PlanFingerprint& provenance) const noexcept {
    const CandidateProvenanceBatchEntry entry{local, domain};
    return collective_candidate_provenance_batch(&entry, 1U, &provenance);
  }

PlanFingerprint PressureVelocityCoupler::Impl::fixed_candidate_numeric_fingerprint() const noexcept {
    if (!current.valid() || fixed_candidate_baseline == 0U ||
        !detail::valid_bdf_coefficients(fixed_candidate_bdf))
      return 0U;
    std::uint64_t hash =
        hash_mix(kFnvOffset, UINT64_C(0x76303466726f7a63));
    hash = hash_mix(hash, fingerprint);
    hash = hash_mix(hash, current.dependency);
    hash = hash_mix(hash, current.corrector);
    hash = hash_mix(hash, double_bits(fixed_candidate_bdf.a0));
    hash = hash_mix(hash, double_bits(fixed_candidate_bdf.a1));
    hash = hash_mix(hash, double_bits(fixed_candidate_bdf.a2));
    hash = hash_mix(hash, fixed_candidate_bdf.order);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    // Keep the diagnostic core's byte-exact mutation detector.  Production
    // fields are mutated only through revision-issuing authorities, so the
    // complete binding below provides the same fixed-candidate guard without
    // rescanning these large arrays at every consumer boundary.
    hash = mix_candidate_field_values(
        hash, as_const(fixed_candidate_density), cells, 1U, 1);
    hash = mix_candidate_field_values(hash, as_const(workspace.h_by_a), cells,
                                      3U, 1);
    hash = mix_candidate_field_values(hash, as_const(workspace.r_au), cells,
                                      3U, 1);
    if (current.corrector == 1U) {
      if (!detail::valid_cell_view(current_pressure_perturbation, cells, 0U,
                                   1U, 1U))
        return 0U;
      hash = hash_mix(
          hash, scalar_reach_one_numeric_fingerprint(
                    current_pressure_perturbation, cells));
      hash = mix_candidate_field_values(
          hash, as_const(workspace.pressure_gradient), cells, 3U, 0);
    }
    hash = mix_candidate_flux_values(hash, as_const(workspace.phi_h_by_a));
    hash = mix_candidate_flux_values(
        hash, as_const(fixed_candidate_face_aux));
#else
    hash = mix_complete_view_identity(
        hash, as_const(fixed_candidate_density));
    hash = mix_complete_view_identity(hash, as_const(workspace.h_by_a));
    hash = mix_complete_view_identity(hash, as_const(workspace.r_au));
    if (current.corrector == 1U) {
      if (!detail::valid_cell_view(current_pressure_perturbation, cells, 0U,
                                   1U, 1U))
        return 0U;
      hash = mix_complete_view_identity(hash, current_pressure_perturbation);
      hash = mix_complete_view_identity(
          hash, as_const(workspace.pressure_gradient));
    }
    hash = mix_candidate_flux_binding(
        hash, as_const(workspace.phi_h_by_a));
    hash = mix_candidate_flux_binding(
        hash, as_const(fixed_candidate_face_aux));
#endif
    if (immersed_interface != nullptr ||
        candidate_pressure_correction_donors != nullptr) {
      hash = hash_mix(
          hash, immersed_interface == nullptr
                    ? PlanFingerprint{0U}
                    : immersed_interface->fingerprint());
      hash = hash_mix(hash, continuity_activity.local_fingerprint);
      hash = hash_mix(hash, continuity_activity.collective_fingerprint);
      hash = hash_mix(hash,
                      candidate_pressure_correction_donor_fingerprint);
      hash = hash_mix(hash, candidate_pressure_correction_donor_stage);
      hash = hash_mix(hash, candidate_pressure_correction_field);
      hash = hash_mix(hash, candidate_pressure_correction_donor_reach);
    }
    return hash == 0U ? PlanFingerprint{1U} : hash;
  }

PressureVelocityCoupler::~PressureVelocityCoupler() noexcept { release(); }

PressureVelocityCoupler::PressureVelocityCoupler(
    PressureVelocityCoupler&& other) noexcept
    : implementation_(other.implementation_) {
  other.implementation_ = nullptr;
}

PressureVelocityCoupler& PressureVelocityCoupler::operator=(
    PressureVelocityCoupler&& other) noexcept {
  if (this != &other) {
    release();
    implementation_ = other.implementation_;
    other.implementation_ = nullptr;
  }
  return *this;
}

void PressureVelocityCoupler::release() noexcept {
  delete implementation_;
  implementation_ = nullptr;
}

Status PressureVelocityCoupler::bind(
    const PisoPlan& plan, const EquationPlanSet& equations,
    PisoCouplerServices services,
    PisoCouplerWorkspace workspace, PressureVelocityCoupler& out) noexcept {
  int communicator_rank = -1;
  int communicator_size = 0;
  const bool valid_communicator =
      services.communicator != MPI_COMM_NULL &&
      MPI_Comm_rank(services.communicator, &communicator_rank) == MPI_SUCCESS &&
      MPI_Comm_size(services.communicator, &communicator_size) == MPI_SUCCESS &&
      communicator_rank >= 0 && communicator_rank < communicator_size &&
      communicator_size > 0;
  const Int3 cells = equations.pressure_reference().cells();
  const bool valid_cells = same_cells(cells, plan.cells_);
  const bool valid_cell_workspace =
      detail::valid_cell_view(workspace.r_au, cells, 0U, 3U) &&
      workspace.r_au.ghosts.x >= 1 && workspace.r_au.ghosts.y >= 1 &&
      workspace.r_au.ghosts.z >= 1 &&
      detail::valid_cell_view(workspace.h_by_a, cells, 0U, 3U) &&
      workspace.h_by_a.ghosts.x >=
          static_cast<std::int32_t>(equations.kernels().reach()) &&
      workspace.h_by_a.ghosts.y >=
          static_cast<std::int32_t>(equations.kernels().reach()) &&
      workspace.h_by_a.ghosts.z >=
          static_cast<std::int32_t>(equations.kernels().reach()) &&
      detail::valid_cell_view(workspace.pressure_gradient, cells, 0U, 3U) &&
      workspace.pressure_gradient.ghosts.x >= 1 &&
      workspace.pressure_gradient.ghosts.y >= 1 &&
      workspace.pressure_gradient.ghosts.z >= 1 &&
      !detail::field_views_overlap(as_const(workspace.r_au),
                                   as_const(workspace.h_by_a)) &&
      !detail::field_views_overlap(as_const(workspace.r_au),
                                   as_const(workspace.pressure_gradient)) &&
      !detail::field_views_overlap(as_const(workspace.h_by_a),
                                   as_const(workspace.pressure_gradient));
  const bool valid_faces =
      valid_face_workspace(workspace.x_pressure_coefficient,
                           CartesianAxis::x, cells) &&
      valid_face_workspace(workspace.y_pressure_coefficient,
                           CartesianAxis::y, cells) &&
      valid_face_workspace(workspace.z_pressure_coefficient,
                           CartesianAxis::z, cells) &&
      !detail::face_views_overlap(workspace.x_pressure_coefficient,
                                  workspace.y_pressure_coefficient) &&
      !detail::face_views_overlap(workspace.x_pressure_coefficient,
                                  workspace.z_pressure_coefficient) &&
      !detail::face_views_overlap(workspace.y_pressure_coefficient,
                                  workspace.z_pressure_coefficient);
  const ConstFaceFluxView phi = as_const(workspace.phi_h_by_a);
  const bool valid_phi =
      detail::valid_flux_view(phi, cells, phi.revision) &&
      !phi.certificate.valid();
  const FaceFieldView pressure_faces[]{workspace.x_pressure_coefficient,
                                       workspace.y_pressure_coefficient,
                                       workspace.z_pressure_coefficient};
  const ConstFaceFieldView phi_faces[]{phi.x, phi.y, phi.z};
  bool disjoint = valid_cell_workspace && valid_faces && valid_phi;
  for (FaceFieldView pressure_face : pressure_faces) {
    disjoint = disjoint &&
               !cell_aliases_face(as_const(workspace.r_au), pressure_face) &&
               !cell_aliases_face(as_const(workspace.h_by_a), pressure_face) &&
               !cell_aliases_face(as_const(workspace.pressure_gradient),
                                  pressure_face);
    for (ConstFaceFieldView phi_face : phi_faces) {
      disjoint = disjoint &&
                 !detail::face_views_overlap(pressure_face, phi_face);
    }
  }
  for (ConstFaceFieldView phi_face : phi_faces) {
    disjoint = disjoint &&
               !detail::cell_face_views_overlap(workspace.r_au, phi_face) &&
               !detail::cell_face_views_overlap(workspace.h_by_a, phi_face) &&
               !detail::cell_face_views_overlap(workspace.pressure_gradient,
                                                phi_face);
  }
  const std::array<HaloFieldSpec, 4U> halo_fields{{
      {services.density_field, 1U, 1U},
      {workspace.r_au.field, 1U, 3U},
      {workspace.h_by_a.field, equations.kernels().reach(), 3U},
      {workspace.pressure_gradient.field, 1U, 3U}}};
  const std::array<HaloFieldSpec, 1U> correction_halo_fields{{
      {services.correction_field, 1U, 1U}}};
  const bool valid_services =
      valid_communicator && services.geometry != nullptr &&
      services.geometry->fingerprint() != 0U && services.boundary != nullptr &&
      services.boundary->semantic_fingerprint() != 0U &&
      services.thermodynamics != nullptr &&
      services.thermodynamics->fingerprint() ==
          equations.thermodynamics_fingerprint() &&
      services.halo != nullptr && services.halo->ready() &&
      services.halo_stage != 0U &&
      services.density_field != workspace.r_au.field &&
      services.density_field != workspace.h_by_a.field &&
      services.density_field != workspace.pressure_gradient.field &&
      workspace.r_au.field != workspace.pressure_gradient.field &&
      workspace.h_by_a.field != workspace.pressure_gradient.field &&
      services.correction_halo != nullptr &&
      services.correction_halo->ready() &&
      services.correction_halo_stage != 0U &&
      same_cells(services.patch.cells, cells) &&
      same_cells(services.geometry->global_cells(), equations.global_cells()) &&
      same_cells(services.boundary->local_cells(), cells) &&
      static_cast<bool>(services.halo->validate_contract(
          services.communicator, services.patch,
          {halo_fields.data(), halo_fields.size()},
          services.boundary->halo_topology())) &&
      static_cast<bool>(services.correction_halo->validate_contract(
          services.communicator, services.patch,
          {correction_halo_fields.data(), correction_halo_fields.size()},
          services.boundary->halo_topology()));
  const std::size_t cell_count = static_cast<std::size_t>(cells.x) *
                                 static_cast<std::size_t>(cells.y) *
                                 static_cast<std::size_t>(cells.z);
  const std::size_t x_face_count =
      static_cast<std::size_t>(cells.x + 1) *
      static_cast<std::size_t>(cells.y) * static_cast<std::size_t>(cells.z);
  const std::size_t y_face_count = static_cast<std::size_t>(cells.x) *
                                   static_cast<std::size_t>(cells.y + 1) *
                                   static_cast<std::size_t>(cells.z);
  const std::size_t z_face_count = static_cast<std::size_t>(cells.x) *
                                   static_cast<std::size_t>(cells.y) *
                                   static_cast<std::size_t>(cells.z + 1);
  const auto binary_span = [](Span<const std::uint8_t> values,
                              std::size_t expected) noexcept {
    if (values.data == nullptr || values.size != expected) return false;
    for (std::size_t index = 0U; index < values.size; ++index)
      if (values.data[index] > 1U) return false;
    return true;
  };
  const PressureContinuityActivityView activity =
      services.continuity_activity;
  const bool empty_activity =
      activity.cells.data == nullptr && activity.cells.size == 0U &&
      activity.x_faces.data == nullptr && activity.x_faces.size == 0U &&
      activity.y_faces.data == nullptr && activity.y_faces.size == 0U &&
      activity.z_faces.data == nullptr && activity.z_faces.size == 0U &&
      activity.local_fingerprint == 0U &&
      activity.collective_fingerprint == 0U;
  const bool complete_activity =
      binary_span(activity.cells, cell_count) &&
      binary_span(activity.x_faces, x_face_count) &&
      binary_span(activity.y_faces, y_face_count) &&
      binary_span(activity.z_faces, z_face_count) &&
      activity.local_fingerprint != 0U &&
      activity.collective_fingerprint != 0U;
  const bool valid_pressure_donors =
      (services.pressure_correction_donors == nullptr &&
       services.pressure_correction_donor_stage == 0U) ||
      (services.pressure_correction_donors != nullptr &&
       services.pressure_correction_donors->ready() &&
       services.pressure_correction_donor_stage != 0U);
  const bool empty_candidate_pressure_donors =
      services.candidate_pressure_correction_donors == nullptr &&
      services.candidate_pressure_correction_donor_stage == 0U &&
      services.candidate_pressure_correction_field == 0U &&
      services.candidate_pressure_correction_donor_reach == 0U &&
      services.candidate_pressure_correction_donor_fingerprint == 0U;
  const bool complete_candidate_pressure_donors =
      services.candidate_pressure_correction_donors != nullptr &&
      services.candidate_pressure_correction_donors->ready() &&
      services.candidate_pressure_correction_donors !=
          services.pressure_correction_donors &&
      services.candidate_pressure_correction_donor_stage != 0U &&
      services.candidate_pressure_correction_donor_stage !=
          services.pressure_correction_donor_stage &&
      services.candidate_pressure_correction_field != 0U &&
      services.candidate_pressure_correction_field !=
          services.correction_field &&
      services.candidate_pressure_correction_donor_reach >= 1U &&
      services.candidate_pressure_correction_donor_reach ==
          services.candidate_pressure_correction_donors->reach() &&
      services.candidate_pressure_correction_donor_fingerprint != 0U &&
      services.candidate_pressure_correction_donor_fingerprint ==
          services.candidate_pressure_correction_donors->fingerprint();
  const bool valid_candidate_pressure_donors =
      empty_candidate_pressure_donors ||
      (complete_candidate_pressure_donors &&
       services.pressure_correction_donors != nullptr &&
       services.immersed_interface != nullptr &&
       services.immersed_interface->fingerprint() != 0U);
  if (plan.fingerprint_ == 0U || equations.fingerprint() == 0U ||
      equations.fingerprint() != plan.equations_fingerprint_ || !valid_cells ||
      !disjoint || !valid_services ||
      (!empty_activity && !complete_activity) || !valid_pressure_donors ||
      !valid_candidate_pressure_donors) {
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  PressureCorrectionBoundaryPlan pressure_boundary;
  const Status pressure_boundary_status =
      PressureCorrectionBoundaryPlan::compile(
          *services.geometry, services.patch, *services.boundary,
          pressure_boundary);
  if (!pressure_boundary_status) return pressure_boundary_status;
  auto* candidate = new (std::nothrow) Impl;
  if (candidate == nullptr) {
    return {StatusCode::allocation_failure, kPisoCoupler};
  }
  const std::size_t fixed_nx = static_cast<std::size_t>(cells.x + 2);
  const std::size_t fixed_ny = static_cast<std::size_t>(cells.y + 2);
  const std::size_t fixed_nz = static_cast<std::size_t>(cells.z + 2);
  const std::size_t fixed_density_count = fixed_nx * fixed_ny * fixed_nz;
  const std::size_t fixed_face_count = x_face_count + y_face_count +
                                        z_face_count;
  candidate->fixed_candidate_density_storage.reset(
      new (std::nothrow) double[fixed_density_count]);
  candidate->fixed_candidate_face_aux_storage.reset(
      new (std::nothrow) double[fixed_face_count]);
  candidate->fixed_candidate_collective_hashes.reset(
      new (std::nothrow) std::uint64_t[
          static_cast<std::size_t>(communicator_size) *
          2U * Impl::kCandidateProvenanceBatchCapacity]);
  candidate->independent_species_count =
      services.thermodynamics->independent_species_count();
  if (candidate->independent_species_count != 0U) {
    candidate->fixed_candidate_composition_values.reset(
        new (std::nothrow) double[candidate->independent_species_count]);
    candidate->independent_species_semantic_fields.reset(
        new (std::nothrow) FieldId[candidate->independent_species_count]);
  }
  if (!candidate->fixed_candidate_density_storage ||
      !candidate->fixed_candidate_face_aux_storage ||
      !candidate->fixed_candidate_collective_hashes ||
      (candidate->independent_species_count != 0U &&
       (!candidate->fixed_candidate_composition_values ||
        !candidate->independent_species_semantic_fields))) {
    delete candidate;
    return {StatusCode::allocation_failure, kPisoCoupler};
  }
  std::size_t semantic_species = 0U;
  const Span<const BoundaryTransportedField> transported =
      services.boundary->transported_fields();
  if (equations.species().size() != candidate->independent_species_count) {
    delete candidate;
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  for (std::size_t index = 0U; index < transported.size; ++index) {
    if (transported.data[index].role != BoundaryScalarRole::species) continue;
    const ScalarEquationSpec* expected =
        equations.species().spec(semantic_species);
    if (semantic_species >= candidate->independent_species_count ||
        expected == nullptr ||
        expected->role != TransportedScalarRole::species ||
        expected->field == 0U ||
        transported.data[index].field != expected->field) {
      delete candidate;
      return {StatusCode::invalid_plan, kPisoCoupler};
    }
    candidate->independent_species_semantic_fields[semantic_species++] =
        expected->field;
  }
  if (semantic_species != candidate->independent_species_count) {
    delete candidate;
    return {StatusCode::invalid_plan, kPisoCoupler};
  }
  double* const fixed_density_base =
      candidate->fixed_candidate_density_storage.get();
  const StorageIdentity fixed_density_storage =
      reinterpret_cast<std::uintptr_t>(fixed_density_base) == 0U
          ? StorageIdentity{1U}
          : static_cast<StorageIdentity>(
                reinterpret_cast<std::uintptr_t>(fixed_density_base));
  candidate->fixed_candidate_density = {
      fixed_density_base + 1U + fixed_nx + fixed_nx * fixed_ny,
      cells,
      {1, 1, 1},
      1U,
      fixed_nx,
      fixed_nx * fixed_ny,
      fixed_density_count,
      0U,
      services.density_field,
      1U,
      fixed_density_storage,
      static_cast<RevisionDomainIdentity>(fixed_density_storage ^
                                          UINT64_C(0x66726f7a656e7268))};
  if (candidate->fixed_candidate_density.revision_domain == 0U)
    candidate->fixed_candidate_density.revision_domain = 1U;
  double* const fixed_face_base =
      candidate->fixed_candidate_face_aux_storage.get();
  const StorageIdentity fixed_face_storage =
      reinterpret_cast<std::uintptr_t>(fixed_face_base) == 0U
          ? StorageIdentity{1U}
          : static_cast<StorageIdentity>(
                reinterpret_cast<std::uintptr_t>(fixed_face_base));
  RevisionDomainIdentity fixed_face_domain =
      static_cast<RevisionDomainIdentity>(fixed_face_storage ^
                                          UINT64_C(0x66726f7a656e6661));
  if (fixed_face_domain == 0U) fixed_face_domain = 1U;
  candidate->fixed_candidate_face_aux = {
      {fixed_face_base,
       {cells.x + 1, cells.y, cells.z},
       static_cast<std::size_t>(cells.x + 1),
       static_cast<std::size_t>(cells.x + 1) * cells.y,
       CartesianAxis::x,
       fixed_face_storage,
       fixed_face_domain},
      {fixed_face_base + x_face_count,
       {cells.x, cells.y + 1, cells.z},
       static_cast<std::size_t>(cells.x),
       static_cast<std::size_t>(cells.x) * (cells.y + 1),
       CartesianAxis::y,
       fixed_face_storage,
       fixed_face_domain},
      {fixed_face_base + x_face_count + y_face_count,
       {cells.x, cells.y, cells.z + 1},
       static_cast<std::size_t>(cells.x),
       static_cast<std::size_t>(cells.x) * cells.y,
       CartesianAxis::z,
       fixed_face_storage,
       fixed_face_domain},
      1U,
      {}};
  candidate->kernels = &equations.kernels();
  candidate->coupling = plan.coupling_;
  candidate->geometry = services.geometry;
  candidate->boundary = services.boundary;
  // flow_kind is global sealed metadata; parameter slots exist only on
  // owning ranks. This local bind must not introduce a collective after
  // fallible allocations. Only inspect the global kind for the hot flag.
  for (std::size_t f = 0U; f < 6U; ++f) {
    const BoundaryFacePlan* face = nullptr;
    if (services.boundary->face(static_cast<CartesianFace>(f), face) && face &&
        !face->periodic && is_candidate_transport_outlet(face->flow_kind))
      candidate->has_pressure_outlet_boundary = true;
  }
  candidate->thermodynamics_plan = services.thermodynamics;
  candidate->pressure_reference = &equations.pressure_reference();
  candidate->communicator = services.communicator;
  candidate->rank = communicator_rank;
  candidate->size = communicator_size;
  candidate->pressure_boundary = std::move(pressure_boundary);
  candidate->halo = services.halo;
  candidate->correction_halo = services.correction_halo;
  candidate->patch = services.patch;
  candidate->halo_stage = services.halo_stage;
  candidate->correction_halo_stage = services.correction_halo_stage;
  candidate->density_field = services.density_field;
  candidate->correction_field = services.correction_field;
  candidate->continuity_activity = activity;
  candidate->pressure_correction_donors =
      services.pressure_correction_donors;
  candidate->pressure_correction_donor_stage =
      services.pressure_correction_donor_stage;
  candidate->candidate_pressure_correction_donors =
      services.candidate_pressure_correction_donors;
  candidate->candidate_pressure_correction_donor_stage =
      services.candidate_pressure_correction_donor_stage;
  candidate->candidate_pressure_correction_field =
      services.candidate_pressure_correction_field;
  candidate->candidate_pressure_correction_donor_reach =
      services.candidate_pressure_correction_donor_reach;
  candidate->candidate_pressure_correction_donor_fingerprint =
      services.candidate_pressure_correction_donor_fingerprint;
  candidate->immersed_interface = services.immersed_interface;
  candidate->workspace = workspace;
  candidate->cells = cells;
  candidate->plan = plan.fingerprint_;
  candidate->momentum_plan = equations.momentum().fingerprint();
  candidate->predictor_plan = plan.predictor_fingerprint_;
  candidate->pressure_reference_plan =
      plan.pressure_reference_fingerprint_;
  candidate->thermodynamics = equations.thermodynamics_fingerprint();
  candidate->transport = equations.transport_fingerprint();
  candidate->pressure_reference_kind =
      equations.pressure_reference().kind();
  candidate->pressure_gauge = equations.pressure_reference().gauge();
  candidate->equations = equations.fingerprint();
  candidate->pressure_algorithm = plan.pressure_algorithm_;
  candidate->mg_correction_scaling = plan.mg_correction_scaling_;
  candidate->eos_tolerance = plan.eos_tolerance_;
  candidate->continuity_tolerance = plan.continuity_tolerance_;
  candidate->mass_source_identity = equations.continuity().mass_source_identity();
  candidate->energy_tolerance = plan.energy_tolerance_;
  candidate->closed_mass_tolerance = plan.closed_mass_tolerance_;
  candidate->gauge_tolerance = plan.gauge_tolerance_;
  std::uint64_t hash = kFnvOffset;
  hash = hash_mix(hash, candidate->plan);
  hash = mix_view(hash, as_const(workspace.r_au));
  hash = mix_view(hash, as_const(workspace.h_by_a));
  hash = mix_view(hash, as_const(workspace.pressure_gradient));
  hash = mix_face(hash, as_const(workspace.x_pressure_coefficient));
  hash = mix_face(hash, as_const(workspace.y_pressure_coefficient));
  hash = mix_face(hash, as_const(workspace.z_pressure_coefficient));
  hash = mix_face(hash, phi.x);
  hash = mix_face(hash, phi.y);
  hash = mix_face(hash, phi.z);
  hash = hash_mix(
      hash, candidate->pressure_boundary.certificate().semantic);
  hash = hash_mix(
      hash, candidate->pressure_boundary.certificate().rank_local_layout);
  if (candidate->pressure_correction_donors != nullptr) {
    hash = hash_mix(hash,
                    candidate->pressure_correction_donors->fingerprint());
    hash = hash_mix(hash, candidate->pressure_correction_donor_stage);
  }
  if (candidate->candidate_pressure_correction_donors != nullptr) {
    hash = hash_mix(
        hash, candidate->candidate_pressure_correction_donor_fingerprint);
    hash = hash_mix(
        hash, candidate->candidate_pressure_correction_donor_stage);
    hash = hash_mix(hash, candidate->candidate_pressure_correction_field);
    hash = hash_mix(
        hash, candidate->candidate_pressure_correction_donor_reach);
  }
  candidate->fingerprint = hash == 0U ? 1U : hash;
  out.release();
  out.implementation_ = candidate;
  return {};
}

PlanFingerprint PressureVelocityCoupler::fingerprint() const noexcept {
  return implementation_ == nullptr ? 0U : implementation_->fingerprint;
}

std::uintptr_t PressureVelocityCoupler::workspace_storage_address() const
    noexcept {
  return implementation_ == nullptr
             ? 0U
             : reinterpret_cast<std::uintptr_t>(
                   implementation_->workspace.r_au.base);
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
void PressureVelocityCoupler::set_fixed_stationary_tolerances_for_test(
    double continuity_tolerance, double energy_tolerance) noexcept {
  if (implementation_ == nullptr) return;
  implementation_->continuity_tolerance = continuity_tolerance;
  implementation_->energy_tolerance = energy_tolerance;
}
#endif

}  // namespace hundun
