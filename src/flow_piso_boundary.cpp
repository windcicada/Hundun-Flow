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

namespace hundun {

using piso_detail::axis_value;
using piso_detail::collective_status;
using piso_detail::double_bits;
using piso_detail::finite_positive;
using piso_detail::hash_mix;
using piso_detail::kFnvOffset;
using piso_detail::kPisoCollective;
using piso_detail::kPisoPressureBoundary;
using piso_detail::patch_rank;
using piso_detail::same_cells;
using piso_detail::valid_control;

namespace {

constexpr std::uint32_t kPisoPlan = 1501U;

constexpr std::uint64_t kPressureCorrectionBoundarySemanticSchema =
    UINT64_C(0x763034706362736d);

constexpr std::uint64_t kPressureCorrectionBoundaryLayoutSchema =
    UINT64_C(0x7630347063626c79);

PressureCorrectionFaceKind pressure_correction_kind(
    BoundaryKind kind) noexcept {
  if (kind == BoundaryKind::periodic) {
    return PressureCorrectionFaceKind::periodic;
  }
  if (kind == BoundaryKind::pressure_outlet ||
      kind == BoundaryKind::nscbc_outlet ||
      kind == BoundaryKind::static_state_inlet ||
      kind == BoundaryKind::total_state_inlet) {
    return PressureCorrectionFaceKind::homogeneous_dirichlet;
  }
  return PressureCorrectionFaceKind::homogeneous_neumann;
}

MgBoundaryKind mg_boundary_kind(PressureCorrectionFaceKind kind) noexcept {
  if (kind == PressureCorrectionFaceKind::periodic) {
    return MgBoundaryKind::periodic;
  }
  return kind == PressureCorrectionFaceKind::homogeneous_dirichlet
             ? MgBoundaryKind::dirichlet
             : MgBoundaryKind::neumann;
}

bool valid_pressure_algorithm(LinearAlgorithm algorithm) noexcept {
  return algorithm == LinearAlgorithm::fgmres ||
         algorithm == LinearAlgorithm::bicgstab || algorithm == LinearAlgorithm::pcg;
}

PlanFingerprint spec_fingerprint(PlanFingerprint semantics,
                                 PlanFingerprint predictor,
                                 PlanFingerprint pressure_reference,
                                 const PisoPlanSpec& spec) noexcept {
  std::uint64_t hash = kFnvOffset;
  hash = hash_mix(hash, UINT64_C(0x7630347069736f32));
  // The cold PISO identity is collective and therefore uses the
  // decomposition-independent equation semantics.  The rank-local equation
  // fingerprint is retained separately for bind-time layout validation.
  hash = hash_mix(hash, semantics);
  hash = hash_mix(hash, predictor);
  hash = hash_mix(hash, pressure_reference);
  if (spec.coupling != CouplingKind::piso)
    hash = hash_mix(hash, static_cast<std::uint8_t>(spec.coupling));
  hash = hash_mix(hash, spec.pressure_correctors);
  hash = hash_mix(hash, spec.pressure_stage);
  hash = hash_mix(hash, spec.final_flux_slot);
  // Keep the legacy default FGMRES tag in the plan identity.  The old
  // implementation hard-coded this value, so omitted-default plans must keep
  // their fingerprint byte-for-byte stable while explicit BiCGStab remains
  // distinguishable below.
  hash = hash_mix(hash, static_cast<std::uint8_t>(spec.pressure_algorithm));
  if (spec.mg_correction_scaling != MgCorrectionScaling::residual_minimizing) {
    hash =
        hash_mix(hash, static_cast<std::uint8_t>(spec.mg_correction_scaling));
  }
  hash = hash_mix(hash, double_bits(spec.pressure_solve.absolute_tolerance));
  hash = hash_mix(hash, double_bits(spec.pressure_solve.relative_tolerance));
  hash = hash_mix(hash, spec.pressure_solve.maximum_iterations);
  hash = hash_mix(hash, spec.pressure_solve.true_residual_interval);
  hash = hash_mix(hash, spec.pressure_solve.restart);
  hash = hash_mix(hash, double_bits(spec.eos_tolerance));
  hash = hash_mix(hash, double_bits(spec.continuity_tolerance));
  if (spec.energy_tolerance != 0.0)
    hash = hash_mix(hash, double_bits(spec.energy_tolerance));
  hash = hash_mix(hash, double_bits(spec.closed_mass_tolerance));
  hash = hash_mix(hash, double_bits(spec.gauge_tolerance));
  return hash == 0U ? 1U : hash;
}

}  // namespace

Status PressureCorrectionBoundaryPlan::compile(
    const CartesianGeometryPlan& geometry, MeshPatch patch,
    const BoundaryPlan& boundary,
    PressureCorrectionBoundaryPlan& out) noexcept {
  const Int3 global_cells = geometry.global_cells();
  int patch_rank_value = 0;
  int patch_rank_count = 0;
  const bool valid_patch =
      patch_rank(patch, patch_rank_value, patch_rank_count) &&
      global_cells.x > 0 && global_cells.y > 0 && global_cells.z > 0 &&
      patch.cells.x > 0 && patch.cells.y > 0 && patch.cells.z > 0 &&
      patch.begin.x >= 0 && patch.begin.y >= 0 && patch.begin.z >= 0 &&
      patch.begin.x <= global_cells.x - patch.cells.x &&
      patch.begin.y <= global_cells.y - patch.cells.y &&
      patch.begin.z <= global_cells.z - patch.cells.z &&
      same_cells(boundary.local_cells(), patch.cells);
  if (geometry.fingerprint() == 0U || geometry.topology_revision() == 0U ||
      boundary.semantic_fingerprint() == 0U ||
      boundary.local_layout_fingerprint() == 0U ||
      boundary.revision() == 0U ||
      boundary.geometry_fingerprint() != geometry.fingerprint() ||
      !valid_patch) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }

  PressureCorrectionBoundaryPlan candidate;
  candidate.geometry_ = &geometry;
  candidate.boundary_ = &boundary;
  candidate.patch_ = patch;
  candidate.geometry_fingerprint_ = geometry.fingerprint();
  candidate.boundary_semantic_ = boundary.semantic_fingerprint();
  candidate.boundary_local_layout_ = boundary.local_layout_fingerprint();

  std::uint64_t semantic = hash_mix(
      kFnvOffset, kPressureCorrectionBoundarySemanticSchema);
  semantic = hash_mix(semantic, geometry.fingerprint());
  semantic = hash_mix(semantic, boundary.semantic_fingerprint());
  std::uint64_t local =
      hash_mix(kFnvOffset, kPressureCorrectionBoundaryLayoutSchema);
  bool valid_faces = true;
  for (std::size_t index = 0U; index < candidate.kinds_.size(); ++index) {
    const auto face = static_cast<CartesianFace>(index);
    const BoundaryFacePlan* source = nullptr;
    if (!boundary.face(face, source) || source == nullptr) {
      valid_faces = false;
      break;
    }
    const PressureCorrectionFaceKind kind =
        pressure_correction_kind(source->flow_kind);
    const bool periodic = kind == PressureCorrectionFaceKind::periodic;
    const CartesianAxis axis =
        index < 2U ? CartesianAxis::x
                   : (index < 4U ? CartesianAxis::y : CartesianAxis::z);
    const bool high = (index & 1U) != 0U;
    const std::int32_t begin = axis_value(patch.begin, axis);
    const std::int32_t cells = axis_value(patch.cells, axis);
    const std::int32_t global = axis_value(global_cells, axis);
    const bool expected_owner = high ? begin + cells == global : begin == 0;
    if (source->periodic != periodic ||
        source->local_owner != expected_owner) {
      valid_faces = false;
      break;
    }
    candidate.kinds_[index] = kind;
    candidate.local_physical_[index] = expected_owner;
    semantic = hash_mix(semantic, static_cast<std::uint8_t>(kind));
  }
  if (!valid_faces) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  if (semantic == 0U) semantic = 1U;
  local = hash_mix(local, semantic);
  local = hash_mix(local, boundary.local_layout_fingerprint());
  const Int3 local_values[]{patch.begin, patch.cells, patch.process_grid,
                            patch.process_coord};
  for (Int3 value : local_values) {
    local = hash_mix(local, static_cast<std::uint32_t>(value.x));
    local = hash_mix(local, static_cast<std::uint32_t>(value.y));
    local = hash_mix(local, static_cast<std::uint32_t>(value.z));
  }
  for (bool physical : candidate.local_physical_) {
    local = hash_mix(local, physical ? 1U : 0U);
  }
  if (local == 0U) local = 1U;
  candidate.certificate_ = {semantic,
                            local,
                            geometry.topology_revision(),
                            boundary.revision(),
                            global_cells,
                            patch.begin,
                            patch.cells,
                            geometry.fingerprint()};
  if (!candidate.certificate_.valid()) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  out = std::move(candidate);
  return {};
}

bool PressureCorrectionBoundaryPlan::current() const noexcept {
  return certificate_.valid() && geometry_ != nullptr && boundary_ != nullptr &&
         geometry_->fingerprint() == geometry_fingerprint_ &&
         geometry_->fingerprint() == certificate_.geometry_fingerprint &&
         geometry_->topology_revision() == certificate_.geometry &&
         same_cells(geometry_->global_cells(), certificate_.global_cells) &&
         boundary_->semantic_fingerprint() == boundary_semantic_ &&
         boundary_->geometry_fingerprint() ==
             certificate_.geometry_fingerprint &&
         boundary_->local_layout_fingerprint() == boundary_local_layout_ &&
         boundary_->revision() == certificate_.source_revision &&
         same_cells(boundary_->local_cells(), certificate_.local_cells);
}

PressureCorrectionFaceKind PressureCorrectionBoundaryPlan::kind(
    CartesianFace face) const noexcept {
  const std::size_t index = static_cast<std::size_t>(face);
  return current() && index < kinds_.size()
             ? kinds_[index]
             : PressureCorrectionFaceKind::invalid;
}

Status PressureCorrectionBoundaryPlan::face_rule(
    CartesianAxis axis, Int3 face, PressureCorrectionFaceRule& out) const
    noexcept {
  if (!current()) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  return face_rule_unchecked(axis, face, out);
}

Status PressureCorrectionBoundaryPlan::face_rule_unchecked(
    CartesianAxis axis, Int3 face, PressureCorrectionFaceRule& out) const
    noexcept {
  const std::size_t axis_index = static_cast<std::size_t>(axis);
  if (axis_index >= 3U) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  const Int3 cells = certificate_.local_cells;
  const std::int32_t normal = axis_value(face, axis);
  const std::int32_t extent = axis_value(cells, axis);
  const bool tangential_valid =
      axis == CartesianAxis::x
          ? face.y >= 0 && face.y < cells.y && face.z >= 0 &&
                face.z < cells.z
          : (axis == CartesianAxis::y
                 ? face.x >= 0 && face.x < cells.x && face.z >= 0 &&
                       face.z < cells.z
                 : face.x >= 0 && face.x < cells.x && face.y >= 0 &&
                       face.y < cells.y);
  if (!tangential_valid || normal < 0 || normal > extent) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  const bool local_edge = normal == 0 || normal == extent;
  if (!local_edge) {
    out = {PressureCorrectionFaceKind::exchanged, false, false};
    return {};
  }
  const bool high = normal == extent;
  const std::int32_t global_face =
      axis_value(certificate_.patch_begin, axis) + normal;
  const bool physical =
      global_face == 0 ||
      global_face == axis_value(certificate_.global_cells, axis);
  if (!physical) {
    out = {PressureCorrectionFaceKind::exchanged, false, high};
    return {};
  }
  const std::size_t index = 2U * axis_index + (high ? 1U : 0U);
  if (!local_physical_[index]) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  out = {kinds_[index], true, high};
  return {};
}

Status PressureCorrectionBoundaryPlan::mg_boundaries(
    MgBoundarySet& out) const noexcept {
  if (!current()) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  const MgBoundarySet candidate{
      mg_boundary_kind(kinds_[0U]), mg_boundary_kind(kinds_[1U]),
      mg_boundary_kind(kinds_[2U]), mg_boundary_kind(kinds_[3U]),
      mg_boundary_kind(kinds_[4U]), mg_boundary_kind(kinds_[5U])};
  out = candidate;
  return {};
}

Status PressureCorrectionBoundaryPlan::fill_ghosts(
    FieldView correction) const noexcept {
  const Int3 cells = certificate_.local_cells;
  if (!current() ||
      !detail::valid_cell_view(as_const(correction), cells, 0U, 1U, 1U) ||
      correction.components != 1U) {
    return {StatusCode::invalid_plan, kPisoPressureBoundary};
  }
  for (std::size_t index = 0U; index < kinds_.size(); ++index) {
    const PressureCorrectionFaceKind face_kind = kinds_[index];
    if (!local_physical_[index] ||
        face_kind == PressureCorrectionFaceKind::periodic) {
      continue;
    }
    const CartesianAxis axis =
        index < 2U ? CartesianAxis::x
                   : (index < 4U ? CartesianAxis::y : CartesianAxis::z);
    const bool high = (index & 1U) != 0U;
    const std::int32_t inner_count =
        axis == CartesianAxis::x ? cells.y : cells.x;
    const std::int32_t outer_count =
        axis == CartesianAxis::z ? cells.y : cells.z;
    for (std::int32_t outer = 0; outer < outer_count; ++outer) {
      for (std::int32_t inner = 0; inner < inner_count; ++inner) {
        Int3 owner{};
        Int3 ghost{};
        if (axis == CartesianAxis::x) {
          owner = {high ? cells.x - 1 : 0, inner, outer};
          ghost = {high ? cells.x : -1, inner, outer};
        } else if (axis == CartesianAxis::y) {
          owner = {inner, high ? cells.y - 1 : 0, outer};
          ghost = {inner, high ? cells.y : -1, outer};
        } else {
          owner = {inner, outer, high ? cells.z - 1 : 0};
          ghost = {inner, outer, high ? cells.z : -1};
        }
        const double value = correction.unchecked(owner, 0U);
        correction.unchecked(ghost, 0U) =
            face_kind == PressureCorrectionFaceKind::homogeneous_dirichlet
                ? -value
                : value;
      }
    }
  }
  return {};
}

double PressureCorrectionBoundaryPlan::neighbor_value(
    ConstFieldView correction, Int3 cell, CartesianAxis axis,
    int direction) const noexcept {
  const Int3 cells = certificate_.local_cells;
  if (!current() || (direction != -1 && direction != 1) ||
      !detail::valid_cell_view(correction, cells, 0U, 1U, 1U) || cell.x < 0 ||
      cell.y < 0 || cell.z < 0 || cell.x >= cells.x || cell.y >= cells.y ||
      cell.z >= cells.z) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return neighbor_value_unchecked(correction, cell, axis, direction);
}

double PressureCorrectionBoundaryPlan::neighbor_value_unchecked(
    ConstFieldView correction, Int3 cell, CartesianAxis axis,
    int direction) const noexcept {
  const Int3 cells = certificate_.local_cells;
  Int3 selected = cell;
  if (axis == CartesianAxis::x) {
    selected.x += direction;
  } else if (axis == CartesianAxis::y) {
    selected.y += direction;
  } else if (axis == CartesianAxis::z) {
    selected.z += direction;
  } else {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const std::int32_t coordinate = axis_value(selected, axis);
  const std::int32_t extent = axis_value(cells, axis);
  if (coordinate >= 0 && coordinate < extent) {
    return correction.unchecked(selected, 0U);
  }
  Int3 face = cell;
  if (direction > 0) {
    if (axis == CartesianAxis::x) {
      ++face.x;
    } else if (axis == CartesianAxis::y) {
      ++face.y;
    } else {
      ++face.z;
    }
  }
  PressureCorrectionFaceRule rule;
  if (!face_rule_unchecked(axis, face, rule)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (rule.kind == PressureCorrectionFaceKind::homogeneous_dirichlet) {
    return 0.0;
  }
  if (rule.kind == PressureCorrectionFaceKind::homogeneous_neumann) {
    return correction.unchecked(cell, 0U);
  }
  return correction.unchecked(selected, 0U);
}

double PressureCorrectionBoundaryPlan::jump(ConstFieldView correction,
                                             CartesianAxis axis,
                                             Int3 face) const noexcept {
  if (!current() || !detail::valid_cell_view(
                        correction, certificate_.local_cells, 0U, 1U, 1U)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return jump_unchecked(correction, axis, face);
}

double PressureCorrectionBoundaryPlan::jump_unchecked(
    ConstFieldView correction, CartesianAxis axis, Int3 face) const noexcept {
  PressureCorrectionFaceRule rule;
  if (!face_rule_unchecked(axis, face, rule)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  Int3 left = face;
  if (axis == CartesianAxis::x) {
    --left.x;
  } else if (axis == CartesianAxis::y) {
    --left.y;
  } else {
    --left.z;
  }
  if (rule.kind == PressureCorrectionFaceKind::homogeneous_neumann) {
    return 0.0;
  }
  if (rule.kind == PressureCorrectionFaceKind::homogeneous_dirichlet) {
    const Int3 owner = rule.high ? left : face;
    const double value = correction.unchecked(owner, 0U);
    return rule.high ? -value : value;
  }
  return correction.unchecked(face, 0U) - correction.unchecked(left, 0U);
}

double PressureCorrectionBoundaryPlan::mass_flux_response(
    ConstFieldView correction, CartesianAxis axis, Int3 face,
    double pressure_face_coefficient, double correction_scale) const noexcept {
  if (!current() || !detail::valid_cell_view(
                        correction, certificate_.local_cells, 0U, 1U, 1U)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return mass_flux_response_unchecked(correction, axis, face,
                                      pressure_face_coefficient,
                                      correction_scale);
}

double PressureCorrectionBoundaryPlan::mass_flux_response_unchecked(
    ConstFieldView correction, CartesianAxis axis, Int3 face,
    double pressure_face_coefficient, double correction_scale) const noexcept {
  if (!std::isfinite(pressure_face_coefficient) ||
      !std::isfinite(correction_scale)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double correction_jump = jump_unchecked(correction, axis, face);
  const double applied_jump = correction_scale == 1.0
                                  ? correction_jump
                                  : correction_scale * correction_jump;
  return -pressure_face_coefficient * applied_jump;
}

Status PisoPlan::compile(MPI_Comm communicator,
                         const EquationPlanSet& equations,
                         const PisoPlanSpec& spec, PisoPlan& out,
                         PisoCompileDiagnostics* diagnostics) noexcept {
  if (diagnostics != nullptr) {
    diagnostics->lowest_failing_rank = -1;
  }
  int rank = 0;
  int size = 0;
  if (communicator == MPI_COMM_NULL ||
      MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS ||
      MPI_Comm_size(communicator, &size) != MPI_SUCCESS || size <= 0) {
    return {StatusCode::mpi_failure, kPisoCollective};
  }
  const Int3 cells = equations.pressure_reference().cells();
  Status local;
  if (equations.fingerprint() == 0U ||
      equations.thermophysical_predictor().fingerprint() == 0U ||
      equations.pressure_reference().fingerprint() == 0U || cells.x <= 0 ||
      cells.y <= 0 || cells.z <= 0 ||
      (spec.pressure_algorithm == LinearAlgorithm::pcg
           ? spec.coupling != CouplingKind::outer_corrected
           : (spec.coupling != CouplingKind::piso && spec.coupling != CouplingKind::simple)) ||
      spec.pressure_correctors != 2U ||
      spec.pressure_stage == 0U ||
      !valid_pressure_algorithm(spec.pressure_algorithm) ||
      !valid_control(spec.pressure_algorithm, spec.mg_correction_scaling,
                     spec.pressure_solve) ||
      !finite_positive(spec.eos_tolerance) ||
      !finite_positive(spec.continuity_tolerance) ||
      (!finite_positive(spec.energy_tolerance) &&
       spec.energy_tolerance != 0.0) ||
      !finite_positive(spec.closed_mass_tolerance) ||
      !finite_positive(spec.gauge_tolerance) ||
      spec.pressure_solve.relative_tolerance >
          std::min(spec.continuity_tolerance, spec.gauge_tolerance)) {
    local = {StatusCode::invalid_plan, kPisoPlan};
  }
  int lowest = -1;
  Status consensus = collective_status(communicator, local, rank, size, lowest);
  if (!consensus) {
    if (diagnostics != nullptr) {
      diagnostics->lowest_failing_rank = lowest;
    }
    return consensus;
  }
  const PlanFingerprint fingerprint = spec_fingerprint(
      equations.semantic_fingerprint(), equations.thermophysical_predictor().fingerprint(),
      equations.pressure_reference().fingerprint(), spec);
  PlanFingerprint minimum = fingerprint;
  PlanFingerprint maximum = fingerprint;
  const int minimum_rc = MPI_Allreduce(MPI_IN_PLACE, &minimum, 1,
                                       MPI_UINT64_T, MPI_MIN, communicator);
  const int maximum_rc = MPI_Allreduce(MPI_IN_PLACE, &maximum, 1,
                                       MPI_UINT64_T, MPI_MAX, communicator);
  if (minimum_rc != MPI_SUCCESS || maximum_rc != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kPisoCollective};
  }
  if (minimum != maximum) {
    if (diagnostics != nullptr) {
      diagnostics->lowest_failing_rank = 0;
    }
    return {StatusCode::invalid_plan, kPisoCollective};
  }
  PisoPlan candidate;
  candidate.cells_ = cells;
  candidate.equations_fingerprint_ = equations.fingerprint();
  candidate.predictor_fingerprint_ =
      equations.thermophysical_predictor().fingerprint();
  candidate.pressure_reference_fingerprint_ =
      equations.pressure_reference().fingerprint();
  candidate.coupling_ = spec.coupling;
  candidate.pressure_stage_ = spec.pressure_stage;
  candidate.final_flux_slot_ = spec.final_flux_slot;
  candidate.pressure_algorithm_ = spec.pressure_algorithm;
  candidate.mg_correction_scaling_ = spec.mg_correction_scaling;
  candidate.pressure_solve_ = spec.pressure_solve;
  candidate.eos_tolerance_ = spec.eos_tolerance;
  candidate.continuity_tolerance_ = spec.continuity_tolerance;
  candidate.energy_tolerance_ = spec.energy_tolerance;
  candidate.closed_mass_tolerance_ = spec.closed_mass_tolerance;
  candidate.gauge_tolerance_ = spec.gauge_tolerance;
  candidate.fingerprint_ = fingerprint;
  candidate.legacy_afc_v3_fingerprint_ = spec_fingerprint(
      equations.legacy_afc_v3_semantic_, equations.legacy_afc_v3_predictor_,
      equations.legacy_afc_v3_pressure_reference_, spec);
  out = std::move(candidate);
  return {};
}

}  // namespace hundun
