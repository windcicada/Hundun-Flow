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

namespace hundun::piso_detail {

std::uint64_t hash_mix(std::uint64_t hash, std::uint64_t value) noexcept {
  hash ^= value;
  hash *= kFnvPrime;
  return hash;
}

std::uint64_t double_bits(double value) noexcept {
  std::uint64_t bits = 0U;
  static_assert(sizeof(bits) == sizeof(value),
                "PISO identity requires binary64");
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

bool finite_positive(double value) noexcept {
  return std::isfinite(value) && value > 0.0;
}

bool same_bdf_coefficients(BdfCoefficients left,
                           BdfCoefficients right) noexcept {
  return left.order == right.order &&
         double_bits(left.a0) == double_bits(right.a0) &&
         double_bits(left.a1) == double_bits(right.a1) &&
         double_bits(left.a2) == double_bits(right.a2);
}

bool patch_rank(MeshPatch patch, int& rank, int& count) noexcept {
  const std::int64_t gx = patch.process_grid.x;
  const std::int64_t gy = patch.process_grid.y;
  const std::int64_t gz = patch.process_grid.z;
  if (gx <= 0 || gy <= 0 || gz <= 0 || patch.process_coord.x < 0 ||
      patch.process_coord.y < 0 || patch.process_coord.z < 0 ||
      patch.process_coord.x >= gx || patch.process_coord.y >= gy ||
      patch.process_coord.z >= gz ||
      gx > std::numeric_limits<int>::max() / gy ||
      gx * gy > std::numeric_limits<int>::max() / gz) {
    return false;
  }
  const std::int64_t process_count = gx * gy * gz;
  // CartesianGeometryCompiler assigns ranks in x-fastest order.  The halo
  // contract validated by bind() carries this exact patch/rank association.
  const std::int64_t process_rank =
      patch.process_coord.x +
      gx * (patch.process_coord.y + gy * patch.process_coord.z);
  if (process_rank < 0 || process_rank >= process_count) return false;
  rank = static_cast<int>(process_rank);
  count = static_cast<int>(process_count);
  return true;
}

std::int32_t axis_value(Int3 value, CartesianAxis axis) noexcept {
  return axis == CartesianAxis::x
             ? value.x
             : (axis == CartesianAxis::y ? value.y : value.z);
}

bool valid_control(LinearAlgorithm algorithm, MgCorrectionScaling scaling,
                   LinearSolveControl control) noexcept {
  const bool valid_restart =
      algorithm == LinearAlgorithm::fgmres
          ? control.restart >= 2U && control.restart <= 64U
          : control.restart == 0U;
  const bool valid_pair =
      (algorithm == LinearAlgorithm::fgmres &&
       scaling == MgCorrectionScaling::residual_minimizing) ||
      ((algorithm == LinearAlgorithm::bicgstab || algorithm == LinearAlgorithm::pcg) &&
       scaling == MgCorrectionScaling::unit_linear);
  return finite_positive(control.absolute_tolerance) &&
         finite_positive(control.relative_tolerance) &&
         control.relative_tolerance < 1.0 && control.maximum_iterations > 0U &&
         control.true_residual_interval > 0U && valid_restart && valid_pair;
}

Status collective_status(MPI_Comm communicator, Status local, int rank,
                         int size, int& lowest) noexcept {
  const int candidate = local ? size : rank;
  if (MPI_Allreduce(&candidate, &lowest, 1, MPI_INT, MPI_MIN, communicator) !=
      MPI_SUCCESS) {
    lowest = -1;
    return {StatusCode::mpi_failure, kPisoCollective};
  }
  if (lowest == size) {
    lowest = -1;
    return {};
  }
  std::uint64_t encoded = 0U;
  if (rank == lowest) {
    encoded = (static_cast<std::uint64_t>(local.code) << 32U) | local.detail;
  }
  if (MPI_Bcast(&encoded, 1, MPI_UINT64_T, lowest, communicator) !=
      MPI_SUCCESS) {
    lowest = -1;
    return {StatusCode::mpi_failure, kPisoCollective};
  }
  return {static_cast<StatusCode>(encoded >> 32U),
          static_cast<std::uint32_t>(encoded)};
}

bool same_cells(Int3 left, Int3 right) noexcept {
  return left.x == right.x && left.y == right.y && left.z == right.z;
}

std::uint64_t mix_view(std::uint64_t hash, ConstFieldView view) noexcept {
  hash = hash_mix(hash, view.field);
  hash = hash_mix(hash, view.revision);
  hash = hash_mix(hash, view.storage_identity);
  return hash_mix(hash, view.revision_domain);
}

std::uint64_t mix_face(std::uint64_t hash,
                       ConstFaceFieldView view) noexcept {
  hash = hash_mix(hash, view.storage_identity);
  hash = hash_mix(hash, view.revision_domain);
  hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(view.base));
  hash = hash_mix(hash, view.stride_y);
  return hash_mix(hash, view.stride_z);
}

bool same_field_identity(ConstFieldView left, ConstFieldView right) noexcept {
  return left.base == right.base && same_cells(left.interior, right.interior) &&
         same_cells(left.ghosts, right.ghosts) &&
         left.components == right.components && left.stride_y == right.stride_y &&
         left.stride_z == right.stride_z &&
         left.component_stride == right.component_stride &&
         left.replica == right.replica && left.field == right.field &&
         left.revision == right.revision &&
         left.storage_identity == right.storage_identity &&
         left.revision_domain == right.revision_domain;
}

bool same_intermediate_certificate(
    const PisoIntermediateCertificate& left,
    const PisoIntermediateCertificate& right) noexcept {
  return left.plan == right.plan && left.r_au == right.r_au &&
         left.h_by_a == right.h_by_a &&
         left.pressure_face_coefficient == right.pressure_face_coefficient &&
         left.phi_h_by_a == right.phi_h_by_a &&
         left.trial_face_flux == right.trial_face_flux &&
         left.temporal_face_flux == right.temporal_face_flux &&
         left.committed_face_history == right.committed_face_history &&
         left.dependency == right.dependency &&
         left.corrector == right.corrector &&
         left.thermophysical_boundary_semantics ==
             right.thermophysical_boundary_semantics &&
         left.thermophysical_boundary_target ==
             right.thermophysical_boundary_target &&
         left.thermophysical_boundary_rank_local_binding ==
             right.thermophysical_boundary_rank_local_binding &&
         left.thermophysical_boundary_collective_lineage ==
             right.thermophysical_boundary_collective_lineage &&
         left.thermophysical_boundary_rank_local_lineage ==
             right.thermophysical_boundary_rank_local_lineage &&
         left.pressure_energy_refinement ==
             right.pressure_energy_refinement &&
         left.pressure_energy_refinement_collective_lineage ==
             right.pressure_energy_refinement_collective_lineage &&
         left.pressure_energy_refinement_lineage ==
             right.pressure_energy_refinement_lineage;
}

PlanFingerprint scalar_reach_one_numeric_fingerprint(
    ConstFieldView field, Int3 cells) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, UINT64_C(0x7069726561636831));
  hash = mix_complete_view_identity(hash, field);
  for (std::int32_t z = -1; z <= cells.z; ++z) {
    for (std::int32_t y = -1; y <= cells.y; ++y) {
      for (std::int32_t x = -1; x <= cells.x; ++x) {
        hash = hash_mix(
            hash, double_bits(field.unchecked({x, y, z}, 0U)));
      }
    }
  }
  return hash == 0U ? PlanFingerprint{1U} : hash;
}

bool entirely_periodic(const BoundaryPlan& boundary) noexcept {
  for (std::size_t index = 0U; index < 6U; ++index) {
    const BoundaryFacePlan* face = nullptr;
    if (!boundary.face(static_cast<CartesianFace>(index), face) ||
        face == nullptr || !face->periodic) {
      return false;
    }
  }
  return true;
}

CartesianFace cartesian_face(CartesianAxis axis, bool high) noexcept {
  const std::size_t axis_index = static_cast<std::size_t>(axis);
  return static_cast<CartesianFace>(2U * axis_index + (high ? 1U : 0U));
}

std::uint64_t mix_complete_view_identity(std::uint64_t hash,
                                         ConstFieldView view) noexcept {
  hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(view.base));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.interior.x));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.interior.y));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.interior.z));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.ghosts.x));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.ghosts.y));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.ghosts.z));
  hash = hash_mix(hash, view.components);
  hash = hash_mix(hash, view.stride_y);
  hash = hash_mix(hash, view.stride_z);
  hash = hash_mix(hash, view.component_stride);
  hash = hash_mix(hash, view.replica);
  hash = hash_mix(hash, view.field);
  hash = hash_mix(hash, view.revision);
  hash = hash_mix(hash, view.storage_identity);
  return hash_mix(hash, view.revision_domain);
}

std::uint64_t mix_stable_view_lineage(std::uint64_t hash,
                                      ConstFieldView view) noexcept {
  hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(view.base));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.interior.x));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.interior.y));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.interior.z));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.ghosts.x));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.ghosts.y));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.ghosts.z));
  hash = hash_mix(hash, view.components);
  hash = hash_mix(hash, view.stride_y);
  hash = hash_mix(hash, view.stride_z);
  hash = hash_mix(hash, view.component_stride);
  hash = hash_mix(hash, view.replica);
  hash = hash_mix(hash, view.field);
  hash = hash_mix(hash, view.storage_identity);
  return hash_mix(hash, view.revision_domain);
}

bool thermophysical_boundary_tokens(
    const BoundaryPlan& boundary, BoundaryThermophysicalGhostContext context,
    const BoundaryThermophysicalGhostUse& use, ConstFieldView density,
    PlanFingerprint expected_thermodynamics,
    PlanFingerprint expected_transport,
    bool physical_inlet_material,
    ThermophysicalBoundaryTokens& tokens) noexcept {
  tokens = {};
  if (!context.valid() || context.numeric_boundary != boundary.revision() ||
      expected_thermodynamics == 0U || expected_transport == 0U)
    return false;
  if (entirely_periodic(boundary)) {
    std::uint64_t semantics = kFnvOffset;
    semantics = hash_mix(semantics, UINT64_C(0x706572696f646963));
    semantics = hash_mix(semantics, boundary.semantic_fingerprint());
    semantics = hash_mix(semantics, boundary.pressure_field());
    semantics = hash_mix(semantics, boundary.enthalpy_field());
    semantics = hash_mix(semantics, expected_thermodynamics);
    semantics = hash_mix(semantics, expected_transport);
    semantics = semantics == 0U ? 1U : semantics;
    std::uint64_t lineage = kFnvOffset;
    lineage = hash_mix(lineage, semantics);
    lineage = hash_mix(lineage, boundary.revision());
    lineage = hash_mix(lineage, context.target_time);
    lineage = hash_mix(lineage, context.geometry);
    lineage = hash_mix(lineage, context.pressure_reference != 0U);
    lineage = hash_mix(lineage, context.numeric_boundary);
    lineage = lineage == 0U ? 1U : lineage;
    std::uint64_t target = kFnvOffset;
    target = hash_mix(target, lineage);
    target = hash_mix(target, static_cast<std::uint8_t>(context.phase));
    target = target == 0U ? 1U : target;
    std::uint64_t local_lineage = kFnvOffset;
    local_lineage = hash_mix(local_lineage, lineage);
    local_lineage =
        hash_mix(local_lineage, boundary.local_layout_fingerprint());
    local_lineage = hash_mix(local_lineage, context.pressure_reference);
    local_lineage = mix_stable_view_lineage(local_lineage, density);
    local_lineage = local_lineage == 0U ? 1U : local_lineage;
    std::uint64_t local = kFnvOffset;
    local = hash_mix(local, local_lineage);
    local = hash_mix(local, target);
    tokens = {semantics, lineage, target, local_lineage,
              local == 0U ? 1U : local};
    return true;
  }
  const BoundaryThermophysicalGhostBinding& binding = use.binding;
  if ((binding.closure_kind==BoundaryThermophysicalClosureKind::physical_inlet_face)!=physical_inlet_material)
    return false;
  if (use.certificate.thermodynamics() != expected_thermodynamics ||
      use.certificate.transport() != expected_transport ||
      !same_field_identity(binding.density, density) ||
      !use.certificate.matches(boundary, context, binding)) {
    return false;
  }
  tokens = {use.certificate.collective_semantics(),
            use.certificate.collective_lineage(),
            use.certificate.collective_target(),
            use.certificate.rank_local_lineage(),
            use.certificate.rank_local_binding()};
  return tokens.valid();
}

std::uint64_t mix_candidate_field_values(std::uint64_t hash,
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
          hash = hash_mix(
              hash, double_bits(field.unchecked({x, y, z}, component)));
        }
      }
    }
  }
  return hash;
}

std::uint64_t mix_candidate_flux_values(std::uint64_t hash,
                                        ConstFaceFluxView flux) noexcept {
  const std::array<ConstFaceFieldView, 3U> faces{flux.x, flux.y, flux.z};
  for (ConstFaceFieldView face : faces) {
    for (std::int32_t z = 0; z < face.extents.z; ++z)
      for (std::int32_t y = 0; y < face.extents.y; ++y)
        for (std::int32_t x = 0; x < face.extents.x; ++x)
          hash = hash_mix(hash,
                          double_bits(face.unchecked({x, y, z})));
  }
  return hash;
}

PlanFingerprint pressure_energy_refinement_state_numeric(
    PisoCoupledStateView state, Int3 cells) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x7265667374617465));
  hash = mix_candidate_field_values(
      hash, as_const(state.pressure_perturbation), cells, 1U, 0);
  hash = mix_candidate_field_values(hash, as_const(state.enthalpy), cells,
                                    1U, 0);
  hash = mix_candidate_field_values(hash, as_const(state.density), cells, 1U,
                                    0);
  hash = mix_candidate_field_values(hash, as_const(state.temperature), cells,
                                    1U, 0);
  hash = mix_candidate_field_values(hash, as_const(state.velocity), cells, 3U,
                                    0);
  return hash == 0U ? PlanFingerprint{1U} : hash;
}

PlanFingerprint pressure_energy_refinement_flux_numeric(
    ConstFaceFluxView flux) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x726566666c7578));
  hash = mix_candidate_flux_values(hash, flux);
  return hash == 0U ? PlanFingerprint{1U} : hash;
}

std::uint64_t mix_candidate_flux_binding(std::uint64_t hash,
                                         ConstFaceFluxView flux) noexcept {
  hash = mix_face(hash, flux.x);
  hash = mix_face(hash, flux.y);
  hash = mix_face(hash, flux.z);
  return hash_mix(hash, flux.revision);
}

std::uint64_t candidate_composition_numeric_local_provenance(
    Span<const ConstFieldView> independent_species, Int3 cells) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x636f6d706e756d76));
  hash = hash_mix(hash,
                  static_cast<std::uint64_t>(independent_species.size));
  for (std::size_t species = 0U; species < independent_species.size;
       ++species) {
    const ConstFieldView field = independent_species.data[species];
    hash = hash_mix(hash, field.components);
    for (std::uint8_t component = 0U; component < field.components;
         ++component)
      for (std::int32_t z = 0; z < cells.z; ++z)
        for (std::int32_t y = 0; y < cells.y; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x)
            hash = hash_mix(
                hash,
                double_bits(field.unchecked({x, y, z}, component)));
  }
  return hash == 0U ? 1U : hash;
}

PlanFingerprint semantic_composition_rank_local_binding(
    Span<const ConstFieldView> independent_species) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x7465726d636f6d70));
  for (std::size_t species = 0U; species < independent_species.size;
       ++species)
    hash = mix_complete_view_identity(hash,
                                      independent_species.data[species]);
  return hash == 0U ? 1U : hash;
}

std::uint64_t exact_composition_identity_local(
    PlanFingerprint thermodynamics,
    Span<const ConstFieldView> independent_species, Int3 cells) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x706563636f6d706f));
  hash = hash_mix(hash, thermodynamics);
  hash = hash_mix(hash,
                  static_cast<std::uint64_t>(independent_species.size));
  for (std::size_t species = 0U; species < independent_species.size;
       ++species) {
    const ConstFieldView field = independent_species.data[species];
    hash = hash_mix(hash, field.components);
    for (std::uint8_t component = 0U; component < field.components;
         ++component)
      for (std::int32_t z = 0; z < cells.z; ++z)
        for (std::int32_t y = 0; y < cells.y; ++y)
          for (std::int32_t x = 0; x < cells.x; ++x)
            hash = hash_mix(
                hash,
                double_bits(field.unchecked({x, y, z}, component)));
  }
  return hash == 0U ? 1U : hash;
}

bool same_candidate_face_identity(ConstFaceFieldView left,
                                  ConstFaceFieldView right) noexcept {
  return left.base == right.base && same_cells(left.extents, right.extents) &&
         left.stride_y == right.stride_y &&
         left.stride_z == right.stride_z && left.axis == right.axis &&
         left.storage_identity == right.storage_identity &&
         left.revision_domain == right.revision_domain;
}

bool same_candidate_flux_identity(ConstFaceFluxView left,
                                  ConstFaceFluxView right) noexcept {
  return left.revision == right.revision &&
         same_candidate_face_identity(left.x, right.x) &&
         same_candidate_face_identity(left.y, right.y) &&
         same_candidate_face_identity(left.z, right.z);
}

bool valid_pressure_energy_refinement_state_views(
    PisoCoupledStateView state, Int3 cells) noexcept {
  const std::array<ConstFieldView, 5U> fields{
      as_const(state.velocity), as_const(state.pressure_perturbation),
      as_const(state.enthalpy), as_const(state.density),
      as_const(state.temperature)};
  if (!detail::valid_cell_view(fields[0U], cells, 0U, 3U, 0U)) return false;
  for (std::size_t index = 1U; index < fields.size(); ++index)
    if (!detail::valid_cell_view(fields[index], cells, 0U, 1U, 0U))
      return false;
  for (std::size_t index = 0U; index < fields.size(); ++index)
    for (std::size_t other = index + 1U; other < fields.size(); ++other)
      if (detail::field_views_overlap(fields[index], fields[other]))
        return false;
  return true;
}

bool refinement_state_flux_alias_free(PisoCoupledStateView state,
                                      ConstFaceFluxView flux) noexcept {
  const std::array<ConstFieldView, 5U> fields{
      as_const(state.velocity), as_const(state.pressure_perturbation),
      as_const(state.enthalpy), as_const(state.density),
      as_const(state.temperature)};
  const std::array<ConstFaceFieldView, 3U> faces{flux.x, flux.y, flux.z};
  for (ConstFieldView field : fields)
    for (ConstFaceFieldView face : faces)
      if (detail::cell_face_views_overlap(field, face)) return false;
  return true;
}

std::uint64_t fixed_exact_candidate_state_local_provenance(
    ConstFieldView pressure, ConstFieldView enthalpy, ConstFieldView density,
    ConstFieldView temperature, ConstFieldView velocity, Int3 cells,
    const PisoExactThermodynamicCandidateView& thermodynamic) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x66726f7a65786163));
  hash = hash_mix(hash, thermodynamic.closure.thermodynamics);
  hash = hash_mix(hash, thermodynamic.closure.pressure_reference);
  hash = hash_mix(hash, thermodynamic.closure.composition);
  hash = hash_mix(hash,
                  double_bits(thermodynamic.closed_gauge
                                  .next_pressure_reference));
  hash = mix_candidate_field_values(hash, pressure, cells, 1U, 0);
  hash = mix_candidate_field_values(hash, enthalpy, cells, 1U, 0);
  hash = mix_candidate_field_values(hash, density, cells, 1U, 0);
  hash = mix_candidate_field_values(hash, temperature, cells, 1U, 0);
  return mix_candidate_field_values(hash, velocity, cells, 3U, 0);
}

std::uint64_t fixed_exact_base_state_local_provenance(
    ConstFieldView pressure, ConstFieldView enthalpy, ConstFieldView density,
    ConstFieldView temperature, ConstFieldView velocity, Int3 cells,
    double absolute_pressure_reference) noexcept {
  std::uint64_t hash =
      hash_mix(kFnvOffset, UINT64_C(0x66726f7a65626173));
  hash = hash_mix(hash, double_bits(absolute_pressure_reference));
  hash = mix_candidate_field_values(hash, pressure, cells, 1U, 0);
  hash = mix_candidate_field_values(hash, enthalpy, cells, 1U, 0);
  hash = mix_candidate_field_values(hash, density, cells, 1U, 0);
  hash = mix_candidate_field_values(hash, temperature, cells, 1U, 0);
  return mix_candidate_field_values(hash, velocity, cells, 3U, 0);
}

bool same_piso_field_revision_identity(
    const PisoFieldRevisionIdentity& identity,
    ConstFieldView field) noexcept {
  return identity.valid() && identity.base == field.base &&
         identity.replica == field.replica && identity.field == field.field &&
         identity.revision == field.revision &&
         identity.storage == field.storage_identity &&
         identity.revision_domain == field.revision_domain;
}

bool empty_field_view(ConstFieldView field) noexcept {
  return field.base == nullptr && field.interior.x == 0 &&
         field.interior.y == 0 && field.interior.z == 0 &&
         field.ghosts.x == 0 && field.ghosts.y == 0 && field.ghosts.z == 0 &&
         field.components == 0U && field.stride_y == 0U &&
         field.stride_z == 0U && field.component_stride == 0U &&
         field.replica == 0U && field.field == 0U && field.revision == 0U &&
         field.storage_identity == 0U && field.revision_domain == 0U;
}

bool same_pressure_reference_certificate(
    const PressureReferenceCertificate& left,
    const PressureReferenceCertificate& right) noexcept {
  return left.plan == right.plan && left.predictor == right.predictor &&
         left.thermodynamics == right.thermodynamics &&
         left.closure == right.closure && left.time == right.time &&
         left.pressure_reference == right.pressure_reference &&
         left.kind == right.kind;
}

bool empty_closed_gauge_certificate(
    const ClosedGaugeCorrectionCertificate& certificate) noexcept {
  const PressureReferenceCertificate& output =
      certificate.output_pressure_reference;
  return certificate.shift == 0.0 &&
         certificate.next_pressure_reference == 0.0 &&
         certificate.local_moment == 0.0 &&
         certificate.local_weight == 0.0 &&
         certificate.global_moment == 0.0 &&
         certificate.global_weight == 0.0 &&
         certificate.local_post_shift_moment == 0.0 &&
         certificate.local_post_shift_absolute_moment == 0.0 &&
         certificate.global_post_shift_moment == 0.0 &&
         certificate.global_post_shift_absolute_moment == 0.0 &&
         certificate.post_shift_gauge_residual == 0.0 &&
         certificate.post_shift_gauge_tolerance == 0.0 &&
         output.plan == 0U && output.predictor == 0U &&
         output.thermodynamics == 0U && output.closure == 0U &&
         output.time == 0U && output.pressure_reference == 0U &&
         output.kind == PressureReferenceKind::boundary_absolute &&
         certificate.predecessor_pressure_reference == 0U &&
         certificate.time == 0U && certificate.geometry == 0U &&
         certificate.pressure_correction_authority == 0U &&
         certificate.target_thermodynamic_closure == 0U &&
         certificate.activity_local_fingerprint == 0U &&
         certificate.activity_collective_fingerprint == 0U &&
         certificate.collective_transaction == 0U &&
         certificate.rank_local_transaction == 0U &&
         certificate.local_active_cells == 0U &&
         certificate.corrector == 0U;
}

std::uint64_t mix_piso_field_revision_identity(
    std::uint64_t hash,
    const PisoFieldRevisionIdentity& identity) noexcept {
  hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(identity.base));
  hash = hash_mix(hash, identity.replica);
  hash = hash_mix(hash, identity.field);
  hash = hash_mix(hash, identity.revision);
  hash = hash_mix(hash, identity.storage);
  return hash_mix(hash, identity.revision_domain);
}

PlanFingerprint exact_eos_closure_fingerprint(
    const PisoExactEosClosureIdentity& identity) noexcept {
  std::uint64_t hash = kFnvOffset;
  hash = hash_mix(hash, UINT64_C(0x6578616374656f73));
  hash = hash_mix(hash, identity.thermodynamics);
  hash = hash_mix(hash, identity.pressure_reference);
  hash = hash_mix(hash, identity.composition);
  hash = mix_piso_field_revision_identity(hash, identity.pressure_state);
  hash = mix_piso_field_revision_identity(hash, identity.pressure_correction);
  hash = mix_piso_field_revision_identity(hash, identity.enthalpy_state);
  hash =
      mix_piso_field_revision_identity(hash, identity.enthalpy_correction);
  hash = mix_piso_field_revision_identity(hash, identity.candidate_enthalpy);
  hash = mix_piso_field_revision_identity(hash, identity.candidate_density);
  hash =
      mix_piso_field_revision_identity(hash, identity.candidate_temperature);
  hash = hash_mix(hash, identity.closure);
  return hash == 0U ? 1U : hash;
}

bool same_pressure_certificate(const PressureCorrectionCertificate& left,
                               const PressureCorrectionCertificate& right) noexcept {
  return left.plan == right.plan && left.intermediate == right.intermediate &&
         left.time == right.time && left.geometry == right.geometry &&
         left.numeric_boundary == right.numeric_boundary &&
         left.state == right.state && left.corrector == right.corrector &&
         left.thermophysical_boundary_semantics ==
             right.thermophysical_boundary_semantics &&
         left.thermophysical_boundary_target ==
             right.thermophysical_boundary_target &&
         left.thermophysical_boundary_rank_local_binding ==
             right.thermophysical_boundary_rank_local_binding &&
         left.thermophysical_boundary_collective_lineage ==
             right.thermophysical_boundary_collective_lineage &&
         left.thermophysical_boundary_rank_local_lineage ==
             right.thermophysical_boundary_rank_local_lineage &&
         left.pressure_energy_refinement ==
             right.pressure_energy_refinement &&
         left.pressure_energy_refinement_collective_lineage ==
             right.pressure_energy_refinement_collective_lineage &&
         left.pressure_energy_refinement_lineage ==
             right.pressure_energy_refinement_lineage;
}

bool same_state_correction_certificate(
    const PisoStateCorrectionCertificate& left,
    const PisoStateCorrectionCertificate& right) noexcept {
  return left.plan == right.plan &&
         left.pressure_system == right.pressure_system &&
         left.correction == right.correction &&
         left.enthalpy_correction == right.enthalpy_correction &&
         left.velocity == right.velocity && left.pressure == right.pressure &&
         left.enthalpy == right.enthalpy && left.density == right.density &&
         left.temperature == right.temperature &&
         left.face_flux == right.face_flux &&
         left.exact_eos_closure == right.exact_eos_closure &&
         left.state == right.state && left.corrector == right.corrector &&
         left.closure == right.closure &&
         left.thermophysical_boundary_semantics ==
             right.thermophysical_boundary_semantics &&
         left.thermophysical_boundary_target ==
             right.thermophysical_boundary_target &&
         left.thermophysical_boundary_rank_local_binding ==
             right.thermophysical_boundary_rank_local_binding &&
         left.thermophysical_boundary_collective_lineage ==
             right.thermophysical_boundary_collective_lineage &&
         left.thermophysical_boundary_rank_local_lineage ==
             right.thermophysical_boundary_rank_local_lineage &&
         same_pressure_reference_certificate(
             left.input_pressure_reference,
             right.input_pressure_reference) &&
         same_pressure_reference_certificate(
             left.output_pressure_reference,
             right.output_pressure_reference) &&
         left.closed_gauge_collective_transaction ==
             right.closed_gauge_collective_transaction &&
         left.closed_gauge_rank_local_transaction ==
             right.closed_gauge_rank_local_transaction &&
         left.composition_numeric_provenance ==
             right.composition_numeric_provenance &&
         left.composition_rank_local_binding ==
             right.composition_rank_local_binding &&
         left.independent_species_count ==
             right.independent_species_count;
}

}  // namespace hundun::piso_detail
