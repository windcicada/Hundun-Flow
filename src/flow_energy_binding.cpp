// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow.hpp"
#include "ibm.hpp"

#include "data_view_interval_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "flow_conservative_energy_detail.hpp"
#include "flow_ibm_scalar_transport_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <utility>

#include "flow_energy_binding_detail.hpp"

namespace hundun::energy_detail {

std::uint64_t hash_mix(std::uint64_t hash, std::uint64_t value) noexcept {
  hash ^= value;
  hash *= kFnvPrime;
  return hash;
}

std::uint64_t double_bits(double value) noexcept {
  std::uint64_t bits = 0U;
  static_assert(sizeof(bits) == sizeof(value),
                "pressure-energy identity requires binary64");
  std::memcpy(&bits, &value, sizeof(bits));
  return bits;
}

bool same_bits(double left, double right) noexcept {
  return double_bits(left) == double_bits(right);
}

std::uint64_t nonzero_hash(std::uint64_t value) noexcept {
  return value == 0U ? UINT64_C(0x9e3779b97f4a7c15) : value;
}

void retain_first_failure(Status candidate, Status& deferred) noexcept {
  if (deferred && !candidate) deferred = candidate;
}

bool same_shape(Int3 left, Int3 right) noexcept {
  return left.x == right.x && left.y == right.y && left.z == right.z;
}

bool valid_identity(const LinearIdentity& identity) noexcept {
  return identity.symbolic != 0U && identity.numeric != 0U &&
         identity.hierarchy != 0U && identity.workspace != 0U &&
         identity.fingerprint != 0U;
}

bool same_identity(LinearIdentity left, LinearIdentity right) noexcept {
  return left.symbolic == right.symbolic && left.numeric == right.numeric &&
         left.hierarchy == right.hierarchy &&
         left.workspace == right.workspace &&
         left.fingerprint == right.fingerprint;
}

bool same_certificate(LinearOperatorCertificate left,
                      LinearOperatorCertificate right) noexcept {
  return same_identity(left.identity, right.identity) &&
         left.collective_fingerprint == right.collective_fingerprint &&
         same_shape(left.local_shape, right.local_shape) &&
         left.operator_class == right.operator_class;
}

std::size_t cell_count(Int3 shape) noexcept {
  return static_cast<std::size_t>(shape.x) *
         static_cast<std::size_t>(shape.y) *
         static_cast<std::size_t>(shape.z);
}

std::size_t cell_offset(Int3 shape, Int3 cell) noexcept {
  return static_cast<std::size_t>(cell.x) +
         static_cast<std::size_t>(shape.x) *
             (static_cast<std::size_t>(cell.y) +
              static_cast<std::size_t>(shape.y) *
                  static_cast<std::size_t>(cell.z));
}

std::size_t face_offset(Int3 shape, Int3 face) noexcept {
  return static_cast<std::size_t>(face.x) +
         static_cast<std::size_t>(shape.x) *
             (static_cast<std::size_t>(face.y) +
              static_cast<std::size_t>(shape.y) *
                  static_cast<std::size_t>(face.z));
}

Int3 face_shape(Int3 cells, CartesianAxis axis) noexcept {
  if (axis == CartesianAxis::x) {
    ++cells.x;
  } else if (axis == CartesianAxis::y) {
    ++cells.y;
  } else {
    ++cells.z;
  }
  return cells;
}

ConstFaceFieldView select_face(ConstFaceFieldView x, ConstFaceFieldView y,
                               ConstFaceFieldView z,
                               CartesianAxis axis) noexcept {
  return axis == CartesianAxis::x ? x : (axis == CartesianAxis::y ? y : z);
}

Span<const std::uint8_t> select_face_activity(
    PressureContinuityActivityView activity, CartesianAxis axis) noexcept {
  return axis == CartesianAxis::x
             ? activity.x_faces
             : (axis == CartesianAxis::y ? activity.y_faces : activity.z_faces);
}

bool active_face(PressureContinuityActivityView activity, CartesianAxis axis,
                 Int3 cells, Int3 face) noexcept {
  const Span<const std::uint8_t> selected =
      select_face_activity(activity, axis);
  return selected.size == 0U ||
         selected.data[face_offset(face_shape(cells, axis), face)] == 1U;
}

bool valid_face_view(ConstFaceFieldView view, CartesianAxis axis,
                     Int3 cells) noexcept {
  detail::FieldStorageInterval interval;
  return detail::face_storage_interval(view, interval) && view.axis == axis &&
         same_shape(view.extents, face_shape(cells, axis)) &&
         view.storage_identity != 0U && view.revision_domain != 0U;
}

bool valid_pressure_flux_activity(PressureContinuityActivityView activity,
                                  Int3 cells) noexcept {
  const bool empty = activity.cells.size == 0U && activity.x_faces.size == 0U &&
                     activity.y_faces.size == 0U && activity.z_faces.size == 0U;
  if (empty) {
    return activity.cells.data == nullptr && activity.x_faces.data == nullptr &&
           activity.y_faces.data == nullptr &&
           activity.z_faces.data == nullptr &&
           activity.local_fingerprint == 0U &&
           activity.collective_fingerprint == 0U;
  }
  const Int3 x_shape = face_shape(cells, CartesianAxis::x);
  const Int3 y_shape = face_shape(cells, CartesianAxis::y);
  const Int3 z_shape = face_shape(cells, CartesianAxis::z);
  const auto count = [](Int3 shape) noexcept {
    return static_cast<std::size_t>(shape.x) *
           static_cast<std::size_t>(shape.y) *
           static_cast<std::size_t>(shape.z);
  };
  if (activity.cells.data == nullptr ||
      activity.cells.size != cell_count(cells) ||
      activity.x_faces.data == nullptr ||
      activity.x_faces.size != count(x_shape) ||
      activity.y_faces.data == nullptr ||
      activity.y_faces.size != count(y_shape) ||
      activity.z_faces.data == nullptr ||
      activity.z_faces.size != count(z_shape) ||
      activity.local_fingerprint == 0U ||
      activity.collective_fingerprint == 0U) {
    return false;
  }
  const Span<const std::uint8_t> spans[]{activity.cells, activity.x_faces,
                                         activity.y_faces, activity.z_faces};
  for (Span<const std::uint8_t> span : spans) {
    for (std::size_t index = 0U; index < span.size; ++index) {
      if (span.data[index] > 1U) return false;
    }
  }
  // A solid control volume cannot retain a live interface in the conservative
  // pressure/energy block.  Fluid-fluid faces may still be disabled by a
  // stricter topology authority.
  for (std::int32_t z = 0; z < cells.z; ++z) {
    for (std::int32_t y = 0; y < cells.y; ++y) {
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const Int3 cell{x, y, z};
        if (activity.cells.data[cell_offset(cells, cell)] != 0U) continue;
        const Int3 x_plus{x + 1, y, z};
        const Int3 y_plus{x, y + 1, z};
        const Int3 z_plus{x, y, z + 1};
        if (active_face(activity, CartesianAxis::x, cells, cell) ||
            active_face(activity, CartesianAxis::x, cells, x_plus) ||
            active_face(activity, CartesianAxis::y, cells, cell) ||
            active_face(activity, CartesianAxis::y, cells, y_plus) ||
            active_face(activity, CartesianAxis::z, cells, cell) ||
            active_face(activity, CartesianAxis::z, cells, z_plus)) {
          return false;
        }
      }
    }
  }
  return true;
}

bool valid_activity(PressureEnergyCellActivity activity,
                    Int3 shape) noexcept {
  if (activity.cells.size == 0U) {
    return activity.cells.data == nullptr &&
           activity.local_fingerprint == 0U &&
           activity.collective_fingerprint == 0U;
  }
  if (activity.cells.data == nullptr ||
      activity.cells.size != cell_count(shape) ||
      activity.local_fingerprint == 0U ||
      activity.collective_fingerprint == 0U) {
    return false;
  }
  for (std::size_t index = 0U; index < activity.cells.size; ++index) {
    if (activity.cells.data[index] > 1U) return false;
  }
  return true;
}

bool active_cell(PressureEnergyCellActivity activity, Int3 shape,
                 Int3 cell) noexcept {
  return activity.cells.size == 0U ||
         activity.cells.data[cell_offset(shape, cell)] == 1U;
}

std::uint64_t mix_identity(std::uint64_t hash,
                           LinearIdentity identity) noexcept {
  hash = hash_mix(hash, identity.symbolic);
  hash = hash_mix(hash, identity.hierarchy);
  // Numeric coefficients and workspace replicas are deliberately rank-local
  // identities.  Match the Krylov solve-contract convention: their presence
  // is collective, their values are not.  Symbolic and hierarchy authorities
  // remain exact collective values.
  hash = hash_mix(hash, identity.numeric != 0U);
  hash = hash_mix(hash, identity.workspace != 0U);
  return hash_mix(hash, identity.fingerprint != 0U);
}

std::uint64_t mix_collective_view(std::uint64_t hash,
                                  ConstFieldView view) noexcept {
  hash = hash_mix(hash, view.field);
  // Revision and replica are producer-local authorities.  The exact values
  // belong to the rank-local binding certificate; only a valid revision's
  // presence may enter the collective solve contract.
  return hash_mix(hash, view.revision != 0U);
}

std::uint64_t mix_local_face(std::uint64_t hash,
                             ConstFaceFieldView view) noexcept {
  hash = hash_mix(hash, view.storage_identity);
  hash = hash_mix(hash, view.revision_domain);
  hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(view.base));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.extents.x));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.extents.y));
  hash = hash_mix(hash, static_cast<std::uint32_t>(view.extents.z));
  hash = hash_mix(hash, view.stride_y);
  hash = hash_mix(hash, view.stride_z);
  return hash_mix(hash, static_cast<std::uint8_t>(view.axis));
}

std::uint64_t mix_local_field(std::uint64_t hash,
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
  hash = hash_mix(hash, view.field);
  hash = hash_mix(hash, view.revision);
  hash = hash_mix(hash, view.storage_identity);
  hash = hash_mix(hash, view.revision_domain);
  return hash_mix(hash, view.replica);
}

const IbmEquationInterfacePlan* inlet_source_interface(
    const PressureEnergyEnthalpyBinding& binding) noexcept {
  return binding.immersed_interface != nullptr &&
                 binding.immersed_interface->has_inlet_sources()
             ? binding.immersed_interface
             : nullptr;
}

PlanFingerprint inlet_source_fingerprint(
    const PressureEnergyEnthalpyBinding& binding) noexcept {
  const IbmEquationInterfacePlan* source = inlet_source_interface(binding);
  return source == nullptr ? 0U : source->fingerprint();
}

PlanFingerprint enthalpy_collective_fingerprint(
    const PressureEnergyEnthalpyBinding& binding) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kPressureEnergyEnthalpySchema);
  if (binding.unity_lewis_total_enthalpy)
    hash = hash_mix(hash, UINT64_C(0x756e6974794c6531));
  hash = hash_mix(hash, binding.conservative_total_energy);
  hash = mix_identity(hash, binding.identity);
  hash = hash_mix(hash, static_cast<std::uint8_t>(binding.convection));
  hash =
      hash_mix(hash, static_cast<std::uint8_t>(binding.linearization_policy));
  hash = hash_mix(hash, double_bits(binding.authority.bdf.a0));
  hash = hash_mix(hash, double_bits(binding.authority.bdf.a1));
  hash = hash_mix(hash, double_bits(binding.authority.bdf.a2));
  hash = hash_mix(hash, binding.authority.bdf.order);
  hash = hash_mix(hash, binding.authority.target_time);
  hash = hash_mix(hash, binding.authority.geometry);
  hash = hash_mix(hash, binding.authority.numeric_boundary != 0U);
  hash = hash_mix(hash, binding.authority.thermodynamics != 0U);
  hash = hash_mix(hash, binding.authority.transport != 0U);
  hash = hash_mix(hash, binding.authority.equation_semantics);
  hash = hash_mix(hash, binding.authority.thermodynamics_semantics);
  hash = hash_mix(hash, binding.authority.transport_semantics);
  hash = hash_mix(hash, binding.geometry->fingerprint());
  hash = hash_mix(hash, binding.boundary->semantic_fingerprint());
  hash = hash_mix(hash, binding.convection_context.collective_semantics);
  hash = hash_mix(hash, binding.fixed_face_enthalpy.reconstruction);
  hash = hash_mix(hash, binding.target_flux.revision != 0U);
  const ConstFieldView fields[]{binding.assembled_diagonal,
                                binding.target_enthalpy,
                                binding.density_enthalpy_derivative,
                                binding.heat_capacity,
                                binding.thermal_conductivity,
                                binding.enthalpy_diffusivity,
                                as_const(binding.workspace.delta_temperature)};
  for (ConstFieldView field : fields)
    hash = mix_collective_view(hash, field);
  hash = mix_collective_view(hash, binding.boundary_velocity);
  const bool compiled =
      binding.workspace.compiled.local_diagonal.base != nullptr ||
      binding.workspace.compiled.response_stage.base != nullptr ||
      binding.workspace.compiled.directional_branches.values.data != nullptr ||
      binding.workspace.compiled.thermal_conductance.x.base != nullptr ||
      binding.workspace.compiled.thermal_conductance.y.base != nullptr ||
      binding.workspace.compiled.thermal_conductance.z.base != nullptr;
  hash = hash_mix(hash, compiled ? 1U : 0U);
  if (compiled) {
    hash = mix_collective_view(
        hash, as_const(binding.workspace.compiled.local_diagonal));
    hash = mix_collective_view(
        hash, as_const(binding.workspace.compiled.response_stage));
  }
  hash = hash_mix(hash, binding.services.enthalpy_variation_field);
  hash = hash_mix(hash, binding.services.temperature_variation_field);
  hash = hash_mix(hash, binding.activity.collective_fingerprint);
  // Prescribed IBM links are rank-local: a decomposition may own source faces
  // on only a subset of ranks.  Their exact plan fingerprint belongs in the
  // local binding revision, while equation_semantics already carries the
  // case-wide inlet model.  Mixing local presence here would make an otherwise
  // valid collective Krylov contract disagree across ranks.
  return nonzero_hash(hash);
}

RevisionToken enthalpy_binding_revision(
    const PressureEnergyEnthalpyBinding& binding,
    PlanFingerprint directional_branch_authority) noexcept {
  std::uint64_t hash = enthalpy_collective_fingerprint(binding);
  hash = hash_mix(hash, binding.geometry->topology_revision());
  hash = hash_mix(hash, binding.kernels->fingerprint());
  hash = hash_mix(hash, binding.boundary->revision());
  hash = hash_mix(hash, binding.boundary->local_layout_fingerprint());
  hash = hash_mix(hash, binding.convection_context.closure);
  hash = hash_mix(hash, binding.fixed_face_enthalpy.revision);
  hash = hash_mix(hash, binding.fixed_face_enthalpy.local_binding);
  hash = hash_mix(hash, binding.target_flux.revision);
  hash = hash_mix(hash, binding.services.halo->instance_identity());
  hash = hash_mix(hash, binding.services.halo_stage);
  hash = hash_mix(hash, binding.activity.local_fingerprint);
  hash = hash_mix(hash, inlet_source_fingerprint(binding));
  hash = hash_mix(hash, directional_branch_authority);
  const ConstFieldView fields[]{binding.assembled_diagonal,
                                binding.target_enthalpy,
                                binding.density_enthalpy_derivative,
                                binding.heat_capacity,
                                binding.thermal_conductivity,
                                binding.enthalpy_diffusivity,
                                as_const(binding.workspace.delta_temperature)};
  for (ConstFieldView field : fields)
    hash = mix_local_field(hash, field);
  hash = mix_local_field(hash, binding.boundary_velocity);
  const bool compiled =
      binding.workspace.compiled.local_diagonal.base != nullptr ||
      binding.workspace.compiled.response_stage.base != nullptr ||
      binding.workspace.compiled.directional_branches.values.data != nullptr ||
      binding.workspace.compiled.thermal_conductance.x.base != nullptr ||
      binding.workspace.compiled.thermal_conductance.y.base != nullptr ||
      binding.workspace.compiled.thermal_conductance.z.base != nullptr;
  hash = hash_mix(hash, compiled ? 1U : 0U);
  if (compiled) {
    hash = mix_local_field(
        hash, as_const(binding.workspace.compiled.local_diagonal));
    hash = mix_local_field(
        hash, as_const(binding.workspace.compiled.response_stage));
    hash = hash_mix(
        hash, reinterpret_cast<std::uintptr_t>(
                  binding.workspace.compiled.directional_branches.values.data));
    hash = hash_mix(
        hash, binding.workspace.compiled.directional_branches.values.size);
  }
  const ConstFaceFieldView faces[]{
      binding.target_flux.x,
      binding.target_flux.y,
      binding.target_flux.z,
      binding.fixed_face_enthalpy.x,
      binding.fixed_face_enthalpy.y,
      binding.fixed_face_enthalpy.z,
      as_const(binding.workspace.directional_enthalpy.x),
      as_const(binding.workspace.directional_enthalpy.y),
      as_const(binding.workspace.directional_enthalpy.z)};
  for (ConstFaceFieldView face : faces)
    hash = mix_local_face(hash, face);
  if (compiled) {
    const ConstFaceFieldView compiled_faces[]{
        as_const(binding.workspace.compiled.thermal_conductance.x),
        as_const(binding.workspace.compiled.thermal_conductance.y),
        as_const(binding.workspace.compiled.thermal_conductance.z)};
    for (ConstFaceFieldView face : compiled_faces)
      hash = mix_local_face(hash, face);
  }
  return nonzero_hash(hash);
}

PlanFingerprint compiled_enthalpy_local_binding(
    const PressureEnergyEnthalpyBinding& binding,
    const ConvectionJacobianBranchPlan& branches) noexcept {
  std::uint64_t hash = hash_mix(kFnvOffset, kPressureEnergyEnthalpySchema);
  hash = hash_mix(hash, binding.conservative_total_energy);
  if (binding.conservative_total_energy)
    hash = mix_local_field(hash, binding.boundary_velocity);
  hash = hash_mix(hash, branches.revision);
  hash = hash_mix(hash, branches.branch_authority);
  hash = hash_mix(hash, branches.local_binding);
  hash = hash_mix(hash, inlet_source_fingerprint(binding));
  hash = mix_local_field(
      hash, as_const(binding.workspace.compiled.local_diagonal));
  hash = mix_local_field(hash,
                         as_const(binding.workspace.compiled.response_stage));
  hash = hash_mix(hash,
                  reinterpret_cast<std::uintptr_t>(branches.values.data));
  hash = hash_mix(hash, branches.values.size);
  const ConstFaceFieldView faces[]{
      as_const(binding.workspace.compiled.thermal_conductance.x),
      as_const(binding.workspace.compiled.thermal_conductance.y),
      as_const(binding.workspace.compiled.thermal_conductance.z)};
  for (ConstFaceFieldView face : faces) hash = mix_local_face(hash, face);
  return nonzero_hash(hash);
}

RevisionToken compiled_enthalpy_numeric_revision(
    const PressureEnergyEnthalpyBinding& binding,
    const ConvectionJacobianBranchPlan& branches) noexcept {
  std::uint64_t hash = compiled_enthalpy_local_binding(binding, branches);
  hash = hash_mix(hash, binding.assembled_diagonal.revision);
  hash = hash_mix(hash, binding.target_enthalpy.revision);
  hash = hash_mix(hash, binding.density_enthalpy_derivative.revision);
  hash = hash_mix(hash, binding.heat_capacity.revision);
  hash = hash_mix(hash, binding.thermal_conductivity.revision);
  hash = hash_mix(hash, binding.enthalpy_diffusivity.revision);
  hash = hash_mix(hash, binding.authority.target_time);
  return nonzero_hash(hash);
}

bool valid_component_certificate(LinearOperatorCertificate certificate,
                                 Int3 shape) noexcept {
  return valid_identity(certificate.identity) &&
         certificate.collective_fingerprint != 0U &&
         same_shape(certificate.local_shape, shape) &&
         (certificate.operator_class == LinearOperatorClass::spd ||
          certificate.operator_class == LinearOperatorClass::nonsymmetric);
}

}  // namespace hundun::energy_detail
