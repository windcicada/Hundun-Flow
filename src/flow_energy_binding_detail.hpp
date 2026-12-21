// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "flow.hpp"
#include "ibm.hpp"
#include "data_view_interval_detail.hpp"
#include <cstdint>
#include <cstddef>

namespace hundun::energy_detail {

inline constexpr std::uint32_t kPressureEnergySchurBinding = 5782U;

inline constexpr std::uint32_t kPressureEnergyDiagonalBinding = 5786U;

inline constexpr std::uint64_t kPressureEnergyPressureFluxSchema =
    UINT64_C(0x7630347065666c78);

inline constexpr std::uint64_t kPressureEnergyEnthalpySchema =
    UINT64_C(0x7630347065653034);

inline constexpr std::uint64_t kFnvOffset = UINT64_C(1469598103934665603);

inline constexpr std::uint64_t kFnvPrime = UINT64_C(1099511628211);

std::uint64_t hash_mix(std::uint64_t hash, std::uint64_t value) noexcept;

std::uint64_t double_bits(double value) noexcept;

bool same_bits(double left, double right) noexcept;

std::uint64_t nonzero_hash(std::uint64_t value) noexcept;

void retain_first_failure(Status candidate, Status& deferred) noexcept;

bool same_shape(Int3 left, Int3 right) noexcept;

bool valid_identity(const LinearIdentity& identity) noexcept;

bool same_identity(LinearIdentity left, LinearIdentity right) noexcept;

bool same_certificate(LinearOperatorCertificate left,
                      LinearOperatorCertificate right) noexcept;

std::size_t cell_count(Int3 shape) noexcept;

std::size_t cell_offset(Int3 shape, Int3 cell) noexcept;

std::size_t face_offset(Int3 shape, Int3 face) noexcept;

Int3 face_shape(Int3 cells, CartesianAxis axis) noexcept;

ConstFaceFieldView select_face(ConstFaceFieldView x, ConstFaceFieldView y,
                               ConstFaceFieldView z,
                               CartesianAxis axis) noexcept;

Span<const std::uint8_t> select_face_activity(
    PressureContinuityActivityView activity, CartesianAxis axis) noexcept;

bool active_face(PressureContinuityActivityView activity, CartesianAxis axis,
                 Int3 cells, Int3 face) noexcept;

bool valid_face_view(ConstFaceFieldView view, CartesianAxis axis,
                     Int3 cells) noexcept;

bool valid_pressure_flux_activity(PressureContinuityActivityView activity,
                                  Int3 cells) noexcept;

bool valid_activity(PressureEnergyCellActivity activity,
                    Int3 shape) noexcept;

bool active_cell(PressureEnergyCellActivity activity, Int3 shape,
                 Int3 cell) noexcept;

std::uint64_t mix_identity(std::uint64_t hash,
                           LinearIdentity identity) noexcept;

std::uint64_t mix_collective_view(std::uint64_t hash,
                                  ConstFieldView view) noexcept;

std::uint64_t mix_local_face(std::uint64_t hash,
                             ConstFaceFieldView view) noexcept;

std::uint64_t mix_local_field(std::uint64_t hash,
                              ConstFieldView view) noexcept;

const IbmEquationInterfacePlan* inlet_source_interface(
    const PressureEnergyEnthalpyBinding& binding) noexcept;

PlanFingerprint inlet_source_fingerprint(
    const PressureEnergyEnthalpyBinding& binding) noexcept;

PlanFingerprint enthalpy_collective_fingerprint(
    const PressureEnergyEnthalpyBinding& binding) noexcept;

RevisionToken enthalpy_binding_revision(
    const PressureEnergyEnthalpyBinding& binding,
    PlanFingerprint directional_branch_authority) noexcept;

template <class T>
bool valid_scalar_view(BasicFieldView<T> view, Int3 shape) noexcept {
  detail::FieldStorageInterval interval;
  return same_shape(view.interior, shape) && view.components == 1U &&
         view.revision != 0U && view.storage_identity != 0U &&
         view.revision_domain != 0U &&
         detail::field_storage_interval(view, interval);
}

PlanFingerprint compiled_enthalpy_local_binding(
    const PressureEnergyEnthalpyBinding& binding,
    const ConvectionJacobianBranchPlan& branches) noexcept;

RevisionToken compiled_enthalpy_numeric_revision(
    const PressureEnergyEnthalpyBinding& binding,
    const ConvectionJacobianBranchPlan& branches) noexcept;

template <class Left, class Right>
bool overlaps(BasicFieldView<Left> left,
              BasicFieldView<Right> right) noexcept {
  return detail::field_views_overlap(left, right);
}

bool valid_component_certificate(LinearOperatorCertificate certificate,
                                 Int3 shape) noexcept;

template <class Function>
void for_each_cell(Int3 cells, Function&& function) noexcept {
  for (std::int32_t z = 0; z < cells.z; ++z)
    for (std::int32_t y = 0; y < cells.y; ++y)
      for (std::int32_t x = 0; x < cells.x; ++x)
        function(Int3{x, y, z});
}

}  // namespace hundun::energy_detail
