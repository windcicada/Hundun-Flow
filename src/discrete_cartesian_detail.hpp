// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "execution.hpp"
#include "mesh.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace hundun::detail {

struct DerivativeWeights {
  double minus{};
  double centre{};
  double plus{};
};

// Shared cell-local authority for both the provisional momentum CFL and the
// committed C2 terminal CFL.  Flux order is x-, x+, y-, y+, z-, z+; stored
// face-flux signs are interpreted outward from the selected control volume.
enum class CellConvectiveCflStatus : std::uint8_t {
  success,
  inactive_nonzero_flux,
  invalid_activity,
  nonphysical_state,
};

struct CellConvectiveCflResult {
  double density_volume{};
  double outgoing_mass_flow{};
  double absolute_mass_flow{};
  double out{};
  double absolute{};
  double directional_max{};
  double maximum_face_mass_flow{};
};

CellConvectiveCflStatus evaluate_cell_convective_cfl(
    double density, double volume, const std::array<double, 6U>& face_flux,
    const std::array<std::uint8_t, 6U>& active, double dt,
    CellConvectiveCflResult& result) noexcept;

bool valid_cells(Int3 cells) noexcept;
bool same_cells(Int3 left, Int3 right) noexcept;
bool valid_kernel_box(KernelBox box, Int3 cells) noexcept;
std::uint64_t box_cell_count(KernelBox box) noexcept;
bool valid_cell_view(ConstFieldView view, Int3 cells,
                     std::uint8_t component_begin,
                     std::uint8_t component_count,
                     std::uint8_t required_ghost_width) noexcept;
bool valid_cell_view(FieldView view, Int3 cells,
                     std::uint8_t component_begin,
                     std::uint8_t component_count) noexcept;
bool valid_flux_view(ConstFaceFluxView flux, Int3 cells,
                     RevisionToken required_revision) noexcept;
bool valid_flux_view(FaceFluxView flux, Int3 cells) noexcept;

bool component_ranges_overlap(ConstFieldView input,
                              std::uint8_t input_component_begin,
                              std::uint8_t input_component_count,
                              FieldView output,
                              std::uint8_t output_component_begin,
                              std::uint8_t output_component_count) noexcept;

double cell_width(const CartesianKernelPlan& plan, CartesianAxis axis,
                  std::int32_t local_index) noexcept;
double inverse_cell_width(const CartesianKernelPlan& plan, CartesianAxis axis,
                          std::int32_t local_index) noexcept;
double face_area(const CartesianKernelPlan& plan, CartesianAxis axis,
                 Int3 local_face) noexcept;
double cell_volume(const CartesianKernelPlan& plan, Int3 local) noexcept;
double centre_coordinate(const CartesianKernelPlan& plan, CartesianAxis axis,
                         std::int32_t local_index) noexcept;
double face_coordinate(const CartesianKernelPlan& plan, CartesianAxis axis,
                       std::int32_t local_face) noexcept;
DerivativeWeights derivative_weights(const CartesianKernelPlan& plan,
                                     CartesianAxis axis,
                                     std::int32_t local_index) noexcept;
double interpolate_face(const CartesianKernelPlan& plan, CartesianAxis axis,
                        std::int32_t local_face, double left,
                        double right) noexcept;

// Signed advective rate, including the common mixture limiter. Reuse
// this expression when observing an accepted exterior enthalpy face.
inline double mixture_advection(const CartesianKernelPlan& plan,CartesianAxis axis,
                                int normal,double mass,double gamma,double lo,double hi) noexcept {
  return mass * interpolate_face(plan,axis,normal,lo,hi) - gamma*(hi-lo);
}

ConstFaceFieldView select(ConstFaceFluxView flux,
                          CartesianAxis axis) noexcept;
FaceFieldView select(FaceFluxView flux, CartesianAxis axis) noexcept;

bool checked_counter_add(std::uint64_t& destination,
                         std::uint64_t increment) noexcept;
Status add_kernel_counters(KernelCounters* counters, KernelBox box,
                           std::uint64_t faces_per_cell,
                           std::uint64_t read_doubles_per_cell,
                           std::uint64_t written_doubles_per_cell) noexcept;
Status add_kernel_counter_totals(KernelCounters* counters,
                                 std::uint64_t cells,
                                 std::uint64_t faces,
                                 std::uint64_t read_doubles,
                                 std::uint64_t written_doubles) noexcept;

template <bool Uniform>
inline double metric_width(const CartesianKernelPlan& plan,
                           std::size_t axis,
                           std::int32_t local_index) noexcept {
  const CartesianMetricPacket& metric = plan.metric(axis);
  if constexpr (Uniform) {
    return metric.uniform_width;
  }
  return metric.widths[static_cast<std::size_t>(metric.global_begin +
                                                local_index)];
}

template <bool Uniform>
inline double metric_inverse_width(const CartesianKernelPlan& plan,
                                   std::size_t axis,
                                   std::int32_t local_index) noexcept {
  const CartesianMetricPacket& metric = plan.metric(axis);
  if constexpr (Uniform) {
    return metric.uniform_inverse_width;
  }
  return metric.inverse_widths[static_cast<std::size_t>(metric.global_begin +
                                                        local_index)];
}

template <bool Uniform>
inline double metric_centre(const CartesianKernelPlan& plan,
                            std::size_t axis,
                            std::int32_t local_index) noexcept {
  const CartesianMetricPacket& metric = plan.metric(axis);
  if constexpr (Uniform) {
    return metric.local_centre_origin +
           static_cast<double>(local_index) * metric.uniform_width;
  }
  const std::int32_t global = metric.global_begin + local_index;
  if (global < 0) {
    return metric.centres[0U] + static_cast<double>(global) * metric.widths[0U];
  }
  if (static_cast<std::size_t>(global) >= metric.cells) {
    const auto last = static_cast<std::int32_t>(metric.cells - 1U);
    return metric.centres[metric.cells - 1U] +
           static_cast<double>(global - last) * metric.widths[metric.cells - 1U];
  }
  return metric.centres[static_cast<std::size_t>(global)];
}

template <bool Uniform>
inline double metric_face(const CartesianKernelPlan& plan, std::size_t axis,
                          std::int32_t local_face) noexcept {
  const CartesianMetricPacket& metric = plan.metric(axis);
  if constexpr (Uniform) {
    return metric.local_face_origin +
           static_cast<double>(local_face) * metric.uniform_width;
  }
  const std::int32_t global = metric.global_begin + local_face;
  if (global < 0) {
    return metric.faces[0U] + static_cast<double>(global) * metric.widths[0U];
  }
  if (static_cast<std::size_t>(global) > metric.cells) {
    const auto last = static_cast<std::int32_t>(metric.cells);
    return metric.faces[metric.cells] +
           static_cast<double>(global - last) * metric.widths[metric.cells - 1U];
  }
  return metric.faces[static_cast<std::size_t>(global)];
}

template <bool Uniform>
inline DerivativeWeights metric_derivative_weights(
    const CartesianKernelPlan& plan, std::size_t axis,
    std::int32_t local_index) noexcept {
  if constexpr (Uniform) {
    const double half_inverse =
        0.5 * plan.metric(axis).uniform_inverse_width;
    return {-half_inverse, 0.0, half_inverse};
  }
  const double centre = metric_centre<false>(plan, axis, local_index);
  const double minus = metric_centre<false>(plan, axis, local_index - 1);
  const double plus = metric_centre<false>(plan, axis, local_index + 1);
  const double left = centre - minus;
  const double right = plus - centre;
  const double total = left + right;
  return {-right / (left * total), (right - left) / (left * right),
          left / (right * total)};
}

// Three-point derivative at the first fluid centre next to an exact wall.
// The reflected centre is one fluid cell width away even if the inactive
// neighbour has a different width. Both jumps follow increasing coordinates.
// The mirror jump vanishes for pressure, not for the no-slip velocity.
inline double reflected_derivative(const CartesianKernelPlan& plan,
                                   CartesianAxis axis, std::int32_t index,
                                   double gap, double jump,
                                   double mirror_jump = 0.) noexcept {
  const double width = cell_width(plan, axis, index);
  return jump * (width / (gap * (width + gap)))
       + mirror_jump * (gap / (width * (width + gap)));
}

inline const CartesianFaceMetric* cached_face_metric(
    const CartesianKernelPlan& plan, std::size_t axis,
    std::int32_t local_face) noexcept {
  const auto& metric=plan.metric(axis);
  const auto index=static_cast<std::int64_t>(metric.global_begin)+local_face;
  return index>=0 && static_cast<std::size_t>(index)<=metric.cells && metric.face_geometry
      ? metric.face_geometry+index : nullptr;
}

template <bool Uniform, class Scalar>
inline Scalar metric_interpolate_face(const CartesianKernelPlan& plan,
                                      std::size_t axis,
                                      std::int32_t local_face, Scalar left,
                                      Scalar right) noexcept {
  if constexpr (Uniform) {
    return 0.5 * (left + right);
  }
  if (plan.geometry_kind()!=GeometryKind::uniform)
    if (const auto* metric=cached_face_metric(plan,axis,local_face))
      // Difference form preserves a constant exactly and avoids subtracting
      // a spurious face perturbation from its upwind value in AFC.
      return left + (metric->left_distance * metric->inverse_distance) *
                        (right - left);
  const double face = metric_face<false>(plan, axis, local_face);
  const double left_centre =
      metric_centre<false>(plan, axis, local_face - 1);
  const double right_centre = metric_centre<false>(plan, axis, local_face);
  const double left_distance = face - left_centre;
  const double right_distance = right_centre - face;
  return left + (left_distance / (left_distance + right_distance)) *
                    (right - left);
}

template <bool Uniform>
inline double metric_interpolate_material_face(const CartesianKernelPlan& plan,
    std::size_t axis, Int3 face, double left, double right) noexcept {
  const auto normal=axis==0 ? face.x : axis==1 ? face.y : face.z;
  if (plan.face_material(axis,face)) return normal==0 ? left : right;
  return metric_interpolate_face<Uniform>(plan,axis,normal,left,right);
}

template <bool Uniform>
inline double metric_inverse_volume(const CartesianKernelPlan& plan,
                                    Int3 local) noexcept {
  return metric_inverse_width<Uniform>(plan, 0U, local.x) *
         metric_inverse_width<Uniform>(plan, 1U, local.y) *
         metric_inverse_width<Uniform>(plan, 2U, local.z);
}

template <bool Uniform>
inline double metric_face_area(const CartesianKernelPlan& plan,
                               std::size_t axis, Int3 face) noexcept {
  if (axis == 0U) {
    return metric_width<Uniform>(plan, 1U, face.y) *
           metric_width<Uniform>(plan, 2U, face.z);
  }
  if (axis == 1U) {
    return metric_width<Uniform>(plan, 0U, face.x) *
           metric_width<Uniform>(plan, 2U, face.z);
  }
  return metric_width<Uniform>(plan, 0U, face.x) *
         metric_width<Uniform>(plan, 1U, face.y);
}

}  // namespace hundun::detail
