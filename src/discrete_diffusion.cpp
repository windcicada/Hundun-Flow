// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_case_ids.hpp"
#include "execution.hpp"

#include "case.hpp"
#include "mesh.hpp"

#include "data_view_interval_detail.hpp"
#include "discrete_cartesian_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "discrete_shared_faces_detail.hpp"
#include "discrete_diffusion_faces_detail.hpp"
#include "ibm.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>
#include "flow_conservative_energy_detail.hpp"

namespace hundun {
namespace {

constexpr std::uint32_t kTransportKernel = 921U;
constexpr std::uint32_t kTransportNumerical = 922U;
constexpr std::uint32_t kTransportNondifferentiable = 923U;
constexpr std::int32_t kXBlock = 16;
constexpr std::uint64_t kConvectionJacobianSchema =
    UINT64_C(0x7630346672636f6e);
constexpr std::uint64_t kConvectionJacobianDerivativeSchema =
    UINT64_C(0x7630346672646572);
constexpr std::uint64_t kConvectionBoundaryFaceSchema =
    UINT64_C(0x7630346669786564);
constexpr std::uint64_t kFnvOffset = UINT64_C(1469598103934665603);
constexpr std::uint64_t kFnvPrime = UINT64_C(1099511628211);
constexpr std::uint16_t kCompiledBranchFixed = UINT16_C(0x4000);

std::uint64_t hash_mix(std::uint64_t hash, std::uint64_t value) noexcept {
  hash ^= value;
  hash *= kFnvPrime;
  return hash;
}

std::uint64_t nonzero_hash(std::uint64_t value) noexcept {
  return value == 0U ? 1U : value;
}

bool same_bits(double left, double right) noexcept {
  std::uint64_t left_bits = 0U;
  std::uint64_t right_bits = 0U;
  std::memcpy(&left_bits, &left, sizeof(left_bits));
  std::memcpy(&right_bits, &right, sizeof(right_bits));
  return left_bits == right_bits;
}

template <std::size_t Axis>
inline Int3 offset_axis(Int3 value, std::int32_t amount) noexcept {
  if constexpr (Axis == 0U) {
    value.x += amount;
  } else if constexpr (Axis == 1U) {
    value.y += amount;
  } else {
    value.z += amount;
  }
  return value;
}

template <std::size_t Axis>
inline std::int32_t axis_index(Int3 value) noexcept {
  if constexpr (Axis == 0U) {
    return value.x;
  } else if constexpr (Axis == 1U) {
    return value.y;
  } else {
    return value.z;
  }
}

template<class Scalar>
inline Scalar minmod(Scalar left, Scalar right) noexcept {
  if (left == 0.0 || right == 0.0 ||
      std::signbit(left) != std::signbit(right)) {
    return 0.0;
  }
  return std::copysign(std::min(std::abs(left), std::abs(right)), left);
}

// Keep ordinary binary64 arithmetic unchanged. A representable rate density
// must not be lost when a face integral underflows before division by the
// small cell volume. Reaccumulate only that exceptional product range.
inline double transport_product_sum_rate(const std::array<double,6U>& a,
    const std::array<double,6U>& b, double inverse_volume) noexcept {
  std::array<double,6U> product{};
  bool underflow=false;
  for(std::size_t i=0U;i<6U;++i) {
    product[i]=a[i]*b[i];
    underflow |= a[i]!=0.0 && b[i]!=0.0 &&
        std::abs(product[i])<std::numeric_limits<double>::min();
  }
  const double raw=product[0]-product[1]+product[2]-product[3]+product[4]-product[5];
  if(!underflow) return raw*inverse_volume;
  const long double precise=static_cast<long double>(a[0])*b[0]-
      static_cast<long double>(a[1])*b[1]+static_cast<long double>(a[2])*b[2]-
      static_cast<long double>(a[3])*b[3]+static_cast<long double>(a[4])*b[4]-
      static_cast<long double>(a[5])*b[5];
  return static_cast<double>(precise*inverse_volume);
}

enum class LimitedSlopeBranch : std::uint8_t {
  zero = 1U,
  centred = 2U,
  left_delta = 3U,
  right_delta = 4U,
  nondifferentiable = 5U
};

template<class Scalar>
struct LimitedSlopeEvaluationValue {
  Scalar value{};
  LimitedSlopeBranch branch{LimitedSlopeBranch::nondifferentiable};
};
using LimitedSlopeEvaluation=LimitedSlopeEvaluationValue<double>;

template<class Scalar>
bool branch_tie(Scalar left, Scalar right) noexcept {
  const Scalar scale = std::max(std::abs(left), std::abs(right));
  return left == right ||
         (scale > 0.0 &&
          std::abs(left - right) <=
              64.0 * std::numeric_limits<double>::epsilon() * scale);
}

template <bool Uniform, std::size_t Axis, class Scalar>
inline LimitedSlopeEvaluationValue<Scalar> evaluate_limited_slope_values(
    const CartesianKernelPlan& plan, std::int32_t normal, Scalar q_minus,
    Scalar q_centre, Scalar q_plus) noexcept {
  const double centre_coordinate =
      detail::metric_centre<Uniform>(plan, Axis, normal);
  const double left_distance =
      centre_coordinate -
      detail::metric_centre<Uniform>(plan, Axis, normal - 1);
  const double right_distance =
      detail::metric_centre<Uniform>(plan, Axis, normal + 1) -
      centre_coordinate;
  const Scalar delta_left = (q_centre - q_minus) / left_distance;
  const Scalar delta_right = (q_plus - q_centre) / right_distance;
  const Scalar centred =
      (right_distance * delta_left + left_distance * delta_right) /
      (left_distance + right_distance);
  // The MC endpoint bounds are distances to the actual donor-cell faces.
  // 2*centre-gradient is equivalent only on a uniform mesh; on a wide cell
  // beside a narrow one it can extrapolate past a nonnegative neighbour.
  const Scalar left_bound = Uniform ? 2.0 * delta_left :
      (q_centre - q_minus) /
          (centre_coordinate - detail::metric_face<Uniform>(plan, Axis, normal));
  const Scalar right_bound = Uniform ? 2.0 * delta_right :
      (q_plus - q_centre) /
          (detail::metric_face<Uniform>(plan, Axis, normal + 1) - centre_coordinate);
  const Scalar monotone = minmod(left_bound, right_bound);
  LimitedSlopeEvaluationValue<Scalar> result{
      plan.limiter() * minmod(centred, monotone),
      LimitedSlopeBranch::nondifferentiable};
  if (!std::isfinite(result.value) || !std::isfinite(delta_left) ||
      !std::isfinite(delta_right) || !std::isfinite(centred) ||
      !std::isfinite(monotone)) {
    return result;
  }
  if (plan.limiter() == 0.0) {
    result.branch = LimitedSlopeBranch::zero;
    return result;
  }
  if (delta_left == 0.0 || delta_right == 0.0) {
    return result;
  }
  if (std::signbit(delta_left) != std::signbit(delta_right)) {
    result.branch = LimitedSlopeBranch::zero;
    return result;
  }
  const Scalar centred_magnitude = std::abs(centred);
  const Scalar monotone_magnitude = std::abs(monotone);
  if (branch_tie(centred_magnitude, monotone_magnitude)) {
    return result;
  }
  if (centred_magnitude < monotone_magnitude) {
    result.branch = LimitedSlopeBranch::centred;
    return result;
  }
  const Scalar left_magnitude = std::abs(left_bound);
  const Scalar right_magnitude = std::abs(right_bound);
  if (branch_tie(left_magnitude, right_magnitude)) {
    return result;
  }
  result.branch = left_magnitude < right_magnitude
                      ? LimitedSlopeBranch::left_delta
                      : LimitedSlopeBranch::right_delta;
  return result;
}

template <bool Uniform, std::size_t Axis, class Scalar>
inline Scalar limited_slope_values(const CartesianKernelPlan& plan,
                                   std::int32_t normal, Scalar q_minus,
                                   Scalar q_centre, Scalar q_plus) noexcept {
  return evaluate_limited_slope_values<Uniform, Axis>(
             plan, normal, q_minus, q_centre, q_plus)
      .value;
}

// At the MC bound on the reconstructed face, slope*distance equals the
// neighbor difference. Evaluate the resulting interpolation directly: the
// subtract/add form destroys a trace neighbor when the donor is much larger.
// This is the same active limiter branch, including on stretched cells.
template<class Scalar>
inline Scalar limited_face_value(Scalar donor,Scalar neighbor,Scalar slope,
    LimitedSlopeBranch branch,LimitedSlopeBranch endpoint,double distance,
    double limiter) noexcept {
  return branch==endpoint ? (1.0-limiter)*donor+limiter*neighbor
                          : donor+slope*distance;
}

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme, class Field>
inline auto reconstructed_face(const CartesianKernelPlan& plan,
                                 Field field,
                                 std::uint8_t component_id, Int3 face,
                                 double mass_rate, bool* trace=nullptr) noexcept {
  using Scalar=std::decay_t<decltype(field.unchecked(face,component_id))>;
  const std::int32_t normal = axis_index<Axis>(face);
  const Int3 left = offset_axis<Axis>(face, -1);
  const Int3 right = face;
  const Scalar q_left = field.unchecked(left, component_id);
  const Scalar q_right = field.unchecked(right, component_id);
  if(trace!=nullptr &&
      ((q_left!=0.0 && std::abs(q_left)<std::numeric_limits<double>::min()) ||
       (q_right!=0.0 && std::abs(q_right)<std::numeric_limits<double>::min())))
    *trace=true;
  if constexpr (Scheme == ConvectionScheme::central2) {
    return detail::metric_interpolate_face<Uniform>(
        plan, Axis, normal, q_left, q_right);
  }

  const double face_coordinate =
      detail::metric_face<Uniform>(plan, Axis, normal);
  const auto reconstruct_left = [&]() noexcept {
    const auto slope = evaluate_limited_slope_values<Uniform, Axis>(
        plan, normal - 1,
        field.unchecked(offset_axis<Axis>(left, -1), component_id),
        q_left, q_right);
    return limited_face_value(q_left, q_right, slope.value, slope.branch,
        LimitedSlopeBranch::right_delta,
        face_coordinate - detail::metric_centre<Uniform>(plan, Axis, normal - 1),
        plan.limiter());
  };
  const auto reconstruct_right = [&]() noexcept {
    const auto slope = evaluate_limited_slope_values<Uniform, Axis>(
        plan, normal, q_left, q_right,
        field.unchecked(offset_axis<Axis>(right, 1), component_id));
    return limited_face_value(q_right, q_left, slope.value, slope.branch,
        LimitedSlopeBranch::left_delta,
        face_coordinate - detail::metric_centre<Uniform>(plan, Axis, normal),
        plan.limiter());
  };
  if constexpr (Scheme == ConvectionScheme::tvd2) {
    // The metric limiter guarantees this envelope in exact arithmetic.
    // Keep a trace component nonnegative when the endpoint subtraction
    // rounds by one ulp. This bounds the face reconstruction, never a state.
    // TVD uses one donor. Form only that donor's slope and face value.
    return std::clamp(mass_rate >= 0.0 ? reconstruct_left() : reconstruct_right(),
                      std::min(q_left, q_right), std::max(q_left, q_right));
  }
  return 0.5 * (reconstruct_left() + reconstruct_right());
}

// Widen only subnormal input stencils. The very same reconstruction/limiter
// templates then retain fractional input ulps until rate-density rounding.
// Cell fields, their binary64 storage and all normal-range arithmetic stay
// unchanged. Widening only the later phi*q product would already be too late.
struct ExtendedScalarView {
  ConstFieldView field;
  long double unchecked(Int3 c,std::uint8_t component) const noexcept {
    return field.unchecked(c,component);
  }
};

template<bool Uniform,ConvectionScheme Scheme>
double extended_convection_rate(const CartesianKernelPlan& plan,
    ConstFieldView field,std::uint8_t component,Int3 cell,
    const std::array<double,6U>& rate,double inverse_volume) noexcept {
  const ExtendedScalarView extended{field};
  const auto face=[&](auto axis,Int3 index,double mass) {
    return reconstructed_face<Uniform,decltype(axis)::value,Scheme>(plan,extended,component,index,mass);
  };
  const long double sum=static_cast<long double>(rate[0])*face(std::integral_constant<std::size_t,0U>{},{cell.x+1,cell.y,cell.z},rate[0])-
      static_cast<long double>(rate[1])*face(std::integral_constant<std::size_t,0U>{},cell,rate[1])+
      static_cast<long double>(rate[2])*face(std::integral_constant<std::size_t,1U>{},{cell.x,cell.y+1,cell.z},rate[2])-
      static_cast<long double>(rate[3])*face(std::integral_constant<std::size_t,1U>{},cell,rate[3])+
      static_cast<long double>(rate[4])*face(std::integral_constant<std::size_t,2U>{},{cell.x,cell.y,cell.z+1},rate[4])-
      static_cast<long double>(rate[5])*face(std::integral_constant<std::size_t,2U>{},cell,rate[5]);
  return static_cast<double>(sum*inverse_volume);
}

struct FaceBranchSelection {
  LimitedSlopeEvaluation left{};
  LimitedSlopeEvaluation right{};
  std::uint64_t code{};
  bool differentiable{};
};

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme, class Target>
inline FaceBranchSelection select_face_branches(
    const CartesianKernelPlan& plan, Target target,
    std::uint8_t component, Int3 face, double mass_rate) noexcept {
  if constexpr (Scheme == ConvectionScheme::central2) {
    return {{}, {}, UINT64_C(0x101), true};
  }
  const std::int32_t normal = axis_index<Axis>(face);
  const Int3 left = offset_axis<Axis>(face, -1);
  const Int3 right = face;
  const double q_left = target.unchecked(left, component);
  const double q_right = target.unchecked(right, component);
  const auto evaluate_left = [&]() noexcept {
    return evaluate_limited_slope_values<Uniform, Axis>(
          plan, normal - 1,
          target.unchecked(offset_axis<Axis>(left, -1), component), q_left,
          q_right);
  };
  const auto evaluate_right = [&]() noexcept {
    return evaluate_limited_slope_values<Uniform, Axis>(
          plan, normal, q_left, q_right,
          target.unchecked(offset_axis<Axis>(right, 1), component));
  };
  LimitedSlopeEvaluation left_slope{}, right_slope{};
  if constexpr (Scheme == ConvectionScheme::tvd2) {
    const bool left_donor = mass_rate >= 0.0;
    if (left_donor) left_slope = evaluate_left();
    else right_slope = evaluate_right();
    LimitedSlopeBranch selected =
        left_donor ? left_slope.branch : right_slope.branch;
    const double raw = left_donor
        ? limited_face_value(q_left,q_right,left_slope.value,left_slope.branch,
            LimitedSlopeBranch::right_delta,
            detail::metric_face<Uniform>(plan,Axis,normal)-detail::metric_centre<Uniform>(plan,Axis,normal-1),plan.limiter())
        : limited_face_value(q_right,q_left,right_slope.value,right_slope.branch,
            LimitedSlopeBranch::left_delta,
            detail::metric_face<Uniform>(plan,Axis,normal)-detail::metric_centre<Uniform>(plan,Axis,normal),plan.limiter());
    if (raw < std::min(q_left, q_right) || raw > std::max(q_left, q_right))
      selected = LimitedSlopeBranch::nondifferentiable;
    const std::uint64_t code =
        UINT64_C(0x300) |
        (left_donor ? UINT64_C(0x80) : UINT64_C(0x40)) |
        static_cast<std::uint8_t>(selected);
    return {left_slope, right_slope, code,
            selected != LimitedSlopeBranch::nondifferentiable};
  }
  left_slope = evaluate_left();
  right_slope = evaluate_right();
  const std::uint64_t code =
      UINT64_C(0x200) |
      static_cast<std::uint8_t>(left_slope.branch) |
      (static_cast<std::uint64_t>(
           static_cast<std::uint8_t>(right_slope.branch))
       << 4U);
  return {left_slope, right_slope, code,
          left_slope.branch != LimitedSlopeBranch::nondifferentiable &&
              right_slope.branch !=
                  LimitedSlopeBranch::nondifferentiable};
}

template <bool Uniform, std::size_t Axis>
inline double directional_limited_slope_values(
    const CartesianKernelPlan& plan, std::int32_t normal, double q_minus,
    double q_centre, double q_plus, LimitedSlopeBranch branch) noexcept {
  const double centre_coordinate =
      detail::metric_centre<Uniform>(plan, Axis, normal);
  const double left_distance =
      centre_coordinate -
      detail::metric_centre<Uniform>(plan, Axis, normal - 1);
  const double right_distance =
      detail::metric_centre<Uniform>(plan, Axis, normal + 1) -
      centre_coordinate;
  const double delta_left = (q_centre - q_minus) / left_distance;
  const double delta_right = (q_plus - q_centre) / right_distance;
  switch (branch) {
    case LimitedSlopeBranch::zero:
      return 0.0;
    case LimitedSlopeBranch::centred:
      return plan.limiter() *
             (right_distance * delta_left + left_distance * delta_right) /
             (left_distance + right_distance);
    case LimitedSlopeBranch::left_delta:
      return plan.limiter() * (Uniform ? 2.0 * delta_left :
          (q_centre - q_minus) /
              (centre_coordinate - detail::metric_face<Uniform>(plan, Axis, normal)));
    case LimitedSlopeBranch::right_delta:
      return plan.limiter() * (Uniform ? 2.0 * delta_right :
          (q_plus - q_centre) /
              (detail::metric_face<Uniform>(plan, Axis, normal + 1) - centre_coordinate));
    case LimitedSlopeBranch::nondifferentiable:
      break;
  }
  return std::numeric_limits<double>::quiet_NaN();
}

struct DirectionalFaceEvaluation {
  double value{};
  std::uint64_t branch_code{};
  bool differentiable{};
  bool generalized{};
};

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme, class Target, class Variation>
inline DirectionalFaceEvaluation reconstructed_face_direction(
    const CartesianKernelPlan& plan, Target target,
    std::uint8_t target_component, Variation variation,
    std::uint8_t variation_component, Int3 face,
    double mass_rate, ConvectionJacobianLinearizationPolicy policy) noexcept {
  const FaceBranchSelection selection = select_face_branches<
      Uniform, Axis, Scheme>(plan, target, target_component, face, mass_rate);
  const std::int32_t normal = axis_index<Axis>(face);
  const Int3 left = offset_axis<Axis>(face, -1);
  const Int3 right = face;
  const double v_left = variation.unchecked(left, variation_component);
  const double v_right = variation.unchecked(right, variation_component);
  if constexpr (Scheme == ConvectionScheme::central2) {
    return {detail::metric_interpolate_face<Uniform>(
                plan, Axis, normal, v_left, v_right),
            selection.code, true, false};
  }
  if (!selection.differentiable) {
    if (policy != ConvectionJacobianLinearizationPolicy::
                      semismooth_generalized_zero_slope) {
      return {std::numeric_limits<double>::quiet_NaN(), selection.code, false,
              false};
    }
    if constexpr (Scheme == ConvectionScheme::tvd2) {
      return {mass_rate >= 0.0 ? v_left : v_right, selection.code, true,
              true};
    }
    return {0.5 * (v_left + v_right), selection.code, true, true};
  }
  const double face_coordinate =
      detail::metric_face<Uniform>(plan, Axis, normal);
  const auto reconstruct_left = [&]() noexcept {
    const double slope = directional_limited_slope_values<Uniform, Axis>(
        plan, normal - 1,
        variation.unchecked(offset_axis<Axis>(left, -1), variation_component),
        v_left, v_right, selection.left.branch);
    return limited_face_value(v_left, v_right, slope, selection.left.branch,
        LimitedSlopeBranch::right_delta,
        face_coordinate - detail::metric_centre<Uniform>(plan, Axis, normal - 1),
        plan.limiter());
  };
  const auto reconstruct_right = [&]() noexcept {
    const double slope = directional_limited_slope_values<Uniform, Axis>(
        plan, normal, v_left, v_right,
        variation.unchecked(offset_axis<Axis>(right, 1), variation_component),
        selection.right.branch);
    return limited_face_value(v_right, v_left, slope, selection.right.branch,
        LimitedSlopeBranch::left_delta,
        face_coordinate - detail::metric_centre<Uniform>(plan, Axis, normal),
        plan.limiter());
  };
  if constexpr (Scheme == ConvectionScheme::tvd2) {
    return {mass_rate >= 0.0 ? reconstruct_left() : reconstruct_right(),
            selection.code, true, false};
  }
  return {0.5 * (reconstruct_left() + reconstruct_right()), selection.code,
          true, false};
}

template <std::size_t Axis>
inline double face_rate(ConstFaceFluxView flux, Int3 face) noexcept {
  if constexpr (Axis == 0U) {
    return flux.x.unchecked(face);
  } else if constexpr (Axis == 1U) {
    return flux.y.unchecked(face);
  } else {
    return flux.z.unchecked(face);
  }
}

Int3 expected_face_extents(Int3 cells, CartesianAxis axis) noexcept {
  if (axis == CartesianAxis::x) {
    ++cells.x;
  } else if (axis == CartesianAxis::y) {
    ++cells.y;
  } else {
    ++cells.z;
  }
  return cells;
}

bool same_shape(Int3 left, Int3 right) noexcept {
  return left.x == right.x && left.y == right.y && left.z == right.z;
}

template <class T>
bool valid_fixed_output(BasicFaceFieldView<T> view, CartesianAxis axis,
                         Int3 cells) noexcept {
  detail::FieldStorageInterval interval;
  return detail::face_storage_interval(view, interval) && view.axis == axis &&
         same_shape(view.extents, expected_face_extents(cells, axis)) &&
         view.storage_identity != 0U && view.revision_domain != 0U;
}

template <class T>
std::uint64_t mix_face_view(std::uint64_t hash,
                            BasicFaceFieldView<T> view) noexcept {
  hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(view.base));
  hash = hash_mix(hash, static_cast<std::uint64_t>(view.extents.x));
  hash = hash_mix(hash, static_cast<std::uint64_t>(view.extents.y));
  hash = hash_mix(hash, static_cast<std::uint64_t>(view.extents.z));
  hash = hash_mix(hash, view.stride_y);
  hash = hash_mix(hash, view.stride_z);
  hash = hash_mix(hash, static_cast<std::uint8_t>(view.axis));
  hash = hash_mix(hash, view.storage_identity);
  return hash_mix(hash, view.revision_domain);
}

std::uint64_t mix_field_view(std::uint64_t hash,
                             ConstFieldView view) noexcept {
  hash = hash_mix(hash, reinterpret_cast<std::uintptr_t>(view.base));
  hash = hash_mix(hash, view.field);
  hash = hash_mix(hash, view.revision);
  hash = hash_mix(hash, view.storage_identity);
  hash = hash_mix(hash, view.revision_domain);
  hash = hash_mix(hash, view.stride_y);
  hash = hash_mix(hash, view.stride_z);
  hash = hash_mix(hash, view.component_stride);
  return hash_mix(hash, view.replica);
}

bool fixed_face_less(const ConvectionBoundaryFace& left,
                     const ConvectionBoundaryFace& right) noexcept {
  const auto left_axis = static_cast<std::uint8_t>(left.axis);
  const auto right_axis = static_cast<std::uint8_t>(right.axis);
  if (left_axis != right_axis) return left_axis < right_axis;
  if (left.index.z != right.index.z) return left.index.z < right.index.z;
  if (left.index.y != right.index.y) return left.index.y < right.index.y;
  return left.index.x < right.index.x;
}

bool valid_fixed_face_schedule(
    Span<const ConvectionBoundaryFace> fixed_faces,
    PlanFingerprint authority, Int3 cells) noexcept {
  if ((fixed_faces.size == 0U) != (authority == 0U) ||
      (fixed_faces.size != 0U && fixed_faces.data == nullptr)) {
    return false;
  }
  for (std::size_t index = 0U; index < fixed_faces.size; ++index) {
    const ConvectionBoundaryFace& fixed = fixed_faces.data[index];
    const auto axis = static_cast<std::uint8_t>(fixed.axis);
    if (axis > static_cast<std::uint8_t>(CartesianAxis::z)) return false;
    const Int3 extents = expected_face_extents(cells, fixed.axis);
    if (fixed.index.x < 0 || fixed.index.y < 0 || fixed.index.z < 0 ||
        fixed.index.x >= extents.x || fixed.index.y >= extents.y ||
        fixed.index.z >= extents.z ||
        (index != 0U &&
         !fixed_face_less(fixed_faces.data[index - 1U], fixed))) {
      return false;
    }
  }
  return true;
}

template <std::size_t Axis>
bool consume_fixed_face(Span<const ConvectionBoundaryFace> fixed_faces,
                        std::size_t& next, Int3 face) noexcept {
  if (next >= fixed_faces.size) return false;
  const ConvectionBoundaryFace& fixed = fixed_faces.data[next];
  if (static_cast<std::uint8_t>(fixed.axis) != Axis ||
      fixed.index.x != face.x || fixed.index.y != face.y ||
      fixed.index.z != face.z) {
    return false;
  }
  ++next;
  return true;
}

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
bool preflight_fixed_axis(const CartesianKernelPlan& plan,
                           ConstFaceFluxView flux,
                           ConstFieldView transported,
                           std::uint8_t component,
                           FaceFieldView output) noexcept {
  for (std::int32_t z = 0; z < output.extents.z; ++z) {
    for (std::int32_t y = 0; y < output.extents.y; ++y) {
      for (std::int32_t x = 0; x < output.extents.x; ++x) {
        const Int3 face{x, y, z};
        const double rate = face_rate<Axis>(flux, face);
        const double value = reconstructed_face<Uniform, Axis, Scheme>(
            plan, transported, component, face, rate);
        if (!std::isfinite(rate) || !std::isfinite(value)) return false;
      }
    }
  }
  return true;
}

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
void commit_fixed_axis(const CartesianKernelPlan& plan,
                        ConstFaceFluxView flux,
                        ConstFieldView transported,
                        std::uint8_t component,
                        FaceFieldView output) noexcept {
  for (std::int32_t z = 0; z < output.extents.z; ++z) {
    for (std::int32_t y = 0; y < output.extents.y; ++y) {
      for (std::int32_t x = 0; x < output.extents.x; ++x) {
        const Int3 face{x, y, z};
        output.unchecked(face) = reconstructed_face<Uniform, Axis, Scheme>(
            plan, transported, component, face,
            face_rate<Axis>(flux, face));
      }
    }
  }
}

template <bool Uniform, ConvectionScheme Scheme>
bool preflight_fixed_faces(const CartesianKernelPlan& plan,
                            ConstFaceFluxView flux,
                            ConstFieldView transported,
                            std::uint8_t component,
                            ConvectionJacobianFaceOutput output) noexcept {
  return preflight_fixed_axis<Uniform, 0U, Scheme>(
             plan, flux, transported, component, output.x) &&
         preflight_fixed_axis<Uniform, 1U, Scheme>(
             plan, flux, transported, component, output.y) &&
         preflight_fixed_axis<Uniform, 2U, Scheme>(
             plan, flux, transported, component, output.z);
}

template <bool Uniform, ConvectionScheme Scheme>
void commit_fixed_faces(const CartesianKernelPlan& plan,
                         ConstFaceFluxView flux,
                         ConstFieldView transported,
                         std::uint8_t component,
                         ConvectionJacobianFaceOutput output) noexcept {
  commit_fixed_axis<Uniform, 0U, Scheme>(plan, flux, transported, component,
                                          output.x);
  commit_fixed_axis<Uniform, 1U, Scheme>(plan, flux, transported, component,
                                          output.y);
  commit_fixed_axis<Uniform, 2U, Scheme>(plan, flux, transported, component,
                                          output.z);
}

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
bool validate_resealed_fixed_axis(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView transported, std::uint8_t component,
    ConstFaceFieldView bound_state,
    Span<const ConvectionBoundaryFace> fixed_faces,
    std::size_t& next_fixed) noexcept {
  for (std::int32_t z = 0; z < bound_state.extents.z; ++z) {
    for (std::int32_t y = 0; y < bound_state.extents.y; ++y) {
      for (std::int32_t x = 0; x < bound_state.extents.x; ++x) {
        const Int3 face{x, y, z};
        const double rate = face_rate<Axis>(flux, face);
        const double value = bound_state.unchecked(face);
        if (!std::isfinite(rate) || !std::isfinite(value)) return false;
        if (consume_fixed_face<Axis>(fixed_faces, next_fixed, face)) continue;
        const double expected = reconstructed_face<Uniform, Axis, Scheme>(
            plan, transported, component, face, rate);
        if (!std::isfinite(expected) || !same_bits(value, expected))
          return false;
      }
    }
  }
  return true;
}

template <bool Uniform, ConvectionScheme Scheme>
bool validate_resealed_fixed_faces(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView transported, std::uint8_t component,
    const ConvectionJacobianFaceField& bound_state,
    Span<const ConvectionBoundaryFace> fixed_faces) noexcept {
  std::size_t next_fixed = 0U;
  const bool valid = validate_resealed_fixed_axis<Uniform, 0U, Scheme>(
                         plan, flux, transported, component, bound_state.x,
                         fixed_faces, next_fixed) &&
                     validate_resealed_fixed_axis<Uniform, 1U, Scheme>(
                         plan, flux, transported, component, bound_state.y,
                         fixed_faces, next_fixed) &&
                     validate_resealed_fixed_axis<Uniform, 2U, Scheme>(
                         plan, flux, transported, component, bound_state.z,
                         fixed_faces, next_fixed);
  return valid && next_fixed == fixed_faces.size;
}

template <ConvectionScheme Scheme>
bool dispatch_fixed_preflight(const CartesianKernelPlan& plan,
                               ConstFaceFluxView flux,
                               ConstFieldView transported,
                               std::uint8_t component,
                               ConvectionJacobianFaceOutput output) noexcept {
  return plan.geometry_kind() == GeometryKind::uniform
             ? preflight_fixed_faces<true, Scheme>(
                   plan, flux, transported, component, output)
             : preflight_fixed_faces<false, Scheme>(
                   plan, flux, transported, component, output);
}

template <ConvectionScheme Scheme>
void dispatch_fixed_commit(const CartesianKernelPlan& plan,
                            ConstFaceFluxView flux,
                            ConstFieldView transported,
                            std::uint8_t component,
                            ConvectionJacobianFaceOutput output) noexcept {
  if (plan.geometry_kind() == GeometryKind::uniform) {
    commit_fixed_faces<true, Scheme>(plan, flux, transported, component,
                                      output);
  } else {
    commit_fixed_faces<false, Scheme>(plan, flux, transported, component,
                                       output);
  }
}

std::uint64_t fixed_reconstruction_identity(
    ConvectionScheme scheme, ConvectionJacobianContext context) noexcept {
  std::uint64_t reconstruction = hash_mix(kFnvOffset, kConvectionJacobianSchema);
  reconstruction = hash_mix(reconstruction, context.collective_semantics);
  reconstruction = hash_mix(reconstruction, case_id::encode(scheme));
  return nonzero_hash(reconstruction);
}

std::uint64_t fixed_revision_identity(
    std::uint64_t reconstruction, ConvectionJacobianContext context,
    ConstFaceFluxView target_flux, ConstFieldView transported,
    std::uint8_t component) noexcept {
  std::uint64_t revision = hash_mix(kFnvOffset, reconstruction);
  revision = hash_mix(revision, context.closure);
  revision = hash_mix(revision, target_flux.revision);
  revision = hash_mix(revision, transported.field);
  revision = hash_mix(revision, transported.revision);
  revision = hash_mix(revision, component);
  return nonzero_hash(revision);
}

template <class OutputFace>
std::uint64_t fixed_local_binding_identity(
    std::uint64_t revision, std::uint64_t reconstruction,
    const CartesianKernelPlan& plan, ConstFaceFluxView target_flux,
    ConstFieldView transported,
    const std::array<OutputFace, 3U>& output_faces) noexcept {
  const ConstFaceFieldView flux_faces[]{target_flux.x, target_flux.y,
                                       target_flux.z};
  std::uint64_t local = hash_mix(kFnvOffset, revision);
  local = hash_mix(local, reconstruction);
  local = hash_mix(local, plan.fingerprint());
  local = mix_field_view(local, transported);
  for (ConstFaceFieldView face : flux_faces)
    local = mix_face_view(local, face);
  for (OutputFace face : output_faces) local = mix_face_view(local, face);
  return nonzero_hash(local);
}

std::uint64_t fixed_target_revision_identity(
    std::uint64_t ordinary_revision,
    Span<const ConvectionBoundaryFace> fixed_faces,
    PlanFingerprint fixed_face_authority) noexcept {
  if (fixed_faces.size == 0U) return ordinary_revision;
  std::uint64_t revision =
      hash_mix(kFnvOffset, kConvectionBoundaryFaceSchema);
  revision = hash_mix(revision, ordinary_revision);
  revision = hash_mix(revision, fixed_face_authority);
  revision = hash_mix(revision, fixed_faces.size);
  for (std::size_t index = 0U; index < fixed_faces.size; ++index) {
    const ConvectionBoundaryFace& fixed = fixed_faces.data[index];
    revision = hash_mix(revision, static_cast<std::uint8_t>(fixed.axis));
    revision = hash_mix(revision, static_cast<std::uint32_t>(fixed.index.x));
    revision = hash_mix(revision, static_cast<std::uint32_t>(fixed.index.y));
    revision = hash_mix(revision, static_cast<std::uint32_t>(fixed.index.z));
  }
  return nonzero_hash(revision);
}

std::uint64_t fixed_target_local_binding_identity(
    std::uint64_t ordinary_local, std::uint64_t fixed_revision,
    Span<const ConvectionBoundaryFace> fixed_faces,
    PlanFingerprint fixed_face_authority) noexcept {
  if (fixed_faces.size == 0U) return ordinary_local;
  std::uint64_t local = hash_mix(kFnvOffset, kConvectionBoundaryFaceSchema);
  local = hash_mix(local, ordinary_local);
  local = hash_mix(local, fixed_revision);
  local = hash_mix(local, fixed_face_authority);
  local = hash_mix(
      local, reinterpret_cast<std::uintptr_t>(fixed_faces.data));
  local = hash_mix(local, fixed_faces.size);
  return nonzero_hash(local);
}

template <class OutputFace>
void expected_fixed_identities(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView target_flux, ConstFieldView transported,
    std::uint8_t component, ConvectionJacobianContext context,
    const std::array<OutputFace, 3U>& output_faces,
    Span<const ConvectionBoundaryFace> fixed_faces,
    PlanFingerprint fixed_face_authority, std::uint64_t& reconstruction,
    std::uint64_t& revision, std::uint64_t& local) noexcept {
  reconstruction = fixed_reconstruction_identity(scheme, context);
  const std::uint64_t ordinary_revision = fixed_revision_identity(
      reconstruction, context, target_flux, transported, component);
  const std::uint64_t ordinary_local = fixed_local_binding_identity(
      ordinary_revision, reconstruction, plan, target_flux, transported,
      output_faces);
  revision = fixed_target_revision_identity(
      ordinary_revision, fixed_faces, fixed_face_authority);
  local = fixed_target_local_binding_identity(
      ordinary_local, revision, fixed_faces, fixed_face_authority);
}

bool valid_linearization_policy(
    ConvectionJacobianLinearizationPolicy policy) noexcept {
  return policy ==
             ConvectionJacobianLinearizationPolicy::classical_active_branch ||
         policy == ConvectionJacobianLinearizationPolicy::
                       semismooth_generalized_zero_slope;
}

std::uint64_t directional_reconstruction_identity(
    std::uint64_t fixed_reconstruction,
    ConvectionJacobianLinearizationPolicy policy) noexcept {
  std::uint64_t identity =
      hash_mix(kFnvOffset, kConvectionJacobianDerivativeSchema);
  identity = hash_mix(identity, fixed_reconstruction);
  identity = hash_mix(identity, static_cast<std::uint8_t>(policy));
  return nonzero_hash(identity);
}

enum class DirectionalPreflight : std::uint8_t {
  success,
  nonfinite,
  nondifferentiable,
  stale_numeric
};

struct DirectionalPreflightState {
  DirectionalPreflight result{DirectionalPreflight::success};
  std::uint64_t branch_hash{};
  std::uint64_t generalized_face_count{};
  std::size_t next_fixed_face{};
};

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
void preflight_direction_axis(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    ConstFieldView variation, std::uint8_t variation_component,
    ConvectionJacobianLinearizationPolicy policy, ConstFaceFieldView bound_state,
    Span<const ConvectionBoundaryFace> fixed_faces,
    FaceFieldView output, DirectionalPreflightState& state) noexcept {
  state.branch_hash = hash_mix(state.branch_hash, Axis);
  for (std::int32_t z = 0; z < output.extents.z; ++z) {
    for (std::int32_t y = 0; y < output.extents.y; ++y) {
      for (std::int32_t x = 0; x < output.extents.x; ++x) {
        const Int3 face{x, y, z};
        const double rate = face_rate<Axis>(flux, face);
        const bool fixed = consume_fixed_face<Axis>(
            fixed_faces, state.next_fixed_face, face);
        if (!std::isfinite(rate) || !std::isfinite(bound_state.unchecked(face))) {
          state.result = DirectionalPreflight::nonfinite;
          return;
        }
        if (fixed) {
          state.branch_hash = hash_mix(state.branch_hash,
                                       kCompiledBranchFixed);
          state.branch_hash = hash_mix(state.branch_hash, 0U);
          continue;
        }
        const double target_value = reconstructed_face<Uniform, Axis, Scheme>(
            plan, target, target_component, face, rate);
        const DirectionalFaceEvaluation directional =
            reconstructed_face_direction<Uniform, Axis, Scheme>(
                plan, target, target_component, variation,
                variation_component, face, rate, policy);
        if (!std::isfinite(target_value)) {
          state.result = DirectionalPreflight::nonfinite;
          return;
        }
        if (!same_bits(target_value, bound_state.unchecked(face))) {
          state.result = DirectionalPreflight::stale_numeric;
          return;
        }
        if (!directional.differentiable) {
          state.result = DirectionalPreflight::nondifferentiable;
          return;
        }
        if (!std::isfinite(directional.value)) {
          state.result = DirectionalPreflight::nonfinite;
          return;
        }
        state.branch_hash = hash_mix(state.branch_hash,
                                     directional.branch_code);
        state.branch_hash = hash_mix(state.branch_hash,
                                     directional.generalized ? 1U : 0U);
        if (directional.generalized) {
          if (state.generalized_face_count ==
              std::numeric_limits<std::uint64_t>::max()) {
            state.result = DirectionalPreflight::nonfinite;
            return;
          }
          ++state.generalized_face_count;
        }
      }
    }
  }
}

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
void commit_direction_axis(const CartesianKernelPlan& plan,
                           ConstFaceFluxView flux, ConstFieldView target,
                           std::uint8_t target_component,
                           ConstFieldView variation,
                           std::uint8_t variation_component,
                           ConvectionJacobianLinearizationPolicy policy,
                           Span<const ConvectionBoundaryFace> fixed_faces,
                           std::size_t& next_fixed,
                           FaceFieldView output) noexcept {
  for (std::int32_t z = 0; z < output.extents.z; ++z) {
    for (std::int32_t y = 0; y < output.extents.y; ++y) {
      for (std::int32_t x = 0; x < output.extents.x; ++x) {
        const Int3 face{x, y, z};
        if (consume_fixed_face<Axis>(fixed_faces, next_fixed, face)) {
          output.unchecked(face) = 0.0;
        } else {
          output.unchecked(face) =
              reconstructed_face_direction<Uniform, Axis, Scheme>(
                  plan, target, target_component, variation,
                  variation_component, face, face_rate<Axis>(flux, face),
                  policy)
                  .value;
        }
      }
    }
  }
}

template <bool Uniform, ConvectionScheme Scheme>
void preflight_direction_faces(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    ConstFieldView variation, std::uint8_t variation_component,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state,
    ConvectionJacobianFaceOutput output,
    DirectionalPreflightState& state) noexcept {
  preflight_direction_axis<Uniform, 0U, Scheme>(
      plan, flux, target, target_component, variation, variation_component,
      policy, bound_state.x, bound_state.fixed_faces, output.x, state);
  if (state.result == DirectionalPreflight::success)
    preflight_direction_axis<Uniform, 1U, Scheme>(
        plan, flux, target, target_component, variation, variation_component,
        policy, bound_state.y, bound_state.fixed_faces, output.y, state);
  if (state.result == DirectionalPreflight::success)
    preflight_direction_axis<Uniform, 2U, Scheme>(
        plan, flux, target, target_component, variation, variation_component,
        policy, bound_state.z, bound_state.fixed_faces, output.z, state);
}

template <bool Uniform, ConvectionScheme Scheme>
void commit_direction_faces(const CartesianKernelPlan& plan,
                            ConstFaceFluxView flux, ConstFieldView target,
                            std::uint8_t target_component,
                            ConstFieldView variation,
                            std::uint8_t variation_component,
                            ConvectionJacobianLinearizationPolicy policy,
                            Span<const ConvectionBoundaryFace> fixed_faces,
                            ConvectionJacobianFaceOutput output) noexcept {
  std::size_t next_fixed = 0U;
  commit_direction_axis<Uniform, 0U, Scheme>(
      plan, flux, target, target_component, variation, variation_component,
      policy, fixed_faces, next_fixed, output.x);
  commit_direction_axis<Uniform, 1U, Scheme>(
      plan, flux, target, target_component, variation, variation_component,
      policy, fixed_faces, next_fixed, output.y);
  commit_direction_axis<Uniform, 2U, Scheme>(
      plan, flux, target, target_component, variation, variation_component,
      policy, fixed_faces, next_fixed, output.z);
}

template <ConvectionScheme Scheme>
void dispatch_direction_preflight(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    ConstFieldView variation, std::uint8_t variation_component,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state, ConvectionJacobianFaceOutput output,
    DirectionalPreflightState& state) noexcept {
  if (plan.geometry_kind() == GeometryKind::uniform) {
    preflight_direction_faces<true, Scheme>(
        plan, flux, target, target_component, variation, variation_component,
        policy, bound_state, output, state);
  } else {
    preflight_direction_faces<false, Scheme>(
        plan, flux, target, target_component, variation, variation_component,
        policy, bound_state, output, state);
  }
}

template <ConvectionScheme Scheme>
void dispatch_direction_commit(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    ConstFieldView variation, std::uint8_t variation_component,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state,
    ConvectionJacobianFaceOutput output) noexcept {
  if (plan.geometry_kind() == GeometryKind::uniform) {
    commit_direction_faces<true, Scheme>(
        plan, flux, target, target_component, variation, variation_component,
        policy, bound_state.fixed_faces, output);
  } else {
    commit_direction_faces<false, Scheme>(
        plan, flux, target, target_component, variation, variation_component,
        policy, bound_state.fixed_faces, output);
  }
}

constexpr std::uint16_t kCompiledBranchGeneralized = UINT16_C(0x8000);

std::size_t face_value_count(Int3 extents) noexcept {
  return static_cast<std::size_t>(extents.x) *
         static_cast<std::size_t>(extents.y) *
         static_cast<std::size_t>(extents.z);
}

std::size_t compiled_branch_count(Int3 cells) noexcept {
  return face_value_count(expected_face_extents(cells, CartesianAxis::x)) +
         face_value_count(expected_face_extents(cells, CartesianAxis::y)) +
         face_value_count(expected_face_extents(cells, CartesianAxis::z));
}

template <std::size_t Axis>
std::size_t compiled_branch_offset(Int3 cells, Int3 face) noexcept {
  const CartesianAxis axis = static_cast<CartesianAxis>(Axis);
  const Int3 extents = expected_face_extents(cells, axis);
  std::size_t base = 0U;
  if constexpr (Axis >= 1U)
    base += face_value_count(
        expected_face_extents(cells, CartesianAxis::x));
  if constexpr (Axis >= 2U)
    base += face_value_count(
        expected_face_extents(cells, CartesianAxis::y));
  return base + static_cast<std::size_t>(face.x) +
         static_cast<std::size_t>(extents.x) *
             (static_cast<std::size_t>(face.y) +
              static_cast<std::size_t>(extents.y) *
                  static_cast<std::size_t>(face.z));
}

template <bool Uniform, std::size_t Axis, bool Commit, ConvectionScheme Scheme>
void compile_limited_branch_axis(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianLinearizationPolicy policy, ConstFaceFieldView bound_state,
    Span<const ConvectionBoundaryFace> fixed_faces,
    std::uint16_t* output_values,
    DirectionalPreflightState& state) noexcept {
  state.branch_hash = hash_mix(state.branch_hash, Axis);
  for (std::int32_t z = 0; z < bound_state.extents.z; ++z) {
    for (std::int32_t y = 0; y < bound_state.extents.y; ++y) {
      for (std::int32_t x = 0; x < bound_state.extents.x; ++x) {
        const Int3 face{x, y, z};
        const double rate = face_rate<Axis>(flux, face);
        const bool fixed = consume_fixed_face<Axis>(
            fixed_faces, state.next_fixed_face, face);
        if (!std::isfinite(rate) || !std::isfinite(bound_state.unchecked(face))) {
          state.result = DirectionalPreflight::nonfinite;
          return;
        }
        if (fixed) {
          state.branch_hash = hash_mix(state.branch_hash,
                                       kCompiledBranchFixed);
          state.branch_hash = hash_mix(state.branch_hash, 0U);
          if constexpr (Commit) {
            output_values[compiled_branch_offset<Axis>(plan.cells(), face)] =
                kCompiledBranchFixed;
          }
          continue;
        }
        const double target_value =
            reconstructed_face<Uniform, Axis, Scheme>(
                plan, target, target_component, face, rate);
        const FaceBranchSelection selection =
            select_face_branches<Uniform, Axis, Scheme>(
                plan, target, target_component, face, rate);
        const bool generalized = !selection.differentiable;
        if (!std::isfinite(target_value)) {
          state.result = DirectionalPreflight::nonfinite;
          return;
        }
        if (!same_bits(target_value, bound_state.unchecked(face))) {
          state.result = DirectionalPreflight::stale_numeric;
          return;
        }
        if (generalized &&
            policy != ConvectionJacobianLinearizationPolicy::
                          semismooth_generalized_zero_slope) {
          state.result = DirectionalPreflight::nondifferentiable;
          return;
        }
        if (selection.code >
            static_cast<std::uint64_t>(
                std::numeric_limits<std::uint16_t>::max() &
                ~kCompiledBranchGeneralized)) {
          state.result = DirectionalPreflight::nonfinite;
          return;
        }
        state.branch_hash = hash_mix(state.branch_hash, selection.code);
        state.branch_hash = hash_mix(state.branch_hash, generalized ? 1U : 0U);
        if (generalized) {
          if (state.generalized_face_count ==
              std::numeric_limits<std::uint64_t>::max()) {
            state.result = DirectionalPreflight::nonfinite;
            return;
          }
          ++state.generalized_face_count;
        }
        if constexpr (Commit) {
          output_values[compiled_branch_offset<Axis>(plan.cells(), face)] =
              static_cast<std::uint16_t>(selection.code) |
              (generalized ? kCompiledBranchGeneralized : UINT16_C(0));
        }
      }
    }
  }
}

template <bool Uniform, bool Commit, ConvectionScheme Scheme>
void compile_limited_branch_faces_for_scheme(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state,
    std::uint16_t* output_values,
    DirectionalPreflightState& state) noexcept {
  compile_limited_branch_axis<Uniform, 0U, Commit, Scheme>(
      plan, flux, target, target_component, policy, bound_state.x,
      bound_state.fixed_faces, output_values, state);
  if (state.result == DirectionalPreflight::success)
    compile_limited_branch_axis<Uniform, 1U, Commit, Scheme>(
        plan, flux, target, target_component, policy, bound_state.y,
        bound_state.fixed_faces, output_values, state);
  if (state.result == DirectionalPreflight::success)
    compile_limited_branch_axis<Uniform, 2U, Commit, Scheme>(
        plan, flux, target, target_component, policy, bound_state.z,
        bound_state.fixed_faces, output_values, state);
}

template <bool Uniform, bool Commit>
void compile_limited_branch_faces(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView flux, ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state, std::uint16_t* output_values,
    DirectionalPreflightState& state) noexcept {
  if (scheme == ConvectionScheme::tvd2)
    compile_limited_branch_faces_for_scheme<Uniform, Commit,
                                            ConvectionScheme::tvd2>(
        plan, flux, target, target_component, policy, bound_state, output_values, state);
  else
    compile_limited_branch_faces_for_scheme<Uniform, Commit,
                                            ConvectionScheme::limited_central2>(
        plan, flux, target, target_component, policy, bound_state, output_values, state);
}

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
bool apply_limited_branch_axis(
    const CartesianKernelPlan& plan,
    const ConvectionJacobianBranchPlan& branches, ConstFieldView variation,
    std::uint8_t variation_component, FaceFieldView output) noexcept {
  for (std::int32_t z = 0; z < output.extents.z; ++z) {
    for (std::int32_t y = 0; y < output.extents.y; ++y) {
      for (std::int32_t x = 0; x < output.extents.x; ++x) {
        const Int3 face{x, y, z};
        const std::uint16_t encoded =
            branches.values.data[compiled_branch_offset<Axis>(plan.cells(),
                                                               face)];
        if (encoded == kCompiledBranchFixed) {
          output.unchecked(face) = 0.0;
          continue;
        }
        const std::uint16_t branch_code =
            encoded & static_cast<std::uint16_t>(~kCompiledBranchGeneralized);
        const bool generalized =
            (encoded & kCompiledBranchGeneralized) != 0U;
        if constexpr (Scheme == ConvectionScheme::tvd2) {
          const auto slope_branch = static_cast<LimitedSlopeBranch>(
              branch_code & UINT16_C(0x0f));
          const auto donor_code = branch_code & UINT16_C(0x00f0);
          if ((branch_code & UINT16_C(0xff00)) != UINT16_C(0x0300) ||
              (donor_code != UINT16_C(0x0080) &&
               donor_code != UINT16_C(0x0040)) ||
              slope_branch < LimitedSlopeBranch::zero ||
              slope_branch > LimitedSlopeBranch::nondifferentiable ||
              generalized !=
                  (slope_branch == LimitedSlopeBranch::nondifferentiable))
            return false;
          const bool left_donor = donor_code == UINT16_C(0x0080);
          const Int3 donor = left_donor ? offset_axis<Axis>(face, -1) : face;
          double value = variation.unchecked(donor, variation_component);
          if (generalized) {
            if (branches.policy != ConvectionJacobianLinearizationPolicy::
                                       semismooth_generalized_zero_slope)
              return false;
          } else {
            const std::int32_t normal = axis_index<Axis>(donor);
            const double slope = directional_limited_slope_values<Uniform, Axis>(
                plan, normal,
                variation.unchecked(offset_axis<Axis>(donor, -1), variation_component),
                value,
                variation.unchecked(offset_axis<Axis>(donor, 1), variation_component),
                slope_branch);
            const Int3 neighbor=left_donor ? face : offset_axis<Axis>(face,-1);
            value=limited_face_value(value,variation.unchecked(neighbor,variation_component),
                slope,slope_branch,left_donor ? LimitedSlopeBranch::right_delta : LimitedSlopeBranch::left_delta,
                detail::metric_face<Uniform>(plan,Axis,axis_index<Axis>(face))-
                detail::metric_centre<Uniform>(plan,Axis,normal),plan.limiter());
          }
          if (!std::isfinite(value)) return false;
          output.unchecked(face) = value;
          continue;
        }
        const LimitedSlopeBranch left_branch =
            static_cast<LimitedSlopeBranch>(branch_code & UINT16_C(0x0f));
        const LimitedSlopeBranch right_branch = static_cast<LimitedSlopeBranch>(
            (branch_code >> 4U) & UINT16_C(0x0f));
        if ((branch_code & UINT16_C(0xff00)) != UINT16_C(0x0200) ||
            static_cast<std::uint8_t>(left_branch) <
                static_cast<std::uint8_t>(LimitedSlopeBranch::zero) ||
            static_cast<std::uint8_t>(left_branch) >
                static_cast<std::uint8_t>(
                    LimitedSlopeBranch::nondifferentiable) ||
            static_cast<std::uint8_t>(right_branch) <
                static_cast<std::uint8_t>(LimitedSlopeBranch::zero) ||
            static_cast<std::uint8_t>(right_branch) >
                static_cast<std::uint8_t>(
                    LimitedSlopeBranch::nondifferentiable)) {
          return false;
        }
        const Int3 left = offset_axis<Axis>(face, -1);
        const Int3 right = face;
        const double v_left = variation.unchecked(left, variation_component);
        const double v_right = variation.unchecked(right, variation_component);
        double value = 0.0;
        if (generalized) {
          if (branches.policy != ConvectionJacobianLinearizationPolicy::
                                     semismooth_generalized_zero_slope ||
              left_branch != LimitedSlopeBranch::nondifferentiable &&
                  right_branch != LimitedSlopeBranch::nondifferentiable) {
            return false;
          }
          value = 0.5 * (v_left + v_right);
        } else {
          if (left_branch == LimitedSlopeBranch::nondifferentiable ||
              right_branch == LimitedSlopeBranch::nondifferentiable) {
            return false;
          }
          const std::int32_t normal = axis_index<Axis>(face);
          const double face_coordinate =
              detail::metric_face<Uniform>(plan, Axis, normal);
          const double left_slope =
              directional_limited_slope_values<Uniform, Axis>(
                  plan, normal - 1,
                  variation.unchecked(offset_axis<Axis>(left, -1),
                                      variation_component),
                  v_left, v_right, left_branch);
          const double right_slope =
              directional_limited_slope_values<Uniform, Axis>(
                  plan, normal, v_left, v_right,
                  variation.unchecked(offset_axis<Axis>(right, 1),
                                      variation_component),
                  right_branch);
          const double left_reconstructed=limited_face_value(v_left,v_right,left_slope,
              left_branch,LimitedSlopeBranch::right_delta,
              face_coordinate-detail::metric_centre<Uniform>(plan,Axis,normal-1),plan.limiter());
          const double right_reconstructed=limited_face_value(v_right,v_left,right_slope,
              right_branch,LimitedSlopeBranch::left_delta,
              face_coordinate-detail::metric_centre<Uniform>(plan,Axis,normal),plan.limiter());
          value = 0.5 * (left_reconstructed + right_reconstructed);
        }
        if (!std::isfinite(value)) return false;
        output.unchecked(face) = value;
      }
    }
  }
  return true;
}

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
bool verify_limited_branch_axis(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianBranchPlan& branches,
    ConstFaceFieldView bound_state,
    Span<const ConvectionBoundaryFace> fixed_faces,
    std::size_t& next_fixed) noexcept {
  for (std::int32_t z = 0; z < bound_state.extents.z; ++z) {
    for (std::int32_t y = 0; y < bound_state.extents.y; ++y) {
      for (std::int32_t x = 0; x < bound_state.extents.x; ++x) {
        const Int3 face{x, y, z};
        const bool fixed = consume_fixed_face<Axis>(
            fixed_faces, next_fixed, face);
        const std::uint16_t encoded =
            branches.values.data[compiled_branch_offset<Axis>(plan.cells(),
                                                               face)];
        if (fixed) {
          if (encoded != kCompiledBranchFixed) return false;
          continue;
        }
        if (encoded == kCompiledBranchFixed) return false;
        const double rate = face_rate<Axis>(flux, face);
        const FaceBranchSelection selection =
            select_face_branches<Uniform, Axis, Scheme>(
                plan, target, target_component, face, rate);
        const bool generalized = !selection.differentiable;
        if (generalized &&
            policy != ConvectionJacobianLinearizationPolicy::
                          semismooth_generalized_zero_slope) {
          return false;
        }
        const std::uint16_t expected =
            static_cast<std::uint16_t>(selection.code) |
            (generalized ? kCompiledBranchGeneralized : UINT16_C(0));
        if (encoded != expected) {
          return false;
        }
      }
    }
  }
  return true;
}

template <bool Uniform, ConvectionScheme Scheme>
bool verify_limited_branch_faces(
    const CartesianKernelPlan& plan, ConstFaceFluxView flux,
    ConstFieldView target, std::uint8_t target_component,
    const ConvectionJacobianFaceField& bound_state,
    const ConvectionJacobianBranchPlan& branches) noexcept {
  std::size_t next_fixed = 0U;
  return verify_limited_branch_axis<Uniform, 0U, Scheme>(
             plan, flux, target, target_component, branches.policy, branches,
             bound_state.x, bound_state.fixed_faces, next_fixed) &&
         verify_limited_branch_axis<Uniform, 1U, Scheme>(
             plan, flux, target, target_component, branches.policy, branches,
             bound_state.y, bound_state.fixed_faces, next_fixed) &&
         verify_limited_branch_axis<Uniform, 2U, Scheme>(
             plan, flux, target, target_component, branches.policy, branches,
             bound_state.z, bound_state.fixed_faces, next_fixed) &&
         next_fixed == bound_state.fixed_faces.size;
}

template <bool Uniform, ConvectionScheme Scheme>
bool apply_limited_branch_faces(
    const CartesianKernelPlan& plan,
    const ConvectionJacobianBranchPlan& branches, ConstFieldView variation,
    std::uint8_t variation_component, ConvectionJacobianFaceOutput output) noexcept {
  return apply_limited_branch_axis<Uniform, 0U, Scheme>(
             plan, branches, variation, variation_component, output.x) &&
         apply_limited_branch_axis<Uniform, 1U, Scheme>(
             plan, branches, variation, variation_component, output.y) &&
         apply_limited_branch_axis<Uniform, 2U, Scheme>(
             plan, branches, variation, variation_component, output.z);
}

template <bool Uniform, std::size_t Axis>
inline double diffusion_transmissibility(const CartesianKernelPlan& plan,
                                         ConstFieldView diffusivity,
                                         Int3 face) noexcept {
  const std::int32_t normal = axis_index<Axis>(face);
  const Int3 left = offset_axis<Axis>(face, -1);
  const double gamma_left = diffusivity.unchecked(left, 0U);
  const double gamma_right = diffusivity.unchecked(face, 0U);
  const double face_coordinate =
      detail::metric_face<Uniform>(plan, Axis, normal);
  const double distance_left =
      face_coordinate -
      detail::metric_centre<Uniform>(plan, Axis, normal - 1);
  const double distance_right =
      detail::metric_centre<Uniform>(plan, Axis, normal) - face_coordinate;
  if (!std::isfinite(gamma_left) || !std::isfinite(gamma_right) ||
      gamma_left <= 0.0 || gamma_right <= 0.0 || distance_left <= 0.0 ||
      distance_right <= 0.0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return detail::metric_face_area<Uniform>(plan, Axis, face) /
         (plan.physical_inlet_material(Axis,normal)
              ? (distance_left+distance_right)/(normal==0 ? gamma_left : gamma_right)
              : distance_left / gamma_left + distance_right / gamma_right);
}

bool valid_transport_invocation(const CartesianKernelPlan& plan,
                                const KernelInvocation& invocation,
                                std::uint8_t required_ghost_width,
                                bool face_flux_required) noexcept {
  return plan.fingerprint() != 0U && invocation.reads.data != nullptr &&
         invocation.reads.size == 1U && invocation.writes.data != nullptr &&
         invocation.writes.size == 1U &&
         detail::valid_kernel_box(invocation.box, plan.cells()) &&
         detail::valid_cell_view(invocation.reads.data[0U], plan.cells(),
                                 invocation.read_component_begin,
                                 invocation.component_count,
                                 required_ghost_width) &&
         detail::valid_cell_view(invocation.writes.data[0U], plan.cells(),
                                 invocation.write_component_begin,
                                 invocation.component_count) &&
         (!face_flux_required ||
          invocation.required_face_flux_revision != 0U);
}

template <bool Uniform, ConvectionScheme Scheme>
Status convection_kernel(const CartesianKernelPlan& plan,
                         ConstFaceFluxView flux,
                         const KernelInvocation& invocation,
                         ConstFieldView transported,
                         FieldView output) noexcept {
  const std::uint64_t components = invocation.component_count;
  const std::uint64_t scalar_reads =
      Scheme == ConvectionScheme::central2 ? 12U : 24U;
  KernelCounters prepared{};
  if (invocation.counters != nullptr) {
    prepared = *invocation.counters;
    const Status counted = detail::add_kernel_counters(
        &prepared, invocation.box, 6U,
        6U + scalar_reads * components, components);
    if (!counted) {
      return counted;
    }
  }
  const Int3 end{invocation.box.begin.x + invocation.box.cells.x,
                 invocation.box.begin.y + invocation.box.cells.y,
                 invocation.box.begin.z + invocation.box.cells.z};
  for (std::int32_t z = invocation.box.begin.z; z < end.z; ++z) {
    for (std::int32_t y = invocation.box.begin.y; y < end.y; ++y) {
      alignas(64) std::array<double, kXBlock> mxm;
      alignas(64) std::array<double, kXBlock> mxp;
      alignas(64) std::array<double, kXBlock> mym;
      alignas(64) std::array<double, kXBlock> myp;
      alignas(64) std::array<double, kXBlock> mzm;
      alignas(64) std::array<double, kXBlock> mzp;
      alignas(64) std::array<double, kXBlock> inverse_volume;
      for (std::int32_t x_begin = invocation.box.begin.x; x_begin < end.x;) {
        const std::int32_t lanes =
            std::min(kXBlock, static_cast<std::int32_t>(end.x - x_begin));
        for (std::int32_t lane = 0; lane < lanes; ++lane) {
          const std::int32_t x = x_begin + lane;
          const Int3 cell{x, y, z};
          mxm[static_cast<std::size_t>(lane)] = face_rate<0U>(flux, cell);
          mxp[static_cast<std::size_t>(lane)] =
              face_rate<0U>(flux, {x + 1, y, z});
          mym[static_cast<std::size_t>(lane)] = face_rate<1U>(flux, cell);
          myp[static_cast<std::size_t>(lane)] =
              face_rate<1U>(flux, {x, y + 1, z});
          mzm[static_cast<std::size_t>(lane)] = face_rate<2U>(flux, cell);
          mzp[static_cast<std::size_t>(lane)] =
              face_rate<2U>(flux, {x, y, z + 1});
          inverse_volume[static_cast<std::size_t>(lane)] =
              detail::metric_inverse_volume<Uniform>(plan, cell);
        }
        for (std::uint8_t component_id = 0U;
             component_id < invocation.component_count; ++component_id) {
          const std::uint8_t read_component = static_cast<std::uint8_t>(
              invocation.read_component_begin + component_id);
          const std::uint8_t write_component = static_cast<std::uint8_t>(
              invocation.write_component_begin + component_id);
          for (std::int32_t lane = 0; lane < lanes; ++lane) {
            const std::size_t selected = static_cast<std::size_t>(lane);
            const std::int32_t x = x_begin + lane;
            const Int3 cell{x, y, z};
            const Int3 xp{x + 1, y, z};
            const Int3 yp{x, y + 1, z};
            const Int3 zp{x, y, z + 1};
            bool trace=false;
            const std::array<double,6U> face_value{
                reconstructed_face<Uniform, 0U, Scheme>(
                                    plan, transported, read_component, xp,
                                    mxp[selected],&trace),
                reconstructed_face<Uniform, 0U, Scheme>(
                                    plan, transported, read_component, cell,
                                    mxm[selected],&trace),
                reconstructed_face<Uniform, 1U, Scheme>(
                                    plan, transported, read_component, yp,
                                    myp[selected],&trace),
                reconstructed_face<Uniform, 1U, Scheme>(
                                    plan, transported, read_component, cell,
                                    mym[selected],&trace),
                reconstructed_face<Uniform, 2U, Scheme>(
                                    plan, transported, read_component, zp,
                                    mzp[selected],&trace),
                reconstructed_face<Uniform, 2U, Scheme>(
                                    plan, transported, read_component, cell,
                                    mzm[selected],&trace)};
            const std::array<double,6U> rate{mxp[selected],mxm[selected],myp[selected],mym[selected],mzp[selected],mzm[selected]};
            const double value=trace
                ? extended_convection_rate<Uniform,Scheme>(plan,transported,read_component,cell,rate,inverse_volume[selected])
                : transport_product_sum_rate(rate,face_value,inverse_volume[selected]);
            if (!std::isfinite(value)) {
              return {StatusCode::numerical_failure, kTransportNumerical};
            }
            output.unchecked(cell, write_component) = value;
          }
        }
        x_begin += lanes;
      }
    }
  }
  if (invocation.counters != nullptr) {
    *invocation.counters = prepared;
  }
  return {};
}

template <bool Uniform>
Status diffusion_kernel(const CartesianKernelPlan& plan,
                        ConstFieldView diffusivity,
                        const KernelInvocation& invocation,
                        ConstFieldView transported,
                        FieldView output) noexcept {
  const std::uint64_t components = invocation.component_count;
  KernelCounters prepared{};
  if (invocation.counters != nullptr) {
    prepared = *invocation.counters;
    const Status counted = detail::add_kernel_counters(
        &prepared, invocation.box, 6U, 12U + 12U * components, components);
    if (!counted) {
      return counted;
    }
  }
  const Int3 end{invocation.box.begin.x + invocation.box.cells.x,
                 invocation.box.begin.y + invocation.box.cells.y,
                 invocation.box.begin.z + invocation.box.cells.z};
  for (std::int32_t z = invocation.box.begin.z; z < end.z; ++z) {
    for (std::int32_t y = invocation.box.begin.y; y < end.y; ++y) {
      alignas(64) std::array<double, kXBlock> txm;
      alignas(64) std::array<double, kXBlock> txp;
      alignas(64) std::array<double, kXBlock> tym;
      alignas(64) std::array<double, kXBlock> typ;
      alignas(64) std::array<double, kXBlock> tzm;
      alignas(64) std::array<double, kXBlock> tzp;
      alignas(64) std::array<double, kXBlock> inverse_volume;
      for (std::int32_t x_begin = invocation.box.begin.x; x_begin < end.x;) {
        const std::int32_t lanes =
            std::min(kXBlock, static_cast<std::int32_t>(end.x - x_begin));
        for (std::int32_t lane = 0; lane < lanes; ++lane) {
          const std::size_t selected = static_cast<std::size_t>(lane);
          const std::int32_t x = x_begin + lane;
          const Int3 cell{x, y, z};
          txm[selected] = diffusion_transmissibility<Uniform, 0U>(
              plan, diffusivity, cell);
          txp[selected] = diffusion_transmissibility<Uniform, 0U>(
              plan, diffusivity, {x + 1, y, z});
          tym[selected] = diffusion_transmissibility<Uniform, 1U>(
              plan, diffusivity, cell);
          typ[selected] = diffusion_transmissibility<Uniform, 1U>(
              plan, diffusivity, {x, y + 1, z});
          tzm[selected] = diffusion_transmissibility<Uniform, 2U>(
              plan, diffusivity, cell);
          tzp[selected] = diffusion_transmissibility<Uniform, 2U>(
              plan, diffusivity, {x, y, z + 1});
          inverse_volume[selected] =
              detail::metric_inverse_volume<Uniform>(plan, cell);
          if (!std::isfinite(txm[selected]) ||
              !std::isfinite(txp[selected]) ||
              !std::isfinite(tym[selected]) ||
              !std::isfinite(typ[selected]) ||
              !std::isfinite(tzm[selected]) ||
              !std::isfinite(tzp[selected])) {
            return {StatusCode::numerical_failure, kTransportNumerical};
          }
        }
        for (std::uint8_t component_id = 0U;
             component_id < invocation.component_count; ++component_id) {
          const std::uint8_t read_component = static_cast<std::uint8_t>(
              invocation.read_component_begin + component_id);
          const std::uint8_t write_component = static_cast<std::uint8_t>(
              invocation.write_component_begin + component_id);
          for (std::int32_t lane = 0; lane < lanes; ++lane) {
            const std::size_t selected = static_cast<std::size_t>(lane);
            const std::int32_t x = x_begin + lane;
            const Int3 cell{x, y, z};
            const double q = transported.unchecked(cell, read_component);
            const std::array<double,6U> jump{
                    (transported.unchecked({x + 1, y, z}, read_component) -
                     q),
                    (q - transported.unchecked({x - 1, y, z},
                                               read_component)),
                    (transported.unchecked({x, y + 1, z}, read_component) -
                     q),
                    (q - transported.unchecked({x, y - 1, z},
                                               read_component)),
                    (transported.unchecked({x, y, z + 1}, read_component) -
                     q),
                    (q - transported.unchecked({x, y, z - 1},
                                               read_component))};
            const double value=transport_product_sum_rate(
                {txp[selected],txm[selected],typ[selected],tym[selected],tzp[selected],tzm[selected]},
                jump,inverse_volume[selected]);
            if (!std::isfinite(value)) {
              return {StatusCode::numerical_failure, kTransportNumerical};
            }
            output.unchecked(cell, write_component) = value;
          }
        }
        x_begin += lanes;
      }
    }
  }
  if (invocation.counters != nullptr) {
    *invocation.counters = prepared;
  }
  return {};
}

template <ConvectionScheme Scheme>
Status dispatch_convection_geometry(const CartesianKernelPlan& plan,
                                    ConstFaceFluxView flux,
                                    const KernelInvocation& invocation,
                                    ConstFieldView transported,
                                    FieldView output) noexcept {
  return plan.geometry_kind() == GeometryKind::uniform
             ? convection_kernel<true, Scheme>(plan, flux, invocation,
                                                transported, output)
             : convection_kernel<false, Scheme>(plan, flux, invocation,
                                                 transported, output);
}

struct PointDiagnosticAccumulator {
  double convection_integral{};
  long double precise_convection_integral{};
  bool underflow{};
  double mass_integral{};
  double maximum_violation{};
  double envelope_scale{1.0};
  double selected_face{};
  double selected_minimum{};
  double selected_maximum{};
  bool sampled{};
};

template <bool Uniform, std::size_t Axis, ConvectionScheme Scheme>
Status accumulate_diagnostic_face(const CartesianKernelPlan& plan,
                                  ConstFaceFluxView flux,
                                  ConstFieldView transported,
                                  std::uint8_t component, Int3 face,
                                  double sign,
                                  PointDiagnosticAccumulator& out) noexcept {
  const double rate = face_rate<Axis>(flux, face);
  bool trace=false;
  const double value = reconstructed_face<Uniform, Axis, Scheme>(
      plan, transported, component, face, rate,&trace);
  const long double precise=trace
      ? reconstructed_face<Uniform,Axis,Scheme>(plan,ExtendedScalarView{transported},component,face,rate)
      : static_cast<long double>(value);
  const Int3 left = offset_axis<Axis>(face, -1);
  const double left_value = transported.unchecked(left, component);
  const double right_value = transported.unchecked(face, component);
  const double donor_minimum = std::min(left_value, right_value);
  const double donor_maximum = std::max(left_value, right_value);
  const double violation =
      std::max({0.0, donor_minimum - value, value - donor_maximum});
  if (!std::isfinite(rate) || !std::isfinite(value) ||
      !std::isfinite(donor_minimum) || !std::isfinite(donor_maximum) ||
      !std::isfinite(violation)) {
    return {StatusCode::numerical_failure, kTransportNumerical};
  }
  out.convection_integral += sign * rate * value;
  out.precise_convection_integral += sign * static_cast<long double>(rate) * precise;
  out.underflow |= trace || (rate!=0.0 && value!=0.0 &&
      std::abs(rate*value)<std::numeric_limits<double>::min());
  out.mass_integral += sign * rate;
  out.envelope_scale =
      std::max({out.envelope_scale, std::abs(value),
                std::abs(donor_minimum), std::abs(donor_maximum)});
  if (!out.sampled || violation > out.maximum_violation) {
    out.maximum_violation = violation;
    out.selected_face = value;
    out.selected_minimum = donor_minimum;
    out.selected_maximum = donor_maximum;
    out.sampled = true;
  }
  return {};
}

template <bool Uniform, ConvectionScheme Scheme>
Status diagnose_convection_geometry(const CartesianKernelPlan& plan,
                                    ConstFaceFluxView flux,
                                    ConstFieldView transported,
                                    std::uint8_t component, Int3 cell,
                                    ConvectionPointDiagnostic& out) noexcept {
  PointDiagnosticAccumulator accumulated;
  Status status = accumulate_diagnostic_face<Uniform, 0U, Scheme>(
      plan, flux, transported, component, cell, -1.0, accumulated);
  if (status)
    status = accumulate_diagnostic_face<Uniform, 0U, Scheme>(
        plan, flux, transported, component,
        {cell.x + 1, cell.y, cell.z}, 1.0, accumulated);
  if (status)
    status = accumulate_diagnostic_face<Uniform, 1U, Scheme>(
        plan, flux, transported, component, cell, -1.0, accumulated);
  if (status)
    status = accumulate_diagnostic_face<Uniform, 1U, Scheme>(
        plan, flux, transported, component,
        {cell.x, cell.y + 1, cell.z}, 1.0, accumulated);
  if (status)
    status = accumulate_diagnostic_face<Uniform, 2U, Scheme>(
        plan, flux, transported, component, cell, -1.0, accumulated);
  if (status)
    status = accumulate_diagnostic_face<Uniform, 2U, Scheme>(
        plan, flux, transported, component,
        {cell.x, cell.y, cell.z + 1}, 1.0, accumulated);
  if (!status) return status;

  const double inverse_volume =
      detail::metric_inverse_volume<Uniform>(plan, cell);
  ConvectionPointDiagnostic candidate;
  candidate.divergence = accumulated.underflow
      ? static_cast<double>(accumulated.precise_convection_integral*inverse_volume)
      : accumulated.convection_integral * inverse_volume;
  candidate.mass_divergence = accumulated.mass_integral * inverse_volume;
  candidate.maximum_face_envelope_violation =
      accumulated.maximum_violation;
  candidate.selected_face_value = accumulated.selected_face;
  candidate.selected_donor_minimum = accumulated.selected_minimum;
  candidate.selected_donor_maximum = accumulated.selected_maximum;
  candidate.face_envelope_checked = Scheme == ConvectionScheme::tvd2;
  candidate.face_envelope_valid =
      !candidate.face_envelope_checked ||
      candidate.maximum_face_envelope_violation <=
          128.0 * std::numeric_limits<double>::epsilon() *
              accumulated.envelope_scale;
  if (!std::isfinite(candidate.divergence) ||
      !std::isfinite(candidate.mass_divergence)) {
    return {StatusCode::numerical_failure, kTransportNumerical};
  }
  out = candidate;
  return {};
}

}  // namespace

Status capture_cartesian_target_convection_faces(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView target_flux, ConstFieldView transported,
    std::uint8_t component, ConvectionJacobianContext context,
    ConvectionJacobianFaceOutput output,
    ConvectionJacobianFaceField& bound_state) noexcept {
  const Int3 cells = plan.cells();
  const std::uint8_t required_ghost_width =
      scheme == ConvectionScheme::central2 ? 1U : 2U;
  const bool valid_scheme =
      case_id::known(scheme);
  const ConstFaceFieldView flux_faces[]{target_flux.x, target_flux.y,
                                       target_flux.z};
  const FaceFieldView output_faces[]{output.x, output.y, output.z};
  bool aliases = false;
  for (std::size_t axis = 0U; axis < 3U; ++axis) {
    aliases = aliases ||
              detail::cell_face_views_overlap(transported,
                                               output_faces[axis]);
    for (std::size_t flux_axis = 0U; flux_axis < 3U; ++flux_axis)
      aliases = aliases || detail::face_views_overlap(
                               output_faces[axis], flux_faces[flux_axis]);
    for (std::size_t prior = 0U; prior < axis; ++prior)
      aliases = aliases || detail::face_views_overlap(
                               output_faces[axis], output_faces[prior]);
  }
  if (plan.fingerprint() == 0U || !valid_scheme ||
      context.collective_semantics == 0U || context.closure == 0U ||
      !detail::valid_cell_view(transported, cells, component, 1U,
                               required_ghost_width) ||
      !detail::valid_flux_view(target_flux, cells, target_flux.revision) ||
      target_flux.certificate.valid() ||
      !valid_fixed_output(output.x, CartesianAxis::x, cells) ||
      !valid_fixed_output(output.y, CartesianAxis::y, cells) ||
      !valid_fixed_output(output.z, CartesianAxis::z, cells) ||
      output.x.storage_identity != output.y.storage_identity ||
      output.x.storage_identity != output.z.storage_identity ||
      output.x.revision_domain != output.y.revision_domain ||
      output.x.revision_domain != output.z.revision_domain || aliases) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }

  bool finite = false;
  switch (scheme) {
    case ConvectionScheme::central2:
      finite = dispatch_fixed_preflight<ConvectionScheme::central2>(
          plan, target_flux, transported, component, output);
      break;
    case ConvectionScheme::limited_central2:
      finite =
          dispatch_fixed_preflight<ConvectionScheme::limited_central2>(
              plan, target_flux, transported, component, output);
      break;
    case ConvectionScheme::tvd2:
      finite = dispatch_fixed_preflight<ConvectionScheme::tvd2>(
          plan, target_flux, transported, component, output);
      break;
  }
  if (!finite) return {StatusCode::numerical_failure, kTransportNumerical};

  switch (scheme) {
    case ConvectionScheme::central2:
      dispatch_fixed_commit<ConvectionScheme::central2>(
          plan, target_flux, transported, component, output);
      break;
    case ConvectionScheme::limited_central2:
      dispatch_fixed_commit<ConvectionScheme::limited_central2>(
          plan, target_flux, transported, component, output);
      break;
    case ConvectionScheme::tvd2:
      dispatch_fixed_commit<ConvectionScheme::tvd2>(
          plan, target_flux, transported, component, output);
      break;
  }

  const std::uint64_t reconstruction =
      fixed_reconstruction_identity(scheme, context);
  const std::uint64_t revision = fixed_revision_identity(
      reconstruction, context, target_flux, transported, component);
  const std::array<FaceFieldView, 3U> local_output_faces{
      output.x, output.y, output.z};
  const std::uint64_t local = fixed_local_binding_identity(
      revision, reconstruction, plan, target_flux, transported,
      local_output_faces);

  ConvectionJacobianFaceField candidate{
      as_const(output.x), as_const(output.y), as_const(output.z), revision,
      reconstruction, local, true};
  bound_state = candidate;
  return {};
}

Status seal_fixed_cartesian_target_convection_faces(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView target_flux, ConstFieldView transported,
    std::uint8_t component, ConvectionJacobianContext context,
    Span<const ConvectionBoundaryFace> fixed_faces,
    PlanFingerprint fixed_face_authority,
    ConvectionJacobianFaceField& bound_state) noexcept {
  const ConvectionJacobianFaceField ordinary = bound_state;
  bound_state = {};
  const Int3 cells = plan.cells();
  const bool valid_scheme =
      case_id::known(scheme);
  const std::uint8_t required_ghost_width =
      scheme == ConvectionScheme::central2 ? 1U : 2U;
  if (plan.fingerprint() == 0U || !valid_scheme ||
      context.collective_semantics == 0U || context.closure == 0U ||
      fixed_faces.size == 0U || fixed_face_authority == 0U ||
      !valid_fixed_face_schedule(fixed_faces, fixed_face_authority, cells) ||
      !detail::valid_cell_view(transported, cells, component, 1U,
                               required_ghost_width) ||
      !detail::valid_flux_view(target_flux, cells, target_flux.revision) ||
      target_flux.certificate.valid() || !ordinary.valid() ||
      ordinary.fixed_faces.size != 0U ||
      ordinary.fixed_face_authority != 0U ||
      !valid_fixed_output(ordinary.x, CartesianAxis::x, cells) ||
      !valid_fixed_output(ordinary.y, CartesianAxis::y, cells) ||
      !valid_fixed_output(ordinary.z, CartesianAxis::z, cells)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  const std::array<ConstFaceFieldView, 3U> output_faces{
      ordinary.x, ordinary.y, ordinary.z};
  std::uint64_t expected_reconstruction = 0U;
  std::uint64_t expected_revision = 0U;
  std::uint64_t expected_local = 0U;
  expected_fixed_identities(
      plan, scheme, target_flux, transported, component, context, output_faces,
      {}, 0U, expected_reconstruction, expected_revision, expected_local);
  if (ordinary.reconstruction != expected_reconstruction ||
      ordinary.revision != expected_revision ||
      ordinary.local_binding != expected_local ||
      !ordinary.exact_target_reconstruction) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }

  bool exact_nonfixed = false;
  switch (scheme) {
    case ConvectionScheme::central2:
      exact_nonfixed =
          plan.geometry_kind() == GeometryKind::uniform
              ? validate_resealed_fixed_faces<
                    true, ConvectionScheme::central2>(
                    plan, target_flux, transported, component, ordinary,
                    fixed_faces)
              : validate_resealed_fixed_faces<
                    false, ConvectionScheme::central2>(
                    plan, target_flux, transported, component, ordinary,
                    fixed_faces);
      break;
    case ConvectionScheme::limited_central2:
      exact_nonfixed =
          plan.geometry_kind() == GeometryKind::uniform
              ? validate_resealed_fixed_faces<
                    true, ConvectionScheme::limited_central2>(
                    plan, target_flux, transported, component, ordinary,
                    fixed_faces)
              : validate_resealed_fixed_faces<
                    false, ConvectionScheme::limited_central2>(
                    plan, target_flux, transported, component, ordinary,
                    fixed_faces);
      break;
    case ConvectionScheme::tvd2:
      exact_nonfixed =
          plan.geometry_kind() == GeometryKind::uniform
              ? validate_resealed_fixed_faces<true, ConvectionScheme::tvd2>(
                    plan, target_flux, transported, component, ordinary,
                    fixed_faces)
              : validate_resealed_fixed_faces<false, ConvectionScheme::tvd2>(
                    plan, target_flux, transported, component, ordinary,
                    fixed_faces);
      break;
  }
  if (!exact_nonfixed)
    return {StatusCode::invalid_plan, kTransportKernel};

  ConvectionJacobianFaceField candidate = ordinary;
  candidate.fixed_faces = fixed_faces;
  candidate.fixed_face_authority = fixed_face_authority;
  expected_fixed_identities(
      plan, scheme, target_flux, transported, component, context, output_faces,
      fixed_faces, fixed_face_authority, candidate.reconstruction,
      candidate.revision, candidate.local_binding);
  if (!candidate.valid())
    return {StatusCode::invalid_plan, kTransportKernel};
  bound_state = candidate;
  return {};
}

Status differentiate_fixed_cartesian_target_convection_faces(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView target_flux, ConstFieldView target,
    std::uint8_t target_component, ConvectionJacobianContext context,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state, ConstFieldView variation,
    std::uint8_t variation_component, ConvectionJacobianFaceOutput output,
    ConvectionJacobianFaceDirectionalDerivative& derivative) noexcept {
  const Int3 cells = plan.cells();
  const bool valid_scheme =
      case_id::known(scheme);
  const std::uint8_t required_ghost_width =
      scheme == ConvectionScheme::central2 ? 1U : 2U;
  const ConstFaceFieldView flux_faces[]{target_flux.x, target_flux.y,
                                       target_flux.z};
  const ConstFaceFieldView fixed_faces[]{bound_state.x, bound_state.y, bound_state.z};
  const FaceFieldView output_faces[]{output.x, output.y, output.z};
  bool aliases = false;
  for (std::size_t axis = 0U; axis < 3U; ++axis) {
    aliases = aliases ||
              detail::cell_face_views_overlap(target, output_faces[axis]) ||
              detail::cell_face_views_overlap(variation,
                                               output_faces[axis]);
    for (std::size_t input_axis = 0U; input_axis < 3U; ++input_axis) {
      aliases = aliases || detail::face_views_overlap(
                               output_faces[axis], flux_faces[input_axis]) ||
                detail::face_views_overlap(output_faces[axis],
                                           fixed_faces[input_axis]);
    }
    for (std::size_t prior = 0U; prior < axis; ++prior)
      aliases = aliases || detail::face_views_overlap(
                               output_faces[axis], output_faces[prior]);
  }
  if (plan.fingerprint() == 0U || !valid_scheme ||
      !valid_linearization_policy(policy) ||
      context.collective_semantics == 0U || context.closure == 0U ||
      !detail::valid_cell_view(target, cells, target_component, 1U,
                               required_ghost_width) ||
      !detail::valid_cell_view(variation, cells, variation_component, 1U,
                               required_ghost_width) ||
      !detail::valid_flux_view(target_flux, cells, target_flux.revision) ||
      target_flux.certificate.valid() || !bound_state.valid() ||
      !valid_fixed_output(bound_state.x, CartesianAxis::x, cells) ||
      !valid_fixed_output(bound_state.y, CartesianAxis::y, cells) ||
      !valid_fixed_output(bound_state.z, CartesianAxis::z, cells) ||
      bound_state.x.storage_identity != bound_state.y.storage_identity ||
      bound_state.x.storage_identity != bound_state.z.storage_identity ||
      bound_state.x.revision_domain != bound_state.y.revision_domain ||
      bound_state.x.revision_domain != bound_state.z.revision_domain ||
      !valid_fixed_output(output.x, CartesianAxis::x, cells) ||
      !valid_fixed_output(output.y, CartesianAxis::y, cells) ||
      !valid_fixed_output(output.z, CartesianAxis::z, cells) ||
      output.x.storage_identity != output.y.storage_identity ||
      output.x.storage_identity != output.z.storage_identity ||
      output.x.revision_domain != output.y.revision_domain ||
      output.x.revision_domain != output.z.revision_domain || aliases ||
      !valid_fixed_face_schedule(bound_state.fixed_faces,
                                 bound_state.fixed_face_authority, cells)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }

  std::uint64_t fixed_reconstruction = 0U;
  std::uint64_t fixed_revision = 0U;
  std::uint64_t fixed_local = 0U;
  const std::array<ConstFaceFieldView, 3U> fixed_output_faces{
      bound_state.x, bound_state.y, bound_state.z};
  expected_fixed_identities(
      plan, scheme, target_flux, target, target_component, context,
      fixed_output_faces, bound_state.fixed_faces, bound_state.fixed_face_authority,
      fixed_reconstruction, fixed_revision, fixed_local);
  if (bound_state.revision != fixed_revision ||
      bound_state.reconstruction != fixed_reconstruction ||
      bound_state.local_binding != fixed_local ||
      !bound_state.exact_target_reconstruction) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }

  const std::uint64_t reconstruction =
      directional_reconstruction_identity(fixed_reconstruction, policy);
  DirectionalPreflightState preflight;
  preflight.branch_hash = hash_mix(kFnvOffset, reconstruction);
  preflight.branch_hash = hash_mix(preflight.branch_hash, fixed_revision);
  switch (scheme) {
    case ConvectionScheme::central2:
      dispatch_direction_preflight<ConvectionScheme::central2>(
          plan, target_flux, target, target_component, variation,
          variation_component, policy, bound_state, output, preflight);
      break;
    case ConvectionScheme::limited_central2:
      dispatch_direction_preflight<
          ConvectionScheme::limited_central2>(
          plan, target_flux, target, target_component, variation,
          variation_component, policy, bound_state, output, preflight);
      break;
    case ConvectionScheme::tvd2:
      dispatch_direction_preflight<ConvectionScheme::tvd2>(
          plan, target_flux, target, target_component, variation,
          variation_component, policy, bound_state, output, preflight);
      break;
  }
  if (preflight.result == DirectionalPreflight::success &&
      preflight.next_fixed_face != bound_state.fixed_faces.size) {
    preflight.result = DirectionalPreflight::stale_numeric;
  }
  if (preflight.result == DirectionalPreflight::stale_numeric) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  if (preflight.result == DirectionalPreflight::nondifferentiable) {
    return {StatusCode::numerical_failure, kTransportNondifferentiable};
  }
  if (preflight.result != DirectionalPreflight::success) {
    return {StatusCode::numerical_failure, kTransportNumerical};
  }

  switch (scheme) {
    case ConvectionScheme::central2:
      dispatch_direction_commit<ConvectionScheme::central2>(
          plan, target_flux, target, target_component, variation,
          variation_component, policy, bound_state, output);
      break;
    case ConvectionScheme::limited_central2:
      dispatch_direction_commit<ConvectionScheme::limited_central2>(
          plan, target_flux, target, target_component, variation,
          variation_component, policy, bound_state, output);
      break;
    case ConvectionScheme::tvd2:
      dispatch_direction_commit<ConvectionScheme::tvd2>(
          plan, target_flux, target, target_component, variation,
          variation_component, policy, bound_state, output);
      break;
  }

  const std::uint64_t branch_authority =
      nonzero_hash(preflight.branch_hash);
  std::uint64_t derivative_revision =
      hash_mix(kFnvOffset, kConvectionJacobianDerivativeSchema);
  derivative_revision = hash_mix(derivative_revision, reconstruction);
  derivative_revision = hash_mix(derivative_revision, fixed_revision);
  derivative_revision = hash_mix(derivative_revision, variation.field);
  derivative_revision = hash_mix(derivative_revision, variation.revision);
  derivative_revision = hash_mix(derivative_revision, variation_component);
  derivative_revision = nonzero_hash(derivative_revision);
  std::uint64_t local = hash_mix(kFnvOffset, derivative_revision);
  local = hash_mix(local, reconstruction);
  local = hash_mix(local, branch_authority);
  local = hash_mix(local, static_cast<std::uint8_t>(policy));
  local = hash_mix(local, preflight.generalized_face_count);
  local = hash_mix(local, plan.fingerprint());
  local = mix_field_view(local, target);
  local = mix_field_view(local, variation);
  for (ConstFaceFieldView face : flux_faces)
    local = mix_face_view(local, face);
  for (ConstFaceFieldView face : fixed_faces)
    local = mix_face_view(local, face);
  for (FaceFieldView face : output_faces)
    local = mix_face_view(local, face);
  local = nonzero_hash(local);
  const bool classical_everywhere =
      preflight.generalized_face_count == 0U;
  derivative = {as_const(output.x), as_const(output.y), as_const(output.z),
                derivative_revision, reconstruction, branch_authority, local,
                policy, preflight.generalized_face_count,
                classical_everywhere};
  return {};
}

Status compile_fixed_limited_convection_branches(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView target_flux,
    ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianContext context,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state,
    ConvectionJacobianBranchOutput output,
    ConvectionJacobianBranchPlan& branches) noexcept {
  branches = {};
  const Int3 cells = plan.cells();
  const ConstFaceFieldView flux_faces[]{target_flux.x, target_flux.y,
                                       target_flux.z};
  const ConstFaceFieldView fixed_faces[]{bound_state.x, bound_state.y, bound_state.z};
  if ((scheme != ConvectionScheme::limited_central2 &&
       scheme != ConvectionScheme::tvd2) || plan.fingerprint() == 0U || !valid_linearization_policy(policy) ||
      context.collective_semantics == 0U || context.closure == 0U ||
      !detail::valid_cell_view(target, cells, target_component, 1U, 2U) ||
      !detail::valid_flux_view(target_flux, cells, target_flux.revision) ||
      target_flux.certificate.valid() || !bound_state.valid() ||
      !valid_fixed_output(bound_state.x, CartesianAxis::x, cells) ||
      !valid_fixed_output(bound_state.y, CartesianAxis::y, cells) ||
      !valid_fixed_output(bound_state.z, CartesianAxis::z, cells) ||
      bound_state.x.storage_identity != bound_state.y.storage_identity ||
      bound_state.x.storage_identity != bound_state.z.storage_identity ||
      bound_state.x.revision_domain != bound_state.y.revision_domain ||
      bound_state.x.revision_domain != bound_state.z.revision_domain ||
      !valid_fixed_face_schedule(bound_state.fixed_faces,
                                 bound_state.fixed_face_authority, cells) ||
      output.values.data == nullptr ||
      output.values.size != compiled_branch_count(cells)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }

  std::uint64_t fixed_reconstruction = 0U;
  std::uint64_t fixed_revision = 0U;
  std::uint64_t fixed_local = 0U;
  const std::array<ConstFaceFieldView, 3U> fixed_output_faces{
      bound_state.x, bound_state.y, bound_state.z};
  expected_fixed_identities(
      plan, scheme, target_flux, target,
      target_component, context, fixed_output_faces, bound_state.fixed_faces,
      bound_state.fixed_face_authority, fixed_reconstruction, fixed_revision,
      fixed_local);
  if (bound_state.revision != fixed_revision ||
      bound_state.reconstruction != fixed_reconstruction ||
      bound_state.local_binding != fixed_local ||
      !bound_state.exact_target_reconstruction) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }

  const std::uint64_t reconstruction =
      directional_reconstruction_identity(fixed_reconstruction, policy);
  DirectionalPreflightState preflight;
  preflight.branch_hash = hash_mix(kFnvOffset, reconstruction);
  preflight.branch_hash = hash_mix(preflight.branch_hash, fixed_revision);
  if (plan.geometry_kind() == GeometryKind::uniform) {
    compile_limited_branch_faces<true, false>(
        plan, scheme, target_flux, target, target_component, policy, bound_state, nullptr,
        preflight);
  } else {
    compile_limited_branch_faces<false, false>(
        plan, scheme, target_flux, target, target_component, policy, bound_state, nullptr,
        preflight);
  }
  if (preflight.result == DirectionalPreflight::success &&
      preflight.next_fixed_face != bound_state.fixed_faces.size) {
    preflight.result = DirectionalPreflight::stale_numeric;
  }
  if (preflight.result == DirectionalPreflight::stale_numeric)
    return {StatusCode::invalid_plan, kTransportKernel};
  if (preflight.result == DirectionalPreflight::nondifferentiable)
    return {StatusCode::numerical_failure, kTransportNondifferentiable};
  if (preflight.result != DirectionalPreflight::success)
    return {StatusCode::numerical_failure, kTransportNumerical};

  DirectionalPreflightState commit;
  commit.branch_hash = hash_mix(kFnvOffset, reconstruction);
  commit.branch_hash = hash_mix(commit.branch_hash, fixed_revision);
  if (plan.geometry_kind() == GeometryKind::uniform) {
    compile_limited_branch_faces<true, true>(
        plan, scheme, target_flux, target, target_component, policy, bound_state,
        output.values.data, commit);
  } else {
    compile_limited_branch_faces<false, true>(
        plan, scheme, target_flux, target, target_component, policy, bound_state,
        output.values.data, commit);
  }
  if (commit.result == DirectionalPreflight::success &&
      commit.next_fixed_face != bound_state.fixed_faces.size) {
    commit.result = DirectionalPreflight::stale_numeric;
  }
  if (commit.result != DirectionalPreflight::success ||
      commit.branch_hash != preflight.branch_hash ||
      commit.generalized_face_count != preflight.generalized_face_count) {
    return {StatusCode::numerical_failure, kTransportNumerical};
  }

  const std::uint64_t branch_authority = nonzero_hash(preflight.branch_hash);
  std::uint64_t revision =
      hash_mix(kFnvOffset, kConvectionJacobianDerivativeSchema);
  revision = hash_mix(revision, reconstruction);
  revision = hash_mix(revision, fixed_revision);
  revision = hash_mix(revision, target.field);
  revision = hash_mix(revision, target.revision);
  revision = nonzero_hash(revision);
  std::uint64_t local = hash_mix(kFnvOffset, revision);
  local = hash_mix(local, reconstruction);
  local = hash_mix(local, branch_authority);
  local = hash_mix(local, static_cast<std::uint8_t>(policy));
  local = hash_mix(local, preflight.generalized_face_count);
  local = hash_mix(local, plan.fingerprint());
  local = mix_field_view(local, target);
  for (ConstFaceFieldView face : flux_faces) local = mix_face_view(local, face);
  for (ConstFaceFieldView face : fixed_faces)
    local = mix_face_view(local, face);
  local = hash_mix(local,
                   reinterpret_cast<std::uintptr_t>(output.values.data));
  local = hash_mix(local, output.values.size);
  local = nonzero_hash(local);

  ConvectionJacobianBranchPlan candidate{
      {output.values.data, output.values.size},
      cells,
      plan.fingerprint(),
      revision,
      reconstruction,
      branch_authority,
      local,
      policy,
      preflight.generalized_face_count,
      preflight.generalized_face_count == 0U,
      scheme == ConvectionScheme::tvd2};
  if (!candidate.valid())
    return {StatusCode::invalid_plan, kTransportKernel};
  branches = candidate;
  return {};
}

Status validate_fixed_limited_convection_branches(
    const CartesianKernelPlan& plan, ConstFaceFluxView target_flux,
    ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianContext context,
    const ConvectionJacobianFaceField& bound_state,
    const ConvectionJacobianBranchPlan& branches) noexcept {
  const ConvectionScheme scheme = branches.tvd_donor
      ? ConvectionScheme::tvd2 : ConvectionScheme::limited_central2;
  const Int3 cells = plan.cells();
  if (!branches.valid() || !same_shape(branches.cells, cells) ||
      branches.kernels != plan.fingerprint() ||
      branches.values.size != compiled_branch_count(cells) ||
      !detail::valid_cell_view(target, cells, target_component, 1U, 2U) ||
      !detail::valid_flux_view(target_flux, cells, target_flux.revision) ||
      target_flux.certificate.valid() || !bound_state.valid() ||
      !valid_fixed_face_schedule(bound_state.fixed_faces,
                                 bound_state.fixed_face_authority, cells)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  std::uint64_t fixed_reconstruction = 0U;
  std::uint64_t fixed_revision = 0U;
  std::uint64_t fixed_local = 0U;
  const std::array<ConstFaceFieldView, 3U> fixed_output_faces{
      bound_state.x, bound_state.y, bound_state.z};
  expected_fixed_identities(
      plan, scheme, target_flux, target,
      target_component, context, fixed_output_faces, bound_state.fixed_faces,
      bound_state.fixed_face_authority, fixed_reconstruction, fixed_revision,
      fixed_local);
  if (bound_state.revision != fixed_revision ||
      bound_state.reconstruction != fixed_reconstruction ||
      bound_state.local_binding != fixed_local ||
      !bound_state.exact_target_reconstruction) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  const std::uint64_t reconstruction = directional_reconstruction_identity(
      fixed_reconstruction, branches.policy);
  DirectionalPreflightState preflight;
  preflight.branch_hash = hash_mix(kFnvOffset, reconstruction);
  preflight.branch_hash = hash_mix(preflight.branch_hash, fixed_revision);
  if (plan.geometry_kind() == GeometryKind::uniform) {
    compile_limited_branch_faces<true, false>(
        plan, scheme, target_flux, target, target_component, branches.policy, bound_state,
        nullptr, preflight);
  } else {
    compile_limited_branch_faces<false, false>(
        plan, scheme, target_flux, target, target_component, branches.policy, bound_state,
        nullptr, preflight);
  }
  if (preflight.result == DirectionalPreflight::success &&
      preflight.next_fixed_face != bound_state.fixed_faces.size) {
    preflight.result = DirectionalPreflight::stale_numeric;
  }
  if (preflight.result == DirectionalPreflight::stale_numeric)
    return {StatusCode::invalid_plan, kTransportKernel};
  if (preflight.result == DirectionalPreflight::nondifferentiable)
    return {StatusCode::numerical_failure, kTransportNondifferentiable};
  if (preflight.result != DirectionalPreflight::success)
    return {StatusCode::numerical_failure, kTransportNumerical};
  const std::uint64_t branch_authority = nonzero_hash(preflight.branch_hash);
  std::uint64_t revision =
      hash_mix(kFnvOffset, kConvectionJacobianDerivativeSchema);
  revision = hash_mix(revision, reconstruction);
  revision = hash_mix(revision, fixed_revision);
  revision = hash_mix(revision, target.field);
  revision = hash_mix(revision, target.revision);
  revision = nonzero_hash(revision);
  const ConstFaceFieldView flux_faces[]{target_flux.x, target_flux.y,
                                       target_flux.z};
  const ConstFaceFieldView fixed_faces[]{bound_state.x, bound_state.y, bound_state.z};
  std::uint64_t local = hash_mix(kFnvOffset, revision);
  local = hash_mix(local, reconstruction);
  local = hash_mix(local, branch_authority);
  local = hash_mix(local, static_cast<std::uint8_t>(branches.policy));
  local = hash_mix(local, preflight.generalized_face_count);
  local = hash_mix(local, plan.fingerprint());
  local = mix_field_view(local, target);
  for (ConstFaceFieldView face : flux_faces) local = mix_face_view(local, face);
  for (ConstFaceFieldView face : fixed_faces)
    local = mix_face_view(local, face);
  local = hash_mix(local,
                   reinterpret_cast<std::uintptr_t>(branches.values.data));
  local = hash_mix(local, branches.values.size);
  local = nonzero_hash(local);
  const bool identity = revision == branches.revision &&
                        reconstruction == branches.reconstruction &&
                        branch_authority == branches.branch_authority &&
                        local == branches.local_binding &&
                        preflight.generalized_face_count ==
                            branches.generalized_face_count &&
                        (preflight.generalized_face_count == 0U) ==
                            branches.classical_everywhere;
  if (!identity)
    return {StatusCode::invalid_plan, kTransportKernel};
  const bool uniform = plan.geometry_kind() == GeometryKind::uniform;
  const bool tvd = branches.tvd_donor;
  const bool verified = tvd
      ? (uniform
          ? verify_limited_branch_faces<true, ConvectionScheme::tvd2>(
                plan, target_flux, target, target_component, bound_state, branches)
          : verify_limited_branch_faces<false, ConvectionScheme::tvd2>(
                plan, target_flux, target, target_component, bound_state, branches))
      : (uniform
          ? verify_limited_branch_faces<true, ConvectionScheme::limited_central2>(
                plan, target_flux, target, target_component, bound_state, branches)
          : verify_limited_branch_faces<false, ConvectionScheme::limited_central2>(
                plan, target_flux, target, target_component, bound_state, branches));
  return verified ? Status{}
                  : Status{StatusCode::invalid_plan, kTransportKernel};
}

Status apply_fixed_limited_convection_branches(
    const CartesianKernelPlan& plan,
    const ConvectionJacobianBranchPlan& branches, ConstFieldView variation,
    std::uint8_t variation_component,
    ConvectionJacobianFaceOutput output) noexcept {
  const Int3 cells = plan.cells();
  const FaceFieldView outputs[]{output.x, output.y, output.z};
  bool aliases = false;
  for (FaceFieldView face : outputs)
    aliases = aliases || detail::cell_face_views_overlap(variation, face);
  for (std::size_t left = 0U; left < 3U; ++left)
    for (std::size_t right = left + 1U; right < 3U; ++right)
      aliases = aliases || detail::face_views_overlap(outputs[left],
                                                      outputs[right]);
  if (!branches.valid() || !same_shape(branches.cells, cells) ||
      branches.kernels != plan.fingerprint() ||
      branches.values.size != compiled_branch_count(cells) ||
      !detail::valid_cell_view(variation, cells, variation_component, 1U, 2U) ||
      !valid_fixed_output(output.x, CartesianAxis::x, cells) ||
      !valid_fixed_output(output.y, CartesianAxis::y, cells) ||
      !valid_fixed_output(output.z, CartesianAxis::z, cells) || aliases) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  const bool uniform = plan.geometry_kind() == GeometryKind::uniform;
  const bool tvd = branches.tvd_donor;
  const bool finite = tvd
      ? (uniform
          ? apply_limited_branch_faces<true, ConvectionScheme::tvd2>(
                plan, branches, variation, variation_component, output)
          : apply_limited_branch_faces<false, ConvectionScheme::tvd2>(
                plan, branches, variation, variation_component, output))
      : (uniform
          ? apply_limited_branch_faces<true, ConvectionScheme::limited_central2>(
                plan, branches, variation, variation_component, output)
          : apply_limited_branch_faces<false, ConvectionScheme::limited_central2>(
                plan, branches, variation, variation_component, output));
  return finite ? Status{}
                : Status{StatusCode::numerical_failure, kTransportNumerical};
}

Status compile_fixed_limited_central2_branches(
    const CartesianKernelPlan& plan, ConstFaceFluxView target_flux,
    ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianContext context,
    ConvectionJacobianLinearizationPolicy policy,
    const ConvectionJacobianFaceField& bound_state,
    ConvectionJacobianBranchOutput output,
    ConvectionJacobianBranchPlan& branches) noexcept {
  return compile_fixed_limited_convection_branches(
      plan, ConvectionScheme::limited_central2, target_flux, target,
      target_component, context, policy, bound_state, output, branches);
}

Status validate_fixed_limited_central2_branches(
    const CartesianKernelPlan& plan, ConstFaceFluxView target_flux,
    ConstFieldView target, std::uint8_t target_component,
    ConvectionJacobianContext context,
    const ConvectionJacobianFaceField& bound_state,
    const ConvectionJacobianBranchPlan& branches) noexcept {
  if (branches.tvd_donor)
    return {StatusCode::invalid_plan, kTransportKernel};
  return validate_fixed_limited_convection_branches(
      plan, target_flux, target, target_component, context, bound_state, branches);
}

Status apply_fixed_limited_central2_branches(
    const CartesianKernelPlan& plan,
    const ConvectionJacobianBranchPlan& branches, ConstFieldView variation,
    std::uint8_t variation_component,
    ConvectionJacobianFaceOutput output) noexcept {
  if (branches.tvd_donor)
    return {StatusCode::invalid_plan, kTransportKernel};
  return apply_fixed_limited_convection_branches(
      plan, branches, variation, variation_component, output);
}

Status cartesian_provisional_convection(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView flux, const KernelInvocation& invocation) noexcept {
  const std::uint8_t required_ghost_width =
      scheme == ConvectionScheme::central2 ? 1U : 2U;
  if (!valid_transport_invocation(plan, invocation, required_ghost_width,
                                  true) ||
      !case_id::known(scheme) ||
      !detail::valid_flux_view(flux, plan.cells(),
                               invocation.required_face_flux_revision) ||
      detail::component_ranges_overlap(
          invocation.reads.data[0U], invocation.read_component_begin,
          invocation.component_count, invocation.writes.data[0U],
          invocation.write_component_begin, invocation.component_count)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  const ConstFieldView transported = invocation.reads.data[0U];
  const FieldView output = invocation.writes.data[0U];
  switch (scheme) {
    case ConvectionScheme::central2:
      return dispatch_convection_geometry<ConvectionScheme::central2>(
          plan, flux, invocation, transported, output);
    case ConvectionScheme::limited_central2:
      return dispatch_convection_geometry<
          ConvectionScheme::limited_central2>(plan, flux, invocation,
                                               transported, output);
    case ConvectionScheme::tvd2:
      return dispatch_convection_geometry<ConvectionScheme::tvd2>(
          plan, flux, invocation, transported, output);
  }
  return {StatusCode::invalid_plan, kTransportKernel};
}

Status cartesian_convection(const CartesianKernelPlan& plan,
                            ConvectionScheme scheme, ConstFaceFluxView flux,
                            const KernelInvocation& invocation) noexcept {
  if (!flux.certificate.matches(flux)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  return cartesian_provisional_convection(plan, scheme, flux, invocation);
}

double detail::kinetic_convection_face(const CartesianKernelPlan& plan,
    ConvectionScheme scheme, ConstFieldView velocity, CartesianAxis axis,
    Int3 face, double mass_rate) noexcept {
  struct KineticField {
    ConstFieldView velocity;
    double unchecked(Int3 c, std::uint8_t) const noexcept {
      return detail::kinetic_energy(velocity,c);
    }
  };
  const auto metric=[&](auto uniform) noexcept {
    const auto direction=[&](auto axis_tag) noexcept {
      const auto reconstruct=[&](auto scheme_tag) noexcept {
        return reconstructed_face<decltype(uniform)::value,
            decltype(axis_tag)::value,decltype(scheme_tag)::value>(
                plan,KineticField{velocity},0U,face,mass_rate);
      };
      switch(scheme) {
        case ConvectionScheme::central2:
          return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::central2>{});
        case ConvectionScheme::limited_central2:
          return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::limited_central2>{});
        case ConvectionScheme::tvd2:
          return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::tvd2>{});
      }
      return std::numeric_limits<double>::quiet_NaN();
    };
    switch(axis) {
      case CartesianAxis::x: return direction(std::integral_constant<std::size_t,0U>{});
      case CartesianAxis::y: return direction(std::integral_constant<std::size_t,1U>{});
      case CartesianAxis::z: return direction(std::integral_constant<std::size_t,2U>{});
    }
    return std::numeric_limits<double>::quiet_NaN();
  };
  return plan.geometry_kind()==GeometryKind::uniform ? metric(std::true_type{}) :
                                                      metric(std::false_type{});
}

long double detail::precise_scalar_convection_face(const CartesianKernelPlan& plan,
    ConvectionScheme scheme, ConstFieldView scalar, CartesianAxis axis,
    Int3 face, double mass_rate) noexcept {
  const auto metric=[&](auto uniform) noexcept {
    const auto direction=[&](auto axis_tag) noexcept {
      const auto reconstruct=[&](auto scheme_tag) noexcept -> long double {
        bool trace=false;
        const double ordinary=reconstructed_face<decltype(uniform)::value,
            decltype(axis_tag)::value,decltype(scheme_tag)::value>(
                plan,scalar,0U,face,mass_rate,&trace);
        return trace ? reconstructed_face<decltype(uniform)::value,
            decltype(axis_tag)::value,decltype(scheme_tag)::value>(
                plan,ExtendedScalarView{scalar},0U,face,mass_rate) : ordinary;
      };
      switch(scheme) {
        case ConvectionScheme::central2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::central2>{});
        case ConvectionScheme::limited_central2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::limited_central2>{});
        case ConvectionScheme::tvd2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::tvd2>{});
      }
      return std::numeric_limits<long double>::quiet_NaN();
    };
    switch(axis) {
      case CartesianAxis::x: return direction(std::integral_constant<std::size_t,0U>{});
      case CartesianAxis::y: return direction(std::integral_constant<std::size_t,1U>{});
      case CartesianAxis::z: return direction(std::integral_constant<std::size_t,2U>{});
    }
    return std::numeric_limits<long double>::quiet_NaN();
  };
  return plan.geometry_kind()==GeometryKind::uniform ? metric(std::true_type{}) : metric(std::false_type{});
}

double detail::sampled_convection_face(const CartesianKernelPlan& plan,
    ConvectionScheme scheme, const std::array<double,4U>& samples,
    CartesianAxis axis, Int3 face, double mass_rate) noexcept {
  struct SampleField {
    const std::array<double,4U>& values; CartesianAxis axis; int begin;
    double unchecked(Int3 c,std::uint8_t) const noexcept {
      const int normal=axis==CartesianAxis::x ? c.x : axis==CartesianAxis::y ? c.y : c.z;
      return values[static_cast<std::size_t>(normal-begin)];
    }
  };
  const int normal=axis==CartesianAxis::x ? face.x : axis==CartesianAxis::y ? face.y : face.z;
  const SampleField field{samples,axis,normal-2};
  const auto metric=[&](auto uniform) noexcept {
    const auto direction=[&](auto axis_tag) noexcept {
      const auto reconstruct=[&](auto scheme_tag) noexcept {
        return reconstructed_face<decltype(uniform)::value,
            decltype(axis_tag)::value,decltype(scheme_tag)::value>(plan,field,0U,face,mass_rate);
      };
      switch(scheme) {
        case ConvectionScheme::central2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::central2>{});
        case ConvectionScheme::limited_central2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::limited_central2>{});
        case ConvectionScheme::tvd2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::tvd2>{});
      }
      return std::numeric_limits<double>::quiet_NaN();
    };
    switch(axis) {
      case CartesianAxis::x: return direction(std::integral_constant<std::size_t,0U>{});
      case CartesianAxis::y: return direction(std::integral_constant<std::size_t,1U>{});
      case CartesianAxis::z: return direction(std::integral_constant<std::size_t,2U>{});
    }
    return std::numeric_limits<double>::quiet_NaN();
  };
  return plan.geometry_kind()==GeometryKind::uniform ? metric(std::true_type{}) : metric(std::false_type{});
}

double detail::sampled_convection_direction(const CartesianKernelPlan& plan,
    ConvectionScheme scheme, const std::array<double,4U>& samples, const std::array<double,4U>& delta,
    CartesianAxis axis, Int3 face, double mass_rate) noexcept {
  struct SampleField {
    const std::array<double,4U>& values; CartesianAxis axis; int begin;
    double unchecked(Int3 c,std::uint8_t) const noexcept {
      const int normal=axis==CartesianAxis::x ? c.x : axis==CartesianAxis::y ? c.y : c.z;
      return values[static_cast<std::size_t>(normal-begin)];
    }
  };
  const int normal=axis==CartesianAxis::x ? face.x : axis==CartesianAxis::y ? face.y : face.z;
  const SampleField field{samples,axis,normal-2};
  const SampleField variation{delta,axis,normal-2};
  const auto metric=[&](auto uniform) noexcept {
    const auto direction=[&](auto axis_tag) noexcept {
      const auto reconstruct=[&](auto scheme_tag) noexcept {
        return reconstructed_face_direction<decltype(uniform)::value,
            decltype(axis_tag)::value,decltype(scheme_tag)::value>(plan,field,0U,variation,0U,face,mass_rate,ConvectionJacobianLinearizationPolicy::semismooth_generalized_zero_slope).value;
      };
      switch(scheme) {
        case ConvectionScheme::central2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::central2>{});
        case ConvectionScheme::limited_central2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::limited_central2>{});
        case ConvectionScheme::tvd2: return reconstruct(std::integral_constant<ConvectionScheme,ConvectionScheme::tvd2>{});
      }
      return std::numeric_limits<double>::quiet_NaN();
    };
    switch(axis) {
      case CartesianAxis::x: return direction(std::integral_constant<std::size_t,0U>{});
      case CartesianAxis::y: return direction(std::integral_constant<std::size_t,1U>{});
      case CartesianAxis::z: return direction(std::integral_constant<std::size_t,2U>{});
    }
    return std::numeric_limits<double>::quiet_NaN();
  };
  return plan.geometry_kind()==GeometryKind::uniform ? metric(std::true_type{}) : metric(std::false_type{});
}

// The full transport builder checks the scalar views once for the entire
// face grid. A standalone face request must validate its own views.
static Status mixture_face_impl(bool checked_views,
    const CartesianKernelPlan& plan, Span<const ConstFieldView> independent,
    ConstFieldView thermal_coordinate, CartesianAxis axis, Int3 face,
    double mass_rate, double physical_diffusion, MixtureFaceTransport& out,
    bool allow_upwind, MixtureFlatStencilPolicy flat) noexcept {
  const auto cells = plan.cells();
  const auto a = static_cast<unsigned>(axis);
  if (plan.fingerprint() == 0U || a > 2U ||
      (flat != MixtureFlatStencilPolicy::ignore_roundoff &&
       flat != MixtureFlatStencilPolicy::upwind_constraint &&
       flat != MixtureFlatStencilPolicy::gradient_ratio) ||
      (independent.size && independent.data == nullptr) ||
      !std::isfinite(mass_rate) || !std::isfinite(physical_diffusion) ||
      physical_diffusion < 0.0)
    return {StatusCode::invalid_plan, kTransportKernel};
  const std::array<int,3> coordinate{face.x,face.y,face.z};
  const std::array<int,3> extent{cells.x,cells.y,cells.z};
  for (unsigned d = 0; d < 3; ++d)
    if (coordinate[d] < 0 || coordinate[d] >= extent[d] + (a == d))
      return {StatusCode::invalid_plan, kTransportKernel};
  if (!checked_views) {
    for (std::size_t s = 0; s < independent.size; ++s)
      if (!detail::valid_cell_view(independent.data[s],cells,0U,1U,2U))
        return {StatusCode::invalid_plan, kTransportKernel};
    if (thermal_coordinate.base &&
        !detail::valid_cell_view(thermal_coordinate,cells,0U,1U,2U))
      return {StatusCode::invalid_plan, kTransportKernel};
  }
  const int normal = coordinate[a];
  const double weight = detail::interpolate_face(plan,axis,normal,1.0,0.0);
  std::array<double,3> distance{};
  for (int i = 0; i < 3; ++i) {
    distance[i] = detail::centre_coordinate(plan,axis,normal+i-1) -
                  detail::centre_coordinate(plan,axis,normal+i-2);
    if (!std::isfinite(distance[i]) || distance[i] <= 0.0)
      return {StatusCode::invalid_plan, kTransportKernel};
  }
  double conductance = physical_diffusion;
  const bool lower = mass_rate > 0.0 && allow_upwind;
  const auto constrain = [&](const std::array<double,4>& sample,
                             double reference_scale) {
    // Only the three cells used by the chosen gradient participate. The
    // opposite far cell may be an IBM solid placeholder.
    const auto begin=sample.begin()+(lower ? 0 : 1);
    for(auto value=begin;value!=begin+3;++value)
      if(!std::isfinite(*value)) return false;
    const double upstream_difference=lower ? sample[1]-sample[0] : sample[3]-sample[2];
    if (flat != MixtureFlatStencilPolicy::gradient_ratio) {
      const auto bounds=std::minmax_element(begin,begin+3);
      const double roundoff=128.0*std::numeric_limits<double>::epsilon()*
          std::max(reference_scale,
              std::max(std::abs(*bounds.first),std::abs(*bounds.second)));
      // Species use the unit composition scale, shared with the coupled row
      // solve. Sub-resolution traces otherwise modulate every bulk scalar's
      // diffusion while their own updates are already at the FP64 floor.
      // A constant coordinate contributes no transport restriction. Resolve
      // PH roundoff before forming gradient ratios shared by all species;
      // otherwise a uniform temperature can toggle O(|mass_rate|) diffusion.
      if (*bounds.second-*bounds.first<=roundoff) {
        // An implicit solve couples even a locally constant coordinate to its
        // neighbours. Retain the VLS ratio=0 upwind constraint in this policy;
        // otherwise central off-diagonals can propagate negative trace species.
        if (flat == MixtureFlatStencilPolicy::upwind_constraint)
          conductance=std::max(conductance,
              (lower ? 1.0-weight : weight)*std::abs(mass_rate));
        return true;
      }
      // Either slope can be FP64-flat while the other is resolved. Dividing
      // a one-ULP upstream difference by a small middle difference also makes
      // a noisy shared coefficient, which acts on every bulk scalar. Both
      // zero-slope limits are upwind; apply the same coordinate resolution
      // band used above before forming either gradient of the ratio.
      if (std::abs(sample[2]-sample[1])<=roundoff ||
          std::abs(upstream_difference)<=roundoff) {
        conductance=std::max(conductance,
            (lower ? 1.0-weight : weight)*std::abs(mass_rate));
        return true;
      }
    }
    const double middle = (sample[2]-sample[1])/distance[1];
    const double upstream = upstream_difference/(lower ? distance[0] : distance[2]);
    if (!std::isfinite(middle) || !std::isfinite(upstream)) return false;
    const double epsilon = std::max(1e-30,
        std::numeric_limits<double>::epsilon() *
            std::max(std::abs(upstream),std::abs(middle)));
    double ratio = upstream/(middle+std::copysign(epsilon,middle));
    if (!std::isfinite(ratio)) ratio = 0.0;
    const double limiter = 1.0-std::max(std::min(2.0*ratio,1.0),0.0);
    conductance = std::max(conductance,
        (lower ? 1.0-weight : weight)*std::abs(mass_rate)*limiter);
    return std::isfinite(conductance);
  };
  const auto read = [&](ConstFieldView field) {
    std::array<double,4> values{};
    for (int i = 0; i < 4; ++i) {
      auto c = face;
      (a == 0 ? c.x : a == 1 ? c.y : c.z) += i-2;
      values[i] = field.unchecked(c,0U);
    }
    return values;
  };
  std::array<long double,4> dependent{1.0L,1.0L,1.0L,1.0L};
  for (std::size_t s = 0; s < independent.size; ++s) {
    const auto sample = read(independent.data[s]);
    if (!constrain(sample,1.0)) return {StatusCode::numerical_failure,kTransportNumerical};
    for (unsigned i = 0; i < 4; ++i) dependent[i] -= sample[i];
  }
  std::array<double,4> sample{};
  for (unsigned i = 0; i < 4; ++i) sample[i] = static_cast<double>(dependent[i]);
  if (!constrain(sample,1.0) ||
      (thermal_coordinate.base && !constrain(read(thermal_coordinate),0.0)))
    return {StatusCode::numerical_failure,kTransportNumerical};
  const double extra = conductance-physical_diffusion;
  const double blend = mass_rate == 0.0 ? weight : weight+extra/mass_rate;
  if (!std::isfinite(blend)) return {StatusCode::numerical_failure,kTransportNumerical};
  out = {blend,conductance,extra};
  return {};
}

Status prepare_cartesian_mixture_face(
    const CartesianKernelPlan& plan, Span<const ConstFieldView> independent,
    ConstFieldView thermal_coordinate, CartesianAxis axis, Int3 face,
    double mass_rate, double physical_diffusion, MixtureFaceTransport& out,
    bool allow_upwind, MixtureFlatStencilPolicy flat) noexcept {
  return mixture_face_impl(false,plan,independent,thermal_coordinate,axis,face,
                           mass_rate,physical_diffusion,out,allow_upwind,flat);
}

Status prepare_cartesian_mixture_transport(
    const CartesianKernelPlan& plan, Span<const ConstFieldView> independent,
    ConstFieldView thermal_coordinate, ConstFieldView mass_diffusivity,
    ConstFaceFluxView flux, FaceFluxView workspace,
    RevisionToken linearization, MixtureTransportFaces& out,
    const IbmEquationInterfacePlan* immersed, MixtureFlatStencilPolicy flat,
    bool zero_diffusion_bound) noexcept {
  const auto cells = plan.cells();
  if (plan.fingerprint() == 0U || linearization == 0U ||
      (flat != MixtureFlatStencilPolicy::ignore_roundoff &&
       flat != MixtureFlatStencilPolicy::upwind_constraint &&
       flat != MixtureFlatStencilPolicy::gradient_ratio) ||
      !detail::valid_flux_view(flux,cells,flux.revision) ||
      !detail::valid_flux_view(workspace,cells) ||
      !detail::valid_cell_view(mass_diffusivity,cells,0U,1U,1U) ||
      (thermal_coordinate.base &&
       !detail::valid_cell_view(thermal_coordinate,cells,0U,1U,2U)) ||
      (independent.size && independent.data == nullptr) ||
      (immersed && immersed->fingerprint() == 0U))
    return {StatusCode::invalid_plan,kTransportKernel};
  const std::array<ConstFaceFieldView,3> input{flux.x,flux.y,flux.z};
  const std::array<FaceFieldView,3> output{workspace.x,workspace.y,workspace.z};
  for (unsigned a = 0; a < 3; ++a) {
    for (unsigned b=0; b<a; ++b)
      if (detail::face_views_overlap(output[a],output[b]))
        return {StatusCode::invalid_plan,kTransportKernel};
    for (const auto& in : input)
      if (detail::face_views_overlap(output[a],in))
        return {StatusCode::invalid_plan,kTransportKernel};
    if (detail::cell_face_views_overlap(mass_diffusivity,output[a]) ||
        (thermal_coordinate.base &&
         detail::cell_face_views_overlap(thermal_coordinate,output[a])))
      return {StatusCode::invalid_plan,kTransportKernel};
    for (std::size_t s = 0; s < independent.size; ++s)
      if (!detail::valid_cell_view(independent.data[s],cells,0U,1U,2U) ||
          detail::cell_face_views_overlap(independent.data[s],output[a]))
        return {StatusCode::invalid_plan,kTransportKernel};
  }
  out = {};
  for (unsigned a = 0; a < 3; ++a) {
    const auto axis = static_cast<CartesianAxis>(a);
    const auto extent = output[a].extents;
    for (int z = 0; z < extent.z; ++z)
      for (int y = 0; y < extent.y; ++y)
        for (int x = 0; x < extent.x; ++x) {
          const Int3 face{x,y,z};
          const double mass_rate = input[a].unchecked(face);
          double imposed{};
          const int normal=a==0 ? x : a==1 ? y : z;
          if (mass_rate == 0.0 || plan.physical_inlet_material(a,normal) ||
              (immersed && immersed->prescribed_face_flux(axis,face,imposed))) {
            output[a].unchecked(face) = 0.0;
            continue;
          }
          // A coupled multicomponent law has no scalar lower bound.
          const double physical = zero_diffusion_bound ? 0. :
              detail::positive_transmissibility(plan,mass_diffusivity,axis,face);
          bool fluid_upstream=true;
          if (immersed) {
            const int first=mass_rate>0.0 ? -2 : -1;
            for (int offset=first; offset<=first+2; ++offset) {
              // Metric packets use an offset into their local sliced arrays.
              // IBM topology instead consumes true global cell coordinates.
              const auto begin = plan.patch_begin();
              Int3 global{face.x + begin.x, face.y + begin.y, face.z + begin.z};
              (a==0 ? global.x : a==1 ? global.y : global.z)+=offset;
              if (!immersed->topology_->is_fluid_stencil(global))
                fluid_upstream=false;
            }
          }
          if (!fluid_upstream) {
            // A missing upstream donor gives a first-order fluid-side face;
            // it never selects a gradient through a solid placeholder.
            const double lower_weight=detail::interpolate_face(plan,axis,normal,1.0,0.0);
            const double upwind=(mass_rate>0.0 ? 1.0-lower_weight : lower_weight)*std::abs(mass_rate);
            output[a].unchecked(face)=std::max(physical,upwind)-physical;
            continue;
          }
          MixtureFaceTransport transport;
          const auto status = mixture_face_impl(true,plan,independent,
              thermal_coordinate,axis,face,mass_rate,physical,transport,true,flat);
          if (!status) return status;
          output[a].unchecked(face) = transport.extra_diffusion;
        }
  }
  out = {as_const(workspace.x),as_const(workspace.y),as_const(workspace.z),
         flux.revision,linearization};
  return {};
}

namespace {
Status mixture_transport_face_rate(const CartesianKernelPlan& plan,
    const std::array<ConstFaceFieldView,3>& faces,
    const std::array<ConstFaceFieldView,3>& extra, ConstFieldView q,
    std::uint8_t component, ConstFieldView physical,
    CartesianAxis axis, Int3 face, double& value, const ConstFaceFieldView& supplied,
    const detail::ScalarDiffusionFaces* cached=nullptr) noexcept {
  const auto a = static_cast<unsigned>(axis);
  auto left = face;
  (a == 0 ? left.x : a == 1 ? left.y : left.z)--;
  const int normal = a == 0 ? face.x : a == 1 ? face.y : face.z;
  const double lo = q.unchecked(left,component);
  const double hi = q.unchecked(face,component);
  const double gamma = extra[a].unchecked(face);
  const double mass = faces[a].unchecked(face);
  if (physical.base) {
    const double diffusion = supplied.base ? 0. : cached ? cached->face(a,face)
        : detail::positive_transmissibility(plan,physical,axis,face);
    if (!std::isfinite(diffusion) || diffusion < 0.0)
      return {StatusCode::numerical_failure,kTransportNumerical};
    const double total = diffusion + gamma;
    const double weight = detail::interpolate_face(plan,axis,normal,1.0,0.0);
    // Anchor on the upwind value. At the upwind limit the downwind
    // coefficient vanishes before multiplication by a trace species.
    value = mass >= 0.0 ? mass*lo + (mass*(1.0-weight)-total)*(hi-lo)
                        : mass*hi + (mass*weight+total)*(lo-hi);
    if (supplied.base) value+=supplied.unchecked(face);
  } else {
    value = mass * detail::interpolate_face(plan,axis,normal,lo,hi) - gamma*(hi-lo);
  }
  return std::isfinite(value) && std::isfinite(gamma) && gamma >= 0.0
      ? Status{} : Status{StatusCode::numerical_failure,kTransportNumerical};
}

Status mixture_divergence(
    const CartesianKernelPlan& plan, const MixtureTransportFaces& mixture,
    ConstFaceFluxView flux, const KernelInvocation& invocation,
    ConstFieldView physical,const detail::ScalarDiffusionFaces* cached=nullptr,
    Span<const std::uint8_t> activity={}) noexcept {
  const auto cells = plan.cells();
  if (plan.fingerprint() == 0U || mixture.linearization == 0U ||
      mixture.face_flux != flux.revision ||
      invocation.required_face_flux_revision != flux.revision ||
      !detail::valid_flux_view(flux,cells,flux.revision) ||
      !detail::valid_kernel_box(invocation.box,cells) ||
      invocation.reads.size != 1U || invocation.reads.data == nullptr ||
      invocation.writes.size != 1U || invocation.writes.data == nullptr ||
      invocation.component_count != 1U ||
      (activity.size && (!activity.data ||
          activity.size != std::size_t(cells.x)*cells.y*cells.z)))
    return {StatusCode::invalid_plan,kTransportKernel};
  const auto q = invocation.reads.data[0];
  const auto result = invocation.writes.data[0];
  if (!detail::valid_cell_view(q,cells,invocation.read_component_begin,1U,1U) ||
      !detail::valid_cell_view(result,cells,invocation.write_component_begin,1U) ||
      detail::field_views_overlap(q,as_const(result)) ||
      (physical.base && (!detail::valid_cell_view(physical,cells,0U,1U,1U) ||
                        detail::field_views_overlap(physical,as_const(result)))))
    return {StatusCode::invalid_plan,kTransportKernel};
  const std::array<ConstFaceFieldView,3> faces{flux.x,flux.y,flux.z};
  const std::array<ConstFaceFieldView,3> extra{mixture.x,mixture.y,mixture.z};
  for (unsigned a = 0; a < 3; ++a)
    if (!detail::valid_equation_face_view(extra[a],static_cast<CartesianAxis>(a),cells) ||
        (mixture.species_flux[a].base && (!physical.base ||
            !detail::valid_equation_face_view(mixture.species_flux[a],static_cast<CartesianAxis>(a),cells) ||
            detail::cell_face_views_overlap(as_const(result),mixture.species_flux[a]))) ||
        bool(mixture.species_flux[a].base)!=bool(mixture.species_flux[0].base) ||
        detail::cell_face_views_overlap(as_const(result),extra[a]) ||
        detail::cell_face_views_overlap(as_const(result),faces[a]))
      return {StatusCode::invalid_plan,kTransportKernel};
  KernelCounters prepared{};
  if (invocation.counters) {
    prepared=*invocation.counters;
    const auto counted=detail::add_kernel_counters(&prepared,invocation.box,6U,
        physical.base ? 36U : 24U,1U);
    if (!counted) return counted;
  }
  // Solid rows have an identity constraint rather than a transport equation.
  // Clear their reused scratch explicitly; the shared-face cache invalidates
  // at inactive cells, keeping every fluid-side evaluation unchanged.
  if(activity.size) {
    const auto box=invocation.box;
    for(int z=box.begin.z;z<box.begin.z+box.cells.z;++z)
      for(int y=box.begin.y;y<box.begin.y+box.cells.y;++y)
        for(int x=box.begin.x;x<box.begin.x+box.cells.x;++x)
          if(activity.data[(std::size_t(z)*cells.y+y)*cells.x+x]==0U)
            result.unchecked({x,y,z},invocation.write_component_begin)=0.0;
  }
  const auto status=detail::shared_cell_faces(cells,invocation.box,activity,
      [&](CartesianAxis axis,Int3 face,double& value) -> Status {
        return mixture_transport_face_rate(plan,faces,extra,q,
            invocation.read_component_begin,physical,axis,face,value,
            mixture.species_flux[static_cast<unsigned>(axis)],cached);
      },
      [&](Int3 c,const std::array<double,6>& values) -> Status {
        long double divergence{};
        for (unsigned a = 0; a < 3; ++a)
          divergence += static_cast<long double>(values[2*a+1])-values[2*a];
        const double value = static_cast<double>(divergence/detail::cell_volume(plan,c));
        if (!std::isfinite(value)) return {StatusCode::numerical_failure,kTransportNumerical};
        result.unchecked(c,invocation.write_component_begin) = value;
        return {};
      });
  if (status && invocation.counters) *invocation.counters=prepared;
  return status;
}
} // namespace

Status cartesian_mixture_convection(
    const CartesianKernelPlan& plan, const MixtureTransportFaces& mixture,
    ConstFaceFluxView flux, const KernelInvocation& invocation) noexcept {
  return mixture_divergence(plan,mixture,flux,invocation,{});
}

Status cartesian_mixture_transport(
    const CartesianKernelPlan& plan, const MixtureTransportFaces& mixture,
    ConstFieldView mass_diffusivity, ConstFaceFluxView flux,
    const KernelInvocation& invocation) noexcept {
  if (!mass_diffusivity.base) return {StatusCode::invalid_plan,kTransportKernel};
  return mixture_divergence(plan,mixture,flux,invocation,mass_diffusivity);
}

Status detail::cached_mixture_transport(const CartesianKernelPlan& plan,
    const MixtureTransportFaces& mixture,const ScalarDiffusionFaces& cached,
    ConstFaceFluxView flux,const KernelInvocation& invocation,
    Span<const std::uint8_t> activity) noexcept {
  if(!cached.matches(plan,cached.material()))return {StatusCode::invalid_plan,kTransportKernel};
  return mixture_divergence(plan,mixture,flux,invocation,cached.material(),&cached,activity);
}

Status form_cartesian_mixture_transport_flux(
    const CartesianKernelPlan& plan, const MixtureTransportFaces& mixture,
    ConstFieldView physical, ConstFaceFluxView flux,
    ConstFieldView scalar, std::array<FaceFieldView,3> output) noexcept {
  const auto cells=plan.cells();
  if(plan.fingerprint()==0 || mixture.linearization==0 ||
      mixture.face_flux!=flux.revision || !detail::valid_flux_view(flux,cells,flux.revision) ||
      scalar.components!=1 || !detail::valid_cell_view(scalar,cells,0,1,1) ||
      physical.components!=1 || !detail::valid_cell_view(physical,cells,0,1,1))
    return {StatusCode::invalid_plan,kTransportKernel};
  const std::array<ConstFaceFieldView,3> faces{flux.x,flux.y,flux.z};
  const std::array<ConstFaceFieldView,3> extra{mixture.x,mixture.y,mixture.z};
  for(unsigned a=0;a<3;++a) {
    const auto axis=static_cast<CartesianAxis>(a);
    if(!detail::valid_equation_face_view(extra[a],axis,cells) ||
        (mixture.species_flux[a].base &&
         !detail::valid_equation_face_view(mixture.species_flux[a],axis,cells)) ||
        bool(mixture.species_flux[a].base)!=bool(mixture.species_flux[0].base) ||
        !detail::valid_equation_face_view(as_const(output[a]),axis,cells) ||
        detail::cell_face_views_overlap(scalar,as_const(output[a])) ||
        detail::cell_face_views_overlap(physical,as_const(output[a])))
      return {StatusCode::invalid_plan,kTransportKernel};
    for(unsigned b=0;b<3;++b)
      if(detail::face_views_overlap(output[a],faces[b]) ||
          detail::face_views_overlap(output[a],extra[b]) ||
          (mixture.species_flux[b].base && detail::face_views_overlap(output[a],mixture.species_flux[b])) ||
          (b<a && detail::face_views_overlap(output[a],output[b])))
        return {StatusCode::invalid_plan,kTransportKernel};
  }
  for(unsigned a=0;a<3;++a) {
    auto end=cells;++(a==0 ? end.x : a==1 ? end.y : end.z);
    for(int z=0;z<end.z;++z)for(int y=0;y<end.y;++y)for(int x=0;x<end.x;++x) {
      const Int3 face{x,y,z};double value{};
      const auto status=mixture_transport_face_rate(plan,faces,extra,scalar,0,
          physical,static_cast<CartesianAxis>(a),face,value,mixture.species_flux[a]);
      if(!status)return status;
      output[a].unchecked(face)=value;
    }
  }
  return {};
}

Status reconstruct_cartesian_convection_face(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFieldView transported, std::uint8_t component, CartesianAxis axis,
    Int3 face, double mass_rate, double& value) noexcept {
  const Int3 cells = plan.cells();
  const std::uint8_t required_ghost_width =
      scheme == ConvectionScheme::central2 ? 1U : 2U;
  const bool valid_face = [&]() noexcept {
    switch (axis) {
      case CartesianAxis::x:
        return face.x >= 0 && face.x <= cells.x && face.y >= 0 &&
               face.y < cells.y && face.z >= 0 && face.z < cells.z;
      case CartesianAxis::y:
        return face.x >= 0 && face.x < cells.x && face.y >= 0 &&
               face.y <= cells.y && face.z >= 0 && face.z < cells.z;
      case CartesianAxis::z:
        return face.x >= 0 && face.x < cells.x && face.y >= 0 &&
               face.y < cells.y && face.z >= 0 && face.z <= cells.z;
    }
    return false;
  }();
  if (plan.fingerprint() == 0U ||
      !case_id::known(scheme) ||
      !valid_face || !std::isfinite(mass_rate) ||
      !detail::valid_cell_view(transported, cells, component, 1U,
                               required_ghost_width))
    return {StatusCode::invalid_plan, kTransportKernel};

  const auto reconstruct = [&](auto uniform) noexcept {
    constexpr bool kUniform = decltype(uniform)::value;
    switch (axis) {
      case CartesianAxis::x:
        switch (scheme) {
          case ConvectionScheme::central2:
            return reconstructed_face<kUniform, 0U,
                                      ConvectionScheme::central2>(
                plan, transported, component, face, mass_rate);
          case ConvectionScheme::limited_central2:
            return reconstructed_face<kUniform, 0U,
                                      ConvectionScheme::limited_central2>(
                plan, transported, component, face, mass_rate);
          case ConvectionScheme::tvd2:
            return reconstructed_face<kUniform, 0U, ConvectionScheme::tvd2>(
                plan, transported, component, face, mass_rate);
        }
        break;
      case CartesianAxis::y:
        switch (scheme) {
          case ConvectionScheme::central2:
            return reconstructed_face<kUniform, 1U,
                                      ConvectionScheme::central2>(
                plan, transported, component, face, mass_rate);
          case ConvectionScheme::limited_central2:
            return reconstructed_face<kUniform, 1U,
                                      ConvectionScheme::limited_central2>(
                plan, transported, component, face, mass_rate);
          case ConvectionScheme::tvd2:
            return reconstructed_face<kUniform, 1U, ConvectionScheme::tvd2>(
                plan, transported, component, face, mass_rate);
        }
        break;
      case CartesianAxis::z:
        switch (scheme) {
          case ConvectionScheme::central2:
            return reconstructed_face<kUniform, 2U,
                                      ConvectionScheme::central2>(
                plan, transported, component, face, mass_rate);
          case ConvectionScheme::limited_central2:
            return reconstructed_face<kUniform, 2U,
                                      ConvectionScheme::limited_central2>(
                plan, transported, component, face, mass_rate);
          case ConvectionScheme::tvd2:
            return reconstructed_face<kUniform, 2U, ConvectionScheme::tvd2>(
                plan, transported, component, face, mass_rate);
        }
        break;
    }
    return std::numeric_limits<double>::quiet_NaN();
  };
  const double candidate =
      plan.geometry_kind() == GeometryKind::uniform
          ? reconstruct(std::true_type{})
          : reconstruct(std::false_type{});
  if (!std::isfinite(candidate))
    return {StatusCode::numerical_failure, kTransportNumerical};
  value = candidate;
  return {};
}

Status cartesian_target_convection(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView flux, const KernelInvocation& invocation) noexcept {
  if (flux.certificate.valid()) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  return cartesian_provisional_convection(plan, scheme, flux, invocation);
}

Status diagnose_cartesian_convection_point(
    const CartesianKernelPlan& plan, ConvectionScheme scheme,
    ConstFaceFluxView flux, ConstFieldView transported,
    std::uint8_t component, Int3 cell,
    ConvectionPointDiagnostic& diagnostic) noexcept {
  const std::uint8_t required_ghost_width =
      scheme == ConvectionScheme::central2 ? 1U : 2U;
  const Int3 cells = plan.cells();
  if (plan.fingerprint() == 0U ||
      !case_id::known(scheme) ||
      component >= transported.components || cell.x < 0 || cell.y < 0 ||
      cell.z < 0 || cell.x >= cells.x || cell.y >= cells.y ||
      cell.z >= cells.z ||
      !detail::valid_cell_view(transported, cells, component, 1U,
                               required_ghost_width) ||
      !detail::valid_flux_view(flux, cells, flux.revision) ||
      !flux.certificate.matches(flux)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  const bool uniform = plan.geometry_kind() == GeometryKind::uniform;
  switch (scheme) {
    case ConvectionScheme::central2:
      return uniform
                 ? diagnose_convection_geometry<
                       true, ConvectionScheme::central2>(
                       plan, flux, transported, component, cell, diagnostic)
                 : diagnose_convection_geometry<
                       false, ConvectionScheme::central2>(
                       plan, flux, transported, component, cell, diagnostic);
    case ConvectionScheme::limited_central2:
      return uniform
                 ? diagnose_convection_geometry<
                       true, ConvectionScheme::limited_central2>(
                       plan, flux, transported, component, cell, diagnostic)
                 : diagnose_convection_geometry<
                       false, ConvectionScheme::limited_central2>(
                       plan, flux, transported, component, cell, diagnostic);
    case ConvectionScheme::tvd2:
      return uniform
                 ? diagnose_convection_geometry<true,
                                                  ConvectionScheme::tvd2>(
                       plan, flux, transported, component, cell, diagnostic)
                 : diagnose_convection_geometry<false,
                                                  ConvectionScheme::tvd2>(
                       plan, flux, transported, component, cell, diagnostic);
  }
  return {StatusCode::invalid_plan, kTransportKernel};
}

Status cartesian_diffusion(const CartesianKernelPlan& plan,
                           ConstFieldView diffusivity,
                           const KernelInvocation& invocation) noexcept {
  if (!valid_transport_invocation(plan, invocation, 1U, false) ||
      invocation.required_face_flux_revision != 0U ||
      !detail::valid_cell_view(diffusivity, plan.cells(), 0U, 1U, 1U) ||
      detail::component_ranges_overlap(
          invocation.reads.data[0U], invocation.read_component_begin,
          invocation.component_count, invocation.writes.data[0U],
          invocation.write_component_begin, invocation.component_count) ||
      detail::component_ranges_overlap(
          diffusivity, 0U, 1U, invocation.writes.data[0U],
          invocation.write_component_begin, invocation.component_count)) {
    return {StatusCode::invalid_plan, kTransportKernel};
  }
  const ConstFieldView transported = invocation.reads.data[0U];
  const FieldView output = invocation.writes.data[0U];
  return plan.geometry_kind() == GeometryKind::uniform
             ? diffusion_kernel<true>(plan, diffusivity, invocation,
                                      transported, output)
             : diffusion_kernel<false>(plan, diffusivity, invocation,
                                       transported, output);
}

}  // namespace hundun
