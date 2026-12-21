// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "linsys_mg_plan_detail.hpp"

namespace hundun::mg {

std::uint64_t mix(std::uint64_t hash, std::uint64_t value) noexcept {
  hash ^= value;
  hash *= UINT64_C(1099511628211);
  return hash;
}

PlanFingerprint finish(std::uint64_t hash) noexcept {
  return hash == 0U ? PlanFingerprint{1U} : hash;
}

bool same_shape(Int3 left, Int3 right) noexcept {
  return left.x == right.x && left.y == right.y && left.z == right.z;
}

std::size_t cell_count(Int3 shape) noexcept {
  if (shape.x <= 0 || shape.y <= 0 || shape.z <= 0) {
    return 0U;
  }
  const std::size_t x = static_cast<std::size_t>(shape.x);
  const std::size_t y = static_cast<std::size_t>(shape.y);
  const std::size_t z = static_cast<std::size_t>(shape.z);
  if (x > std::numeric_limits<std::size_t>::max() / y ||
      x * y > std::numeric_limits<std::size_t>::max() / z) {
    return 0U;
  }
  return x * y * z;
}

bool valid_identity(LinearIdentity identity) noexcept {
  return identity.symbolic != 0U && identity.numeric != 0U &&
         identity.hierarchy != 0U && identity.workspace != 0U &&
         identity.fingerprint != 0U;
}

bool valid_boundary_pair(MgBoundaryKind minimum,
                         MgBoundaryKind maximum) noexcept {
  const bool min_periodic = minimum == MgBoundaryKind::periodic;
  const bool max_periodic = maximum == MgBoundaryKind::periodic;
  return min_periodic == max_periodic;
}

HaloTopology halo_topology(MgBoundarySet boundaries) noexcept {
  return {
      boundaries.x_min == MgBoundaryKind::periodic,
      boundaries.y_min == MgBoundaryKind::periodic,
      boundaries.z_min == MgBoundaryKind::periodic,
  };
}

bool valid_policy(MgHierarchyPolicy policy) noexcept {
  return std::isfinite(policy.anisotropy_threshold) &&
         policy.anisotropy_threshold > 1.0 &&
         std::isfinite(policy.coefficient_change_rebuild_ratio) &&
         policy.coefficient_change_rebuild_ratio >= 0.0 &&
         policy.pre_sweeps != 0U && policy.post_sweeps != 0U &&
         policy.maximum_levels >= 2U &&
         policy.maximum_levels <= detail::kMgMaximumLevels &&
         policy.coarse_sweeps != 0U && policy.minimum_coarse_extent >= 2U &&
         policy.line_relaxation_maximum_extent >= 2U &&
         (policy.point_smoother == MgPointSmootherKind::red_black ||
          policy.point_smoother == MgPointSmootherKind::chebyshev_jacobi) &&
         (policy.cycle == MgCycleKind::v_cycle ||
          policy.cycle == MgCycleKind::f_cycle) &&
         std::isfinite(policy.chebyshev_lower_spectrum_fraction) &&
         policy.chebyshev_lower_spectrum_fraction > 0.0 &&
         policy.chebyshev_lower_spectrum_fraction < 1.0 &&
         std::isfinite(policy.diagonal_shortcut_maximum_ratio) &&
         policy.diagonal_shortcut_maximum_ratio >= 0.0 &&
         policy.diagonal_shortcut_maximum_ratio < 1.0;
}

bool valid_operator_class(MgOperatorClass operator_class) noexcept {
  return operator_class == MgOperatorClass::general ||
         operator_class ==
             MgOperatorClass::symmetric_diagonally_dominant_m_matrix;
}

bool valid_correction_scaling(MgCorrectionScaling scaling) noexcept {
  return scaling == MgCorrectionScaling::residual_minimizing ||
         scaling == MgCorrectionScaling::unit_linear;
}

bool valid_smoother_configuration(const NativeCartesianMgSpec& spec) noexcept {
  return spec.policy.point_smoother != MgPointSmootherKind::chebyshev_jacobi ||
         spec.operator_class ==
             MgOperatorClass::symmetric_diagonally_dominant_m_matrix;
}

bool valid_field(ConstFieldView field, Int3 shape) noexcept {
  return field.base != nullptr && field.components == 1U &&
         same_shape(field.interior, shape) && field.ghosts.x >= 0 &&
         field.ghosts.y >= 0 && field.ghosts.z >= 0 &&
         field.stride_y >= static_cast<std::size_t>(shape.x) &&
         field.stride_z >=
             field.stride_y * static_cast<std::size_t>(shape.y) &&
         field.component_stride >=
             field.stride_z * static_cast<std::size_t>(shape.z) &&
         field.storage_identity != 0U && field.revision_domain != 0U;
}

bool valid_face(ConstFaceFieldView field, CartesianAxis axis,
                Int3 cells) noexcept {
  Int3 expected = cells;
  if (axis == CartesianAxis::x) {
    ++expected.x;
  } else if (axis == CartesianAxis::y) {
    ++expected.y;
  } else {
    ++expected.z;
  }
  return field.base != nullptr && field.axis == axis &&
         same_shape(field.extents, expected) &&
         field.stride_y >= static_cast<std::size_t>(expected.x) &&
         field.stride_z >=
             field.stride_y * static_cast<std::size_t>(expected.y) &&
         field.storage_identity != 0U && field.revision_domain != 0U;
}

bool finite_coefficients(MgCoefficientViews coefficients,
                         Int3 cells) noexcept {
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        const double value = coefficients.diagonal.unchecked({i, j, k}, 0U);
        if (!(value > 0.0) || !std::isfinite(value)) {
          return false;
        }
      }
    }
  }
  const auto finite_face = [](ConstFaceFieldView field) noexcept {
    for (std::int32_t k = 0; k < field.extents.z; ++k) {
      for (std::int32_t j = 0; j < field.extents.y; ++j) {
        for (std::int32_t i = 0; i < field.extents.x; ++i) {
          const double value = field.unchecked({i, j, k});
          if (value < 0.0 || !std::isfinite(value)) {
            return false;
          }
        }
      }
    }
    return true;
  };
  return finite_face(coefficients.x) && finite_face(coefficients.y) &&
         finite_face(coefficients.z);
}

bool valid_coefficients(MgCoefficientViews coefficients,
                        Int3 cells) noexcept {
  return valid_field(coefficients.diagonal, cells) &&
         valid_face(coefficients.x, CartesianAxis::x, cells) &&
         valid_face(coefficients.y, CartesianAxis::y, cells) &&
         valid_face(coefficients.z, CartesianAxis::z, cells) &&
         finite_coefficients(coefficients, cells);
}

bool valid_activity(MgDomainActivityView activity, Int3 cells) noexcept {
  const bool empty = activity.cells.size == 0U &&
                     activity.x_faces.size == 0U &&
                     activity.y_faces.size == 0U &&
                     activity.z_faces.size == 0U;
  if (empty) {
    return activity.local_fingerprint == 0U &&
           activity.collective_fingerprint == 0U;
  }
  const std::size_t cell_values = cell_count(cells);
  const std::size_t x_values = cell_count({cells.x + 1, cells.y, cells.z});
  const std::size_t y_values = cell_count({cells.x, cells.y + 1, cells.z});
  const std::size_t z_values = cell_count({cells.x, cells.y, cells.z + 1});
  if (activity.cells.data == nullptr || activity.x_faces.data == nullptr ||
      activity.y_faces.data == nullptr || activity.z_faces.data == nullptr ||
      activity.cells.size != cell_values ||
      activity.x_faces.size != x_values ||
      activity.y_faces.size != y_values ||
      activity.z_faces.size != z_values ||
      activity.local_fingerprint == 0U ||
      activity.collective_fingerprint == 0U) {
    return false;
  }
  const auto binary = [](Span<const std::uint8_t> values) noexcept {
    for (std::size_t index = 0U; index < values.size; ++index) {
      if (values.data[index] > 1U) return false;
    }
    return true;
  };
  if (!binary(activity.cells) || !binary(activity.x_faces) ||
      !binary(activity.y_faces) || !binary(activity.z_faces)) {
    return false;
  }
  const Int3 xe{cells.x + 1, cells.y, cells.z};
  const Int3 ye{cells.x, cells.y + 1, cells.z};
  const Int3 ze{cells.x, cells.y, cells.z + 1};
  const auto offset = [](Int3 shape, Int3 value) noexcept {
    return static_cast<std::size_t>(value.x) +
           static_cast<std::size_t>(shape.x) *
               (static_cast<std::size_t>(value.y) +
                static_cast<std::size_t>(shape.y) *
                    static_cast<std::size_t>(value.z));
  };
  for (std::int32_t k = 0; k < cells.z; ++k) {
    for (std::int32_t j = 0; j < cells.y; ++j) {
      for (std::int32_t i = 0; i < cells.x; ++i) {
        if (activity.cells.data[offset(cells, {i, j, k})] != 0U) continue;
        if (activity.x_faces.data[offset(xe, {i, j, k})] != 0U ||
            activity.x_faces.data[offset(xe, {i + 1, j, k})] != 0U ||
            activity.y_faces.data[offset(ye, {i, j, k})] != 0U ||
            activity.y_faces.data[offset(ye, {i, j + 1, k})] != 0U ||
            activity.z_faces.data[offset(ze, {i, j, k})] != 0U ||
            activity.z_faces.data[offset(ze, {i, j, k + 1})] != 0U) {
          return false;
        }
      }
    }
  }
  return true;
}

bool valid_services(MgRuntimeServices services,
                    LinearIdentity) noexcept {
  return services.finest_halo != nullptr && services.reductions != nullptr &&
         services.workspace != nullptr && services.finest_halo->ready() &&
         services.reductions->capacity() != 0U &&
         services.workspace->fingerprint() != 0U;
}

double axis_anisotropy(const AxisMetrics& metric) noexcept {
  const Span<const double> widths = metric.widths();
  if (widths.data == nullptr || widths.size == 0U) {
    return std::numeric_limits<double>::infinity();
  }
  double minimum = std::numeric_limits<double>::infinity();
  double maximum = 0.0;
  for (std::size_t index = 0U; index < widths.size; ++index) {
    minimum = std::min(minimum, widths.data[index]);
    maximum = std::max(maximum, widths.data[index]);
  }
  return minimum > 0.0 ? maximum / minimum
                       : std::numeric_limits<double>::infinity();
}

double axis_minimum_width(const AxisMetrics& metric) noexcept {
  const Span<const double> widths = metric.widths();
  double minimum = std::numeric_limits<double>::infinity();
  for (std::size_t index = 0U; index < widths.size; ++index) {
    minimum = std::min(minimum, widths.data[index]);
  }
  return minimum;
}

Strategy choose_strategy(const CartesianGeometryPlan& geometry,
                         MgHierarchyPolicy policy) noexcept {
  const double hx = axis_minimum_width(geometry.x());
  const double hy = axis_minimum_width(geometry.y());
  const double hz = axis_minimum_width(geometry.z());
  const double largest_minimum = std::max({hx, hy, hz});
  const bool strong_x =
      axis_anisotropy(geometry.x()) >= policy.anisotropy_threshold ||
      largest_minimum / hx >= policy.anisotropy_threshold;
  const bool strong_y =
      axis_anisotropy(geometry.y()) >= policy.anisotropy_threshold ||
      largest_minimum / hy >= policy.anisotropy_threshold;
  const bool strong_z =
      axis_anisotropy(geometry.z()) >= policy.anisotropy_threshold ||
      largest_minimum / hz >= policy.anisotropy_threshold;
  const std::uint8_t strong =
      (strong_x ? detail::kMgAxisX : 0U) |
      (strong_y ? detail::kMgAxisY : 0U) |
      (strong_z ? detail::kMgAxisZ : 0U);
  switch (strong) {
    case detail::kMgAxisX:
      return {CoarseningKind::semi_yz,
              detail::kMgAxisY | detail::kMgAxisZ, strong};
    case detail::kMgAxisY:
      return {CoarseningKind::semi_xz,
              detail::kMgAxisX | detail::kMgAxisZ, strong};
    case detail::kMgAxisZ:
      return {CoarseningKind::semi_xy,
              detail::kMgAxisX | detail::kMgAxisY, strong};
    case detail::kMgAxisX | detail::kMgAxisY:
      return {CoarseningKind::z_only, detail::kMgAxisZ, strong};
    case detail::kMgAxisX | detail::kMgAxisZ:
      return {CoarseningKind::y_only, detail::kMgAxisY, strong};
    case detail::kMgAxisY | detail::kMgAxisZ:
      return {CoarseningKind::x_only, detail::kMgAxisX, strong};
    default:
      return {};
  }
}

PlanFingerprint structural_contract(const NativeCartesianMgSpec& spec,
                                    Strategy strategy) noexcept {
  std::uint64_t hash = UINT64_C(1469598103934665603);
  hash = mix(hash, spec.geometry == nullptr ? 0U : spec.geometry->fingerprint());
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.x_min));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.x_max));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.y_min));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.y_max));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.z_min));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.z_max));
  hash = mix(hash, static_cast<std::uint64_t>(spec.null_space));
  hash = mix(hash, static_cast<std::uint64_t>(spec.operator_class));
  if (spec.correction_scaling != MgCorrectionScaling::residual_minimizing) {
      hash = mix(hash, UINT64_C(0x6d675f756e69745f));
      hash = mix(hash, static_cast<std::uint64_t>(spec.correction_scaling));
  }
  hash = mix(hash, static_cast<std::uint64_t>(spec.policy.point_smoother));
  hash = mix(hash, static_cast<std::uint64_t>(spec.policy.cycle));
  if (spec.policy.diagonal_shortcut_maximum_ratio != 0.0) {
    std::uint64_t bits = 0U;
    std::memcpy(&bits, &spec.policy.diagonal_shortcut_maximum_ratio, sizeof(bits));
    hash = mix(hash, bits);
  }
  hash = mix(hash, static_cast<std::uint64_t>(strategy.coarsening));
  hash = mix(hash, strategy.line_mask);
  hash = mix(hash, spec.policy.pre_sweeps);
  hash = mix(hash, spec.policy.post_sweeps);
  hash = mix(hash, spec.policy.maximum_levels);
  hash = mix(hash, spec.policy.coarse_sweeps);
  hash = mix(hash, spec.policy.minimum_coarse_extent);
  hash = mix(hash, spec.policy.line_relaxation_maximum_extent);
  hash = mix(hash, spec.activity.collective_fingerprint);
  std::uint64_t threshold_bits = 0U;
  std::uint64_t rebuild_bits = 0U;
  static_assert(sizeof(threshold_bits) == sizeof(double));
  std::memcpy(&threshold_bits, &spec.policy.anisotropy_threshold,
              sizeof(threshold_bits));
  std::memcpy(&rebuild_bits,
              &spec.policy.coefficient_change_rebuild_ratio,
              sizeof(rebuild_bits));
  hash = mix(hash, threshold_bits);
  hash = mix(hash, rebuild_bits);
  std::uint64_t chebyshev_fraction_bits = 0U;
  std::memcpy(&chebyshev_fraction_bits,
              &spec.policy.chebyshev_lower_spectrum_fraction,
              sizeof(chebyshev_fraction_bits));
  hash = mix(hash, chebyshev_fraction_bits);
  return finish(hash);
}

PlanFingerprint public_symbolic_fingerprint(
    const NativeCartesianMgSpec& spec, Strategy strategy) noexcept {
  std::uint64_t hash = UINT64_C(1469598103934665603);
  hash = mix(hash, spec.geometry->fingerprint());
  hash = mix(hash, spec.identity.symbolic);
  hash = mix(hash, static_cast<std::uint64_t>(spec.operator_class));
  if (spec.correction_scaling != MgCorrectionScaling::residual_minimizing) {
    hash = mix(hash, UINT64_C(0x6d675f756e69745f));
    hash = mix(hash, static_cast<std::uint64_t>(spec.correction_scaling));
  }
  hash = mix(hash, static_cast<std::uint64_t>(spec.policy.point_smoother));
  hash = mix(hash, static_cast<std::uint64_t>(spec.policy.cycle));
  if (spec.policy.diagonal_shortcut_maximum_ratio != 0.0) {
    std::uint64_t bits = 0U;
    std::memcpy(&bits, &spec.policy.diagonal_shortcut_maximum_ratio, sizeof(bits));
    hash = mix(hash, bits);
  }
  hash = mix(hash, spec.policy.pre_sweeps);
  hash = mix(hash, spec.policy.post_sweeps);
  std::uint64_t fraction_bits = 0U;
  std::memcpy(&fraction_bits,
              &spec.policy.chebyshev_lower_spectrum_fraction,
              sizeof(fraction_bits));
  hash = mix(hash, fraction_bits);
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.x_min));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.x_max));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.y_min));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.y_max));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.z_min));
  hash = mix(hash, static_cast<std::uint64_t>(spec.boundaries.z_max));
  hash = mix(hash, static_cast<std::uint64_t>(strategy.coarsening));
  hash = mix(hash, spec.activity.collective_fingerprint);
  return finish(hash);
}

PlanFingerprint make_numeric_fingerprint(MgCoefficientIdentity identity,
                                         PlanFingerprint symbolic) noexcept {
  return finish(mix(mix(mix(UINT64_C(1469598103934665603), symbolic),
                        identity.revision),
                    identity.fingerprint));
}

PlanFingerprint make_hierarchy_fingerprint(
    PlanFingerprint symbolic, MgCoefficientIdentity identity,
    RevisionToken generation) noexcept {
  return finish(mix(mix(mix(UINT64_C(1469598103934665603), symbolic),
                        identity.fingerprint),
                    generation));
}

PlanFingerprint make_collective_preconditioner_fingerprint(
    PlanFingerprint symbolic, RevisionToken generation,
    std::uint64_t numeric_refreshes) noexcept {
  return finish(mix(mix(mix(UINT64_C(1469598103934665603), symbolic),
                        generation),
                    numeric_refreshes));
}

Status validate_compile(const NativeCartesianMgSpec& spec,
                        MgRuntimeServices services,
                        MgCoefficientViews coefficients,
                        Strategy& strategy) noexcept {
  if (spec.communicator == MPI_COMM_NULL || spec.geometry == nullptr ||
      !same_shape(spec.patch.cells, coefficients.diagonal.interior) ||
      !valid_identity(spec.identity) || spec.coefficients.revision == 0U ||
      spec.coefficients.fingerprint == 0U ||
      !std::isfinite(spec.coefficients.maximum_relative_change) ||
      spec.coefficients.maximum_relative_change < 0.0 ||
      !valid_policy(spec.policy) ||
      !valid_operator_class(spec.operator_class) ||
      !valid_correction_scaling(spec.correction_scaling) ||
      !valid_smoother_configuration(spec) ||
      !valid_boundary_pair(spec.boundaries.x_min, spec.boundaries.x_max) ||
      !valid_boundary_pair(spec.boundaries.y_min, spec.boundaries.y_max) ||
      !valid_boundary_pair(spec.boundaries.z_min, spec.boundaries.z_max) ||
      !valid_services(services, spec.identity) ||
      !valid_coefficients(coefficients, spec.patch.cells) ||
      !valid_activity(spec.activity, spec.patch.cells)) {
      return {StatusCode::invalid_plan, kMgPlan};
  }
  strategy = choose_strategy(*spec.geometry, spec.policy);
  return {};
}

bool increment(std::uint64_t current, std::uint64_t& next) noexcept {
  if (current == std::numeric_limits<std::uint64_t>::max()) {
    return false;
  }
  next = current + 1U;
  return true;
}

bool valid_status_code(StatusCode code) noexcept {
  return static_cast<std::uint16_t>(code) <=
         static_cast<std::uint16_t>(StatusCode::io_failure);
}

Status raw_consensus(MPI_Comm communicator, Status local,
                     int* lowest) noexcept {
  if (communicator == MPI_COMM_NULL) {
    return local ? Status{StatusCode::invalid_plan, kMgPlan} : local;
  }
  if (!valid_status_code(local.code)) {
    local = {StatusCode::invalid_plan, kMgPlan};
  }
  int rank = 0;
  int size = 0;
  if (MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS ||
      MPI_Comm_size(communicator, &size) != MPI_SUCCESS || size <= 0) {
    if (lowest != nullptr) *lowest = -1;
    return {StatusCode::mpi_failure, kMgCollective};
  }
  const int candidate = local ? size : rank;
  int selected = size;
  if (MPI_Allreduce(&candidate, &selected, 1, MPI_INT, MPI_MIN,
                    communicator) != MPI_SUCCESS) {
    if (lowest != nullptr) *lowest = -1;
    return {StatusCode::mpi_failure, kMgCollective};
  }
  if (selected == size) {
    if (lowest != nullptr) *lowest = -1;
    return {};
  }
  std::uint64_t wire[2]{};
  if (rank == selected) {
    wire[0] = static_cast<std::uint64_t>(local.code);
    wire[1] = local.detail;
  }
  if (MPI_Bcast(wire, 2, MPI_UINT64_T, selected, communicator) !=
          MPI_SUCCESS ||
      wire[0] > static_cast<std::uint64_t>(StatusCode::io_failure) ||
      wire[1] > std::numeric_limits<std::uint32_t>::max()) {
    if (lowest != nullptr) *lowest = -1;
    return {StatusCode::mpi_failure, kMgCollective};
  }
  if (lowest != nullptr) *lowest = selected;
  return {static_cast<StatusCode>(wire[0]),
          static_cast<std::uint32_t>(wire[1])};
}

Status validate_runtime_communicators(const NativeCartesianMgSpec& spec,
                                      MgRuntimeServices services) noexcept {
  Status local = services.reductions == nullptr ||
                         services.workspace == nullptr ||
                         services.finest_halo == nullptr
                     ? Status{StatusCode::invalid_plan, kMgPlan}
                     : services.reductions->validate_communicator(
                           spec.communicator);
  if (!local) return local;
  const MgWorkspaceRequirements& requirements =
      services.workspace->requirements();
  if (requirements.level_count < 2U ||
      services.level_halos.size + 1U != requirements.level_count ||
      services.workspace->level(0U, MgWorkspaceSlot::solution).base ==
          nullptr) {
    return {StatusCode::invalid_plan, kMgPlan};
  }
  const FieldView workspace_field =
      services.workspace->level(0U, MgWorkspaceSlot::solution);
  const std::array<HaloFieldSpec, 1U> fields{{
      {workspace_field.field, 1U, 1U},
  }};
  const HaloTopology topology = halo_topology(spec.boundaries);
  local = services.finest_halo->validate_contract(
      spec.communicator, requirements.levels[0U].patch,
      {fields.data(), fields.size()}, topology);
  if (!local) return local;
  for (std::size_t level = 1U; level < requirements.level_count; ++level) {
    if (services.level_halos.data == nullptr ||
        services.level_halos.data[level - 1U] == nullptr) {
      return {StatusCode::invalid_plan, kMgPlan};
    }
    local = services.level_halos.data[level - 1U]->validate_contract(
        spec.communicator, requirements.levels[level].patch,
        {fields.data(), fields.size()}, topology);
    if (!local) return local;
  }
  return {};
}

}  // namespace hundun::mg
