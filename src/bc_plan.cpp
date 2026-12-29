// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_plan_parts.hpp"
#include "data_terminal_audit.h"

namespace hundun {

using plan_detail::boundary_first_ghost_cell;
using plan_detail::boundary_owner_cell;
using plan_detail::kProductBinding;
using plan_detail::kProductCollective;
using plan_detail::local_pressure_outlet_closure;
using plan_detail::product_candidate_boundary_supported;
using plan_detail::resolve_static_boundary_values;

namespace {

const BoundaryIndexSpan* scalar_boundary_span(
    const BoundaryPlan& boundary, CartesianFace face,
    FieldId field) noexcept {
  const Span<const BoundaryIndexSpan> spans = boundary.spans();
  for (std::size_t index = 0U; index < spans.size; ++index) {
    const BoundaryIndexSpan& span = spans.data[index];
    if (span.stage == BoundaryStage::scalar && span.face == face &&
        span.field == field)
      return &span;
  }
  return nullptr;
}

Real3 boundary_outward_normal(CartesianFace face) noexcept {
  switch (face) {
    case CartesianFace::x_min:
      return {-1.0, 0.0, 0.0};
    case CartesianFace::x_max:
      return {1.0, 0.0, 0.0};
    case CartesianFace::y_min:
      return {0.0, -1.0, 0.0};
    case CartesianFace::y_max:
      return {0.0, 1.0, 0.0};
    case CartesianFace::z_min:
      return {0.0, 0.0, -1.0};
    case CartesianFace::z_max:
      return {0.0, 0.0, 1.0};
  }
  return {};
}

double boundary_face_area(const CartesianGeometryPlan& geometry,
                          const MeshPatch& patch, CartesianFace face,
                          Int3 owner) noexcept {
  const Int3 global{patch.begin.x + owner.x, patch.begin.y + owner.y,
                    patch.begin.z + owner.z};
  const Span<const double> dx = geometry.x().widths();
  const Span<const double> dy = geometry.y().widths();
  const Span<const double> dz = geometry.z().widths();
  if (global.x < 0 || global.y < 0 || global.z < 0 ||
      static_cast<std::size_t>(global.x) >= dx.size ||
      static_cast<std::size_t>(global.y) >= dy.size ||
      static_cast<std::size_t>(global.z) >= dz.size)
    return std::numeric_limits<double>::quiet_NaN();
  if (face == CartesianFace::x_min || face == CartesianFace::x_max)
    return dy.data[global.y] * dz.data[global.z];
  if (face == CartesianFace::y_min || face == CartesianFace::y_max)
    return dx.data[global.x] * dz.data[global.z];
  return dx.data[global.x] * dy.data[global.y];
}

double vector_dot(Real3 left, Real3 right) noexcept {
  return left.x * right.x + left.y * right.y + left.z * right.z;
}

}  // namespace

namespace plan_detail {

bool product_candidate_boundary_supported(
    const BoundaryPlan& boundary) noexcept {
  if (boundary.pressure_reference() !=
      PressureReferenceKind::boundary_absolute)
    return false;
  for (std::size_t index = 0U; index < 6U; ++index) {
    const BoundaryFacePlan* face = nullptr;
    if (!boundary.face(static_cast<CartesianFace>(index), face) ||
        face == nullptr)
      return false;
    switch (face->flow_kind) {
      case BoundaryKind::velocity_inlet:
      case BoundaryKind::mass_flow_inlet:
      case BoundaryKind::pressure_outlet:
      case BoundaryKind::zero_gradient_mass_outlet:
      case BoundaryKind::no_slip_wall:
      case BoundaryKind::moving_wall:
      case BoundaryKind::slip:
      case BoundaryKind::symmetry:
      case BoundaryKind::periodic:
        break;
      case BoundaryKind::none:
      case BoundaryKind::static_state_inlet:
      case BoundaryKind::total_state_inlet:
      case BoundaryKind::nscbc_inlet:
      case BoundaryKind::nscbc_outlet:
      case BoundaryKind::adiabatic_wall:
      case BoundaryKind::isothermal_wall:
      case BoundaryKind::heat_flux_wall:
        return false;
    }
  }
  return true;
}

Int3 boundary_owner_cell(CartesianFace face, Int3 cells,
                         std::int32_t inner,
                         std::int32_t outer) noexcept {
  switch (face) {
    case CartesianFace::x_min:
      return {0, inner, outer};
    case CartesianFace::x_max:
      return {cells.x - 1, inner, outer};
    case CartesianFace::y_min:
      return {inner, 0, outer};
    case CartesianFace::y_max:
      return {inner, cells.y - 1, outer};
    case CartesianFace::z_min:
      return {inner, outer, 0};
    case CartesianFace::z_max:
      return {inner, outer, cells.z - 1};
  }
  return {};
}

Int3 boundary_first_ghost_cell(CartesianFace face, Int3 cells,
                               std::int32_t inner,
                               std::int32_t outer) noexcept {
  switch (face) {
    case CartesianFace::x_min:
      return {-1, inner, outer};
    case CartesianFace::x_max:
      return {cells.x, inner, outer};
    case CartesianFace::y_min:
      return {inner, -1, outer};
    case CartesianFace::y_max:
      return {inner, cells.y, outer};
    case CartesianFace::z_min:
      return {inner, outer, -1};
    case CartesianFace::z_max:
      return {inner, outer, cells.z};
  }
  return {};
}

Status local_pressure_outlet_closure(
    const BoundaryPlan& boundary,
    const std::array<BoundaryFaceSpec, 6U>& boundary_specs,
    ConstFieldView pressure_perturbation, double pressure_reference,
    double& maximum, std::uint64_t& samples) noexcept {
  maximum = 0.0;
  samples = 0U;
  const Int3 cells = boundary.local_cells();
  if (pressure_perturbation.base == nullptr ||
      pressure_perturbation.field != boundary.pressure_field() ||
      pressure_perturbation.components != 1U ||
      pressure_perturbation.interior.x != cells.x ||
      pressure_perturbation.interior.y != cells.y ||
      pressure_perturbation.interior.z != cells.z ||
      pressure_perturbation.ghosts.x < 1 ||
      pressure_perturbation.ghosts.y < 1 ||
      pressure_perturbation.ghosts.z < 1 ||
      !std::isfinite(pressure_reference) || pressure_reference <= 0.0) {
    return {StatusCode::invalid_plan, kProductBinding};
  }
  const Span<const BoundaryIndexSpan> spans = boundary.spans();
  for (std::size_t span_index = 0U; span_index < spans.size; ++span_index) {
    const BoundaryIndexSpan& span = spans.data[span_index];
    if (span.stage != BoundaryStage::pressure) continue;
    const std::size_t face_index = static_cast<std::size_t>(span.face);
    if (face_index >= boundary_specs.size())
      return {StatusCode::invalid_plan, kProductBinding};
    const BoundaryFaceSpec& spec = boundary_specs[face_index];
    if (!is_candidate_transport_outlet(spec.flow_kind)) continue;
    const bool neumann =
        spec.flow_kind == BoundaryKind::zero_gradient_mass_outlet;
    if (span.relation != (neumann ? BoundaryRelation::zero_gradient
                                 : BoundaryRelation::dirichlet) ||
        span.value_source != (neumann ? BoundaryValueSource::none
                                     : BoundaryValueSource::resolved_scalar) ||
        span.field != pressure_perturbation.field ||
        span.component_begin != 0U || span.component_count != 1U ||
        !std::isfinite(spec.pressure) || spec.pressure <= 0.0) {
      return {StatusCode::invalid_plan, kProductBinding};
    }
    for (std::uint32_t outer = 0U; outer < span.tangent_outer_count;
         ++outer) {
      for (std::uint32_t inner = 0U; inner < span.tangent_inner_count;
           ++inner) {
        const Int3 owner = boundary_owner_cell(
            span.face, cells, static_cast<std::int32_t>(inner),
            static_cast<std::int32_t>(outer));
        const Int3 ghost = boundary_first_ghost_cell(
            span.face, cells, static_cast<std::int32_t>(inner),
            static_cast<std::int32_t>(outer));
        const double face_absolute_pressure =
            pressure_reference +
            0.5 * (pressure_perturbation.unchecked(owner, 0U) +
                   pressure_perturbation.unchecked(ghost, 0U));
        double residual = 0.0;
        // The Neumann outlet declares an EOS reference, not a fixed face
        // pressure. Audit its actual ghost/owner equality; do not invent a
        // Dirichlet sample or bypass the mandatory open-boundary witness.
        const double observed = neumann
            ? pressure_reference + pressure_perturbation.unchecked(ghost, 0U)
            : face_absolute_pressure;
        const double target = neumann
            ? pressure_reference + pressure_perturbation.unchecked(owner, 0U)
            : spec.pressure;
        if (hf_reference_common_terminal_outlet_v1(
                observed, target, &residual) != 0)
          return {StatusCode::numerical_failure, kProductBinding};
        maximum = std::max(maximum, residual);
        if (samples == std::numeric_limits<std::uint64_t>::max())
          return {StatusCode::invalid_plan, kProductBinding};
        ++samples;
      }
    }
  }
  return {};
}

Status resolve_static_boundary_values(
    MPI_Comm communicator, const BoundaryPlan& boundary,
    const std::array<BoundaryFaceSpec, 6U>& boundary_specs,
    detail::CompiledPatchInlets& patch_inlets,
    const CartesianGeometryPlan& geometry, MeshPatch patch,
    const ThermodynamicsPlan& thermodynamics, double pressure_reference,
    ConstFieldView density, ConstFieldView velocity, ConstFieldView enthalpy,
    Span<const ConstFieldView> species,
    Span<const ConstFieldView> passive,
    Span<double> composition, std::vector<double>& scalars,
    std::vector<Real3>& vectors,
    std::vector<double>& normal_gradients,
    bool resolve_vectors, Status prerequisite, ConstFieldView pressure) noexcept {
  if (communicator == MPI_COMM_NULL)
    return {StatusCode::invalid_plan, kProductBinding};
  Status local = prerequisite;
  if (local &&
      (!std::isfinite(pressure_reference) || pressure_reference <= 0.0 ||
       species.size != thermodynamics.independent_species_count() ||
       composition.size != species.size ||
       scalars.size() != boundary.resolved_scalar_count() ||
       vectors.size() != boundary.resolved_vector_count() ||
       normal_gradients.size() !=
           boundary.resolved_normal_gradient_count()))
    local = {StatusCode::invalid_plan, kProductBinding};

  // A prescribed Neumann heat flux is eliminated into the equation source.
  // Ghosts represent its homogeneous linear operator, keeping exterior EOS
  // samples at the owner state. The physical q remains in EnthalpyEquationPlan
  // and is applied by every energy residual, transport rate and boundary audit.
  if (local && !normal_gradients.empty()) {
    const auto gradient_spans = boundary.spans();
    for (std::size_t index = 0; index < gradient_spans.size; ++index) {
      const auto& span = gradient_spans.data[index];
      if (span.value_source != BoundaryValueSource::resolved_normal_gradient) continue;
      if (span.stage != BoundaryStage::enthalpy ||
          span.parameter >= boundary.heat_flux_targets().size ||
          span.resolved_begin > normal_gradients.size() ||
          span.resolved_stride > normal_gradients.size() - span.resolved_begin) {
        local = {StatusCode::invalid_plan, kProductBinding};
        break;
      }
      std::fill_n(normal_gradients.data() + span.resolved_begin, span.resolved_stride, 0.0);
    }
  }

  const Span<const BoundaryIndexSpan> spans = boundary.spans();
  const Span<const double> temperatures = boundary.temperature_targets();
  const Span<const double> backflow_temperatures =
      boundary.backflow_temperature_targets();
  const Span<const double> scalar_targets = boundary.scalar_targets();
  const Span<const double> scalar_backflow_targets =
      boundary.scalar_backflow_targets();
  const auto resolve_scalars = [&]() noexcept {
    if (!local) return;
    for (std::size_t span_index = 0U;
         span_index < spans.size && local; ++span_index) {
      const BoundaryIndexSpan& span = spans.data[span_index];
      if (span.value_source != BoundaryValueSource::resolved_scalar)
        continue;
      const std::size_t begin = span.resolved_begin;
      const std::size_t count = span.resolved_stride;
      if (begin > scalars.size() || count > scalars.size() - begin ||
          span.parameter >= boundary.parameter_count()) {
        local = {StatusCode::invalid_plan, kProductBinding};
        break;
      }
      if (span.stage == BoundaryStage::pressure) {
        double perturbation = 0.0;
        const Status resolved = boundary.pressure_perturbation_target(
            span.face, pressure_reference, perturbation);
        if (!resolved) {
          local = resolved;
          break;
        }
        std::fill_n(scalars.data() + begin, count, perturbation);
        continue;
      }
      if (span.stage == BoundaryStage::scalar) {
        const BoundaryFacePlan* face_plan = nullptr;
        const std::size_t face_index =
            static_cast<std::size_t>(span.face);
        const auto& membership = patch_inlets.face_patch[face_index];
        const bool external_patch_inlet = !membership.empty();
        const bool conditional_backflow =
            face_index < boundary_specs.size() &&
            boundary.face(span.face, face_plan) && face_plan != nullptr &&
            face_plan->flow_kind == BoundaryKind::pressure_outlet &&
            boundary_specs[face_index].allow_backflow;
        ConstFieldView transported_scalar;
        std::size_t transported_index = 0U;
        bool transported_species = true;
        for (std::size_t candidate = 0U; candidate < species.size;
             ++candidate)
          if (species.data[candidate].field == span.field) {
            transported_scalar = species.data[candidate];
            transported_index = candidate;
            break;
          }
        if (transported_scalar.base == nullptr) {
          transported_species = false;
          for (std::size_t candidate = 0U; candidate < passive.size;
               ++candidate)
            if (passive.data[candidate].field == span.field) {
              transported_scalar = passive.data[candidate];
              transported_index = candidate;
              break;
            }
        }
        if ((!conditional_backflow && !external_patch_inlet) ||
            transported_scalar.base == nullptr ||
            (conditional_backflow &&
             span.parameter >= scalar_backflow_targets.size) ||
            (external_patch_inlet && span.parameter >= scalar_targets.size)) {
          local = {StatusCode::invalid_plan, kProductBinding};
          break;
        }
        const Real3 outward = boundary_outward_normal(span.face);
        for (std::uint32_t outer = 0U;
             outer < span.tangent_outer_count && local; ++outer) {
          for (std::uint32_t inner = 0U;
               inner < span.tangent_inner_count; ++inner) {
            const std::size_t face_cell =
                static_cast<std::size_t>(outer) *
                    span.tangent_inner_count +
                inner;
            if (external_patch_inlet) {
              const auto patch_index = membership[face_cell];
              if (patch_index < 0) {
                scalars[begin + face_cell] =
                    scalar_targets.data[span.parameter];
              } else {
                const std::size_t index = static_cast<std::size_t>(patch_index);
                const auto& target = transported_species
                    ? patch_inlets.independent_species[index]
                    : patch_inlets.passive_scalars[index];
                if (transported_index >= target.size()) {
                  local = {StatusCode::invalid_plan, kProductBinding};
                  break;
                }
                scalars[begin + face_cell] = target[transported_index];
              }
              continue;
            }
            const Int3 owner = boundary_owner_cell(
                span.face, boundary.local_cells(),
                static_cast<std::int32_t>(inner),
                static_cast<std::int32_t>(outer));
            const Real3 owner_velocity{
                velocity.unchecked(owner, 0U),
                velocity.unchecked(owner, 1U),
                velocity.unchecked(owner, 2U)};
            const bool backflow =
                vector_dot(owner_velocity, outward) < 0.0;
            scalars[begin + face_cell] =
                backflow
                    ? scalar_backflow_targets.data[span.parameter]
                    : transported_scalar.unchecked(owner, 0U);
          }
        }
        continue;
      }
      if (span.stage != BoundaryStage::enthalpy ||
          span.parameter >= temperatures.size) {
        local = {StatusCode::invalid_plan, kProductBinding};
        break;
      }

      const BoundaryFacePlan* face_plan = nullptr;
      if (!boundary.face(span.face, face_plan) || face_plan == nullptr) {
        local = {StatusCode::invalid_plan, kProductBinding};
        break;
      }
      const bool conditional_backflow =
          face_plan->flow_kind == BoundaryKind::pressure_outlet &&
          boundary_specs[static_cast<std::size_t>(span.face)].allow_backflow;
      const Real3 outward = boundary_outward_normal(span.face);

      for (std::uint32_t outer = 0U;
           outer < span.tangent_outer_count && local; ++outer) {
        for (std::uint32_t inner = 0U;
             inner < span.tangent_inner_count; ++inner) {
          const std::size_t face_cell =
              static_cast<std::size_t>(outer) * span.tangent_inner_count +
              inner;
          const auto& membership = patch_inlets.face_patch[
              static_cast<std::size_t>(span.face)];
          if (!membership.empty() && membership[face_cell] >= 0) {
            scalars[begin + face_cell] = patch_inlets.inlet_enthalpy[
                static_cast<std::size_t>(membership[face_cell])];
            continue;
          }
          if (face_plan->has_wall_inlets) {
            // The scalar ghost kernel uses even reflection here.
            scalars[begin + face_cell] = 0.;
            continue;
          }
          const Int3 owner = boundary_owner_cell(
              span.face, boundary.local_cells(),
              static_cast<std::int32_t>(inner),
              static_cast<std::int32_t>(outer));
          bool backflow = false;
          if (conditional_backflow) {
            const Real3 owner_velocity{
                velocity.unchecked(owner, 0U), velocity.unchecked(owner, 1U),
                velocity.unchecked(owner, 2U)};
            backflow = vector_dot(owner_velocity, outward) < 0.0;
            if (!backflow) {
              scalars[begin + face_cell] = enthalpy.unchecked(owner, 0U);
              continue;
            }
          }
          for (std::size_t species_index = 0U;
               species_index < species.size; ++species_index) {
            double value =
                species.data[species_index].unchecked(owner, 0U);
            const BoundaryIndexSpan* scalar_span = scalar_boundary_span(
                boundary, span.face, species.data[species_index].field);
            if (scalar_span != nullptr) {
              if (backflow &&
                  scalar_span->parameter < scalar_backflow_targets.size) {
                value = scalar_backflow_targets.data[scalar_span->parameter];
              } else if (scalar_span->relation ==
                             BoundaryRelation::dirichlet &&
                         scalar_span->parameter < scalar_targets.size) {
                value = scalar_targets.data[scalar_span->parameter];
              }
            }
            composition.data[species_index] = value;
          }
          double resolved_enthalpy = 0.0;
          double cp = 0.0;
          double gas = 0.0;
          const double temperature =
              backflow
                  ? backflow_temperatures.data[span.parameter]
                  : temperatures.data[span.parameter];
          const Status resolved = thermodynamics.mixture_enthalpy(
              temperature,
              {composition.data, composition.size}, resolved_enthalpy, cp,
              gas);
          if (!resolved) {
            local = resolved;
            break;
          }
          scalars[begin + face_cell] = resolved_enthalpy;
        }
      }
    }
  };

  if (!resolve_vectors) {
    resolve_scalars();
    return local;
  }
  std::array<double, 6U> mass_flow_scales{};
  mass_flow_scales.fill(1.0);
  bool mass_flow_collective_failed = false;
  for (std::size_t face_index = 0U; face_index < 6U; ++face_index) {
    const auto face = static_cast<CartesianFace>(face_index);
    const BoundaryFaceSpec& runtime_spec = boundary_specs[face_index];
    const BoundaryFacePlan* face_plan = nullptr;
    const bool valid_face = boundary.face(face, face_plan) &&
                            face_plan != nullptr;
    if (!valid_face && local)
      local = {StatusCode::invalid_plan, kProductBinding};
    if (runtime_spec.flow_kind != BoundaryKind::mass_flow_inlet &&
        !(runtime_spec.flow_kind == BoundaryKind::pressure_outlet &&
          runtime_spec.allow_backflow))
      continue;
    if (runtime_spec.flow_kind == BoundaryKind::mass_flow_inlet) {
      if (!patch_inlets.face_patch[face_index].empty()) continue;
      const Real3 resolved_direction = runtime_spec.direction;
      const Real3 inward = [&]() noexcept {
        const Real3 outward = boundary_outward_normal(face);
        return Real3{-outward.x, -outward.y, -outward.z};
      }();
      const double inward_component = vector_dot(resolved_direction, inward);
      double local_capacity = 0.0;
      if (local && valid_face && face_plan->local_owner) {
        const std::int32_t inner_count =
            face_index < 2U ? patch.cells.y : patch.cells.x;
        const std::int32_t outer_count =
            face_index >= 4U ? patch.cells.y : patch.cells.z;
        for (std::int32_t outer = 0; outer < outer_count; ++outer)
          for (std::int32_t inner = 0; inner < inner_count; ++inner) {
            const Int3 owner =
                boundary_owner_cell(face, patch.cells, inner, outer);
            local_capacity += density.unchecked(owner, 0U) *
                              boundary_face_area(geometry, patch, face, owner) *
                              inward_component;
          }
      }
      double global_capacity = 0.0;
      if (MPI_Allreduce(&local_capacity, &global_capacity, 1, MPI_DOUBLE,
                        MPI_SUM, communicator) != MPI_SUCCESS) {
        // Keep the per-face collective sequence fixed.  A rank-local MPI
        // error must not let that rank skip a later configured inlet while
        // peers continue into its Allreduce.
        mass_flow_collective_failed = true;
      }
      if (local &&
          (!(global_capacity > 0.0) || !std::isfinite(global_capacity) ||
           !std::isfinite(runtime_spec.mass_flow_rate)))
        local = {StatusCode::numerical_failure, kProductBinding};
      if (local)
        mass_flow_scales[face_index] =
            runtime_spec.mass_flow_rate / global_capacity;
    }
  }
  if (!patch_inlets.patches.empty() && !patch_inlets.inline_windows) {
    std::fill(patch_inlets.local_capacity.begin(), patch_inlets.local_capacity.end(), 0.0);
    for (std::size_t face_index = 0U; face_index < 6U && local; ++face_index) {
      const auto& membership = patch_inlets.face_patch[face_index];
      if (membership.empty()) continue;
      const auto face = static_cast<CartesianFace>(face_index);
      const BoundaryFacePlan* face_plan = nullptr;
      local = boundary.face(face, face_plan);
      if (!local || face_plan == nullptr) {
        local = {StatusCode::invalid_plan, kProductBinding};
        break;
      }
      if (!face_plan->local_owner) continue;
      const int inner_count = face_index < 2U ? patch.cells.y : patch.cells.x;
      const int outer_count = face_index >= 4U ? patch.cells.y : patch.cells.z;
      const Real3 outward = boundary_outward_normal(face);
      for (int outer = 0; outer < outer_count; ++outer)
        for (int inner = 0; inner < inner_count; ++inner) {
          const auto index = membership[static_cast<std::size_t>(outer) * inner_count + inner];
          if (index < 0) continue;
          const Int3 owner = boundary_owner_cell(face, patch.cells, inner, outer);
          const auto& inlet = patch_inlets.patches[static_cast<std::size_t>(index)];
          patch_inlets.local_capacity[static_cast<std::size_t>(index)] +=
              density.unchecked(owner, 0U) * boundary_face_area(geometry, patch, face, owner) *
              -vector_dot(inlet.boundary.direction, outward);
        }
    }
    if (MPI_Allreduce(patch_inlets.local_capacity.data(), patch_inlets.global_capacity.data(),
        static_cast<int>(patch_inlets.patches.size()), MPI_DOUBLE, MPI_SUM, communicator) != MPI_SUCCESS)
      mass_flow_collective_failed = true;
    for (std::size_t i = 0U; i < patch_inlets.patches.size() && local; ++i) {
      if (patch_inlets.patches[i].immersed) continue;
      if (!(patch_inlets.global_capacity[i] > 0.0) || !std::isfinite(patch_inlets.global_capacity[i]))
        local = {StatusCode::numerical_failure, kProductBinding};
    }
  }
  const int local_collective_failure =
      mass_flow_collective_failed ? 1 : 0;
  int collective_failure = 0;
  const int collective_failure_result = MPI_Allreduce(
      &local_collective_failure, &collective_failure, 1, MPI_INT, MPI_MAX,
      communicator);
  if (collective_failure_result != MPI_SUCCESS || collective_failure != 0)
    return {StatusCode::mpi_failure, kProductCollective};

  resolve_scalars();
  if (local) {
    for (std::size_t face_index = 0U; face_index < 6U; ++face_index) {
      const auto face = static_cast<CartesianFace>(face_index);
      const BoundaryFaceSpec& runtime_spec = boundary_specs[face_index];
      const BoundaryFacePlan* face_plan = nullptr;
      if (!boundary.face(face, face_plan) || face_plan == nullptr) {
        local = {StatusCode::invalid_plan, kProductBinding};
        break;
      }
      const bool windowed = runtime_spec.flow_kind == BoundaryKind::velocity_inlet &&
                            !patch_inlets.face_patch[face_index].empty();
      if (!windowed && !face_plan->metered() &&
          !(runtime_spec.flow_kind == BoundaryKind::pressure_outlet &&
            runtime_spec.allow_backflow))
        continue;
      const Real3 resolved_direction = runtime_spec.direction;
      const double scale =
          runtime_spec.flow_kind == BoundaryKind::mass_flow_inlet
              ? mass_flow_scales[face_index]
              : 1.0;
      for (std::size_t span_index = 0U; span_index < spans.size;
           ++span_index) {
        const BoundaryIndexSpan& span = spans.data[span_index];
        if (span.stage != BoundaryStage::momentum || span.face != face ||
            span.value_source != BoundaryValueSource::resolved_vector)
          continue;
        const std::size_t begin = span.resolved_begin;
        if (begin > vectors.size() ||
            span.resolved_stride > vectors.size() - begin) {
          local = {StatusCode::invalid_plan, kProductBinding};
          break;
        }
        for (std::uint32_t outer = 0U; outer < span.tangent_outer_count;
             ++outer)
          for (std::uint32_t inner = 0U; inner < span.tangent_inner_count;
               ++inner) {
            const std::size_t face_cell =
                static_cast<std::size_t>(outer) * span.tangent_inner_count +
                inner;
            if (windowed) {
              const auto index = patch_inlets.face_patch[face_index][face_cell];
              vectors[begin + face_cell] = index < 0 ? runtime_spec.velocity
                  : patch_inlets.patches[static_cast<std::size_t>(index)].boundary.velocity;
            } else if (face_plan->metered()) {
              const auto& membership = patch_inlets.face_patch[face_index];
              if (membership.empty()) {
                vectors[begin + face_cell] = {scale * resolved_direction.x,
                                              scale * resolved_direction.y,
                                              scale * resolved_direction.z};
              } else if (membership[face_cell] < 0) {
                vectors[begin + face_cell] = {};
              } else {
                const auto index = static_cast<std::size_t>(membership[face_cell]);
                const auto& window = patch_inlets.patches[index];
                const auto& inlet = window.boundary;
                const auto direction = window.swirl
                    ? patch_inlets.face_direction[face_index][face_cell] : inlet.direction;
                double patch_scale{};
                if (patch_inlets.inline_windows) {
                  // Static T,Y are prescribed at the face. Evaluate its
                  // density at the same absolute pressure as the EOS trace.
                  if (!pressure.base) return {StatusCode::invalid_plan,kProductBinding};
                  const auto owner = boundary_owner_cell(face, patch.cells,
                      static_cast<int>(inner), static_cast<int>(outer));
                  const double p = pressure_reference + pressure.unchecked(owner, 0U);
                  const double rho = patch_inlets.inlet_density[index] * (p / inlet.pressure);
                  const double normal = inlet.mass_flow_rate / (rho * patch_inlets.global_area[index]);
                  const double cosine = -vector_dot(direction, boundary_outward_normal(face));
                  if (!(normal>0. && normal<patch_inlets.sound_speed[index] && cosine>0.))
                    return {StatusCode::numerical_failure,15920U};
                  patch_scale = normal / cosine;
                } else {
                  patch_scale = inlet.mass_flow_rate / patch_inlets.global_capacity[index];
                }
                vectors[begin + face_cell] = {patch_scale * direction.x,
                    patch_scale * direction.y, patch_scale * direction.z};
              }
            } else {
              const Int3 owner = boundary_owner_cell(
                  face, patch.cells, static_cast<std::int32_t>(inner),
                  static_cast<std::int32_t>(outer));
              const Real3 owner_velocity{
                  velocity.unchecked(owner, 0U),
                  velocity.unchecked(owner, 1U),
                  velocity.unchecked(owner, 2U)};
              if (vector_dot(owner_velocity, boundary_outward_normal(face)) >=
                  0.0)
                vectors[begin + face_cell] = owner_velocity;
              else {
                Real3 incoming = runtime_spec.backflow_velocity;
                if (boundary.pressure_driven_backflow()) {
                  // Static pressure determines the normal flux; the reservoir
                  // supplies only the incoming tangential velocity.
                  const auto normal = boundary_outward_normal(face);
                  const double correction = vector_dot(owner_velocity, normal) -
                      vector_dot(incoming, normal);
                  incoming.x += correction * normal.x;
                  incoming.y += correction * normal.y;
                  incoming.z += correction * normal.z;
                }
                vectors[begin + face_cell] = incoming;
              }
            }
          }
      }
    }
  }

  // Static/total state targets need the characteristic state resolver; any
  // remaining vector slice is therefore unsupported at this node.
  if (local) {
    for (std::size_t span_index = 0U;
         span_index < spans.size && local; ++span_index) {
      const BoundaryIndexSpan& span = spans.data[span_index];
      if (span.value_source == BoundaryValueSource::resolved_vector) {
        const BoundaryFacePlan* face_plan = nullptr;
        if (!boundary.face(span.face, face_plan) || face_plan == nullptr ||
            (!face_plan->metered() &&
             !(face_plan->flow_kind == BoundaryKind::velocity_inlet &&
               !patch_inlets.face_patch[static_cast<std::size_t>(span.face)].empty()) &&
             boundary_specs[static_cast<std::size_t>(span.face)].flow_kind !=
                 BoundaryKind::pressure_outlet))
          local = {StatusCode::invalid_plan, kProductBinding};
      }
    }
  }
  return local;
}

}  // namespace plan_detail

}  // namespace hundun
