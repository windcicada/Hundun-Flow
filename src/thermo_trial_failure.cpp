// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "flow_trial_detail.hpp"

namespace hundun {

using plan_detail::diagnostic_global_cell;
using plan_detail::kProductCollective;
using plan_detail::publish_numerical_failure_context;

namespace {

bool diagnostic_inside(double value, double minimum, double maximum) noexcept {
  return std::isfinite(value) && std::isfinite(minimum) &&
         std::isfinite(maximum) && value >= minimum && value <= maximum;
}

}  // namespace

namespace plan_detail {

std::uint64_t diagnostic_global_cell(Int3 cell, Int3 global) noexcept {
  return static_cast<std::uint64_t>(cell.x) +
         static_cast<std::uint64_t>(global.x) *
             (static_cast<std::uint64_t>(cell.y) +
              static_cast<std::uint64_t>(global.y) *
                  static_cast<std::uint64_t>(cell.z));
}

Status publish_numerical_failure_context(
    MPI_Comm communicator, const NumericalFailureContext& local,
    NumericalFailureContext& published) noexcept {
  static_assert(std::is_trivially_copyable<NumericalFailureContext>::value,
                "failure context must remain a fixed-size MPI payload");
  const std::uint64_t absent = std::numeric_limits<std::uint64_t>::max();
  const std::uint64_t local_cell = local.valid ? local.global_cell : absent;
  std::uint64_t selected_cell = absent;
  if (MPI_Allreduce(&local_cell, &selected_cell, 1, MPI_UINT64_T, MPI_MIN,
                    communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  if (selected_cell == absent) {
    published = {};
    return {};
  }
  int rank = -1;
  if (MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  const int local_owner =
      local.valid && local.global_cell == selected_cell
          ? rank
          : std::numeric_limits<int>::max();
  int owner = std::numeric_limits<int>::max();
  if (MPI_Allreduce(&local_owner, &owner, 1, MPI_INT, MPI_MIN,
                    communicator) != MPI_SUCCESS ||
      owner == std::numeric_limits<int>::max() ||
      sizeof(NumericalFailureContext) >
          static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  NumericalFailureContext candidate = rank == owner ? local
                                                     : NumericalFailureContext{};
  if (MPI_Bcast(&candidate, static_cast<int>(sizeof(candidate)), MPI_BYTE,
                owner, communicator) != MPI_SUCCESS) {
    return {StatusCode::mpi_failure, kProductCollective};
  }
  if (!candidate.valid || candidate.global_cell != selected_cell ||
      candidate.rank != owner) {
    return {StatusCode::invalid_plan, kProductCollective};
  }
  published = candidate;
  return {};
}

}  // namespace plan_detail

void ProductDriver::Impl::Trial::capture_thermo_failure(Int3 cell, double p_ref, Status failure) noexcept {
  NumericalFailureContext context;
  context.valid = true;
  context.field = NumericalFailureField::enthalpy;
  context.first_bad_contributor =
      NumericalFailureContributor::thermodynamic_inversion;
  context.field_id = product.fields.enthalpy;
  context.failure = failure;
  context.stage = 15U;
  context.attempted_step =
      step.accepted_step == std::numeric_limits<std::uint64_t>::max()
          ? step.accepted_step
          : step.accepted_step + 1U;
  context.generation = step.generation;
  context.time = step.time;
  context.target_time = step.time + step.dt;
  context.dt_before = step.dt;
  context.method_before = run.effective_bdf;
  context.origin_before = step.origin;
  context.dt_after = std::numeric_limits<double>::quiet_NaN();
  context.failed_value = trial_enthalpy.unchecked(cell, 0U);
  context.temperature_before =
      temperature_history.accepted.unchecked(cell, 0U);
  context.density_before = rho_history.accepted.unchecked(cell, 0U);
  context.density_previous =
      run.effective_bdf.order == 2U
          ? rho_history.previous.unchecked(cell, 0U)
          : std::numeric_limits<double>::quiet_NaN();
  context.density_predicted = trial_density.unchecked(cell, 0U);
  context.enthalpy_before =
      enthalpy_history.accepted.unchecked(cell, 0U);
  context.enthalpy_previous =
      run.effective_bdf.order == 2U
          ? enthalpy_history.previous.unchecked(cell, 0U)
          : std::numeric_limits<double>::quiet_NaN();
  context.cp_before = heat_capacity.unchecked(cell, 0U);
  context.pressure_absolute =
      product.thermodynamics.eos_pressure(p_ref + trial_pressure.unchecked(cell, 0U));
  context.enthalpy_accepted_revision = enthalpy_history.accepted.revision;
  context.enthalpy_previous_revision =
      run.effective_bdf.order == 2U ? enthalpy_history.previous.revision : 0U;
  context.nonadvective_accepted_revision =
      enthalpy_rate_history.accepted.revision;
  context.nonadvective_previous_revision =
      run.effective_bdf.order == 2U
          ? enthalpy_rate_history.previous.revision
          : 0U;
  context.mass_flux_accepted_revision = accepted_flux.revision;
  context.mass_flux_previous_revision =
      run.effective_bdf.order == 2U ? previous_flux.revision : 0U;
  context.temperature_accepted_revision =
      temperature_history.accepted.revision;
  context.conductivity_revision = conductivity.revision;
  context.effective_viscosity_revision = effective_viscosity.revision;

  int rank = -1;
  if (MPI_Comm_rank(run.communicator, &rank) == MPI_SUCCESS) {
    context.rank = rank;
  }
  context.global_index = {product.patch.begin.x + cell.x,
                          product.patch.begin.y + cell.y,
                          product.patch.begin.z + cell.z};
  const Int3 global_cells = product.geometry.global_cells();
  context.global_cell =
      diagnostic_global_cell(context.global_index, global_cells);
  const auto near_lower = [](std::int32_t index) { return index < 2; };
  const auto near_upper = [](std::int32_t index, std::int32_t extent) {
    return index >= extent - 2;
  };
  context.physical_boundary_stencil =
      near_lower(context.global_index.x) ||
      near_upper(context.global_index.x, global_cells.x) ||
      near_lower(context.global_index.y) ||
      near_upper(context.global_index.y, global_cells.y) ||
      near_lower(context.global_index.z) ||
      near_upper(context.global_index.z, global_cells.z);
  context.mpi_boundary_stencil =
      ((near_lower(cell.x) && product.patch.begin.x != 0) ||
       (near_upper(cell.x, cells.x) &&
        product.patch.begin.x + cells.x != global_cells.x) ||
       (near_lower(cell.y) && product.patch.begin.y != 0) ||
       (near_upper(cell.y, cells.y) &&
        product.patch.begin.y + cells.y != global_cells.y) ||
       (near_lower(cell.z) && product.patch.begin.z != 0) ||
       (near_upper(cell.z, cells.z) &&
        product.patch.begin.z + cells.z != global_cells.z));

  double independent_sum = 0.0;
  const std::size_t full_species_count = run.species_trial.size() + 1U;
  context.mass_fraction_count = std::min(
      full_species_count, kNumericalFailureMassFractionCapacity);
  context.mass_fractions_truncated =
      full_species_count > kNumericalFailureMassFractionCapacity;
  for (std::size_t species = 0U; species < run.species_trial.size(); ++species) {
    const double value = run.species_trial[species].unchecked(cell, 0U);
    run.species_values[species] = value;
    independent_sum += value;
    if (species < context.mass_fraction_count)
      context.mass_fractions[species] = value;
  }
  if (run.species_trial.size() < context.mass_fraction_count)
    context.mass_fractions[run.species_trial.size()] = 1.0 - independent_sum;

  double lower_cp = 0.0;
  double lower_gas = 0.0;
  double upper_cp = 0.0;
  double upper_gas = 0.0;
  const Status lower = product.thermodynamics.mixture_enthalpy(
      product.thermodynamics.minimum_temperature(),
      {run.species_values.data(), run.species_values.size()},
      context.allowed_minimum, lower_cp, lower_gas);
  const Status upper = product.thermodynamics.mixture_enthalpy(
      product.thermodynamics.maximum_temperature(),
      {run.species_values.data(), run.species_values.size()},
      context.allowed_maximum, upper_cp, upper_gas);
  if (lower && upper) {
    if (context.failed_value < context.allowed_minimum && lower_cp > 0.0) {
      context.temperature_estimate =
          product.thermodynamics.minimum_temperature() +
          (context.failed_value - context.allowed_minimum) / lower_cp;
    } else if (context.failed_value > context.allowed_maximum &&
               upper_cp > 0.0) {
      context.temperature_estimate =
          product.thermodynamics.maximum_temperature() +
          (context.failed_value - context.allowed_maximum) / upper_cp;
    } else {
      context.temperature_estimate = context.temperature_before;
    }
  } else {
    context.allowed_minimum = std::numeric_limits<double>::quiet_NaN();
    context.allowed_maximum = std::numeric_limits<double>::quiet_NaN();
    context.temperature_estimate =
        std::numeric_limits<double>::quiet_NaN();
  }

  const ConvectionScheme convection =
      product.equations.thermophysical_predictor().enthalpy_convection();
  ConvectionPointDiagnostic accepted_diagnostic;
  Status diagnostic = diagnose_cartesian_convection_point(
      product.equations.kernels(), convection, accepted_flux,
      enthalpy_history.accepted, 0U, cell, accepted_diagnostic);
  if (diagnostic) {
    context.mass_divergence_accepted =
        accepted_diagnostic.mass_divergence;
    context.advection_accepted = accepted_diagnostic.divergence;
    context.face_envelope_checked =
        accepted_diagnostic.face_envelope_checked;
    context.face_envelope_valid = accepted_diagnostic.face_envelope_valid;
    context.maximum_face_envelope_violation =
        accepted_diagnostic.maximum_face_envelope_violation;
    context.selected_face_value = accepted_diagnostic.selected_face_value;
    context.selected_donor_minimum =
        accepted_diagnostic.selected_donor_minimum;
    context.selected_donor_maximum =
        accepted_diagnostic.selected_donor_maximum;
  } else {
    context.mass_divergence_accepted =
        std::numeric_limits<double>::quiet_NaN();
    context.advection_accepted =
        std::numeric_limits<double>::quiet_NaN();
  }
  if (run.effective_bdf.order == 2U) {
    ConvectionPointDiagnostic previous_diagnostic;
    diagnostic = diagnose_cartesian_convection_point(
        product.equations.kernels(), convection, previous_flux,
        enthalpy_history.previous, 0U, cell, previous_diagnostic);
    if (diagnostic) {
      context.mass_divergence_previous =
          previous_diagnostic.mass_divergence;
      context.advection_previous = previous_diagnostic.divergence;
      context.face_envelope_checked =
          context.face_envelope_checked &&
          previous_diagnostic.face_envelope_checked;
      context.face_envelope_valid =
          context.face_envelope_valid &&
          previous_diagnostic.face_envelope_valid;
      if (previous_diagnostic.maximum_face_envelope_violation >
          context.maximum_face_envelope_violation) {
        context.maximum_face_envelope_violation =
            previous_diagnostic.maximum_face_envelope_violation;
        context.selected_face_value =
            previous_diagnostic.selected_face_value;
        context.selected_donor_minimum =
            previous_diagnostic.selected_donor_minimum;
        context.selected_donor_maximum =
            previous_diagnostic.selected_donor_maximum;
      }
    } else {
      context.mass_divergence_previous =
          std::numeric_limits<double>::quiet_NaN();
      context.advection_previous =
          std::numeric_limits<double>::quiet_NaN();
    }
  }
  context.nonadvective_accepted =
      enthalpy_rate_history.accepted.base == nullptr
          ? 0.0
          : enthalpy_rate_history.accepted.unchecked(cell, 0U);
  context.nonadvective_previous =
      run.effective_bdf.order != 2U ||
              enthalpy_rate_history.previous.base == nullptr
          ? 0.0
          : enthalpy_rate_history.previous.unchecked(cell, 0U);

  const double ratio = run.effective_bdf.order == 2U
                           ? -run.effective_bdf.a1 * step.dt - 1.0
                           : 0.0;
  const double extrapolate_accepted =
      run.effective_bdf.order == 2U ? 1.0 + ratio : 1.0;
  const double extrapolate_previous =
      run.effective_bdf.order == 2U ? -ratio : 0.0;
  const double denominator = run.effective_bdf.a0 * context.density_predicted;
  if (std::isfinite(denominator) && denominator > 0.0) {
    const double conservative_history =
        -run.effective_bdf.a1 * context.density_before *
        context.enthalpy_before;
    const double conservative_previous =
        run.effective_bdf.order == 2U
            ? -run.effective_bdf.a2 * context.density_previous *
                  context.enthalpy_previous
            : 0.0;
    context.conservative_history_value =
        (conservative_history + conservative_previous) / denominator;
    context.accepted_advection_delta =
        -extrapolate_accepted * context.advection_accepted / denominator;
    context.accepted_nonadvective_delta =
        extrapolate_accepted * context.nonadvective_accepted / denominator;
    context.previous_advection_delta =
        -extrapolate_previous * context.advection_previous / denominator;
    context.previous_nonadvective_delta =
        extrapolate_previous * context.nonadvective_previous / denominator;
    context.reconstructed_value =
        context.conservative_history_value +
        context.accepted_advection_delta +
        context.accepted_nonadvective_delta +
        context.previous_advection_delta +
        context.previous_nonadvective_delta;
    double cumulative = context.conservative_history_value;
    if (!diagnostic_inside(cumulative, context.allowed_minimum,
                           context.allowed_maximum)) {
      context.first_bad_contributor =
          NumericalFailureContributor::conservative_history;
    }
    const auto add_contributor = [&](double value,
                                     NumericalFailureContributor which) {
      if (context.first_bad_contributor ==
          NumericalFailureContributor::thermodynamic_inversion) {
        const double next = cumulative + value;
        if (diagnostic_inside(cumulative, context.allowed_minimum,
                              context.allowed_maximum) &&
            !diagnostic_inside(next, context.allowed_minimum,
                               context.allowed_maximum)) {
          context.first_bad_contributor = which;
        }
        cumulative = next;
      } else {
        cumulative += value;
      }
    };
    add_contributor(context.accepted_advection_delta,
                    NumericalFailureContributor::accepted_advection);
    add_contributor(context.accepted_nonadvective_delta,
                    NumericalFailureContributor::accepted_nonadvective);
    add_contributor(context.previous_advection_delta,
                    NumericalFailureContributor::previous_advection);
    add_contributor(context.previous_nonadvective_delta,
                    NumericalFailureContributor::previous_nonadvective);
  }

  context.counterfactual_be_density =
      context.density_before -
      step.dt * context.mass_divergence_accepted;
  const double be_conservative =
      context.density_before * context.enthalpy_before -
      step.dt *
          (context.advection_accepted - context.nonadvective_accepted);
  context.counterfactual_be_enthalpy =
      std::isfinite(context.counterfactual_be_density) &&
              context.counterfactual_be_density > 0.0
          ? be_conservative / context.counterfactual_be_density
          : std::numeric_limits<double>::quiet_NaN();
  context.counterfactual_be_admissible =
      context.counterfactual_be_density > 0.0 &&
      diagnostic_inside(context.counterfactual_be_enthalpy,
                        context.allowed_minimum,
                        context.allowed_maximum);

  ConstFieldView accepted_gradient;
  if (const_layers.runtime_view(FieldLifetime::persistent_workspace,
                                product.fields.velocity_gradient,
                                accepted_gradient)) {
    context.velocity_gradient_revision = accepted_gradient.revision;
    VelocityGradient gradient;
    for (std::uint8_t component = 0U; component < 9U; ++component)
      gradient.value[component] =
          accepted_gradient.unchecked(cell, component);
    const Status dissipated = newtonian_viscous_dissipation(
        gradient, effective_viscosity.unchecked(cell, 0U),
        context.viscous_dissipation_accepted);
    if (!dissipated)
      context.viscous_dissipation_accepted =
          std::numeric_limits<double>::quiet_NaN();
  } else {
    context.viscous_dissipation_accepted =
        std::numeric_limits<double>::quiet_NaN();
  }

  const auto accepted_thermal_point = [&](Int3 point, double& temperature,
                                          double& lambda) noexcept {
    for (std::size_t species = 0U; species < run.species_accepted.size();
         ++species)
      run.species_values[species] =
          run.species_accepted[species].unchecked(point, 0U);
    ThermoState thermo;
    Status evaluated = product.thermodynamics.evaluate(
        1.0, enthalpy_history.accepted.unchecked(point, 0U),
        {run.species_values.data(), run.species_values.size()}, {}, thermo);
    MolecularTransportState transport;
    if (evaluated)
      evaluated = product.transport.evaluate(
          thermo.temperature,
          {run.species_values.data(), run.species_values.size()}, transport);
    if (!evaluated) return evaluated;
    temperature = thermo.temperature;
    lambda = transport.conductivity;
    return Status{};
  };
  const std::array<Int3, 7U> points{{
      cell,
      {cell.x - 1, cell.y, cell.z},
      {cell.x + 1, cell.y, cell.z},
      {cell.x, cell.y - 1, cell.z},
      {cell.x, cell.y + 1, cell.z},
      {cell.x, cell.y, cell.z - 1},
      {cell.x, cell.y, cell.z + 1},
  }};
  std::array<double, 7U> point_temperature{};
  std::array<double, 7U> point_conductivity{};
  Status conduction_status;
  for (std::size_t point = 0U; point < points.size() && conduction_status;
       ++point) {
    conduction_status = accepted_thermal_point(
        points[point], point_temperature[point], point_conductivity[point]);
  }
  const auto transmissibility = [&](CartesianAxis axis, Int3 face,
                                    double left, double right) {
    const std::int32_t normal =
        axis == CartesianAxis::x
            ? face.x
            : (axis == CartesianAxis::y ? face.y : face.z);
    const double face_coordinate = detail::face_coordinate(
        product.equations.kernels(), axis, normal);
    const double left_coordinate = detail::centre_coordinate(
        product.equations.kernels(), axis, normal - 1);
    const double right_coordinate = detail::centre_coordinate(
        product.equations.kernels(), axis, normal);
    return detail::face_area(product.equations.kernels(), axis, face) /
           ((face_coordinate - left_coordinate) / left +
            (right_coordinate - face_coordinate) / right);
  };
  if (conduction_status) {
    const double txm = transmissibility(
        CartesianAxis::x, cell, point_conductivity[1U],
        point_conductivity[0U]);
    const double txp = transmissibility(
        CartesianAxis::x, {cell.x + 1, cell.y, cell.z},
        point_conductivity[0U], point_conductivity[2U]);
    const double tym = transmissibility(
        CartesianAxis::y, cell, point_conductivity[3U],
        point_conductivity[0U]);
    const double typ = transmissibility(
        CartesianAxis::y, {cell.x, cell.y + 1, cell.z},
        point_conductivity[0U], point_conductivity[4U]);
    const double tzm = transmissibility(
        CartesianAxis::z, cell, point_conductivity[5U],
        point_conductivity[0U]);
    const double tzp = transmissibility(
        CartesianAxis::z, {cell.x, cell.y, cell.z + 1},
        point_conductivity[0U], point_conductivity[6U]);
    context.diffusion_accepted =
        (txp * (point_temperature[2U] - point_temperature[0U]) -
         txm * (point_temperature[0U] - point_temperature[1U]) +
         typ * (point_temperature[4U] - point_temperature[0U]) -
         tym * (point_temperature[0U] - point_temperature[3U]) +
         tzp * (point_temperature[6U] - point_temperature[0U]) -
         tzm * (point_temperature[0U] - point_temperature[5U])) /
        detail::cell_volume(product.equations.kernels(), cell);
  } else {
    context.diffusion_accepted =
        std::numeric_limits<double>::quiet_NaN();
  }

  context.immersed_interface_cell = false;
  context.runtime_region = NumericalCellRegion::fluid;
  if (product.topology.has_value()) {
    const std::size_t flat = static_cast<std::size_t>(cell.x) +
        static_cast<std::size_t>(cells.x) *
            (static_cast<std::size_t>(cell.y) +
             static_cast<std::size_t>(cells.y) * cell.z);
    if (product.topology->region().data[flat] == 0U)
      context.runtime_region = NumericalCellRegion::solid_placeholder;
    const Span<const ImmersedLink> links = product.topology->links();
    for (std::size_t link = 0U; link < links.size; ++link) {
      const Int3 fluid = links.data[link].fluid_local_index;
      const Int3 solid = links.data[link].solid_local_index;
      if ((fluid.x == cell.x && fluid.y == cell.y && fluid.z == cell.z) ||
          (solid.x == cell.x && solid.y == cell.y && solid.z == cell.z)) {
        context.immersed_interface_cell = true;
        break;
      }
    }
  }
  context.explicit_source_accepted = 0.0;
  context.implicit_sink_accepted = 0.0;
  const ContributionPlan* contribution_plan = product.contributions.plan();
  const bool no_contributions = contribution_plan != nullptr &&
                                contribution_plan->contributions().size == 0U;
  context.rate_breakdown_complete =
      conduction_status && no_contributions &&
      context.runtime_region == NumericalCellRegion::fluid &&
      !context.immersed_interface_cell &&
      std::isfinite(context.diffusion_accepted) &&
      std::isfinite(context.viscous_dissipation_accepted);
  if (context.rate_breakdown_complete) {
    context.pressure_work_accepted =
        context.nonadvective_accepted - context.diffusion_accepted -
        context.viscous_dissipation_accepted;
  } else {
    context.pressure_work_accepted =
        std::numeric_limits<double>::quiet_NaN();
  }
  // Replay only the failed cell's public inversion for fixed-size evidence.
  // Ordinary successful cells pay no diagnostic allocation or extra inversion.
  // The conduction stencil above borrowed species_values for neighbouring
  // accepted states; restore the failed trial cell's composition first.
  for (std::size_t species = 0U; species < run.species_trial.size(); ++species)
    run.species_values[species] = run.species_trial[species].unchecked(cell, 0U);
  ThermoState diagnostic_state;
  (void)product.thermodynamics.evaluate(
      context.pressure_absolute, context.failed_value,
      {run.species_values.data(), run.species_values.size()}, {}, diagnostic_state,
      context.temperature_before, &context.inversion);
  run.numerical_failure = context;
}

}  // namespace hundun
