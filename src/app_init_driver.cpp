// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::development_options;
using plan_detail::kProductAllocation;
using plan_detail::kProductBinding;
using plan_detail::kProductCollective;
using plan_detail::kProductInput;
using plan_detail::make_pressure_face_views;
using plan_detail::product_collective_status;
using plan_detail::product_local_stage;

ProductDriver::~ProductDriver() noexcept { release(); }

ProductDriver::ProductDriver(ProductDriver&& other) noexcept
    : implementation_(std::exchange(other.implementation_, nullptr)) {}

ProductDriver& ProductDriver::operator=(ProductDriver&& other) noexcept {
  if (this != &other) {
    release();
    implementation_ = std::exchange(other.implementation_, nullptr);
  }
  return *this;
}

void ProductDriver::release() noexcept {
  delete std::exchange(implementation_, nullptr);
}

Status ProductDriver::create(MPI_Comm communicator, CompiledCasePlan&& plan,
                             ProductDriver& out) noexcept try {
  if (communicator == MPI_COMM_NULL) {
    return {StatusCode::invalid_plan, kProductInput};
  }
  Status status = product_collective_status(
      communicator, out.implementation_ != nullptr ||
                            plan.implementation_ == nullptr ||
                            !plan.summary().sealed ||
                            plan.implementation_->development_mask != development_options() ||
                            plan.implementation_->pdf_start_step != detail::pdf_start_step()
                        ? Status{StatusCode::invalid_plan, kProductInput}
                        : Status{});
  if (!status) return status;
  std::unique_ptr<ProductDriver::Impl> candidate;
  status = product_local_stage(communicator, [&] {
    candidate.reset(new ProductDriver::Impl);
    return Status{};
  });
  if (!status) return status;
  if (MPI_Comm_dup(communicator, &candidate->communicator) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCollective};
  CompiledCasePlan::Impl& product = *plan.implementation_;
  status = product_local_stage(communicator, [&] {
    status = AttemptTransaction::create(product.layers.field_count(), 8U,
                                        product.layers.field_count() + 8U,
                                        candidate->transaction);
    if (status)
      status = candidate->final_flux_authority.claim(
          product.piso.pressure_stage(), product.piso.final_flux_slot(),
          candidate->transaction, candidate->final_flux_writer);
    return status;
  });
  if (!status) return status;
  if (status && product.quadrature.has_value()) {
    candidate->final_force_cache.emplace();
    status = FinalForceCache::bind(
        communicator, *product.quadrature,
        product.geometry.topology_revision(), 60U, 1U,
        *candidate->final_force_cache);
  }
  if (!status) return status;
  status = product_local_stage(communicator, [&]() -> Status {
    if (status)
      status = TimeControllerState::start(product.time, 0.0, candidate->time);
    if (status) {
      if(product.piso.pressure_algorithm()==LinearAlgorithm::pcg) {
        const auto n=product.patch.cells;
        const auto count=std::size_t(n.x)*n.y*n.z;
        candidate->iccg_scaled_rows.resize(count);
        candidate->iccg_component_parent.resize(count);
        candidate->iccg_component_grounded.resize(count);
        candidate->iccg_factor.emplace(candidate->iccg_scaled_rows,n,LinearIdentity{});
      }
      candidate->output_fields.resize(product.io.snapshot_fields().size);
      if(product.summary.passive_workspace_bytes) {
        const auto cells=product.patch.cells;
        candidate->passive_rows.resize(std::size_t(cells.x)*cells.y*cells.z);
        candidate->passive_factor.emplace(candidate->passive_rows,cells,LinearIdentity{});
      }
      const auto cells = product.patch.cells;
      const auto count = std::size_t(cells.x)*cells.y*cells.z;
      candidate->output_sgs.resize(product.turbulence.kind() == TurbulenceKind::none ? 0U : 4U*count);
      candidate->output_thermo.resize(product.summary.derived_output_bytes / sizeof(double)
                                      - candidate->output_sgs.size());
      const auto primary_count = 3U + product.fields.scalars.size() +
                                 product.fields.esf_fields.size() +
                                 (product.fields.esf_fields.empty() ? 0U : 2U) +
                                 (product.esf.restart_carrier() ? 1U : 0U);
      candidate->restart_fields.resize(primary_count);
      candidate->restart_previous_fields.resize(primary_count);
      candidate->restart_expected_fields.resize(primary_count);
      candidate->restart_rate_fields.resize(
          1U + product.fields.scalar_nonadvective_rates.size());
      candidate->restart_previous_rate_fields.resize(
          1U + product.fields.scalar_nonadvective_rates.size());
      candidate->restart_expected_rate_fields.resize(
          1U + product.fields.scalar_nonadvective_rates.size());
      candidate->restart_expected_fields[0U] = {RestartFieldRole::velocity,
                                                product.fields.velocity, 3U};
      candidate->restart_expected_fields[1U] = {
          RestartFieldRole::pressure_perturbation, product.fields.pressure, 1U};
      candidate->restart_expected_fields[2U] = {RestartFieldRole::enthalpy,
                                                product.fields.enthalpy, 1U};
      for (std::size_t index = 0U; index < product.fields.scalars.size();
           ++index)
        candidate->restart_expected_fields[index + 3U] = {
            product.fields.scalar_roles[index] == TransportedScalarRole::species
                ? RestartFieldRole::independent_species
                : RestartFieldRole::transported_scalar,
            product.fields.scalars[index], 1U};
      auto esf_slot = 3U + product.fields.scalars.size();
      for (FieldId field : product.fields.esf_fields)
        candidate->restart_expected_fields[esf_slot++] = {
            RestartFieldRole::stochastic_field, field,
            product.fields.esf_components};
      if (!product.fields.esf_fields.empty())
        candidate->restart_expected_fields[esf_slot++] = {
            RestartFieldRole::stochastic_transport,
            product.fields.esf_transport, detail::ProductEsf::transport_components};
      if (!product.fields.esf_fields.empty())
        candidate->restart_expected_fields[esf_slot++] = {
            RestartFieldRole::stochastic_auxiliary, product.fields.esf_auxiliary,
            product.fields.esf_components};
      if (product.esf.restart_carrier())
        candidate->restart_expected_fields[esf_slot++] = {
            RestartFieldRole::carrier_density, product.fields.rho, 1U};
      candidate->restart_expected_rate_fields[0U] = {
          RestartFieldRole::enthalpy_nonadvective_rate,
          product.fields.enthalpy_nonadvective_rate, 1U};
      for (std::size_t index = 0U;
           index < product.fields.scalar_nonadvective_rates.size(); ++index)
        candidate->restart_expected_rate_fields[index + 1U] = {
            RestartFieldRole::scalar_nonadvective_rate,
            product.fields.scalar_nonadvective_rates[index], 1U};
      candidate->species_values.resize(
          product.thermodynamics.independent_species_count());
      const std::size_t species =
          product.thermodynamics.independent_species_count();
      const std::size_t passive = product.fields.scalars.size() - species;
      candidate->species_accepted.resize(species);
      candidate->species_previous.resize(species);
      candidate->passive_accepted.resize(passive);
      candidate->passive_previous.resize(passive);
      candidate->species_trial.resize(species);
      candidate->pressure_energy_candidate_species.resize(species);
      candidate->pressure_energy_candidate_species_const.resize(species);
      candidate->pressure_energy_candidate_species_boundary_aliases.resize(
          species);
      candidate->pressure_energy_candidate_species_history.resize(species);
      std::size_t candidate_cell_count = 0U;
      if (!detail::product_cell_count(product.patch.cells,
                                      candidate_cell_count))
        return {StatusCode::invalid_plan, kProductBinding};
      candidate->pressure_energy_baseline_energy_residual.resize(
          candidate_cell_count);
      candidate->passive_trial.resize(passive);
      candidate->species_low.resize(species);
      candidate->passive_low.resize(passive);
      candidate->species_ghosts.resize(species);
      candidate->passive_ghosts.resize(passive);
      candidate->trial_species_ghosts.resize(species);
      candidate->trial_passive_ghosts.resize(passive);
      candidate->species_history.resize(species);
      candidate->passive_history.resize(passive);
      candidate->species_rate_history.resize(species);
      candidate->passive_rate_history.resize(passive);
      candidate->species_rate_output.resize(species);
      candidate->passive_rate_output.resize(passive);
      candidate->boundary_scalars.resize(
          product.boundary.resolved_scalar_count());
      candidate->boundary_vectors.resize(
          product.boundary.resolved_vector_count());
      candidate->boundary_normal_gradients.resize(
          product.boundary.resolved_normal_gradient_count());
      candidate->boundary_thermo_authority_fields.resize(species + 2U);
      // Reserve the current terminal-rate payload plus the coupled scalar views
      // required by the same-target pressure-energy correction. The coupled
      // halo is bound separately; this vector is the allocation-free hot-path
      // staging capacity shared by both routes.
      // The accepted/previous ESF exchange carries h, T, the transport
      // cache, every scalar and every stochastic field.
      const auto halo_count = product.fields.scalars.size() +
          std::max<std::size_t>(16U, 3U + product.fields.esf_fields.size());
      candidate->halo_views.resize(halo_count);
      candidate->final_dependencies.resize(6U + species);
      if (!product.fields.scalars.empty()) {
        candidate->scalar_remap.emplace();
        status = candidate->scalar_remap->allocate(
            product.patch,
            {product.fields.scalars.data(), product.fields.scalars.size()},
            {product.fields.scalar_roles.data(), product.fields.scalar_roles.size()},
            product.schemes.required_ghost_width(),
            product.time.spec().scheme == TimeScheme::cn_be
                ? detail::SpeciesCouplingSolver::dilu
                : detail::SpeciesCouplingSolver::diagonal);
        if (status && !candidate->species_trial.empty() &&
            product.equations.enthalpy().conservative_total_energy() &&
            !product.esf.enabled() && !product.spray.enabled() &&
            !product.reaction.enabled())
          status = candidate->scalar_remap->reserve_coupling_history();
      }
    }
    if (status && product.equations.enthalpy().conservative_total_energy()) {
      if (candidate->scalar_remap && !candidate->species_trial.empty()) {
        candidate->pressure_direction_history.emplace();
        candidate->pressure_direction_history->reserve(product.patch.cells);
      }
      candidate->coupled_schur.emplace();
      status = candidate->coupled_schur->allocate(
          product.geometry, product.patch, product.boundary,
          product.fields.schur_continuity_response,
          product.fields.schur_eliminated_enthalpy,
          product.fields.pressure_correction, product.fields.pressure_gradient,
          candidate->species_trial.size(),
          product.ibm_pressure_donors.has_value()
              ? product.ibm_pressure_donors->reach() : 1);
    }
    FieldView pressure_diagonal;
    FieldView pressure_rhs;
    if (status)
      status = product.layers.runtime_view(FieldLifetime::persistent_workspace,
                                           product.fields.pressure_diagonal,
                                           pressure_diagonal);
    if (status)
      status = product.layers.runtime_view(FieldLifetime::persistent_workspace,
                                           product.fields.pressure_rhs,
                                           pressure_rhs);
    const std::array<FieldId, 26U> pressure_energy_workspace_fields{{
        product.fields.enthalpy_compressibility,
        product.fields.pressure_energy_c_h,
        product.fields.pressure_energy_c_h_row_scale,
        product.fields.pressure_energy_e_p,
        product.fields.pressure_energy_e_h,
        product.fields.pressure_energy_continuity_residual,
        product.fields.pressure_energy_energy_residual,
        product.fields.enthalpy_correction,
        product.fields.pressure_energy_delta_temperature,
        product.fields.pressure_energy_candidate_pressure,
        product.fields.pressure_energy_candidate_pressure_correction,
        product.fields.pressure_energy_candidate_enthalpy,
        product.fields.pressure_energy_candidate_density,
        product.fields.pressure_energy_candidate_temperature,
        product.fields.pressure_energy_candidate_velocity,
        product.fields.pressure_energy_candidate_molecular_viscosity,
        product.fields.pressure_energy_candidate_effective_viscosity,
        product.fields.pressure_energy_candidate_velocity_gradient,
        product.fields.pressure_energy_candidate_compressibility,
        product.fields.pressure_energy_candidate_enthalpy_compressibility,
        product.fields.pressure_energy_candidate_thermal_conductivity,
        product.fields.pressure_energy_candidate_heat_capacity,
        product.fields.pressure_energy_candidate_enthalpy_diffusivity,
        product.fields.schur_continuity_response,
        product.fields.schur_eliminated_enthalpy,
        product.fields.schur_energy_response,
    }};
    std::array<FieldView, pressure_energy_workspace_fields.size()>
        pressure_energy_workspace_views{};
    for (std::size_t index = 0U;
         index < pressure_energy_workspace_fields.size() && status; ++index) {
      status =
          product.layers.runtime_view(FieldLifetime::persistent_workspace,
                                      pressure_energy_workspace_fields[index],
                                      pressure_energy_workspace_views[index]);
    }
    if (status)
      status = product.coupler.bind_pressure_operator(
          {candidate->communicator, &product.krylov_halo, 140U,
           product.fields.krylov_vectors, 1U},
          {pressure_diagonal, pressure_rhs}, candidate->pressure_operator);
    if (status && product.ibm_boundary.has_value() &&
        product.topology.has_value()) {
      FaceFieldView x_pressure;
      FaceFieldView y_pressure;
      FaceFieldView z_pressure;
      status = make_pressure_face_views(product.pressure_face_storage,
                                        product.patch.cells, x_pressure,
                                        y_pressure, z_pressure);
      if (status) {
        candidate->ibm_pressure_operator.emplace();
        status = IbmPressureOperator::bind_lifecycle(
            candidate->pressure_operator, product.patch.cells,
            *product.topology, *product.ibm_boundary, as_const(x_pressure),
            as_const(y_pressure), as_const(z_pressure),
            product.geometry.topology_revision(), nullptr, 0U,
            *candidate->ibm_pressure_operator);
      }
    }
    FieldView enthalpy_krylov_vectors;
    FieldView enthalpy_krylov_scalars;
    if (status)
      status = product.layers.runtime_view(FieldLifetime::persistent_workspace,
                                           product.fields.krylov_vectors,
                                           enthalpy_krylov_vectors);
    if (status)
      status = product.layers.runtime_view(FieldLifetime::persistent_workspace,
                                           product.fields.krylov_scalars,
                                           enthalpy_krylov_scalars);
    if (status) {
      const MgDomainActivityView activity =
          product.topology.has_value()
              ? MgDomainActivityView{{product.pressure_mg_cell_activity.data(),
                                      product.pressure_mg_cell_activity.size()},
                                     {product.pressure_mg_x_activity.data(),
                                      product.pressure_mg_x_activity.size()},
                                     {product.pressure_mg_y_activity.data(),
                                      product.pressure_mg_y_activity.size()},
                                     {product.pressure_mg_z_activity.data(),
                                      product.pressure_mg_z_activity.size()},
                                     product.pressure_mg_activity_fingerprint,
                                     product.pressure_mg_activity_collective}
              : MgDomainActivityView{};
      const ConservativeEnthalpyEndpointServices endpoint_services{
          candidate->communicator,
          &product.equations.kernels(),
          &product.boundary,
          product.patch,
          activity,
          &product.krylov_halo,
          &product.reductions,
          15U,
          product.auxiliary_krylov_requirements,
          enthalpy_krylov_vectors,
          enthalpy_krylov_scalars,
          product.fields.enthalpy};
      status = ConservativeEnthalpyEndpoint::bind(endpoint_services,
                                                  candidate->enthalpy_endpoint);
    }
    return status;
  });
  if (!status) return status;
  if (candidate->scalar_remap.has_value())
    status = candidate->scalar_remap->bind(candidate->communicator,
                                          product.boundary);
  if (!status) return status;
  if (candidate->coupled_schur.has_value())
    status = candidate->coupled_schur->bind_halo(
        candidate->communicator, product.patch, product.boundary);
  if (!status) return status;
  candidate->plan = std::move(plan);
  out.implementation_ = candidate.release();
  return {};
} catch (const std::bad_alloc&) {
  return {StatusCode::allocation_failure, kProductAllocation};
} catch (...) {
  return {StatusCode::invalid_plan, kProductInput};
}

ProductDriver::Impl::~Impl() noexcept {
  if (communicator != MPI_COMM_NULL) {
    int finalized = 0;
    if (MPI_Finalized(&finalized) == MPI_SUCCESS && finalized == 0)
      MPI_Comm_free(&communicator);
    else
      communicator = MPI_COMM_NULL;
  }
}

}  // namespace hundun
