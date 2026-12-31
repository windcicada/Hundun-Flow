// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::find_descriptor;
using plan_detail::kFreshVelocityAcceptedHaloStage;
using plan_detail::kIbmGradientDonorStage;
using plan_detail::kProductBinding;
using plan_detail::kProductInput;
using plan_detail::product_double_bits;
using plan_detail::resolve_static_boundary_values;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_final_flux_history_diagnostic;
using plan_detail::g_final_flux_history_published;
#endif

Status ProductDriver::observe_spray(spray::Observer& sink) const {
  if (!implementation_ || !implementation_->initialized)
    return {StatusCode::invalid_plan, kProductInput};
  return implementation_->plan.implementation_->spray.observe(sink);
}

Status ProductDriver::committed_port_flows(std::vector<PortFlow>& out) const {
  if (!implementation_ || !implementation_->initialized)
    return {StatusCode::invalid_plan, kProductInput};
  const auto& runtime = *implementation_;
  const auto& product = *runtime.plan.implementation_;
  ConstFaceFluxView flux;
  auto status = runtime.final_flux_writer.committed(product.final_flux, flux);
  if (!status) return status;
  const auto& ports = product.patch_inlets;
  out.assign(6 + ports.patches.size(), PortFlow{});
  const auto n = product.patch.cells, b = product.patch.begin;
  const int cells[]{n.x, n.y, n.z}, begin[]{b.x, b.y, b.z};
  const Span<const double> width[]{product.geometry.x().widths(),
                                  product.geometry.y().widths(),
                                  product.geometry.z().widths()};
  const ConstFaceFieldView planes[]{flux.x, flux.y, flux.z};
  for (unsigned f = 0; f < 6; ++f) {
    const BoundaryFacePlan* boundary{};
    status = product.boundary.face(static_cast<CartesianFace>(f), boundary);
    if (!status) return status;
    if (!boundary->local_owner || boundary->periodic) continue;
    const unsigned d = f / 2, u = d == 0 ? 1 : 0, v = d == 2 ? 1 : 2;
    const int plane = f % 2 ? cells[d] : 0;
    for (int j = 0; j < cells[v]; ++j)
      for (int i = 0; i < cells[u]; ++i) {
        const Int3 face = d == 0 ? Int3{plane, i, j} :
                          d == 1 ? Int3{i, plane, j} : Int3{i, j, plane};
        if (product.topology) {
          Int3 owner{b.x + face.x, b.y + face.y, b.z + face.z};
          if (f % 2) --(d == 0 ? owner.x : d == 1 ? owner.y : owner.z);
          if (!product.topology->is_fluid_global(owner)) continue;
        }
        const double area = width[u].data[i + begin[u]] * width[v].data[j + begin[v]];
        const double mass = planes[d].unchecked(face); // already kg/s
        out[ports.port(f,n,face)].add(area, f % 2 ? -mass : mass);
      }
  }
  for (const auto& link:ports.openings) {
    const auto side=ports.patches[link.patch].face;
    const auto mass=planes[side/2].unchecked(link.face);
    out[6+link.patch].add(link.area,side%2?-mass:mass);
  }
  return {};
}

Status detail::ProductSpray::observe(spray::Observer& sink) const {
  if (!enabled()) return {};
  if (has_exchange_) sink.exchange(accepted_exchange_);
  const auto accepted = history.accepted_parcels();
  for (std::size_t i = 0; i < accepted.size; ++i) {
    const auto& item = accepted.data[i];
    const auto h = spray::detail::evaluate_liquid_enthalpy(asset_, item.parcel.temperature_k);
    if (!h.available) return invalid();
    // A breakup ordinal is a random address local to a parcel, not its generation.
    sink.parcel({item.parcel, item.tab_deformation, item.tab_deformation_rate_per_s,
                 spec_.breakup == SprayBreakupModel::none ? 0 : -1, 0,
                 h.liquid_enthalpy_j_per_kg});
  }
  for (const auto& injector : injectors_) {
    const auto& spec = injector->configured_spec();
    const auto state = injector->committed_state();
    sink.injector({spec.injector_id, state.next_ordinal, spec.represented_mass_per_parcel_kg,
                   spec.mass_flow_rate_kg_per_s, state.residual_mass_kg,
                   spec.by_number, state.delivered_kg});
  }
  return {};
}

Status ProductDriver::committed_output_snapshot(
    CommittedOutputSnapshot& out) noexcept {
  if (implementation_ == nullptr || !implementation_->initialized)
    return {StatusCode::invalid_plan, kProductInput};
  ProductDriver::Impl& runtime = *implementation_;
  CompiledCasePlan::Impl& product = *runtime.plan.implementation_;
  const Span<const SnapshotFieldSpec> sealed = product.io.snapshot_fields();
  for (std::size_t index = 0U; index < product.io.primary_field_count(); ++index) {
    ConstFieldView view;
    Status status = product.layers.view(StateRole::accepted_n,
                                        sealed.data[index].field, view);
    if (!status) return status;
    const FieldDescriptor* descriptor =
        find_descriptor(product.schema, sealed.data[index].field);
    if (descriptor == nullptr)
      return {StatusCode::invalid_plan, kProductBinding};
    runtime.output_fields[index] = {descriptor->stable_name, view,
                                    view.revision};
  }
  out = {&product.geometry,
         product.patch,
         runtime.plan.fingerprint(),
         product.schema_fingerprint,
         runtime.time.time(),
         runtime.time.accepted_step(),
         {runtime.output_fields.data(), product.io.primary_field_count()},
         true,
         product.topology.has_value() ? product.topology->region()
                                      : Span<const std::uint8_t>{},
         runtime.pressure_reference};
  return {};
}

Status ProductDriver::committed_sgs_output_snapshot(
    CommittedOutputSnapshot& out) noexcept {
  if (implementation_ == nullptr || !implementation_->initialized)
    return {StatusCode::invalid_plan, kProductInput};
  auto& runtime = *implementation_;
  auto& product = *runtime.plan.implementation_;
  const auto finish_snapshot = [&]() -> Status {
    CommittedOutputSnapshot snapshot;
    Status status = committed_output_snapshot(snapshot);
    if (!runtime.output_thermo.empty()) {
      const auto cells = product.patch.cells;
      const auto count = std::size_t(cells.x)*cells.y*cells.z;
      const auto ns = product.fields.esf_components - 1U;
      std::array<FieldView, esf::maximum_fields> fields{};
      ConstFieldView auxiliary, pressure, velocity, enthalpy;
      for (std::size_t f=0; f<product.fields.esf_fields.size() && status; ++f)
        status = product.layers.view(StateRole::accepted_n, product.fields.esf_fields[f], fields[f]);
      const StateLayers& layers = product.layers;
      if (status) status = layers.view(StateRole::accepted_n, product.fields.esf_auxiliary, auxiliary);
      if (status) status = layers.view(StateRole::accepted_n, product.fields.pressure, pressure);
      if (status) status = layers.view(StateRole::accepted_n, product.fields.velocity, velocity);
      if (status) status = layers.view(StateRole::accepted_n, product.fields.enthalpy, enthalpy);
      // Read accepted tuples into the existing thermodynamic scratch only.
      // Solid cells have zero diagnostic values, matching the SGS convention.
      std::fill(runtime.output_thermo.begin(), runtime.output_thermo.end(), 0.);
      const auto activity = product.topology ? product.topology->region() : Span<const std::uint8_t>{};
      std::size_t flat = 0U;
      for (int z=0; z<cells.z && status; ++z)
        for (int y=0; y<cells.y && status; ++y)
          for (int x=0; x<cells.x && status; ++x, ++flat) {
            if (activity.size && activity.data[flat]==0U) continue;
            const Int3 cell{x,y,z};
            std::array<double,UINT8_MAX> mean{};
            detail::ProductEsf::DualState state;
            status = product.esf.evaluate_dual_state_cell(cell,
                {fields.data(),product.fields.esf_fields.size()},auxiliary,
                runtime.pressure_reference+pressure.unchecked(cell,0U),0.,
                {velocity.unchecked(cell,0U),velocity.unchecked(cell,1U),velocity.unchecked(cell,2U)},
                product.reaction,product.thermodynamics,
                {runtime.time.accepted_step(),enthalpy.revision,1U},
                {mean.data(),product.fields.esf_components},state);
            if (!status) break;
            runtime.output_thermo[flat] = state.physical.rho;
            runtime.output_thermo[count+flat] = state.statistical_density;
            runtime.output_thermo[2U*count+flat] = state.pressure.density_kg_per_m3;
            runtime.output_thermo[3U*count+flat] = state.auxiliary_temperature;
            runtime.output_thermo[4U*count+flat] = state.auxiliary_enthalpy;
            for (std::size_t s=0; s<ns; ++s)
              runtime.output_thermo[(5U+s)*count+flat] = auxiliary.unchecked(cell,s);
          }
      if (status) {
        constexpr std::array<std::string_view,6U> names{
            "rho_mean_eos","rho_pdf_mean","rho_field0","T_field0","h_field0","Y_field0"};
        const auto offset = product.io.primary_field_count() + (runtime.output_sgs.empty() ? 0U : 4U);
        const auto sealed = product.io.snapshot_fields();
        for (std::size_t q=0; q<names.size(); ++q) {
          ConstFieldView view;
          view.base = runtime.output_thermo.data()+q*count;
          view.interior = cells;
          view.components = sealed.data[offset+q].components;
          view.stride_y = static_cast<std::size_t>(cells.x);
          view.stride_z = view.stride_y*static_cast<std::size_t>(cells.y);
          view.component_stride = count;
          view.field = product.fields.enthalpy;
          view.revision = enthalpy.revision;
          view.storage_identity = reinterpret_cast<std::uintptr_t>(view.base);
          view.revision_domain = enthalpy.revision_domain;
          runtime.output_fields[offset+q] = {names[q],view,view.revision,sealed.data[offset+q].source};
        }
      }
    }
    status = product.reductions.consensus(status);
    if (!status) return status;
    snapshot.fields = {runtime.output_fields.data(),runtime.output_fields.size()};
    out = snapshot;
    return {};
  };
  if (runtime.output_sgs.empty()) return finish_snapshot();
  const StateLayers& layers = product.layers;
  FieldView velocity, gradient;
  ConstFieldView density, temperature, enthalpy;
  ConstFieldView inlet_pressure;
  Status status = product.layers.view(StateRole::accepted_n,
                                      product.fields.velocity, velocity);
  if (status)
    status = layers.view(StateRole::accepted_n, product.fields.pressure, inlet_pressure);
  if (status) status = layers.view(StateRole::accepted_n, product.fields.rho, density);
  if (status) status = layers.view(StateRole::accepted_n, product.fields.temperature, temperature);
  if (status) status = layers.view(StateRole::accepted_n, product.fields.enthalpy, enthalpy);
  std::size_t species_count = 0U, passive_count = 0U;
  for (std::size_t scalar = 0U; scalar < product.fields.scalars.size() && status; ++scalar) {
    if (product.fields.scalar_roles[scalar] == TransportedScalarRole::species)
      status = layers.view(StateRole::accepted_n, product.fields.scalars[scalar],
                           runtime.species_accepted[species_count++]);
    else
      status = layers.view(StateRole::accepted_n, product.fields.scalars[scalar],
                           runtime.passive_accepted[passive_count++]);
  }
  if (status && (species_count != runtime.species_accepted.size() ||
                 passive_count != runtime.passive_accepted.size()))
    status = {StatusCode::invalid_plan, kProductBinding};
  // Resolve mass-flow and backflow values from accepted thermochemical state.
  // Establish rank agreement before the resolver's own collectives.
  status = product.reductions.consensus(status);
  if (!status) return status;
  for (std::size_t species = 0U; species < species_count; ++species)
    runtime.species_values[species] = runtime.species_accepted[species].unchecked({0,0,0},0U);
  status = resolve_static_boundary_values(
      runtime.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
      product.geometry, product.patch, product.thermodynamics,
      runtime.pressure_reference, density, as_const(velocity), enthalpy,
      {runtime.species_accepted.data(), runtime.species_accepted.size()},
      {runtime.passive_accepted.data(), runtime.passive_accepted.size()},
      {runtime.species_values.data(), runtime.species_values.size()},
      runtime.boundary_scalars, runtime.boundary_vectors,
      runtime.boundary_normal_gradients, true, {}, inlet_pressure);
  status = product.reductions.consensus(status);
  if (!status) return status;
  // Only the accepted velocity's ghosts are refreshed. Its interior and all
  // primitive/history revisions retain their accepted authority.
  std::array<FieldView,1U> fields{velocity};
  HaloTicket ticket;
  status = product.final_velocity_halo.begin(kFreshVelocityAcceptedHaloStage,
                                            {fields.data(),fields.size()},ticket);
  if (status) status = product.final_velocity_halo.finish(ticket,{fields.data(),fields.size()});
  if (status) {
    velocity = fields[0U];
    status = apply_boundary_ghosts(BoundaryStage::momentum, product.boundary,
                                   {&velocity,1U},runtime.resolved_boundary_values());
  }
  status = product.reductions.consensus(status);
  if (!status) return status;
  if (product.ibm_gradient_donors.has_value()) {
    fields[0U] = velocity;
    status = product.ibm_gradient_donors->exchange(kIbmGradientDonorStage,
                                                  {fields.data(),fields.size()});
    velocity = fields[0U];
    status = product.reductions.consensus(status);
    if (!status) return status;
  }
  // The candidate gradient is scratch at a quiescent boundary. Live SGS
  // viscosity, material caches and accepted rate histories remain untouched.
  status = product.layers.revise_runtime(FieldLifetime::persistent_workspace,
      product.fields.pressure_energy_candidate_velocity_gradient);
  if (status) status = product.layers.runtime_view(FieldLifetime::persistent_workspace,
      product.fields.pressure_energy_candidate_velocity_gradient,gradient);
  if (status) {
    const ConstFieldView read = as_const(velocity);
    status = cartesian_gradient(product.equations.kernels(),
        {{&read,1U},{&gradient,1U},{{0,0,0},product.patch.cells},0U,0U,3U,0U,nullptr});
  }
  if (status && product.ibm_equations.has_value())
    status = product.ibm_equations->correct_velocity_gradient(as_const(velocity),gradient);
  status = product.reductions.consensus(status);
  if (!status) return status;
  const Int3 cells = product.patch.cells;
  const std::size_t count = runtime.output_sgs.size()/4U;
  const auto activity = product.topology.has_value() ? product.topology->region()
                                                    : Span<const std::uint8_t>{};
  std::size_t flat = 0U;
  for (std::int32_t z = 0; z < cells.z && status; ++z)
    for (std::int32_t y = 0; y < cells.y && status; ++y)
      for (std::int32_t x = 0; x < cells.x && status; ++x, ++flat) {
        const Int3 cell{x,y,z};
        SgsState state;
        if (activity.size == 0U || activity.data[flat] != 0U) {
          for (std::size_t species = 0U; species < species_count; ++species)
            runtime.species_values[species] = runtime.species_accepted[species].unchecked(cell,0U);
          MolecularTransportState molecular;
          status = product.transport.evaluate(temperature.unchecked(cell,0U),
              {runtime.species_values.data(),runtime.species_values.size()},molecular);
          VelocityGradient local_gradient;
          for (std::uint8_t component = 0U; component < 9U; ++component)
            local_gradient.value[component] = gradient.unchecked(cell,component);
          if (status) status = product.turbulence.evaluate_sgs_cell(cell,local_gradient,
              density.unchecked(cell,0U),molecular.viscosity,state);
        }
        if (status) {
          runtime.output_sgs[flat] = state.kinematic_viscosity_m2_s;
          runtime.output_sgs[count+flat] = state.kinetic_energy_m2_s2;
          runtime.output_sgs[2U*count+flat] = state.dissipation_w_m3;
          runtime.output_sgs[3U*count+flat] = state.specific_dissipation_m2_s3;
        }
      }
  status = product.reductions.consensus(status);
  if (!status) return status;
  CommittedOutputSnapshot snapshot;
  status = committed_output_snapshot(snapshot);
  status = product.reductions.consensus(status);
  if (!status) return status;
  constexpr std::array<std::string_view,4U> names{
      "nu_sgs","k_sgs","eps_sgs_volume","eps_sgs_specific"};
  const auto sealed = product.io.snapshot_fields();
  const auto primary = product.io.primary_field_count();
  for (std::size_t quantity = 0U; quantity < names.size(); ++quantity) {
    ConstFieldView view;
    view.base = runtime.output_sgs.data()+quantity*count;
    view.interior = cells;
    view.components = 1U;
    view.stride_y = static_cast<std::size_t>(cells.x);
    view.stride_z = view.stride_y*static_cast<std::size_t>(cells.y);
    view.component_stride = count;
    view.field = product.fields.velocity;
    view.revision = velocity.revision;
    view.storage_identity = reinterpret_cast<std::uintptr_t>(view.base);
    view.revision_domain = velocity.revision_domain;
    runtime.output_fields[primary+quantity] = {
        names[quantity],view,velocity.revision,sealed.data[primary+quantity].source};
  }
  return finish_snapshot();
}

Status ProductDriver::committed_restart_snapshot(RestartSnapshot& out) noexcept {
  if (implementation_ == nullptr || !implementation_->initialized ||
      implementation_->time.accepted_step() == 0U)
    return {StatusCode::invalid_plan, kProductInput};
  ProductDriver::Impl& runtime = *implementation_;
  CompiledCasePlan::Impl& product = *runtime.plan.implementation_;
  std::size_t index = 0U;
  const auto append = [&](RestartFieldRole role, FieldId field,
                          StateRole state,
                          std::vector<RestartFieldView>& fields,
                          std::size_t& selected) {
    ConstFieldView view;
    const Status status = product.layers.view(state, field, view);
    if (status) fields[selected++] = {role, view};
    return status;
  };
  Status status = append(RestartFieldRole::velocity, product.fields.velocity,
                         StateRole::accepted_n, runtime.restart_fields,
                         index);
  if (status)
    status = append(RestartFieldRole::pressure_perturbation,
                    product.fields.pressure, StateRole::accepted_n,
                    runtime.restart_fields, index);
  if (status)
    status = append(RestartFieldRole::enthalpy, product.fields.enthalpy,
                    StateRole::accepted_n, runtime.restart_fields, index);
  for (std::size_t scalar = 0U;
       scalar < product.fields.scalars.size() && status; ++scalar) {
    status = append(product.fields.scalar_roles[scalar] ==
                            TransportedScalarRole::species
                        ? RestartFieldRole::independent_species
                        : RestartFieldRole::transported_scalar,
                    product.fields.scalars[scalar], StateRole::accepted_n,
                    runtime.restart_fields, index);
  }
  for (FieldId field : product.fields.esf_fields)
    if (status)
      status = append(RestartFieldRole::stochastic_field, field,
                      StateRole::accepted_n, runtime.restart_fields, index);
  if (status && !product.fields.esf_fields.empty())
    status = append(RestartFieldRole::stochastic_transport,
                    product.fields.esf_transport, StateRole::accepted_n,
                    runtime.restart_fields, index);
  if (status && !product.fields.esf_fields.empty())
    status = append(RestartFieldRole::stochastic_auxiliary,
                    product.fields.esf_auxiliary, StateRole::accepted_n,
                    runtime.restart_fields, index);
  if (status && product.esf.restart_carrier())
    status = append(RestartFieldRole::carrier_density, product.fields.rho,
                    StateRole::accepted_n, runtime.restart_fields, index);
  index = 0U;
  if (status)
    status = append(RestartFieldRole::velocity, product.fields.velocity,
                    StateRole::accepted_n_minus_one,
                    runtime.restart_previous_fields, index);
  if (status)
    status = append(RestartFieldRole::pressure_perturbation,
                    product.fields.pressure,
                    StateRole::accepted_n_minus_one,
                    runtime.restart_previous_fields, index);
  if (status)
    status = append(RestartFieldRole::enthalpy, product.fields.enthalpy,
                    StateRole::accepted_n_minus_one,
                    runtime.restart_previous_fields, index);
  for (std::size_t scalar = 0U;
       scalar < product.fields.scalars.size() && status; ++scalar) {
    status = append(product.fields.scalar_roles[scalar] ==
                            TransportedScalarRole::species
                        ? RestartFieldRole::independent_species
                        : RestartFieldRole::transported_scalar,
                    product.fields.scalars[scalar],
                    StateRole::accepted_n_minus_one,
                    runtime.restart_previous_fields, index);
  }
  for (FieldId field : product.fields.esf_fields)
    if (status)
      status = append(RestartFieldRole::stochastic_field, field,
                      StateRole::accepted_n_minus_one,
                      runtime.restart_previous_fields, index);
  if (status && !product.fields.esf_fields.empty())
    status =
        append(RestartFieldRole::stochastic_transport,
               product.fields.esf_transport, StateRole::accepted_n_minus_one,
               runtime.restart_previous_fields, index);
  if (status && !product.fields.esf_fields.empty())
    status = append(RestartFieldRole::stochastic_auxiliary,
                    product.fields.esf_auxiliary, StateRole::accepted_n_minus_one,
                    runtime.restart_previous_fields, index);
  if (status && product.esf.restart_carrier())
    status = append(RestartFieldRole::carrier_density, product.fields.rho,
                    StateRole::accepted_n_minus_one, runtime.restart_previous_fields, index);
  index = 0U;
  if (status)
    status = append(RestartFieldRole::enthalpy_nonadvective_rate,
                    product.fields.enthalpy_nonadvective_rate,
                    StateRole::accepted_n, runtime.restart_rate_fields,
                    index);
  for (std::size_t scalar = 0U;
       scalar < product.fields.scalar_nonadvective_rates.size() && status;
       ++scalar)
    status = append(RestartFieldRole::scalar_nonadvective_rate,
                    product.fields.scalar_nonadvective_rates[scalar],
                    StateRole::accepted_n, runtime.restart_rate_fields,
                    index);
  index = 0U;
  if (status)
    status = append(RestartFieldRole::enthalpy_nonadvective_rate,
                    product.fields.enthalpy_nonadvective_rate,
                    StateRole::accepted_n_minus_one,
                    runtime.restart_previous_rate_fields, index);
  for (std::size_t scalar = 0U;
       scalar < product.fields.scalar_nonadvective_rates.size() && status;
       ++scalar)
    status = append(RestartFieldRole::scalar_nonadvective_rate,
                    product.fields.scalar_nonadvective_rates[scalar],
                    StateRole::accepted_n_minus_one,
                    runtime.restart_previous_rate_fields, index);
  ConstFaceFluxView flux;
  ConstFaceFluxView previous_flux;
  if (status)
    status = runtime.final_flux_writer.committed(product.final_flux, flux);
  if (status)
    status = runtime.final_flux_writer.committed_previous(product.final_flux,
                                                          previous_flux);
  if (!status) return status;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  const auto payload = [](ConstFaceFluxView value) noexcept {
    std::uint64_t hash = detail::product_mix(
        UINT64_C(0xcbf29ce484222325), UINT64_C(0x666c757868697374));
    const std::array<ConstFaceFieldView, 3U> faces{
        value.x, value.y, value.z};
    for (ConstFaceFieldView face : faces) {
      hash = detail::product_mix(hash,
                                 static_cast<std::uint8_t>(face.axis));
      hash = detail::product_mix(hash, face.extents.x);
      hash = detail::product_mix(hash, face.extents.y);
      hash = detail::product_mix(hash, face.extents.z);
      for (std::int32_t z = 0; z < face.extents.z; ++z)
        for (std::int32_t y = 0; y < face.extents.y; ++y)
          for (std::int32_t x = 0; x < face.extents.x; ++x)
            hash = detail::product_mix(
                hash, product_double_bits(face.unchecked({x, y, z})));
    }
    return hash == 0U ? PlanFingerprint{1U} : hash;
  };
  detail::ProductFinalFluxHistoryDiagnostic flux_history;
  flux_history.valid = flux.certificate.valid() &&
                       previous_flux.certificate.valid() &&
                       flux.revision != 0U && previous_flux.revision != 0U;
  flux_history.accepted_revision = flux.revision;
  flux_history.previous_revision = previous_flux.revision;
  flux_history.accepted_certificate = flux.certificate;
  flux_history.previous_certificate = previous_flux.certificate;
  flux_history.accepted_payload = payload(flux);
  flux_history.previous_payload = payload(previous_flux);
  g_final_flux_history_diagnostic = flux_history;
  g_final_flux_history_published.store(flux_history.valid,
                                       std::memory_order_release);
#endif
  out = {
      product.geometry.global_cells(),
      product.patch,
      runtime.plan.fingerprint(),
      product.schema_fingerprint,
      product.geometry.fingerprint(),
      runtime.time.time(),
      runtime.time.last_accepted_dt(),
      runtime.pressure_reference,
      runtime.time.accepted_step(),
      runtime.time.next_generation(),
      {runtime.restart_fields.data(), runtime.restart_fields.size()},
      flux,
      {runtime.restart_previous_fields.data(),
       runtime.restart_previous_fields.size()},
      {runtime.restart_rate_fields.data(), runtime.restart_rate_fields.size()},
      {runtime.restart_previous_rate_fields.data(),
       runtime.restart_previous_rate_fields.size()},
      previous_flux,
      runtime.previous_pressure_reference,
      runtime.closed_mass_target,
      detail::product_method_history_signature(
          product.time.spec().scheme, !product.fields.scalars.empty(),
          product.reaction.enabled(),
          product.esf.enabled(), product.esf.tcr_history.enabled(),
          product.spray.enabled(), !product.patch_inlets.patches.empty(),
      product.time.spec().scheme == TimeScheme::cn_be && product.unity_lewis_enthalpy,
      detail::ColdHistoryRevision::pressure_coupled,
      product.time.spec().convective_cfl_definition, product.reference_outer_iterations,
      product.midpoint_enthalpy, product.summary.passive_workspace_bytes != 0U,
      product.esf_history_mode)};
  out.reaction_selection=product.reaction.selection();
  out.cell_records = product.spray.enabled()
                         ? product.spray.history.snapshot()
                         : product.esf.tcr_history.snapshot();
  return {};
}

Status ProductDriver::committed_surface_force(
    SurfaceForce& force, FinalForceCertificate& certificate) const noexcept {
  if (implementation_ == nullptr || !implementation_->initialized ||
      !implementation_->final_force_cache.has_value())
    return {StatusCode::invalid_plan, kProductInput};
  return implementation_->final_force_cache->committed(force, certificate);
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
Status ProductDriver::committed_thermo_for_test(StateRole role,
    ConstFieldView& density, ConstFieldView& temperature) const noexcept {
  if (implementation_ == nullptr || !implementation_->initialized ||
      (role != StateRole::accepted_n && role != StateRole::accepted_n_minus_one))
    return {StatusCode::invalid_plan, kProductInput};
  const auto& product = *implementation_->plan.implementation_;
  ConstFieldView rho, temp;
  auto status = product.layers.view(role, product.fields.rho, rho);
  if (status) status = product.layers.view(role, product.fields.temperature, temp);
  if (status) {density=rho;temperature=temp;}
  return status;
}
Status ProductDriver::committed_final_mass_flux_for_test(
    ConstFaceFluxView& out) const noexcept {
  out = {};
  if (implementation_ == nullptr || !implementation_->initialized)
    return {StatusCode::invalid_plan, kProductInput};
  const ProductDriver::Impl& runtime = *implementation_;
  const CompiledCasePlan::Impl& product = *runtime.plan.implementation_;
  return runtime.final_flux_writer.committed(product.final_flux, out);
}
#endif

}  // namespace hundun
