// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "app_init_gas_detail.hpp"

namespace hundun {

using plan_detail::boundary_owner_cell;
using plan_detail::development_options;
using plan_detail::kFnvOffset;
using plan_detail::kProductBinding;
using plan_detail::kProductCollective;
using plan_detail::kProductInput;
using plan_detail::product_double_bits;
using plan_detail::resolve_static_boundary_values;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::g_cold_velocity_dependents_diagnostic;
using plan_detail::g_cold_velocity_dependents_published;
using plan_detail::g_fresh_initialization_diagnostic;
using plan_detail::g_fresh_initialization_generation;
using plan_detail::g_fresh_initialization_poison_armed;
using plan_detail::g_fresh_initialization_poison_kind;
using plan_detail::g_fresh_initialization_poison_rank;
using plan_detail::g_fresh_initialization_published;
using plan_detail::publish_fresh_initialization_diagnostic;
#endif

Status ProductDriver::initialize(const DriverInitialState& initial) noexcept {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  // Each initialization attempt owns a fresh diagnostic epoch.  In
  // particular, an empty-activity Fresh bypass must never inherit an IBM or
  // Restart derived-state certificate from an earlier driver with the same
  // compiled-plan fingerprint.
  g_cold_velocity_dependents_published.store(false,
                                             std::memory_order_release);
  g_cold_velocity_dependents_diagnostic = {};
  g_fresh_initialization_published.store(false, std::memory_order_release);
  g_fresh_initialization_diagnostic = {};
#endif
  if (implementation_ == nullptr) {
    return {StatusCode::invalid_plan, kProductInput};
  }
  ProductDriver::Impl& runtime = *implementation_;
  CompiledCasePlan::Impl& product = *runtime.plan.implementation_;
  Status status =
      !runtime.initialized && product.development_mask == development_options() &&
              !product.pdf_start_step && !detail::pdf_start_step() &&
              std::isfinite(initial.pressure_reference) &&
              initial.pressure_reference > 0.0 &&
              std::isfinite(initial.temperature) &&
              std::isfinite(initial.velocity.x) &&
              std::isfinite(initial.velocity.y) &&
              std::isfinite(initial.velocity.z) &&
              std::isfinite(initial.start_time) &&
              initial.transported_scalars.size ==
                  product.fields.scalars.size() &&
              (initial.transported_scalars.size == 0U ||
               initial.transported_scalars.data != nullptr)
          ? Status{}
          : Status{StatusCode::invalid_plan, kProductInput};
  std::size_t species_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    const double value = initial.transported_scalars.data[index];
    if (!std::isfinite(value) ||
        (product.fields.scalar_roles[index] == TransportedScalarRole::species &&
         (value < 0.0 || value > 1.0)))
      status = {StatusCode::numerical_failure, kProductInput};
    if (status && product.fields.scalar_roles[index] ==
                      TransportedScalarRole::species)
      ++species_index;
  }
  if (status && species_index != runtime.species_values.size())
    status = {StatusCode::invalid_plan, kProductInput};
  status = product.reductions.consensus(status);
  if (!status) return status;

  std::uint64_t initial_contract =
      detail::product_mix(kFnvOffset, UINT64_C(0x6672657368696e69));
  initial_contract = detail::product_mix(
      initial_contract, product_double_bits(initial.pressure_reference));
  initial_contract = detail::product_mix(
      initial_contract, product_double_bits(initial.temperature));
  initial_contract = detail::product_mix(
      initial_contract, product_double_bits(initial.velocity.x));
  initial_contract = detail::product_mix(
      initial_contract, product_double_bits(initial.velocity.y));
  initial_contract = detail::product_mix(
      initial_contract, product_double_bits(initial.velocity.z));
  initial_contract = detail::product_mix(
      initial_contract, product_double_bits(initial.start_time));
  initial_contract = detail::product_mix(
      initial_contract, initial.transported_scalars.size);
  for (std::size_t index = 0U; index < initial.transported_scalars.size;
       ++index)
    initial_contract = detail::product_mix(
        initial_contract,
        product_double_bits(initial.transported_scalars.data[index]));
  const bool supplied=initial.gas_field_root!=nullptr;
  const bool varying=supplied || initial.regions.size;
  if (supplied) initial_contract=detail::product_mix(initial_contract,0x4741534649454c44ULL);
  if (initial.regions.size) {
    status = plan_detail::initial_regions(product, initial, initial_contract);
    status = product.reductions.consensus(status);
    if (!status) return status;
  }
  if (initial_contract == 0U) initial_contract = 1U;
  status = product.reductions.consensus_contract(initial_contract);
  if (!status) return status;

  species_index = 0U;
  for (std::size_t index = 0U; index < product.fields.scalars.size(); ++index)
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species)
      runtime.species_values[species_index++] =
          initial.transported_scalars.data[index];
  plan_detail::InitialGas background;
  status = plan_detail::initial_gas(
      product, initial, initial.temperature,
      {runtime.species_values.data(), runtime.species_values.size()},
      initial.transported_scalars, background);
  const auto& thermo = background.thermo;
  const auto& transport = background.transport;
  const double enthalpy = background.enthalpy, heat_capacity = background.heat_capacity;
  status = product.reductions.consensus(status);
  if (!status) return status;
  TimeControllerState controller;
  status = TimeControllerState::start(product.time, initial.start_time,
                                      controller);
  status = product.reductions.consensus(status);
  if (!status) return status;

  status = runtime.initialize_common_fields(initial, enthalpy, thermo,
                                            transport, heat_capacity);
  // Every rank must reach the same boundary-resolution sequence.  Field
  // binding is rank-local, while mass-flow boundary resolution may execute
  // collectives, so a local initialization failure cannot be allowed to
  // decide whether the next collective is entered.
  status = product.reductions.consensus(status);
  if (!status) return status;

  // The predictor treats the committed face flux as the fixed-flux boundary
  // authority.  Seed that history from the resolved physical velocity state,
  // rather than from the unconstrained interior initial value.  This is a
  // cold-start service; mass-flow normalization adds no hot-step collective.
  const StateLayers& const_layers = product.layers;
  ConstFieldView initial_density;
  ConstFieldView initial_velocity;
  ConstFieldView initial_enthalpy;
  ConstFieldView inlet_pressure;
  if (status)
    status = const_layers.view(StateRole::accepted_n, product.fields.pressure, inlet_pressure);
  if (status)
    status = const_layers.view(StateRole::accepted_n, product.fields.rho,
                               initial_density);
  if (status)
    status = const_layers.view(StateRole::accepted_n, product.fields.velocity,
                               initial_velocity);
  if (status)
    status = const_layers.view(StateRole::accepted_n, product.fields.enthalpy,
                               initial_enthalpy);
  species_index = 0U;
  std::size_t passive_index = 0U;
  for (std::size_t index = 0U;
       index < product.fields.scalars.size() && status; ++index) {
    if (product.fields.scalar_roles[index] ==
        TransportedScalarRole::species) {
      status = const_layers.view(StateRole::accepted_n,
                                 product.fields.scalars[index],
                                 runtime.species_accepted[species_index++]);
    } else {
      status = const_layers.view(StateRole::accepted_n,
                                 product.fields.scalars[index],
                                 runtime.passive_accepted[passive_index++]);
    }
  }
  if (status &&
      (species_index != runtime.species_accepted.size() ||
       passive_index != runtime.passive_accepted.size()))
    status = {StatusCode::invalid_plan, kProductBinding};
  status = product.reductions.consensus(status);
  if (!status) return status;
  // The carrier contract uses the mass actually stored in the fresh fluid
  // cells. Keep the original uniform-start reduction order when applicable.
  double volume_or_mass = 0.0;
  const Span<const double> dx = product.geometry.x().widths();
  const Span<const double> dy = product.geometry.y().widths();
  const Span<const double> dz = product.geometry.z().widths();
  const Span<const std::uint8_t> active =
      product.topology.has_value() ? product.topology->region()
                                   : Span<const std::uint8_t>{};
  for (std::int32_t z = 0; z < product.patch.cells.z; ++z)
    for (std::int32_t y = 0; y < product.patch.cells.y; ++y)
      for (std::int32_t x = 0; x < product.patch.cells.x; ++x)
        if (active.size == 0U ||
            active.data[static_cast<std::size_t>(x) +
                        static_cast<std::size_t>(product.patch.cells.x) *
                            (static_cast<std::size_t>(y) +
                             static_cast<std::size_t>(product.patch.cells.y) *
                                 z)] != 0U)
          volume_or_mass +=
              (varying ? initial_density.unchecked({x,y,z},0) : 1.0) *
              dx.data[static_cast<std::size_t>(product.patch.begin.x + x)] *
              dy.data[static_cast<std::size_t>(product.patch.begin.y + y)] *
              dz.data[static_cast<std::size_t>(product.patch.begin.z + z)];
  const double local_mass = varying ? volume_or_mass : thermo.rho * volume_or_mass;
  double global_mass = 0.0;
  status = product.reductions.checked_sum({&local_mass, 1U},
                                          {&global_mass, 1U});
  if (status && (!std::isfinite(global_mass) || global_mass <= 0.0))
    status = {StatusCode::numerical_failure, kProductInput};
  if (!status) return status;
  if (status)
    status = resolve_static_boundary_values(
        runtime.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
        product.geometry, product.patch, product.thermodynamics,
        initial.pressure_reference, initial_density, initial_velocity,
        initial_enthalpy,
        {runtime.species_accepted.data(), runtime.species_accepted.size()},
        {runtime.passive_accepted.data(), runtime.passive_accepted.size()},
        {runtime.species_values.data(), runtime.species_values.size()},
        runtime.boundary_scalars, runtime.boundary_vectors,
        runtime.boundary_normal_gradients, true, {}, inlet_pressure);
  FieldView initial_density_with_ghosts;
  FieldView initial_pressure_with_ghosts;
  FieldView initial_enthalpy_with_ghosts;
  FieldView initial_temperature_with_ghosts;
  FieldView initial_velocity_with_ghosts;
  if (status)
    status = product.layers.view(StateRole::accepted_n, product.fields.rho,
                                 initial_density_with_ghosts);
  if (status)
    status = product.layers.view(StateRole::accepted_n,
                                 product.fields.pressure,
                                 initial_pressure_with_ghosts);
  if (status)
    status = product.layers.view(StateRole::accepted_n,
                                 product.fields.enthalpy,
                                 initial_enthalpy_with_ghosts);
  if (status)
    status = product.layers.view(StateRole::accepted_n,
                                 product.fields.temperature,
                                 initial_temperature_with_ghosts);
  if (status)
    status = product.layers.view(StateRole::accepted_n,
                                 product.fields.velocity,
                                 initial_velocity_with_ghosts);
  if (status)
    status = apply_boundary_ghosts(
        BoundaryStage::momentum, product.boundary,
        {&initial_velocity_with_ghosts, 1U},
        runtime.resolved_boundary_values());
  if (status)
    status = apply_boundary_ghosts(
        BoundaryStage::pressure, product.boundary,
        {&initial_pressure_with_ghosts, 1U},
        runtime.resolved_boundary_values());
  if (status)
    status = apply_boundary_ghosts(
        BoundaryStage::enthalpy, product.boundary,
        {&initial_enthalpy_with_ghosts, 1U},
        runtime.resolved_boundary_values());
  if (status && !product.fields.scalars.empty()) {
    species_index = 0U;
    passive_index = 0U;
    for (std::size_t scalar = 0U;
         scalar < product.fields.scalars.size() && status; ++scalar) {
      status = product.layers.view(StateRole::accepted_n,
                                   product.fields.scalars[scalar],
                                   runtime.halo_views[scalar]);
      if (!status) break;
      if (product.fields.scalar_roles[scalar] ==
          TransportedScalarRole::species) {
        runtime.species_accepted[species_index++] =
            as_const(runtime.halo_views[scalar]);
      } else {
        runtime.passive_accepted[passive_index++] =
            as_const(runtime.halo_views[scalar]);
      }
    }
    if (status)
      status = apply_boundary_ghosts(
          BoundaryStage::scalar, product.boundary,
          {runtime.halo_views.data(), product.fields.scalars.size()},
          runtime.resolved_boundary_values());
    if (status) {
      species_index = 0U;
      passive_index = 0U;
      for (std::size_t scalar = 0U; scalar < product.fields.scalars.size();
           ++scalar) {
        if (product.fields.scalar_roles[scalar] ==
            TransportedScalarRole::species)
          runtime.species_accepted[species_index++] =
              as_const(runtime.halo_views[scalar]);
        else
          runtime.passive_accepted[passive_index++] =
              as_const(runtime.halo_views[scalar]);
      }
    }
  }
  FieldView initial_heat_capacity;
  FieldView initial_compressibility;
  FieldView initial_enthalpy_compressibility;
  FieldView initial_molecular_viscosity;
  FieldView initial_effective_viscosity;
  FieldView initial_conductivity;
  FieldView initial_enthalpy_diffusivity;
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace, product.fields.heat_capacity,
        initial_heat_capacity);
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace, product.fields.compressibility,
        initial_compressibility);
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace,
        product.fields.enthalpy_compressibility,
        initial_enthalpy_compressibility);
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace,
        product.fields.molecular_viscosity, initial_molecular_viscosity);
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace,
        product.fields.effective_viscosity, initial_effective_viscosity);
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace,
        product.fields.thermal_conductivity, initial_conductivity);
  if (status)
    status = product.layers.runtime_view(
        FieldLifetime::persistent_workspace,
        product.fields.enthalpy_diffusivity, initial_enthalpy_diffusivity);
  if (status && runtime.boundary_thermo_authority_fields.size() !=
                    runtime.species_accepted.size() + 2U)
    status = {StatusCode::invalid_plan, kProductBinding};
  if (status) {
    runtime.boundary_thermo_authority_fields[0U] =
        make_boundary_ghost_field_authority(
            as_const(initial_pressure_with_ghosts));
    runtime.boundary_thermo_authority_fields[1U] =
        make_boundary_ghost_field_authority(
            as_const(initial_enthalpy_with_ghosts));
    for (std::size_t species = 0U;
         species < runtime.species_accepted.size(); ++species)
      runtime.boundary_thermo_authority_fields[species + 2U] =
          make_boundary_ghost_field_authority(
              runtime.species_accepted[species]);
    const std::int32_t reach_value = std::max(
        {initial_pressure_with_ghosts.ghosts.x,
         initial_pressure_with_ghosts.ghosts.y,
         initial_pressure_with_ghosts.ghosts.z});
    if (reach_value <= 0 || reach_value > UINT8_MAX) {
      status = {StatusCode::invalid_plan, kProductBinding};
    } else {
      const BoundaryThermophysicalGhostAuthority authority{
          static_cast<std::uintptr_t>(product.fingerprint),
          product.boundary.revision(),
          product.boundary.local_layout_fingerprint(), product.patch.cells,
          initial_pressure_with_ghosts.ghosts,
          static_cast<std::uint8_t>(reach_value),
          {runtime.boundary_thermo_authority_fields.data(),
           runtime.boundary_thermo_authority_fields.size()}};
      status = BoundaryThermophysicalFaceClosure::close(
          product.boundary, product.thermodynamics, product.transport,
          {initial.pressure_reference,
           as_const(initial_pressure_with_ghosts),
           as_const(initial_enthalpy_with_ghosts),
           {runtime.species_accepted.data(),
            runtime.species_accepted.size()},
           authority, BoundaryThermophysicalClosureKind::physical_inlet_face},
          {initial_density_with_ghosts, initial_temperature_with_ghosts,
           initial_heat_capacity, initial_compressibility,
           initial_enthalpy_compressibility, initial_molecular_viscosity,
           initial_conductivity, initial_enthalpy_diffusivity});
    }
  }
  // The physical inlet closure above changed molecular mu from the uniform
  // owner composition to the prescribed face composition. Pair mu_eff with
  // that same face material before any predictor consumes mu_eff-mu. Fresh
  // non-IBM initialization does not run rebuild_cold_velocity_dependents().
  if(status)
    status=BoundaryThermophysicalFaceClosure::refresh_inlet_material(
        product.boundary,product.thermodynamics,product.transport,
        initial.pressure_reference,as_const(initial_pressure_with_ghosts),
        {{},{},{},{},{},initial_molecular_viscosity,{},{}},
        initial_effective_viscosity, as_const(initial_enthalpy_with_ghosts),
        {runtime.species_accepted.data(), runtime.species_accepted.size()});
  initial_density = as_const(initial_density_with_ghosts);
  initial_velocity = as_const(initial_velocity_with_ghosts);
  initial_enthalpy = as_const(initial_enthalpy_with_ghosts);
  status = product.reductions.consensus(status);
  if (!status) return status;

  FaceFluxView mechanical_flux;
  status = product.phi_workspace.workspace_view(0U, 1U, mechanical_flux);
  status = product.reductions.consensus(status);
  if (!status) return status;
  const auto mass_speed = [&](CartesianAxis axis, Int3 right, double nominal) {
    if (!varying) return thermo.rho*nominal;
    Int3 left = right;
    const auto normal = axis == CartesianAxis::x ? left.x-- :
                        axis == CartesianAxis::y ? left.y-- : left.z--;
    const double density=detail::interpolate_face(product.equations.kernels(),axis,normal,
                         initial_density.unchecked(left,0),initial_density.unchecked(right,0));
    if (!supplied) return density*nominal;
    const auto d=axis==CartesianAxis::x?0:axis==CartesianAxis::y?1:2;
    return density*detail::interpolate_face(product.equations.kernels(),axis,normal,
                   initial_velocity.unchecked(left,d),initial_velocity.unchecked(right,d));
  };
  for (std::int32_t z = 0; z < mechanical_flux.x.extents.z; ++z)
    for (std::int32_t y = 0; y < mechanical_flux.x.extents.y; ++y)
      for (std::int32_t x = 0; x < mechanical_flux.x.extents.x; ++x)
        mechanical_flux.x.unchecked({x, y, z}) =
            mass_speed(CartesianAxis::x, {x,y,z},initial.velocity.x) *
            dy.data[static_cast<std::size_t>(product.patch.begin.y + y)] *
            dz.data[static_cast<std::size_t>(product.patch.begin.z + z)];
  for (std::int32_t z = 0; z < mechanical_flux.y.extents.z; ++z)
    for (std::int32_t y = 0; y < mechanical_flux.y.extents.y; ++y)
      for (std::int32_t x = 0; x < mechanical_flux.y.extents.x; ++x)
        mechanical_flux.y.unchecked({x, y, z}) =
            mass_speed(CartesianAxis::y, {x,y,z},initial.velocity.y) *
            dx.data[static_cast<std::size_t>(product.patch.begin.x + x)] *
            dz.data[static_cast<std::size_t>(product.patch.begin.z + z)];
  for (std::int32_t z = 0; z < mechanical_flux.z.extents.z; ++z)
    for (std::int32_t y = 0; y < mechanical_flux.z.extents.y; ++y)
      for (std::int32_t x = 0; x < mechanical_flux.z.extents.x; ++x)
        mechanical_flux.z.unchecked({x, y, z}) =
            mass_speed(CartesianAxis::z, {x,y,z},initial.velocity.z) *
            dx.data[static_cast<std::size_t>(product.patch.begin.x + x)] *
            dy.data[static_cast<std::size_t>(product.patch.begin.y + y)];
  const std::array<FaceFieldView, 3U> mechanical_flux_fields{
      mechanical_flux.x, mechanical_flux.y, mechanical_flux.z};
  for (std::size_t face_index = 0U; face_index < 6U && status;
       ++face_index) {
    const auto face = static_cast<CartesianFace>(face_index);
    const BoundaryFacePlan* face_plan = nullptr;
    if (!product.boundary.face(face, face_plan) || face_plan == nullptr) {
      status = {StatusCode::invalid_plan, kProductBinding};
      break;
    }
    if (!face_plan->local_owner || face_plan->periodic) continue;
    const auto axis = face_index < 2U
                          ? CartesianAxis::x
                          : (face_index < 4U ? CartesianAxis::y
                                             : CartesianAxis::z);
    const bool high = (face_index & 1U) != 0U;
    const std::int32_t normal_extent =
        axis == CartesianAxis::x
            ? product.patch.cells.x
            : (axis == CartesianAxis::y ? product.patch.cells.y
                                         : product.patch.cells.z);
    const std::int32_t normal = high ? normal_extent : 0;
    const std::int32_t inner_count =
        axis == CartesianAxis::x ? product.patch.cells.y
                                 : product.patch.cells.x;
    const std::int32_t outer_count =
        axis == CartesianAxis::z ? product.patch.cells.y
                                 : product.patch.cells.z;
    const std::uint8_t component =
        static_cast<std::uint8_t>(face_index / 2U);
    FaceFieldView flux = mechanical_flux_fields[component];
    for (std::int32_t outer = 0; outer < outer_count; ++outer) {
      for (std::int32_t inner = 0; inner < inner_count; ++inner) {
        const Int3 owner =
            boundary_owner_cell(face, product.patch.cells, inner, outer);
        Int3 ghost = owner;
        Int3 face_cell{};
        if (axis == CartesianAxis::x) {
          ghost.x = high ? product.patch.cells.x : -1;
          face_cell = {normal, inner, outer};
        } else if (axis == CartesianAxis::y) {
          ghost.y = high ? product.patch.cells.y : -1;
          face_cell = {inner, normal, outer};
        } else {
          ghost.z = high ? product.patch.cells.z : -1;
          face_cell = {inner, outer, normal};
        }
        const Int3 left = high ? owner : ghost;
        const Int3 right = high ? ghost : owner;
        const double velocity_face = detail::interpolate_face(
            product.equations.kernels(), axis, normal,
            initial_velocity_with_ghosts.unchecked(left, component),
            initial_velocity_with_ghosts.unchecked(right, component));
        const double value =
            (varying ? initial_density.unchecked(owner,0) : thermo.rho) * velocity_face *
            detail::face_area(product.equations.kernels(), axis, face_cell);
        if (!std::isfinite(velocity_face) || !std::isfinite(value)) {
          status = {StatusCode::numerical_failure, kProductBinding};
          break;
        }
        flux.unchecked(face_cell) = value;
      }
      if (!status) break;
    }
  }
  FaceFluxView initial_flux = mechanical_flux;
  const bool fresh_open_physical_flux =
      product.boundary.pressure_reference() ==
      PressureReferenceKind::boundary_absolute;
  if (status && fresh_open_physical_flux)
    status = product.phi_workspace.workspace_view(1U, 1U, initial_flux);
  if (status && fresh_open_physical_flux) {
    status = product.candidate_boundary_finalizer.ready()
                 ? product.candidate_boundary_finalizer
                       .close_fresh_physical_flux(
                           {initial.pressure_reference,
                            as_const(initial_pressure_with_ghosts),
                            as_const(initial_velocity_with_ghosts),
                            {runtime.species_accepted.data(),
                             runtime.species_accepted.size()},
                            as_const(mechanical_flux), initial_flux},
                           product.reductions)
                 : Status{StatusCode::invalid_plan, kProductBinding};
  }
  if (status && !fresh_open_physical_flux &&
      product.ibm_equations.has_value())
    status = product.ibm_equations->zero_interface_flux(initial_flux);
  // A fresh IBM state is not generally compatible with the conservative face
  // flux assembled above.  Project U and phi as one certified transaction
  // before the final-flux writer can publish either value as accepted history.
  // The projection API deliberately has no pressure destination.
  std::array<FieldView, 3U> initial_velocity_layers{};
  if (status) {
    const std::array<StateRole, 3U> roles{{
        StateRole::accepted_n, StateRole::accepted_n_minus_one,
        StateRole::trial}};
    for (std::size_t role = 0U; role < roles.size() && status; ++role)
      status = product.layers.view(roles[role], product.fields.velocity,
                                   initial_velocity_layers[role]);
  }
  if (status && !product.fresh_projection.has_value())
    status = {StatusCode::invalid_plan, kProductBinding};
  // Flux construction, IBM interface closure, and layer lookup are all
  // local.  Rendezvous once more before prepare(), whose first operation is
  // collective, so every rank either enters it or returns together.
  status = product.reductions.consensus(status);
  if (!status) return status;
  FreshStartKinematicProjectionPreparedCertificate fresh_prepared;
  FreshStartKinematicProjectionSolvedCertificate fresh_solved;
  FreshStartKinematicProjectionCandidateCertificate fresh_candidate;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  detail::FreshInitializationDiagnostic fresh_diagnostic;
  fresh_diagnostic.valid = true;
  fresh_diagnostic.driver_plan = product.fingerprint;
  fresh_diagnostic.generation =
      g_fresh_initialization_generation.fetch_add(
          RevisionToken{1U}, std::memory_order_acq_rel) +
      RevisionToken{1U};
  fresh_diagnostic.immersed = product.topology.has_value();
  fresh_diagnostic.projection_attempted = !supplied && product.topology.has_value();
  fresh_diagnostic.no_ibm_bypassed = !product.topology.has_value();
  if (product.fresh_projection.has_value())
    fresh_diagnostic.red_plan = product.fresh_projection->red().plan;
#endif
  // A supplied compressible state already carries the physical divergence.
  // Enforcing a steady, divergence-free cold velocity here would remove its
  // expansion. Keep the boundary/solid face closure and history audits.
  if (!supplied) {
    if (status) {
      RevisionToken fresh_state = detail::product_mix(
          product.fingerprint, initial_density.revision);
      for (const FieldView layer : initial_velocity_layers)
        fresh_state = detail::product_mix(fresh_state, layer.revision);
      fresh_state = detail::product_mix(fresh_state, initial_flux.revision);
      if (fresh_state == 0U) fresh_state = 1U;
      const FreshStartKinematicProjectionInput fresh_input{
          initial_density,
          as_const(initial_velocity_layers[0U]),
          as_const(initial_velocity_layers[1U]),
          as_const(initial_velocity_layers[2U]),
          as_const(initial_flux),
          fresh_state};
      status = product.fresh_projection->prepare(fresh_input, fresh_prepared);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
      if (status)
        fresh_diagnostic.prepared_lineage = fresh_prepared.lineage();
#endif
    }
    if (status)
      status = product.fresh_projection->solve(fresh_prepared, fresh_solved,
                                               &runtime.resources);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    if (status) {
      fresh_diagnostic.solve = fresh_solved.result();
      fresh_diagnostic.solved_lineage = fresh_solved.lineage();
    }
#endif
    if (status)
      status = product.fresh_projection->audit(fresh_solved, fresh_candidate);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    if (status) {
      fresh_diagnostic.audited = true;
      fresh_diagnostic.candidate_lineage = fresh_candidate.lineage();
      fresh_diagnostic.initial_continuity_maximum =
          fresh_candidate.initial_continuity_maximum();
      fresh_diagnostic.final_continuity_maximum =
          fresh_candidate.final_continuity_maximum();
      fresh_diagnostic.continuity_limit =
          1.0e-12 + 1.0e-10 *
                         fresh_candidate.initial_continuity_maximum();
    }
    if (status && g_fresh_initialization_poison_armed.exchange(
                      false, std::memory_order_acq_rel)) {
      int rank = -1;
      if (MPI_Comm_rank(runtime.communicator, &rank) != MPI_SUCCESS) {
        status = {StatusCode::mpi_failure, kProductCollective};
      } else if (rank == g_fresh_initialization_poison_rank.load(
                             std::memory_order_acquire)) {
        const auto poison_kind = static_cast<detail::FreshInitializationPoisonKind>(
            g_fresh_initialization_poison_kind.load(std::memory_order_acquire));
        if (poison_kind == detail::FreshInitializationPoisonKind::velocity) {
          FieldView poisoned;
          status = product.layers.runtime_view(
              FieldLifetime::persistent_workspace,
              product.fields.pressure_energy_candidate_velocity, poisoned);
          if (status) {
            double& value = poisoned.unchecked({0, 0, 0}, 0U);
            value = std::nextafter(value,
                                   std::numeric_limits<double>::infinity());
          }
        } else {
          FaceFluxView poisoned;
          status = product.phi_workspace.workspace_view(
              2U, initial_flux.revision, poisoned);
          if (status) {
            double& value = poisoned.x.unchecked({0, 0, 0});
            value = std::nextafter(value,
                                   std::numeric_limits<double>::infinity());
          }
        }
      }
    }
#endif
    status = product.reductions.consensus(status);
    if (status)
      status = product.fresh_projection->commit(
          fresh_candidate,
          {initial_velocity_layers.data(), initial_velocity_layers.size()},
          initial_flux);
  }
  // Projection may update pressure-outlet faces and their owner velocity.
  // Replay the exact same physical closure against that committed U/phi
  // candidate and require a bit-stable fixed point before either becomes
  // accepted history.  The replay uses replica 3; projection owns replica 2.
  if (status && fresh_open_physical_flux) {
    FaceFluxView replayed_flux;
    status = product.phi_workspace.workspace_view(
        3U, initial_flux.revision, replayed_flux);
    if (status)
      status = product.candidate_boundary_finalizer
                   .close_fresh_physical_flux(
                       {initial.pressure_reference,
                        as_const(initial_pressure_with_ghosts),
                        as_const(initial_velocity_layers[0U]),
                        {runtime.species_accepted.data(),
                         runtime.species_accepted.size()},
                        as_const(initial_flux), replayed_flux},
                       product.reductions);
    bool bitwise_sealed = static_cast<bool>(status);
    if (status) {
      const std::array<ConstFaceFieldView, 3U> accepted_faces{
          as_const(initial_flux.x), as_const(initial_flux.y),
          as_const(initial_flux.z)};
      const std::array<ConstFaceFieldView, 3U> replayed_faces{
          as_const(replayed_flux.x), as_const(replayed_flux.y),
          as_const(replayed_flux.z)};
      for (std::size_t axis = 0U;
           axis < accepted_faces.size() && bitwise_sealed; ++axis)
        for (std::int32_t z = 0;
             z < accepted_faces[axis].extents.z && bitwise_sealed; ++z)
          for (std::int32_t y = 0;
               y < accepted_faces[axis].extents.y && bitwise_sealed; ++y)
            for (std::int32_t x = 0;
                 x < accepted_faces[axis].extents.x; ++x)
              if (std::memcmp(
                      &accepted_faces[axis].unchecked({x, y, z}),
                      &replayed_faces[axis].unchecked({x, y, z}),
                      sizeof(double)) != 0) {
                bitwise_sealed = false;
                break;
              }
    }
    status = product.reductions.consensus(
        status && bitwise_sealed
            ? Status{}
            : (status ? Status{StatusCode::rejected_step, kProductBinding}
                      : status));
  }
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (status) fresh_diagnostic.committed = true;
#endif
  // Inert uniform cold histories already have zero nonadvective rates.
  // Reacting uniform gas still needs its initial chemical derivative; omitting
  // it silently delays chemistry until the second accepted step.
  // A mechanism without a reactor may still have nonuniform species
  // and temperature. Rebuild transport history from that actual state.
  if (status && (product.topology.has_value() || product.material || product.reaction.enabled()))
    status = runtime.rebuild_cold_velocity_dependents(
        initial.pressure_reference, false);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  if (status && g_cold_velocity_dependents_published.load(
                    std::memory_order_acquire)) {
    const detail::ColdVelocityDependentsDiagnostic& derived =
        g_cold_velocity_dependents_diagnostic;
    if (derived.valid && !derived.restart &&
        derived.driver_plan == product.fingerprint) {
      fresh_diagnostic.derived_velocity_dependents_rebuilt = derived.rebuilt;
      fresh_diagnostic.derived_velocity_lineage = derived.lineage;
      fresh_diagnostic.maximum_h_by_a_velocity_difference =
          derived.maximum_h_by_a_velocity_difference;
      fresh_diagnostic.velocity_gradient_nonfinite_count =
          derived.velocity_gradient_nonfinite_count;
      fresh_diagnostic.effective_viscosity_nonpositive_count =
          derived.effective_viscosity_nonpositive_count;
      fresh_diagnostic.solid_velocity_gradient_nonfinite_count =
          derived.solid_velocity_gradient_nonfinite_count;
      fresh_diagnostic.velocity_dependent_rate_layers_bitwise_equal =
          derived.rate_layers_bitwise_equal;
    }
  }
#endif
  if (supplied) {
    status=product.reductions.consensus(status);
    if (status) status=plan_detail::report_imported_gas(
        runtime.communicator,product.patch.begin,product.patch.cells,dx,dy,dz,active,
        initial.pressure_reference,initial_density,initial_velocity,inlet_pressure,initial_enthalpy);
  }
  if (status)
    status = runtime.final_flux_writer.initialize_committed(
        product.final_flux, as_const(initial_flux));
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  {
    double local_face_envelope = 0.0;
    const Span<const std::uint8_t> diagnostic_activity =
        product.topology.has_value() ? product.topology->region()
                                     : Span<const std::uint8_t>{};
    for (std::int32_t z = 0; z < product.patch.cells.z; ++z)
      for (std::int32_t y = 0; y < product.patch.cells.y; ++y)
        for (std::int32_t x = 0; x < product.patch.cells.x; ++x) {
          const std::size_t flat =
              static_cast<std::size_t>(x) +
              static_cast<std::size_t>(product.patch.cells.x) *
                  (static_cast<std::size_t>(y) +
                   static_cast<std::size_t>(product.patch.cells.y) *
                       static_cast<std::size_t>(z));
          if (diagnostic_activity.size != 0U &&
              diagnostic_activity.data[flat] == 0U)
            continue;
          const double envelope =
              std::abs(initial_flux.x.unchecked({x, y, z})) +
              std::abs(initial_flux.x.unchecked({x + 1, y, z})) +
              std::abs(initial_flux.y.unchecked({x, y, z})) +
              std::abs(initial_flux.y.unchecked({x, y + 1, z})) +
              std::abs(initial_flux.z.unchecked({x, y, z})) +
              std::abs(initial_flux.z.unchecked({x, y, z + 1}));
          local_face_envelope = std::max(local_face_envelope, envelope);
        }
    double global_face_envelope = 0.0;
    if (MPI_Allreduce(&local_face_envelope, &global_face_envelope, 1,
                      MPI_DOUBLE, MPI_MAX, runtime.communicator) == MPI_SUCCESS)
      fresh_diagnostic.maximum_face_envelope = global_face_envelope;

    std::uint64_t local_cut_nonzero = 0U;
    std::uint64_t local_cut_negative_zero = 0U;
    if (product.topology.has_value()) {
      const Span<const ImmersedLink> links = product.topology->links();
      for (std::size_t link_index = 0U; link_index < links.size; ++link_index) {
        const ImmersedLink& link = links.data[link_index];
        Int3 face = link.fluid_local_index;
        const FaceFieldView* selected = &initial_flux.x;
        switch (link.direction) {
          case ImmersedFaceDirection::x_negative:
            selected = &initial_flux.x;
            break;
          case ImmersedFaceDirection::x_positive:
            selected = &initial_flux.x;
            ++face.x;
            break;
          case ImmersedFaceDirection::y_negative:
            selected = &initial_flux.y;
            break;
          case ImmersedFaceDirection::y_positive:
            selected = &initial_flux.y;
            ++face.y;
            break;
          case ImmersedFaceDirection::z_negative:
            selected = &initial_flux.z;
            break;
          case ImmersedFaceDirection::z_positive:
            selected = &initial_flux.z;
            ++face.z;
            break;
        }
        const double value = selected->unchecked(face);
        // Both IEEE zero signs are physically zero flux.  Keep the sign count
        // separately so the diagnostic can still certify the wire image
        // without misclassifying a restored -0.0 face as leakage.
        if (value != 0.0) ++local_cut_nonzero;
        if (value == 0.0 && std::signbit(value))
          ++local_cut_negative_zero;
      }
    }
    std::array<std::uint64_t, 2U> local_cut{
        local_cut_nonzero, local_cut_negative_zero};
    std::array<std::uint64_t, 2U> global_cut{};
    if (MPI_Allreduce(local_cut.data(), global_cut.data(),
                      static_cast<int>(local_cut.size()), MPI_UINT64_T,
                      MPI_SUM, runtime.communicator) == MPI_SUCCESS) {
      fresh_diagnostic.cut_face_nonzero_count = global_cut[0U];
      fresh_diagnostic.cut_face_negative_zero_count = global_cut[1U];
    }

    std::uint64_t local_solid_nonzero = 0U;
    bool local_layers_equal = true;
    for (std::int32_t z = 0; z < product.patch.cells.z; ++z)
      for (std::int32_t y = 0; y < product.patch.cells.y; ++y)
        for (std::int32_t x = 0; x < product.patch.cells.x; ++x) {
          const std::size_t flat =
              static_cast<std::size_t>(x) +
              static_cast<std::size_t>(product.patch.cells.x) *
                  (static_cast<std::size_t>(y) +
                   static_cast<std::size_t>(product.patch.cells.y) *
                       static_cast<std::size_t>(z));
          for (std::uint8_t component = 0U; component < 3U; ++component) {
            const std::uint64_t accepted_bits = product_double_bits(
                initial_velocity_layers[0U].unchecked({x, y, z}, component));
            for (std::size_t layer = 1U;
                 layer < initial_velocity_layers.size(); ++layer)
              local_layers_equal =
                  local_layers_equal &&
                  accepted_bits == product_double_bits(
                                       initial_velocity_layers[layer].unchecked(
                                           {x, y, z}, component));
            if (diagnostic_activity.size != 0U &&
                diagnostic_activity.data[flat] == 0U &&
                accepted_bits != product_double_bits(0.0))
              ++local_solid_nonzero;
          }
        }
    std::uint64_t global_solid_nonzero = 0U;
    int local_equal = local_layers_equal ? 1 : 0;
    int global_equal = 0;
    if (MPI_Allreduce(&local_solid_nonzero, &global_solid_nonzero, 1,
                      MPI_UINT64_T, MPI_SUM,
                      runtime.communicator) == MPI_SUCCESS)
      fresh_diagnostic.solid_nonpositive_zero_component_count =
          global_solid_nonzero;
    if (MPI_Allreduce(&local_equal, &global_equal, 1, MPI_INT, MPI_MIN,
                      runtime.communicator) == MPI_SUCCESS)
      fresh_diagnostic.velocity_layers_bitwise_equal = global_equal != 0;
  }
  fresh_diagnostic.terminal_status = status;
  publish_fresh_initialization_diagnostic(fresh_diagnostic);
#endif
  if (!status) return status;
  runtime.time = std::move(controller);
  runtime.pressure_reference = initial.pressure_reference;
  runtime.previous_pressure_reference = initial.pressure_reference;
  runtime.closed_mass_target = global_mass;
  runtime.pressure_correction_warm_start_valid = false;
  runtime.enthalpy_ghosts = {};
  runtime.temperature_ghosts = {};
  std::fill(runtime.species_ghosts.begin(), runtime.species_ghosts.end(),
            ThermophysicalGhostHistory{});
  std::fill(runtime.passive_ghosts.begin(), runtime.passive_ghosts.end(),
            ThermophysicalGhostHistory{});
  runtime.predictor_diagnostics = {};
  runtime.balance_history = {};
  runtime.initialized = true;
  return {};
}

}  // namespace hundun
