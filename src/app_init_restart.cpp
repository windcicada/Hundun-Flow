// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"

namespace hundun {

using plan_detail::development_options;
using plan_detail::kFnvOffset;
using plan_detail::kPdfMatch;
using plan_detail::kProductAllocation;
using plan_detail::kProductBinding;
using plan_detail::kProductCommunication;
using plan_detail::kProductHistoryIncompatible;
using plan_detail::kProductInput;
using plan_detail::product_collective_status;
using plan_detail::resolve_static_boundary_values;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::consume_restart_restore_allocation_failure;
using plan_detail::g_cold_velocity_dependents_diagnostic;
using plan_detail::g_cold_velocity_dependents_published;
using plan_detail::g_fresh_initialization_diagnostic;
using plan_detail::g_fresh_initialization_published;
using plan_detail::g_restart_restore_allocation_lowest_failing_rank;
#endif

Status ProductDriver::initialize_restart(
    const RestartImage& image,
    RestartStorageCompatibility compatibility,
    RestartHistoryPolicy history_policy) noexcept try {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  g_cold_velocity_dependents_published.store(false,
                                             std::memory_order_release);
  g_cold_velocity_dependents_diagnostic = {};
  g_fresh_initialization_published.store(false, std::memory_order_release);
  g_fresh_initialization_diagnostic = {};
#endif
  if (implementation_ == nullptr)
    return {StatusCode::invalid_plan, kProductInput};
  ProductDriver::Impl& runtime = *implementation_;
  CompiledCasePlan::Impl& product = *runtime.plan.implementation_;
  const bool complete_source_history = !image.backward_euler_recovery;
  const bool method_recovery =
      history_policy == RestartHistoryPolicy::rebuild_method_history;
  const bool exact_history = complete_source_history && !method_recovery;
  const auto history_compatibility =
      image.history_compatibility(detail::product_method_history_signature(
          product.time.spec().scheme, !product.fields.scalars.empty(),
          product.reaction.enabled(),
          product.esf.enabled(), product.esf.tcr_history.enabled(),
          product.spray.enabled(), !product.patch_inlets.patches.empty(),
      product.time.spec().scheme == TimeScheme::cn_be && product.unity_lewis_enthalpy,
      detail::ColdHistoryRevision::pressure_coupled,
      product.time.spec().convective_cfl_definition, product.reference_outer_iterations,
      product.midpoint_enthalpy, product.summary.passive_workspace_bytes != 0U,
      product.esf_history_mode));
  const bool current_identity = image.plan == runtime.plan.fingerprint() &&
                                image.schema == product.schema_fingerprint;
  const bool chemistry_refinement = history_policy == RestartHistoryPolicy::refine_chemistry;
  const bool refined_identity = chemistry_refinement && complete_source_history &&
      compatibility == RestartStorageCompatibility::strict && product.chemistry_source_plan &&
      image.source_format_version >= 3U && image.plan == product.chemistry_source_plan &&
      image.schema == product.schema_fingerprint;
  const bool legacy_identity =
      compatibility == RestartStorageCompatibility::mg_bundle_ghost_v1 &&
      exact_history && image.plan == product.legacy_mg_fingerprint &&
      image.schema == product.legacy_mg_schema_fingerprint;
  const bool known_method_identity = method_recovery && complete_source_history &&
      compatibility == RestartStorageCompatibility::strict &&
      image.plan != 0U &&
      ((product.transport_source_plan != 0U &&
        image.plan == product.transport_source_plan &&
        std::find(product.transport_source_histories.begin(),
                  product.transport_source_histories.end(),
                  image.method_history_signature) != product.transport_source_histories.end()) ||
       (product.transport_source_plan == 0U &&
        image.plan == (product.time.spec().scheme == TimeScheme::cn_be
                          ? product.legacy_time_fingerprint
                          : product.legacy_afc_v3_fingerprint))) &&
      image.schema == (product.transport_source_plan != 0U
          ? product.transport_source_schema : product.schema_fingerprint);
  Status status =
      !runtime.initialized && product.reaction.compatible(image.reaction_selection) &&
              product.development_mask == development_options() &&
              product.pdf_start_step == detail::pdf_start_step() &&
              (!product.pdf_start_step ||
               (current_identity && (exact_history ? image.step > product.pdf_start_step
                   : image.source_format_version == 1U && image.step == product.pdf_start_step))) &&
              (product.transport_source_plan == 0U || !method_recovery || known_method_identity) &&
              (history_policy == RestartHistoryPolicy::require_compatible ||
               history_policy == RestartHistoryPolicy::rebuild_method_history ||
               chemistry_refinement) && (!chemistry_refinement || refined_identity) &&
              (!method_recovery ||
               compatibility == RestartStorageCompatibility::strict) &&
              (compatibility == RestartStorageCompatibility::strict ||
               compatibility ==
                   RestartStorageCompatibility::mg_bundle_ghost_v1) &&
              std::isfinite(image.time) && std::isfinite(image.dt) &&
              image.dt > 0.0 && std::isfinite(image.pressure_reference) &&
              image.pressure_reference > 0.0 && image.step != 0U &&
              (!complete_source_history ||
               (image.controller_state != 0U &&
                std::isfinite(image.previous_pressure_reference) &&
                image.previous_pressure_reference > 0.0 &&
                std::isfinite(image.closed_mass_target) &&
                image.closed_mass_target > 0.0 &&
                image.previous_mass_flux_revision != 0U &&
                image.previous_mass_flux_revision <
                    image.final_mass_flux_revision &&
                image.final_mass_flux_revision !=
                    std::numeric_limits<RevisionToken>::max()))
          ? Status{}
          : Status{StatusCode::invalid_plan, kProductInput};
  const auto same_int3 = [](Int3 left, Int3 right) noexcept {
    return left.x == right.x && left.y == right.y && left.z == right.z;
  };
  if (status && exact_history &&
      history_compatibility != RestartHistoryCompatibility::compatible)
    status = {StatusCode::invalid_plan, kProductHistoryIncompatible};
  if (status &&
      (((image.source_format_version == 1U || image.source_format_version == 6U) != image.backward_euler_recovery) ||
       image.source_format_version < 1U || image.source_format_version > 6U ||
       ((image.source_format_version < 3U || image.source_format_version == 6U) &&
        image.method_history_signature != 0U) ||
       (image.source_format_version >= 3U && image.source_format_version <= 5U &&
        image.method_history_signature == 0U)))
    status = {StatusCode::invalid_plan, kProductInput};
  const auto same_patch = [&](MeshPatch left, MeshPatch right) noexcept {
    return same_int3(left.begin, right.begin) &&
           same_int3(left.cells, right.cells) &&
           same_int3(left.process_grid, right.process_grid) &&
           same_int3(left.process_coord, right.process_coord);
  };
  if (status &&
      (!same_int3(image.global_cells, product.geometry.global_cells()) ||
       !same_patch(image.patch, product.patch) ||
       (!current_identity && !legacy_identity && !known_method_identity && !refined_identity) ||
       image.geometry != product.geometry.fingerprint() ||
       image.fields.size() != runtime.restart_expected_fields.size()))
    status = {StatusCode::invalid_plan, kProductInput};
  const std::size_t local_cells =
      static_cast<std::size_t>(product.patch.cells.x) *
      static_cast<std::size_t>(product.patch.cells.y) *
      static_cast<std::size_t>(product.patch.cells.z);
  const auto validate_fields = [&](const std::vector<RestartImageField>& fields,
                                   const std::vector<RestartExpectedField>&
                                       expected_fields) {
    if (fields.size() != expected_fields.size())
      return Status{StatusCode::invalid_plan, kProductInput};
    for (std::size_t index = 0U; index < fields.size(); ++index) {
      const RestartImageField& field = fields[index];
      const RestartExpectedField expected = expected_fields[index];
      if (field.role != expected.role || field.field != expected.field ||
          field.components != expected.components ||
          field.values.size() != local_cells * field.components)
        return Status{StatusCode::invalid_plan, kProductInput};
      for (double value : field.values)
        if (!std::isfinite(value))
          return Status{StatusCode::numerical_failure, kProductInput};
    }
    return Status{};
  };
  if (status)
    status = validate_fields(image.fields, runtime.restart_expected_fields);
  if (status && complete_source_history)
    status = validate_fields(image.previous_fields,
                             runtime.restart_expected_fields);
  if (status && complete_source_history)
    status = validate_fields(image.accepted_rate_fields,
                             runtime.restart_expected_rate_fields);
  if (status && complete_source_history)
    status = validate_fields(image.previous_rate_fields,
                             runtime.restart_expected_rate_fields);
  const Int3 cells = product.patch.cells;
  const std::size_t x_faces =
      static_cast<std::size_t>(cells.x + 1) * cells.y * cells.z;
  const std::size_t y_faces =
      static_cast<std::size_t>(cells.x) * (cells.y + 1) * cells.z;
  const std::size_t z_faces =
      static_cast<std::size_t>(cells.x) * cells.y * (cells.z + 1);
  if (status &&
      (image.final_mass_flux[0U].size() != x_faces ||
       image.final_mass_flux[1U].size() != y_faces ||
       image.final_mass_flux[2U].size() != z_faces ||
       (complete_source_history &&
        (image.previous_mass_flux[0U].size() != x_faces ||
         image.previous_mass_flux[1U].size() != y_faces ||
         image.previous_mass_flux[2U].size() != z_faces))))
    status = {StatusCode::invalid_plan, kProductInput};
  for (const std::vector<double>& face : image.final_mass_flux)
    for (double value : face)
      if (status && !std::isfinite(value))
        status = {StatusCode::numerical_failure, kProductInput};
  if (complete_source_history)
    for (const std::vector<double>& face : image.previous_mass_flux)
      for (double value : face)
        if (status && !std::isfinite(value))
          status = {StatusCode::numerical_failure, kProductInput};
  // Neither method recovery nor exact continuation may silently repair
  // a nonzero prescribed symmetry flux in the matched history.
  if (status && (product.development_mask & kPdfMatch)) {
    const auto begin = product.patch.begin, global = product.geometry.global_cells();
    const int offset[]{begin.x, begin.y, begin.z}, extent[]{global.x, global.y, global.z};
    const int size[]{cells.x, cells.y, cells.z};
    for (unsigned a = 0; a < 3; ++a) {
      const bool low = product.boundary_specs[2*a].flow_kind == BoundaryKind::symmetry;
      const bool high = product.boundary_specs[2*a+1].flow_kind == BoundaryKind::symmetry;
      for (int side = 0; side < 2; ++side) {
        const int at = side * size[a];
        if (!detail::pdf_symmetry_face(offset[a]+at, extent[a], low, high)) continue;
        int point[3]{};
        point[a] = at;
        const unsigned u = (a+1)%3, v = (a+2)%3;
        for (point[v] = 0; point[v] < size[v]; ++point[v])
          for (point[u] = 0; point[u] < size[u]; ++point[u]) {
            const auto i = point[0] + std::size_t(cells.x+(a==0)) *
                (point[1] + std::size_t(cells.y+(a==1))*point[2]);
            if (image.final_mass_flux[a][i] != 0. ||
                (complete_source_history && image.previous_mass_flux[a][i] != 0.))
              status = {StatusCode::invalid_plan, kProductInput};
          }
      }
    }
  }
  // One rank may have rejected a local field or a changed method flag.
  // All spray ranks must agree before entering restore collectives.
  if (product.spray.enabled())
    status = product_collective_status(runtime.communicator, status);
  if (status) {
    if (product.spray.enabled()) {
      status = product.spray.stage_restore(image);
      if (status)
        status = product.esf.tcr_history.stage_restore_records(
            product.spray.history.prepared_tcr_records(), image.step);
      status = product_collective_status(runtime.communicator, status);
      if (status)
        status = product.spray.validate_restored_positions();
      if (status)
        status = product.spray.preflight_commit();
    } else
      status = product.esf.tcr_history.stage_restore(image);
  }
  // All malformed-checkpoint decisions become collective before any rank
  // constructs a view into the checkpoint or enters a later mass reduction.
  status = product.reductions.consensus(status);
  if (!status) return status;
  auto restore_contract = detail::product_mix(kFnvOffset,
      static_cast<std::uint64_t>(history_policy));
  restore_contract = detail::product_mix(restore_contract,
      static_cast<std::uint64_t>(compatibility));
  restore_contract = detail::product_mix(restore_contract, image.source_format_version);
  restore_contract = detail::product_mix(restore_contract, image.method_history_signature);
  // Endpoints and provenance are bound to the configured model. This
  // remaining bit separates legacy continuation from a fresh default.
  restore_contract = detail::product_mix(restore_contract,
      image.reaction_selection && !image.reaction_selection->legacy);
  status = product.reductions.consensus_contract(restore_contract);
  if (!status) return status;
  TimeControllerState controller;
  status = exact_history
               ? TimeControllerState::restart_exact(
                     product.time, image.time, image.dt, image.step,
                     image.controller_state, controller)
               : TimeControllerState::restart(
                     product.time, image.time, image.dt, image.step,
                     controller);
  status = product.reductions.consensus(status);
  if (!status) return status;
  const auto face = [](const std::vector<double>& values, Int3 extents,
                       CartesianAxis axis, StorageIdentity identity) {
    ConstFaceFieldView view;
    view.base = values.data();
    view.extents = extents;
    view.stride_y = static_cast<std::size_t>(extents.x);
    view.stride_z = view.stride_y * extents.y;
    view.axis = axis;
    view.storage_identity = identity;
    view.revision_domain = identity ^ UINT64_C(0x4f04);
    return view;
  };
  const RevisionToken flux_revision =
      exact_history ? image.final_mass_flux_revision : RevisionToken{17U};
  ConstFaceFluxView restored_flux{
      face(image.final_mass_flux[0U], {cells.x + 1, cells.y, cells.z},
           CartesianAxis::x, 401U),
      face(image.final_mass_flux[1U], {cells.x, cells.y + 1, cells.z},
           CartesianAxis::y, 401U),
      face(image.final_mass_flux[2U], {cells.x, cells.y, cells.z + 1},
           CartesianAxis::z, 401U),
      flux_revision,
      {}};
  ConstFaceFluxView restored_previous_flux{
      face(image.previous_mass_flux[0U], {cells.x + 1, cells.y, cells.z},
           CartesianAxis::x, 402U),
      face(image.previous_mass_flux[1U], {cells.x, cells.y + 1, cells.z},
           CartesianAxis::y, 402U),
      face(image.previous_mass_flux[2U], {cells.x, cells.y, cells.z + 1},
           CartesianAxis::z, 402U),
      image.previous_mass_flux_revision,
      {}};
  // Restart owns a shared face from one patch, while an immersed link can
  // belong to its neighbor.  Restore the payload first, then reapply the
  // mandatory zero-flux constraint to both accepted history levels.
  const auto canonicalize_ibm_flux =
      [&](ConstFaceFluxView source, std::size_t replica,
          ConstFaceFluxView& out) noexcept {
        FaceFluxView destination;
        Status local = product.phi_workspace.workspace_view(
            replica, source.revision, destination);
        if (!local) return local;
        const std::array<ConstFaceFieldView, 3U> inputs{
            source.x, source.y, source.z};
        const std::array<FaceFieldView, 3U> outputs{
            destination.x, destination.y, destination.z};
        for (std::size_t axis = 0U; axis < inputs.size(); ++axis)
          for (std::int32_t z = 0; z < inputs[axis].extents.z; ++z)
            for (std::int32_t y = 0; y < inputs[axis].extents.y; ++y)
              for (std::int32_t x = 0; x < inputs[axis].extents.x; ++x)
                outputs[axis].unchecked({x, y, z}) =
                    inputs[axis].unchecked({x, y, z});
        local = product.ibm_equations->zero_interface_flux(destination);
        if (local) out = as_const(destination);
        return local;
      };
  if (product.ibm_equations.has_value())
    status = canonicalize_ibm_flux(restored_flux, 0U, restored_flux);
  if (status && exact_history && product.ibm_equations.has_value())
    status = canonicalize_ibm_flux(restored_previous_flux, 1U,
                                   restored_previous_flux);
  if (status && product.ibm_equations.has_value())
    status = product.ibm_equations->validate_interface_flux(restored_flux);
  if (status && exact_history && product.ibm_equations.has_value())
    status =
        product.ibm_equations->validate_interface_flux(restored_previous_flux);
  status = product.reductions.consensus(status);
  if (!status) return status;

  const RestartImageField& velocity = image.fields[0U];
  const RestartImageField& pressure = image.fields[1U];
  const RestartImageField& enthalpy = image.fields[2U];
  const Span<const double> dx = product.geometry.x().widths();
  const Span<const double> dy = product.geometry.y().widths();
  const Span<const double> dz = product.geometry.z().widths();
  // rho, T, mu, lambda, cp, drho/dp, drho/dh, lambda/cp. This cold staging makes
  // thermodynamic validation atomic with respect to the driver state.
  std::vector<std::array<double, 8U>> restored_thermo;
  std::vector<std::array<double, 8U>> restored_previous_thermo;
  Status allocation_status;
  try {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    int restart_rank = -1;
    (void)MPI_Comm_rank(runtime.communicator, &restart_rank);
    if (consume_restart_restore_allocation_failure(
            detail::RestartRestoreAllocationPoint::thermophysical_staging,
            restart_rank))
      throw std::bad_alloc{};
#endif
    restored_thermo.resize(local_cells);
    if (exact_history) restored_previous_thermo.resize(local_cells);
  } catch (const std::bad_alloc&) {
    allocation_status = {StatusCode::allocation_failure, kProductAllocation};
  } catch (...) {
    allocation_status = {StatusCode::invalid_plan, kProductInput};
  }
  status = product.reductions.consensus(allocation_status);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  g_restart_restore_allocation_lowest_failing_rank.store(
      product.reductions.lowest_failing_rank(), std::memory_order_release);
#endif
  if (!status) return status;
  double local_mass = 0.0;
  double carrier_checks[2]{};
  const auto evaluate_level =
      [&](const std::vector<RestartImageField>& fields,
          double reference_pressure,
          std::vector<std::array<double, 8U>>& states,
          bool accumulate_mass) {
        const RestartImageField& level_velocity = fields[0U];
        const RestartImageField& level_pressure = fields[1U];
        const RestartImageField& level_enthalpy = fields[2U];
        Status level_status;
        for (std::int32_t z = 0; z < cells.z && level_status; ++z)
          for (std::int32_t y = 0; y < cells.y && level_status; ++y)
            for (std::int32_t x = 0; x < cells.x; ++x) {
              const std::size_t cell =
                  static_cast<std::size_t>(x) +
                  static_cast<std::size_t>(cells.x) *
                      (static_cast<std::size_t>(y) +
                       static_cast<std::size_t>(cells.y) * z);
              std::size_t species = 0U;
              for (std::size_t scalar = 0U;
                   scalar < product.fields.scalars.size(); ++scalar)
                if (product.fields.scalar_roles[scalar] ==
                    TransportedScalarRole::species)
                  runtime.species_values[species++] =
                      fields[scalar + 3U].values[cell];
              const Real3 value{
                  level_velocity.values[cell * 3U],
                  level_velocity.values[cell * 3U + 1U],
                  level_velocity.values[cell * 3U + 2U]};
              const bool fluid = !product.topology.has_value() ||
                  product.topology->region().data[cell] != 0U;
              // This layer can be current on import or previous on the
              // very first exact restart. Never infer it from an EOS gap.
              const bool start_layer = fluid && product.pdf_start_step &&
                  image.step - (accumulate_mass ? 0U : 1U) == product.pdf_start_step;
              detail::PdfStartState startup;
              if (product.esf.enabled()) {
                level_status = product.esf.validate_restart_cell(
                    fields, 3U + product.fields.scalars.size(), cell,
                    {runtime.species_values.data(),
                     runtime.species_values.size()},
                    level_enthalpy.values[cell],
                    reference_pressure + level_pressure.values[cell],
                    product.reaction, product.thermodynamics,
                    {image.step, image.controller_state, 1}, start_layer ? &startup : nullptr);
                if (!level_status)
                  break;
              }
              // Restore physical T on the same thermodynamic branch used
              // by evaluate_dual_state_cell. The independently conserved h
              // can differ by ulps from the mean of the shifted tuples.
              // Keep h, the carrier and the stored transport cache intact.
              double physical_h = level_enthalpy.values[cell];
              double hint = 300.0;
              if (exact_history && fluid && product.esf.restart_carrier() &&
                  !product.esf.deterministic()) {
                const std::size_t first = 3U + product.fields.scalars.size();
                const std::size_t n = product.fields.esf_fields.size();
                const std::size_t width = product.fields.esf_components;
                long double average = 0;
                // Same summation order and rounding as dual_state_moments.
                for (std::size_t f = 0; f < n; ++f)
                  average += static_cast<long double>(
                      fields[first + f].values[cell * width + width - 1U]) / n;
                physical_h = static_cast<double>(average);
                hint = std::numeric_limits<double>::quiet_NaN();
              }
              ThermoState thermo;
              level_status =
                  product.thermodynamics.evaluate_from_reference_pressure(
                      reference_pressure, level_pressure.values[cell],
                      physical_h,
                      {runtime.species_values.data(),
                       runtime.species_values.size()},
                      value, thermo, hint);
              if (!level_status) break;
              // Only the imported layer uses a specific-volume temperature
              // for transport. Keep its PDF h, rho and derivatives independent.
              const bool matched = start_layer && (product.development_mask & kPdfMatch);
              const double material_t = matched ? startup.temperature : thermo.temperature;
              double material_cp = thermo.cp;
              if (matched)
                level_status = startup.transport_cp(product.thermodynamics,
                    {runtime.species_values.data(), runtime.species_values.size()}, material_cp);
              MolecularTransportState transport;
              if (level_status)
                level_status = product.transport.evaluate(
                    material_t,
                    {runtime.species_values.data(),
                     runtime.species_values.size()},
                    transport);
              if (!level_status || !(thermo.rho > 0.0) ||
                  !(thermo.cp > 0.0) || !(thermo.drho_dp_hY > 0.0) ||
                  !(transport.viscosity > 0.0) ||
                  !(thermo.drho_dh_pY < 0.0) ||
                  !(transport.conductivity > 0.0)) {
                if (level_status)
                  level_status = {StatusCode::numerical_failure,
                                  kProductInput};
                break;
              }
              double density = thermo.rho;
              double psi = thermo.drho_dp_hY, chi = thermo.drho_dh_pY;
              if (fluid && product.esf.implicit_transport() &&
                  product.summary.coupling == CouplingKind::outer_corrected) {
                const auto& auxiliary = fields[3U+product.fields.scalars.size()+product.fields.esf_fields.size()+1U];
                const std::size_t stride = product.reaction.species_indices().size + 2U;
                esf::detail::AuxiliaryPressureState selected;
                level_status = product.esf.auxiliary_pressure(
                    {auxiliary.values.data() + cell * stride, stride},
                    reference_pressure + level_pressure.values[cell],
                    product.reaction, product.thermodynamics,
                    {image.step, image.controller_state, 1}, selected);
                if (!level_status) break;
                density = selected.density_kg_per_m3;
                psi = selected.density_pressure_derivative;
                chi = selected.density_enthalpy_derivative;
              }
              if (start_layer) {
                density = startup.rho;
                psi = startup.psi;
                chi = startup.chi;
              }
              if (product.esf.restart_carrier()) {
                // Pressure correction advances the carrier density. EOS
                // reconstruction is mathematically redundant but can lose
                // its last bits and change the next frozen transport row.
                // Validate the stored state against EOS, then retain it.
                const auto& stored=fields.back();
                const double restored=stored.values[cell];
                const bool reconstruct_carrier=method_recovery && !complete_source_history && !start_layer;
                // The producer checks ESF against the terminal auxiliary EOS,
                // normalized by the pressure-corrected density. The deterministic
                // split has its own fixed-temperature pressure update contract.
                const bool statistical=!product.esf.deterministic();
                const double gap=std::abs(restored-density)/(statistical ? restored : density);
                if(statistical && !reconstruct_carrier && fluid) {
                  auto& peak=carrier_checks[accumulate_mass ? 0 : 1];
                  peak=std::max(peak,gap);
                }
                if(stored.role!=RestartFieldRole::carrier_density || stored.components!=1 ||
                    !std::isfinite(restored) || restored<=0 ||
                    (!reconstruct_carrier && fluid && (!std::isfinite(gap) ||
                     (statistical ? gap>=128*std::numeric_limits<double>::epsilon() :
                      std::abs(restored-density)>detail::kColdEosRoundoff*density)))) {
                  level_status={StatusCode::numerical_failure,kProductInput};break;
                }
                // A foreign primitive-state import explicitly constructs its
                // missing method state once; native continuation retains it.
                if(!reconstruct_carrier)density=restored;
              }
              states[cell] = {
                  density, material_t, transport.viscosity,
                  transport.conductivity, material_cp, psi,
                  chi, transport.conductivity / material_cp};
              if (accumulate_mass &&
                  (!product.topology.has_value() ||
                   product.topology->region().data[cell] != 0U)) {
                const std::size_t gx = static_cast<std::size_t>(
                    product.patch.begin.x + x);
                const std::size_t gy = static_cast<std::size_t>(
                    product.patch.begin.y + y);
                const std::size_t gz = static_cast<std::size_t>(
                    product.patch.begin.z + z);
                local_mass +=
                    density * dx.data[gx] * dy.data[gy] * dz.data[gz];
              }
            }
        return level_status;
      };
  status = evaluate_level(image.fields, image.pressure_reference,
                          restored_thermo, true);
  if (status && exact_history)
    status = evaluate_level(image.previous_fields,
                            image.previous_pressure_reference,
                            restored_previous_thermo, false);
  status = product.reductions.consensus(status);
  if (!status) return status;
  if(product.esf.restart_carrier() && !product.esf.deterministic() && exact_history) {
    double peak[2]{};
    status=product.reductions.checked_max({carrier_checks,2},{peak,2});
    if(!status)return status;
    int report_rank{};MPI_Comm_rank(runtime.communicator,&report_rank);
    if(report_rank==0)std::fprintf(stdout,"restart_carrier current_EOS=%.17g previous_EOS=%.17g\n",peak[0],peak[1]);
  }
  double global_mass = 0.0;
  status = product.reductions.checked_sum({&local_mass, 1U},
                                          {&global_mass, 1U});
  if (status && (!(global_mass > 0.0) || !std::isfinite(global_mass)))
    status = {StatusCode::numerical_failure, kProductInput};
  status = product.reductions.consensus(status);
  if (!status) return status;

  // Reset state-layer histories and persistent workspaces without entering
  // the fresh-start path.  In particular, a restart must not evaluate the
  // default 300 K seed, resolve fresh boundary fluxes, or run the future IBM
  // compatible-start projection.  The first restored cell is only a finite
  // ghost/workspace fill value; every restored interior authority is copied
  // from the image below before the flux lineage is published.
  std::vector<double> restored_scalars;
  allocation_status = {};
  try {
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    int restart_rank = -1;
    (void)MPI_Comm_rank(runtime.communicator, &restart_rank);
    if (consume_restart_restore_allocation_failure(
            detail::RestartRestoreAllocationPoint::scalar_seed,
            restart_rank))
      throw std::bad_alloc{};
#endif
    restored_scalars.resize(product.fields.scalars.size(), 0.0);
  } catch (const std::bad_alloc&) {
    allocation_status = {StatusCode::allocation_failure, kProductAllocation};
  } catch (...) {
    allocation_status = {StatusCode::invalid_plan, kProductInput};
  }
  status = product.reductions.consensus(allocation_status);
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  g_restart_restore_allocation_lowest_failing_rank.store(
      product.reductions.lowest_failing_rank(), std::memory_order_release);
#endif
  if (!status) return status;
  for (std::size_t scalar = 0U; scalar < restored_scalars.size(); ++scalar)
    restored_scalars[scalar] = image.fields[scalar + 3U].values[0U];
  DriverInitialState restored_seed;
  restored_seed.pressure_reference = image.pressure_reference;
  restored_seed.temperature = restored_thermo[0U][1U];
  restored_seed.velocity = {velocity.values[0U], velocity.values[1U],
                            velocity.values[2U]};
  restored_seed.transported_scalars = {restored_scalars.data(),
                                       restored_scalars.size()};
  restored_seed.start_time = image.time;
  ThermoState common_thermo;
  common_thermo.rho = restored_thermo[0U][0U];
  common_thermo.temperature = restored_thermo[0U][1U];
  common_thermo.cp = restored_thermo[0U][4U];
  common_thermo.drho_dp_hY = restored_thermo[0U][5U];
  common_thermo.drho_dh_pY = restored_thermo[0U][6U];
  MolecularTransportState common_transport;
  common_transport.viscosity = restored_thermo[0U][2U];
  common_transport.conductivity = restored_thermo[0U][3U];
  // ESF initial offsets belong only to a fresh start.  Applying them to an
  // arbitrary rank's first restored mean can create a negative placeholder
  // species before the valid checkpoint fields are copied below.
  status = runtime.initialize_common_fields(
      restored_seed, enthalpy.values[0U], common_thermo, common_transport,
      restored_thermo[0U][4U], false);
  status = product.reductions.consensus(status);
  if (!status) return status;

  const std::array<StateRole, 3U> roles{{
      StateRole::accepted_n, StateRole::accepted_n_minus_one,
      StateRole::trial}};
  const auto copy_image = [&](const RestartImageField& source,
                              FieldView destination) noexcept {
    for (std::int32_t z = 0; z < cells.z; ++z)
      for (std::int32_t y = 0; y < cells.y; ++y)
        for (std::int32_t x = 0; x < cells.x; ++x) {
          const std::size_t cell = static_cast<std::size_t>(x) +
                                   static_cast<std::size_t>(cells.x) *
                                       (static_cast<std::size_t>(y) +
                                        static_cast<std::size_t>(cells.y) * z);
          for (std::uint8_t component = 0U;
               component < source.components; ++component)
            destination.unchecked({x, y, z}, component) =
                source.values[cell * source.components + component];
        }
  };
  for (std::size_t field_index = 0U; field_index < image.fields.size();
       ++field_index) {
    for (StateRole role : roles) {
      FieldView destination;
      status = product.layers.view(
          role, runtime.restart_expected_fields[field_index].field,
          destination);
      const RestartImageField& source =
          exact_history && role == StateRole::accepted_n_minus_one
              ? image.previous_fields[field_index]
              : image.fields[field_index];
      if (status) copy_image(source, destination);
    }
  }

  std::array<FieldView, 3U> rho_views;
  std::array<FieldView, 3U> temperature_views;
  for (std::size_t role = 0U; role < roles.size(); ++role) {
    status = product.layers.view(roles[role], product.fields.rho,
                                 rho_views[role]);
    if (status)
      status = product.layers.view(roles[role], product.fields.temperature,
                                   temperature_views[role]);
  }
  const auto runtime_view_for_write = [&](FieldId field, FieldView& view) {
    Status revised = product.layers.revise_runtime(
        FieldLifetime::persistent_workspace, field);
    return revised ? product.layers.runtime_view(
                         FieldLifetime::persistent_workspace, field, view)
                   : revised;
  };
  FieldView viscosity;
  FieldView effective_viscosity;
  FieldView conductivity;
  FieldView heat_capacity;
  FieldView compressibility;
  FieldView enthalpy_compressibility;
  FieldView enthalpy_diffusivity;
  FieldView eos_density;
  status = runtime_view_for_write(product.fields.molecular_viscosity,
                                  viscosity);
  if (status)
    status = runtime_view_for_write(product.fields.effective_viscosity,
                                    effective_viscosity);
  if (status)
    status = runtime_view_for_write(product.fields.thermal_conductivity,
                                    conductivity);
  if (status)
    status = runtime_view_for_write(product.fields.heat_capacity,
                                    heat_capacity);
  if (status)
    status = runtime_view_for_write(product.fields.compressibility,
                                    compressibility);
  if (status)
    status = runtime_view_for_write(product.fields.enthalpy_compressibility,
                                    enthalpy_compressibility);
  if (status)
    status = runtime_view_for_write(product.fields.enthalpy_diffusivity,
                                    enthalpy_diffusivity);
  if (status)
    status = runtime_view_for_write(product.fields.eos_density, eos_density);
  for (std::int32_t z = 0; z < cells.z && status; ++z)
    for (std::int32_t y = 0; y < cells.y; ++y)
      for (std::int32_t x = 0; x < cells.x; ++x) {
        const std::size_t cell = static_cast<std::size_t>(x) +
                                 static_cast<std::size_t>(cells.x) *
                                     (static_cast<std::size_t>(y) +
                                      static_cast<std::size_t>(cells.y) * z);
        const std::array<double, 8U>& restored = restored_thermo[cell];
        const std::array<double, 8U>& restored_previous =
            exact_history ? restored_previous_thermo[cell] : restored;
        const Int3 index{x, y, z};
        for (std::size_t role = 0U; role < roles.size(); ++role) {
          const std::array<double, 8U>& selected =
              exact_history &&
                      roles[role] == StateRole::accepted_n_minus_one
                  ? restored_previous
                  : restored;
          rho_views[role].unchecked(index, 0U) = selected[0U];
          temperature_views[role].unchecked(index, 0U) = selected[1U];
        }
        viscosity.unchecked(index, 0U) = restored[2U];
        effective_viscosity.unchecked(index, 0U) = restored[2U];
        conductivity.unchecked(index, 0U) = restored[3U];
        heat_capacity.unchecked(index, 0U) = restored[4U];
        compressibility.unchecked(index, 0U) = restored[5U];
        enthalpy_compressibility.unchecked(index, 0U) = restored[6U];
        enthalpy_diffusivity.unchecked(index, 0U) = restored[7U];
        eos_density.unchecked(index, 0U) = restored[0U];
      }

  // The cold-dependent rebuild immediately enters boundary/halo collectives.
  // No rank may skip it due to a local state-layer or runtime-view failure.
  status = product.reductions.consensus(status);
  if (!status) return status;

  // Restart bypasses the Fresh projection, but it must not retain the uniform
  // grad(U), turbulence, or rate placeholders installed by
  // initialize_common_fields.  Rebuild those derived histories from the
  // restored U/state while leaving checkpoint U and phi interiors untouched.
  status = runtime.rebuild_cold_velocity_dependents(
      image.pressure_reference, true, method_recovery);
  if (!status) return status;

  if (exact_history) {
    const auto restore_rates = [&](StateRole role,
                                   const std::vector<RestartImageField>&
                                       sources) {
      for (std::size_t rate = 0U; rate < sources.size(); ++rate) {
        FieldView destination;
        Status copied = product.layers.view(
            role, runtime.restart_expected_rate_fields[rate].field,
            destination);
        if (!copied) return copied;
        copy_image(sources[rate], destination);
      }
      return Status{};
    };
    status = restore_rates(StateRole::accepted_n,
                           image.accepted_rate_fields);
    if (status)
      status = restore_rates(StateRole::accepted_n_minus_one,
                             image.previous_rate_fields);
    if (status)
      status = restore_rates(StateRole::trial, image.accepted_rate_fields);
    status = product.reductions.consensus(status);
    if (!status) return status;
  }

  runtime.enthalpy_ghosts = {};
  runtime.temperature_ghosts = {};
  std::fill(runtime.species_ghosts.begin(), runtime.species_ghosts.end(),
            ThermophysicalGhostHistory{});
  std::fill(runtime.passive_ghosts.begin(), runtime.passive_ghosts.end(),
            ThermophysicalGhostHistory{});
  if (exact_history) {
    std::size_t halo_count = 0U;
    const StateLayers& restored_layers = product.layers;
    ConstFieldView previous_density;
    ConstFieldView previous_velocity;
    status = restored_layers.view(StateRole::accepted_n_minus_one,
                                  product.fields.rho, previous_density);
    if (status)
      status = restored_layers.view(StateRole::accepted_n_minus_one,
                                    product.fields.velocity,
                                    previous_velocity);
    FieldView previous_enthalpy;
    if (status)
      status = product.layers.view(StateRole::accepted_n_minus_one,
                                   product.fields.enthalpy,
                                   previous_enthalpy);
    if (status) runtime.halo_views[halo_count++] = previous_enthalpy;
    for (std::size_t scalar = 0U;
         scalar < product.fields.scalars.size() && status; ++scalar) {
      FieldView previous_scalar;
      status = product.layers.view(StateRole::accepted_n_minus_one,
                                   product.fields.scalars[scalar],
                                   previous_scalar);
      if (status) runtime.halo_views[halo_count++] = previous_scalar;
    }
    FieldView previous_temperature;
    ConstFieldView previous_pressure;
    if(status) status=product.layers.view(StateRole::accepted_n_minus_one,
        product.fields.temperature,previous_temperature);
    if(status) status=restored_layers.view(StateRole::accepted_n_minus_one,
        product.fields.pressure,previous_pressure);
    const auto temperature_slot=halo_count;
    if(status) runtime.halo_views[halo_count++]=previous_temperature;
    status = product.reductions.consensus(status);
    if (!status) return status;
    for (FieldId field : product.fields.esf_fields) {
      FieldView previous;
      if (status)
        status = product.layers.view(StateRole::accepted_n_minus_one, field,
                                     previous);
      if (status)
        runtime.halo_views[halo_count++] = previous;
    }
    if (status && product.esf.enabled()) {
      FieldView previous;
      status = product.layers.view(StateRole::accepted_n_minus_one,
                                   product.fields.esf_transport, previous);
      if (status)
        runtime.halo_views[halo_count++] = previous;
    }
    status = product.reductions.consensus(status);
    if (!status)
      return status;
    HaloTicket ticket;
    status = product.stage_halos[0U].begin(
        10U, {runtime.halo_views.data(), halo_count}, ticket);
    if (status)
      status = product.stage_halos[0U].finish(
          ticket, {runtime.halo_views.data(), halo_count});
    if (status) {
      previous_enthalpy = runtime.halo_views[0U];
      std::size_t species = 0U;
      std::size_t passive = 0U;
      for (std::size_t scalar = 0U;
           scalar < product.fields.scalars.size(); ++scalar) {
        const ConstFieldView value =
            as_const(runtime.halo_views[scalar + 1U]);
        if (product.fields.scalar_roles[scalar] ==
            TransportedScalarRole::species)
          runtime.species_previous[species++] = value;
        else
          runtime.passive_previous[passive++] = value;
      }
      if (species != runtime.species_previous.size() ||
          passive != runtime.passive_previous.size())
        status = {StatusCode::invalid_plan, kProductBinding};
    }
    if (status)
      status = resolve_static_boundary_values(
          runtime.communicator, product.boundary, product.boundary_specs, product.patch_inlets,
          product.geometry, product.patch, product.thermodynamics,
          image.previous_pressure_reference, previous_density,
          previous_velocity, as_const(previous_enthalpy),
          {runtime.species_previous.data(),
           runtime.species_previous.size()},
          {runtime.passive_previous.data(),
           runtime.passive_previous.size()},
          {runtime.species_values.data(), runtime.species_values.size()},
          runtime.boundary_scalars, runtime.boundary_vectors,
          runtime.boundary_normal_gradients, false);
    if (status) {
      status = apply_boundary_ghosts(
          BoundaryStage::enthalpy, product.boundary,
          {&previous_enthalpy, 1U}, runtime.resolved_boundary_values());
    }
    if (status && product.fields.scalars.size() != 0U)
      status = apply_boundary_ghosts(
          BoundaryStage::scalar, product.boundary,
          {runtime.halo_views.data() + 1U,
           product.fields.scalars.size()},
          runtime.resolved_boundary_values());
    if(status) {
      previous_temperature=runtime.halo_views[temperature_slot];
      status=apply_physical_zero_gradient(product.boundary,{&previous_temperature,1U});
    }
    if(status) status=BoundaryThermophysicalFaceClosure::refresh_inlet_material(
        product.boundary,product.thermodynamics,product.transport,
        image.previous_pressure_reference,previous_pressure,
        {{},previous_temperature,{},{},{},{},{},{}},{},
        as_const(previous_enthalpy),
        {runtime.species_previous.data(), runtime.species_previous.size()});
    status = product.reductions.consensus(status);
    if (!status) return status;

    const auto ghost_authority = [&](ConstFieldView view,
                                     std::uint8_t reach,
                                     ThermophysicalGhostAuthority& out) {
      if (product.stage_halos[0U].ghost_revision(view.field) !=
              view.revision ||
          product.stage_halos[0U].instance_identity() == 0U || reach == 0U ||
          view.ghosts.x < reach || view.ghosts.y < reach ||
          view.ghosts.z < reach)
        return Status{StatusCode::invalid_plan, kProductCommunication};
      out = {product.stage_halos[0U].instance_identity(),
             view.field,
             view.revision,
             view.storage_identity,
             view.revision_domain,
             product.geometry.topology_revision(),
             product.boundary.revision(),
             reach};
      return Status{};
    };
    status = ghost_authority(
        as_const(previous_enthalpy),
        product.equations.thermophysical_predictor().enthalpy_reach(),
        runtime.enthalpy_ghosts.previous);
    if(status) status=ghost_authority(as_const(previous_temperature),1U,
        runtime.temperature_ghosts.previous);
    std::size_t species = 0U;
    std::size_t passive = 0U;
    for (std::size_t scalar = 0U;
         scalar < product.fields.scalars.size() && status; ++scalar) {
      const ConstFieldView value =
          as_const(runtime.halo_views[scalar + 1U]);
      if (product.fields.scalar_roles[scalar] ==
          TransportedScalarRole::species) {
        status = ghost_authority(
            value,
            product.equations.thermophysical_predictor().species_reach(),
            runtime.species_ghosts[species++].previous);
      } else {
        status = ghost_authority(
            value,
            product.equations.thermophysical_predictor()
                .passive_scalar_reach(),
            runtime.passive_ghosts[passive++].previous);
      }
    }
    status = product.reductions.consensus(status);
    if (!status) return status;
  }

  // This is the final fallible publication on the restart path.  All
  // thermophysical and ghost-history validation has completed, so a failure
  // cannot leave a visible time/controller authority paired with a partial
  // face-flux lineage.  Legacy images synthesize revision two; exact images
  // retain their distinct accepted/previous revision tokens.
  status = exact_history
               ? runtime.final_flux_writer.initialize_restored_history(
                     product.final_flux, restored_flux,
                     restored_previous_flux)
               : runtime.final_flux_writer.initialize_restored(
                     product.final_flux, restored_flux);
  if (!status) return status;
  product.esf.commit();
  if (product.spray.enabled())
    product.spray.commit();
  product.reaction.restore_selection(image.reaction_selection);
  runtime.time = std::move(controller);
  runtime.pressure_reference = image.pressure_reference;
  runtime.previous_pressure_reference =
      exact_history ? image.previous_pressure_reference
                    : image.pressure_reference;
  runtime.closed_mass_target =
      complete_source_history ? image.closed_mass_target : global_mass;
  runtime.pressure_correction_warm_start_valid = false;
  runtime.predictor_diagnostics = {};
  runtime.balance_history = {};
  runtime.initialized = true;
  return {};
} catch (const std::bad_alloc&) {
  return {StatusCode::allocation_failure, kProductAllocation};
} catch (...) {
  return {StatusCode::invalid_plan, kProductInput};
}

}  // namespace hundun
