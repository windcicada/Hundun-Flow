// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "data_driver_detail.hpp"
#include "thermo_input_detail.hpp"
#include "chem_gas_detail.hpp"
#include "pdf_mix_registry_detail.hpp"
#include "bc_identity_detail.hpp"
#include "flow_piso_detail.hpp"

namespace hundun {

using plan_detail::boundary_owner_cell;
using plan_detail::collective_semantic;
using plan_detail::compile_graph;
using plan_detail::development_keys;
using plan_detail::development_options;
using plan_detail::find_descriptor;
using plan_detail::kAuxiliaryFgmresMaximumRestart;
using plan_detail::kFnvOffset;
using plan_detail::kFreshProjectionCorrectionStage;
using plan_detail::kFreshProjectionOperatorStage;
using plan_detail::kIbmCandidateEnergyRateDonorStage;
using plan_detail::kIbmCandidatePressureCorrectionDonorStage;
using plan_detail::kIbmCandidateVelocityDonorStage;
using plan_detail::kIbmGradientDonorStage;
using plan_detail::kIbmPressureCorrectionDonorStage;
using plan_detail::kLocalFlux;
using plan_detail::kPdfDonor;
using plan_detail::kPdfMatch;
using plan_detail::kPdfProjection;
using plan_detail::kProductAllocation;
using plan_detail::kProductAnalysis;
using plan_detail::kProductBinding;
using plan_detail::kProductCapacity;
using plan_detail::kProductCollective;
using plan_detail::kProductInput;
using plan_detail::kProductInstantiation;
using plan_detail::kProductRegistration;
using plan_detail::make_pressure_face_views;
using plan_detail::make_pressure_mg_activity;
using plan_detail::product_candidate_boundary_supported;
using plan_detail::product_collective_status;
using plan_detail::product_local_stage;
using plan_detail::reduce_ibm_reconstruction_audit;
using plan_detail::register_fields;
using plan_detail::reserve_stage_halo;
using plan_detail::state_field;

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
using plan_detail::candidate_ranges_disjoint;
using plan_detail::capture_candidate_field_storage;
using plan_detail::consume_product_piso_bind_failure;
using plan_detail::g_candidate_storage_diagnostic;
using plan_detail::g_candidate_storage_published;
using plan_detail::publish_candidate_storage_diagnostic;
#endif

Status ProductCompiler::compile(MPI_Comm communicator,
                                const ValidatedModel& model,
                                const std::filesystem::path& case_root,
                                CompiledCasePlan& out,
                                ProductCouplingBindings coupling) noexcept try {
  if (communicator == MPI_COMM_NULL) {
    return {StatusCode::invalid_plan, kProductInput};
  }
  const auto options = development_options();
  const auto start_step = detail::pdf_start_step();
  auto agreement = collective_semantic(communicator, options);
  if (agreement)
    agreement = collective_semantic(communicator, start_step + UINT64_C(1));
  int option_rank{};
  if (MPI_Comm_rank(communicator, &option_rank) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCollective};
  if (!agreement) {
    if (option_rank == 0)
      std::fprintf(stderr, "development_options_v1 rejected: check identical unset/1 switches and optional positive PDF start step on all ranks\n");
    return agreement;
  }
  const bool use_cn_be = model.time.scheme == TimeScheme::cn_be;
  const bool fixed_pressure = model.thermophysics.fixed_pressure_pa > 0;
  const auto schedule = effective_coupling(model.time.scheme, model.solver.coupling);
  const bool cold_perry = use_cn_be && !model.thermophysics.species.empty() &&
      reference_mixture_transport(model.thermophysics.species.front().transport_law);
  const bool incompatible_lewis = cold_perry && std::any_of(
      model.transported_scalars.begin(), model.transported_scalars.end(),
      [](const TransportedScalarSpec &scalar) {
        return scalar.molecular_schmidt != 0.70 || scalar.turbulent_schmidt != 0.70;
      });
  const auto supported_cold_boundary = [](const BoundaryFaceSpec& face) {
    switch (face.flow_kind) {
      case BoundaryKind::velocity_inlet:
      case BoundaryKind::mass_flow_inlet:
      case BoundaryKind::zero_gradient_mass_outlet:
      case BoundaryKind::pressure_outlet:
      case BoundaryKind::symmetry:
      case BoundaryKind::no_slip_wall:
      case BoundaryKind::periodic: return true;
      default: return false;
    }
  };
  const bool implicit_esf = model.reaction.mode == ReactionMode::esf_tpdf &&
      model.reaction.esf && (model.reaction.esf->tcr.mode == TcrMode::off ||
                            model.reaction.esf->tcr.mode == TcrMode::shadow ||
                            dynamic_tcr_model(model.reaction.esf->tcr.model));
  const bool unsupported_cold = use_cn_be &&
      ((model.reaction.mode != ReactionMode::none &&
        model.reaction.mode != ReactionMode::finite_rate_mean &&
        model.reaction.mode != ReactionMode::pasr_algebraic_v1 && !implicit_esf) ||
       model.pressure_reference != PressureReferenceKind::boundary_absolute ||
       schedule != CouplingKind::outer_corrected ||
       (model.solver.pressure.algorithm != LinearAlgorithm::fgmres &&
        model.solver.pressure.algorithm != LinearAlgorithm::bicgstab &&
        model.solver.pressure.algorithm != LinearAlgorithm::pcg) ||
       !std::all_of(model.boundaries.begin(), model.boundaries.end(),
                    supported_cold_boundary));
  Status status = product_collective_status(
      communicator, model.fingerprint == 0U || out.implementation_ != nullptr ||
                        !detail::valid_gas_prandtl(model) ||
                        model.time.scheme == TimeScheme::variable_bdf2 ||
                        (!use_cn_be && (schedule == CouplingKind::outer_corrected ||
                                        model.solver.pressure.algorithm == LinearAlgorithm::pcg)) ||
                        unsupported_cold || incompatible_lewis ||
                        (fixed_pressure && (!use_cn_be ||
                         model.pressure_reference != PressureReferenceKind::boundary_absolute)) ||
                        (model.solver.reference_outer_iterations > 64U ||
                         (model.solver.reference_outer_iterations != 0U && !use_cn_be)) ||
                        (model.solver.cold_stopping &&
                         (!use_cn_be || !model.solver.cold_stopping->valid()))
                        ? Status{StatusCode::invalid_plan, kProductInput}
                        : Status{});
  if (!status) return status;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  g_candidate_storage_published.store(false, std::memory_order_release);
  g_candidate_storage_diagnostic = {};
#endif
  std::shared_ptr<const chemistry::MaterialRates> rates;
  status=collective_semantic(communicator,model.reaction.generated_rates ? 2U : 1U);
  if (!status) return status;
  if (model.reaction.generated_rates) {
#if defined(HUNDUN_REACTING_CANTERA)
    const auto& r=model.reaction;
    status=product_collective_status(communicator,
        (!detail::valid_reaction_spec(r) || r.representation!=ReactionSpec::Representation::direct_cantera ||
         (r.mode!=ReactionMode::esf_tpdf && !detail::split_pasr(model)) ||
         coupling.gas_query || coupling.gas_advance || coupling.chemistry_identity)
        ? Status{StatusCode::invalid_plan,kProductInput} : Status{});
    if (!status) return status;
    try {
      rates=detail::load_rates(communicator,case_root,r.mechanism_file,r.phase,r.mechanism_sha256);
      if (!rates) status={StatusCode::invalid_plan,kProductInput};
    } catch (const std::bad_alloc&) {
      status={StatusCode::allocation_failure,kProductAllocation};
    } catch (const std::exception& e) {
      std::fprintf(stderr,"rate library rank %d: %s\n",option_rank,e.what());
      status={StatusCode::invalid_plan,kProductInput};
    } catch (...) {
      status={StatusCode::invalid_plan,kProductInput};
    }
    status=product_collective_status(communicator,status);
    if (!status) return status;
#else
    if (!option_rank)
      std::fprintf(stderr,"generated material rates require HUNDUN_ENABLE_REACTING_CANTERA\n");
    return {StatusCode::invalid_plan,kProductInput};
#endif
  }
  std::unique_ptr<CompiledCasePlan::Impl> candidate;
  status = product_local_stage(communicator, [&] {
    candidate.reset(new CompiledCasePlan::Impl);
    candidate->development_mask = options;
    candidate->pdf_start_step = start_step;
    candidate->boundary_specs = model.boundaries;
    auto bound=candidate->reaction.configure(model,coupling,case_root,rates);
    if(!bound || !model.gas_material) return bound;
    const auto& source=*model.gas_material;
    if(!use_cn_be || model.reaction.mode!=ReactionMode::none ||
       !detail::valid_gas_material(source)) return Status{StatusCode::invalid_plan,kProductInput};
    // Own the gas for the whole plan, even when there is no reaction.
    // The compiler has already broadcast the typed NASA table. Verify
    // the local mechanism and mapping before any rank compiles a flux.
    candidate->material=std::make_unique<detail::GasMechanism>();
    ThermophysicalSpec local;
    bound=candidate->material->open(case_root/source.file,source.phase,source.sha256,
                                    source.closure,local);
    if(!bound) return bound;
    const auto& names=candidate->material->names();
    std::size_t index{};
    for(const auto& field:model.transported_scalars) {
      if(field.role!=TransportedScalarRole::species) continue;
      if(index+1>=names.size() || names[index++]!=field.stable_name)
        return Status{StatusCode::invalid_plan,kProductInput};
    }
    if(index+1!=names.size() || !candidate->gas_phase())
      return Status{StatusCode::invalid_plan,kProductInput};
    return Status{};
  });
  if (!status) return status;
  status = collective_semantic(communicator, candidate->reaction.enabled()
      ? candidate->reaction.fingerprint() : 1U);
  if (!status) return status;
  status = CartesianGeometryCompiler::compile(
      communicator, model.mesh, {}, candidate->geometry, candidate->patch);
  if (status)
    status = product_local_stage(communicator, [&] {
      Status configured;
      if (model.spray)
        configured = candidate->spray.bind_asset(*model.spray, case_root, candidate->gas_phase());
      if (!configured) return configured;
      configured = candidate->esf.configure(model, candidate->reaction, candidate->patch,
          candidate->geometry.global_cells(), candidate->spray.vapor_index(), option_rank==0);
      if (configured && option_rank==0 && !candidate->esf.fuels().components.empty())
        candidate->esf.describe_fuel(candidate->reaction.gas_identity());
      if (configured && (options & kLocalFlux) && !candidate->esf.flux_stencil().size)
        return Status{StatusCode::invalid_plan, kProductInput};
      return configured;
    });
  if (status)
    candidate->unity_lewis_enthalpy = candidate->esf.enabled() || cold_perry;
  if (status && use_cn_be && candidate->esf.deterministic() && std::getenv("HF_P1_TEST"))
    candidate->esf_history_mode = detail::EsfHistoryMode::strict_pasr;
  if (status && use_cn_be && candidate->esf.enabled() && !candidate->esf.deterministic()) {
    candidate->esf_history_mode = !std::getenv("HF_P1_TEST")
        ? detail::EsfHistoryMode::standard
        : std::getenv("HF_P2_CARRIER") ? detail::EsfHistoryMode::strict_carrier
                                      : detail::EsfHistoryMode::strict;
  }
  if (status && start_step) {
    if (candidate->esf_history_mode != detail::EsfHistoryMode::strict_carrier ||
        !candidate->esf.restart_carrier() || !model.reaction.esf ||
        model.reaction.esf->tcr.mode != TcrMode::off ||
        fixed_pressure || model.spray)
      return {StatusCode::invalid_plan, kProductInput};
    if (options & kPdfMatch) {
      if (!candidate->esf.common_transport() || !candidate->esf.implicit_transport())
        return {StatusCode::invalid_plan, kProductInput};
      if (options & kPdfProjection) {
        for (const auto& face : model.boundaries)
          if (face.flow_kind == BoundaryKind::nscbc_outlet ||
              face.flow_kind == BoundaryKind::static_state_inlet ||
              face.flow_kind == BoundaryKind::total_state_inlet)
            return {StatusCode::invalid_plan, kProductInput};
        candidate->esf_history_mode = detail::EsfHistoryMode::strict_pdf_projection;
      } else {
        candidate->esf_history_mode = (options & kPdfDonor)
            ? detail::EsfHistoryMode::strict_pdf_donor
            : detail::EsfHistoryMode::strict_pdf_match;
      }
    } else {
      candidate->esf_history_mode = detail::EsfHistoryMode::strict_pdf_start;
    }
  }
  if (status && (options & kLocalFlux)) {
    using Mode = detail::EsfHistoryMode;
    if (!model.reaction.esf || model.reaction.esf->tcr.mode != TcrMode::off ||
        model.time.scheme != TimeScheme::cn_be || !candidate->esf.implicit_transport() ||
        model.spray || !candidate->esf.restart_carrier())
      return {StatusCode::invalid_plan, kProductInput};
    if (candidate->esf_history_mode == Mode::strict_pdf_projection)
      candidate->esf_history_mode = Mode::strict_pdf_local;
    else if (candidate->esf_history_mode == Mode::strict_carrier)
      candidate->esf_history_mode = Mode::strict_local;
    else return {StatusCode::invalid_plan, kProductInput};
  }
  if (status && option_rank == 0) {
    if (start_step)
      std::fprintf(stderr, "pdf_start_v1 step=%llu carrier=mean_specific_volume flux=separate_interpolation\n",
                   static_cast<unsigned long long>(start_step));
    if (options & kPdfMatch)
      std::fprintf(stderr, "HF_P8_MATCH=1 start_temperature=specific_volume limiter=transported_enthalpy\n");
    if (options & kPdfDonor)
      std::fprintf(stderr, "HF_P8_DONOR=1 first_bound=outflow repeated_bound=all\n");
    if (options & kPdfProjection)
      std::fprintf(stderr, "HF_P8_PROJECTION=1 projection=full_step pressure_smoothing=0 outlet_dp=zero_ghost outer_acceleration=anderson\n");
    if (options & kLocalFlux)
      std::fprintf(stderr, "HF_P9_LOCAL=1 first_iteration=%u passes=%u mpi_trace=%s terminal=wide_dense\n",
                   detail::LocalFluxSweep::start, detail::LocalFluxSweep::passes,
                   detail::LocalFluxSweep::held_mpi ? "held" : "fresh");
    std::fprintf(stderr, "development_options_v1 esf_history=%u",
                 static_cast<unsigned>(candidate->esf_history_mode));
    for (std::size_t i = 0; i < development_keys.size(); ++i)
      std::fprintf(stderr, " %s=%u", development_keys[i],
                   static_cast<unsigned>((options >> i) & 1U));
    std::fputc('\n', stderr);
  }
  // Original input.d disables ordinary h whenever PDF transport is active.
  // A mean composition/reactor is the single-field branch of that transport;
  // keep its h and species on the same BE layer (formation-h covariance).
  candidate->midpoint_enthalpy = use_cn_be &&
      model.reaction.mode == ReactionMode::none && !model.spray &&
      std::none_of(model.transported_scalars.begin(),model.transported_scalars.end(),
          [](const auto& scalar){return scalar.role == TransportedScalarRole::species;});
  CpuExecutionRequest cpu_request;
  cpu_request.threads_per_rank = 1U;
  cpu_request.pure_mpi = true;
  cpu_request.bind_threads = false;
  if (status)
    status = CpuExecutionPlan::compile(communicator, cpu_request,
                                       candidate->cpu);
  if (status)
    candidate->cpu_fingerprint = candidate->cpu.semantic_fingerprint();
  const bool immersed = model.immersed_boundary.has_value();
  if (status && immersed) {
    ImmersedDomainBoundaryPolicy boundary_policy;
    for (std::size_t face = 0U; face < model.boundaries.size(); ++face) {
      const BoundaryKind kind = model.boundaries[face].flow_kind;
      // At an open-face/wall intersection the existing quadratic fit uses
      // interior fluid donors.  The open face retains its boundary mass-flux
      // authority while IBM supplies the intersecting wall reconstruction.
      boundary_policy.allow_one_sided_quadratic[face] =
          kind == BoundaryKind::symmetry || kind == BoundaryKind::slip ||
          kind == BoundaryKind::velocity_inlet ||
          kind == BoundaryKind::mass_flow_inlet ||
          kind == BoundaryKind::pressure_outlet;
    }
    // Case validation already requires paired periodic faces.  Re-derive
    // the authority here from both faces so an IBM policy can never acquire
    // a one-sided or caller-invented periodic image permission.
    for (int axis = 0; axis < 3 && status; ++axis) {
      const std::size_t lower = static_cast<std::size_t>(2 * axis);
      const std::size_t upper = lower + 1U;
      const bool lower_periodic =
          model.boundaries[lower].flow_kind == BoundaryKind::periodic;
      const bool upper_periodic =
          model.boundaries[upper].flow_kind == BoundaryKind::periodic;
      if (lower_periodic != upper_periodic) {
        status = {StatusCode::invalid_plan, kProductInput};
        break;
      }
      boundary_policy.allow_periodic_images[lower] =
          lower_periodic && upper_periodic;
      boundary_policy.allow_periodic_images[upper] =
          lower_periodic && upper_periodic;
    }

    if (model.immersed_boundary->marker_file) {
      std::vector<std::uint8_t> marker;
      const Int3 cells = candidate->geometry.global_cells();
      status = product_local_stage(communicator, [&] {
        return detail::read_case_binary(case_root, *model.immersed_boundary->marker_file,
            static_cast<std::uint64_t>(cells.x) * cells.y * cells.z,
            model.immersed_boundary->marker_fingerprint, marker);
      });
      if (status && model.immersed_boundary->wall_zones) {
        status = product_local_stage(communicator, [&]() -> Status {
          const auto& file = *model.immersed_boundary->wall_zones;
          std::vector<std::uint8_t> raw;
          const auto loaded=detail::read_case_binary(case_root,file.path,file.bytes,
                                                       file.fingerprint,raw);
          if (!loaded) return loaded;
          auto& heat = candidate->solid_heat.emplace();
          const auto& gas = model.thermophysics;
          if (!detail::resolved_gas_heat(model) ||
              !heat.walls.read({reinterpret_cast<const char*>(raw.data()),raw.size()},
                               {reinterpret_cast<const char*>(marker.data()),marker.size()},
                               model.mesh,gas.minimum_temperature,gas.maximum_temperature,
                               candidate->patch.begin,candidate->patch.cells))
            return {StatusCode::invalid_case,kProductInput};
          const auto bound = heat.bind(candidate->geometry,candidate->patch,gas.species.size());
          if (bound) candidate->summary.solid_heat_workspace_bytes = heat.bytes();
          return bound;
        });
      }
      if (status) {
        candidate->topology.emplace();
        candidate->ibm_boundary.emplace();
        candidate->quadrature.emplace();
        ImmersedPlanLimits limits;
        limits.stencil.policy = model.immersed_boundary->reconstruction_policy;
        if (limits.stencil.policy == IbmReconstructionPolicy::adaptive_order)
          limits.stencil.standard_reach = 2U;
        status = ImportedIbmCompiler::compile(communicator, candidate->geometry,
            candidate->patch, {marker.data(), marker.size()},
            model.immersed_boundary->marker_fingerprint, limits,
            *candidate->topology, *candidate->ibm_boundary, *candidate->quadrature, boundary_policy);
      }
      if (status) {
        candidate->stl_fingerprint = model.immersed_boundary->marker_fingerprint;
        status = product_local_stage(communicator, [&] {
          return make_pressure_mg_activity(*candidate->topology, candidate->patch.cells,
              candidate->pressure_mg_cell_activity, candidate->pressure_mg_x_activity,
              candidate->pressure_mg_y_activity, candidate->pressure_mg_z_activity,
              candidate->pressure_mg_activity_fingerprint,
              candidate->pressure_mg_activity_collective);
        });
      }
      if (status)
        status = reduce_ibm_reconstruction_audit(communicator,
            candidate->ibm_boundary->reconstruction().audit(),
            candidate->ibm_boundary_reconstruction);
      if (status)
        status = reduce_ibm_reconstruction_audit(communicator,
            candidate->quadrature->reconstruction().audit(),
            candidate->ibm_surface_reconstruction);
    } else {
    candidate->scan.emplace();
    StlScanBudget scan_budget{model.mesh.limits.max_memory_bytes_per_rank / 2U,
                              model.mesh.limits.max_memory_bytes_per_rank,
                              UINT64_C(16000000), UINT64_C(100000), 1U};
    // The path-to-optional argument conversion allocates. Agree that local
    // failure before peers enter the scanner's first collective; the outer
    // function-try-block alone cannot make a failed argument copy collective.
    std::optional<std::filesystem::path> stl_file;
    status = product_local_stage(communicator, [&] {
      stl_file.emplace(model.immersed_boundary->stl_file);
      return Status{};
    });
    if (status)
      status = StlScanCompiler::compile(
          communicator, case_root, stl_file,
          candidate->geometry, candidate->patch, CartesianAxis::y, scan_budget,
          *candidate->scan);
    if (status) {
      status = product_local_stage(communicator, [&] {
        candidate->surface.emplace();
        status = ImmersedSurfaceCompiler::compile(*candidate->scan,
                                                  *candidate->surface);
        if (status)
          candidate->stl_fingerprint =
              candidate->surface->source_triangle_fingerprint();
        return status;
      });
    }
    if (status) {
      candidate->topology.emplace();
      ImmersedPlanLimits limits;
      status = EBTopologyCompiler::compile(
          communicator, candidate->geometry, candidate->patch,
          *candidate->scan, *candidate->surface,
          model.immersed_boundary->fluid_side, limits, *candidate->topology, boundary_policy);
    }
    if (status) {
      status = product_local_stage(communicator, [&] {
        return make_pressure_mg_activity(
            *candidate->topology, candidate->patch.cells,
            candidate->pressure_mg_cell_activity,
            candidate->pressure_mg_x_activity,
            candidate->pressure_mg_y_activity,
            candidate->pressure_mg_z_activity,
            candidate->pressure_mg_activity_fingerprint,
            candidate->pressure_mg_activity_collective);
      });
    }
    if (status) {
      ImmersedPlanLimits limits;
      limits.stencil.policy =
          model.immersed_boundary->reconstruction_policy;
      if (limits.stencil.policy ==
          IbmReconstructionPolicy::adaptive_order) {
        limits.stencil.standard_reach = 2U;
      }
      candidate->ibm_boundary.emplace();
      candidate->quadrature.emplace();
      status = product_collective_status(communicator, status);
      if (status)
        status = BoundaryStencilCompiler::compile(
            communicator, candidate->geometry, candidate->patch,
            *candidate->surface, *candidate->topology, boundary_policy, limits,
            *candidate->ibm_boundary);
      if (status)
        status = SurfaceQuadratureCompiler::compile(
            communicator, candidate->geometry, candidate->patch,
            *candidate->surface, *candidate->topology, boundary_policy, limits,
            *candidate->quadrature);
      if (status)
        status = reduce_ibm_reconstruction_audit(
            communicator, candidate->ibm_boundary->reconstruction().audit(),
            candidate->ibm_boundary_reconstruction);
      if (status)
        status = reduce_ibm_reconstruction_audit(
            communicator, candidate->quadrature->reconstruction().audit(),
            candidate->ibm_surface_reconstruction);
    }
    if (status) {
      // Scan triangles and line intersections are cold construction
      // workspace.  Surface/topology plans are the sealed runtime authority.
      candidate->scan.reset();
    }
    }
  }
  if (!status) return status;
  if (status)
    status = product_local_stage(communicator, [&] {
      int rank = 0;
      if (MPI_Comm_rank(communicator, &rank) != MPI_SUCCESS)
        return Status{StatusCode::mpi_failure, kProductCollective};
      return candidate->spray.configure_local(
          model, candidate->gas_phase(), candidate->geometry,
          candidate->patch, rank, candidate->esf.tcr_history.snapshot(),
          candidate->surface ? &*candidate->surface : nullptr,
          candidate->topology ? &*candidate->topology : nullptr,
          &candidate->transport);
    });
  if (!status)
    return status;
  candidate->phases[0U] = ProductPlanPhase::geometry_and_decomposition;
  std::size_t local_cells = 0U;
  std::size_t maximum_cells_per_rank = 0U;
  status = product_local_stage(communicator, [&]() -> Status {
    if (!detail::product_cell_count(candidate->patch.cells, local_cells)) {
      return {StatusCode::invalid_plan, kProductInput};
    }
    if (!detail::product_cell_count(candidate->geometry.global_cells(),
                                    maximum_cells_per_rank)) {
      return {StatusCode::invalid_plan, kProductInput};
    }
    return {};
  });
  if (!status) return status;
  PisoPlanSpec piso_spec;
  // The pressure kernel is shared by the external correction schedule. Its
  // historical identity remains stable for an equivalent native Restart.
  piso_spec.coupling = schedule == CouplingKind::outer_corrected &&
      model.solver.pressure.algorithm != LinearAlgorithm::pcg ? CouplingKind::piso : schedule;
  piso_spec.pressure_correctors = 2U;
  piso_spec.pressure_stage = 50U;
  piso_spec.final_flux_slot = 0U;
  piso_spec.pressure_algorithm = model.solver.pressure.algorithm;
  piso_spec.mg_correction_scaling = model.solver.pressure.mg_correction_scaling;
  piso_spec.pressure_solve = {
      model.solver.pressure.absolute_tolerance,
      model.solver.pressure.relative_tolerance,
      model.solver.pressure.maximum_iterations,
      model.solver.pressure.true_residual_interval,
      model.solver.pressure.krylov_restart};
  piso_spec.eos_tolerance = model.solver.terminal.eos;
  piso_spec.continuity_tolerance = model.solver.terminal.continuity;
  // Energy is normalized by the target-time temporal energy scale in the
  // product driver, so the existing dimensionless terminal conservation
  // tolerance is the compatible authority until a separate case key is
  // introduced.
  piso_spec.energy_tolerance = model.solver.terminal.continuity;
  piso_spec.closed_mass_tolerance = model.solver.terminal.closed_mass;
  piso_spec.gauge_tolerance = model.solver.terminal.gauge;
  constexpr std::uint8_t krylov_ghosts = 1U;
  status = make_linear_workspace_requirements(
      piso_spec.pressure_algorithm, candidate->patch.cells, krylov_ghosts,
      piso_spec.pressure_solve.restart, ReductionMode::mpi_allreduce, 1U,
      candidate->krylov_requirements);
  if (status) {
    if (piso_spec.pressure_algorithm == LinearAlgorithm::fgmres &&
        ((model.reaction.mode!=ReactionMode::esf_tpdf && !detail::split_pasr(model)) || candidate->krylov_requirements.vector_slots>=11)) {
      // Preserve the accepted default identity and layout.  Momentum and the
      // enthalpy endpoint have always shared this storage sequentially with
      // pressure and use at most twelve configured FGMRES directions.
      candidate->auxiliary_krylov_requirements =
          candidate->krylov_requirements;
    } else {
      // Pressure may select a non-FGMRES algorithm, while momentum and the
      // conservative enthalpy endpoint remain FGMRES/Jacobi solves.  Bind an
      // auxiliary logical workspace to the same preallocated storage; these
      // consumers execute in disjoint stages and add no hot allocation.
      status = make_linear_workspace_requirements(
          LinearAlgorithm::fgmres, candidate->patch.cells, krylov_ghosts,
          kAuxiliaryFgmresMaximumRestart, ReductionMode::mpi_allreduce, 1U,
          candidate->auxiliary_krylov_requirements);
    }
  }
  NativeCartesianMgSpec mg_spec;
  mg_spec.policy = detail::production_pressure_mg_policy();
  status = product_collective_status(communicator, status);
  if (status)
    status = make_mg_workspace_requirements(
        communicator, candidate->geometry, candidate->patch, mg_spec.policy,
        1U, candidate->mg_requirements);
  FieldRegistry registry;
  const std::uint8_t ghosts = immersed ? 4U : 2U;
  if (status)
    status = product_local_stage(communicator, [&] {
      return register_fields(registry, candidate->fields, model, ghosts,
                             candidate->krylov_requirements,
                             candidate->auxiliary_krylov_requirements,
                             candidate->mg_requirements);
    });
  if (status && immersed) {
    const std::array<RemoteDonorFieldSpec, 1U> pressure_fields{{
        {candidate->fields.pressure_correction, 1U}}};
    candidate->ibm_pressure_donors.emplace();
    status = RemoteDonorExchangePlan::analyze(
        communicator, candidate->geometry.global_cells(), candidate->patch,
        candidate->ibm_boundary->reconstruction(),
        {pressure_fields.data(), pressure_fields.size()},
        kIbmPressureCorrectionDonorStage,
        *candidate->ibm_pressure_donors);
    const std::array<RemoteDonorFieldSpec, 1U> candidate_pressure_fields{{
        {candidate->fields.pressure_energy_candidate_pressure_correction,
         1U}}};
    if (status) {
      candidate->ibm_candidate_pressure_donors.emplace();
      status = RemoteDonorExchangePlan::analyze(
          communicator, candidate->geometry.global_cells(), candidate->patch,
          candidate->ibm_boundary->reconstruction(),
          {candidate_pressure_fields.data(), candidate_pressure_fields.size()},
          kIbmCandidatePressureCorrectionDonorStage,
          *candidate->ibm_candidate_pressure_donors);
    }
    const std::array<RemoteDonorFieldSpec, 1U> candidate_velocity_fields{{
        {candidate->fields.pressure_energy_candidate_velocity, 3U}}};
    if (status) {
      candidate->ibm_candidate_velocity_donors.emplace();
      status = RemoteDonorExchangePlan::analyze(
          communicator, candidate->geometry.global_cells(), candidate->patch,
          candidate->ibm_boundary->reconstruction(),
          {candidate_velocity_fields.data(), candidate_velocity_fields.size()},
          kIbmCandidateVelocityDonorStage,
          *candidate->ibm_candidate_velocity_donors);
    }
    const std::array<RemoteDonorFieldSpec, 3U> candidate_rate_fields{
        {{candidate->fields.pressure_energy_candidate_pressure, 1U},
         {candidate->unity_lewis_enthalpy
              ? candidate->fields.pressure_energy_candidate_enthalpy
              : candidate->fields.pressure_energy_candidate_temperature,
          1U},
         {candidate->fields.pressure_energy_candidate_effective_viscosity, 1U}}};
    if (status) {
      candidate->ibm_candidate_rate_donors.emplace();
      status = RemoteDonorExchangePlan::analyze(
          communicator, candidate->geometry.global_cells(), candidate->patch,
          candidate->ibm_boundary->reconstruction(),
          {candidate_rate_fields.data(), candidate_rate_fields.size()},
          kIbmCandidateEnergyRateDonorStage,
          *candidate->ibm_candidate_rate_donors);
    }
    const std::array<RemoteDonorFieldSpec, 1U> gradient_fields{{
        {candidate->fields.velocity, 3U}}};
    if (status) {
      candidate->ibm_gradient_donors.emplace();
      status = RemoteDonorExchangePlan::analyze(
          communicator, candidate->geometry.global_cells(), candidate->patch,
          candidate->ibm_boundary->reconstruction(),
          {gradient_fields.data(), gradient_fields.size()},
          kIbmGradientDonorStage, *candidate->ibm_gradient_donors);
    }
    const std::array<RemoteDonorFieldSpec, 2U> momentum_fields{{
        {candidate->fields.effective_viscosity, 1U},
        {candidate->fields.pressure, 1U}}};
    if (status) {
      candidate->ibm_momentum_donors.emplace();
      status = RemoteDonorExchangePlan::analyze(
          communicator, candidate->geometry.global_cells(), candidate->patch,
          candidate->ibm_boundary->reconstruction(),
          {momentum_fields.data(), momentum_fields.size()}, 130U,
          *candidate->ibm_momentum_donors);
    }
    std::vector<RemoteDonorFieldSpec> rate_fields;
    if (status) {
      status = product_local_stage(communicator, [&] {
        rate_fields.reserve(3U + candidate->fields.scalars.size());
        rate_fields.push_back({candidate->fields.pressure, 1U});
        rate_fields.push_back({candidate->unity_lewis_enthalpy
                                   ? candidate->fields.enthalpy
                                   : candidate->fields.temperature,
                               1U});
        rate_fields.push_back({candidate->fields.effective_viscosity, 1U});
        for (FieldId scalar : candidate->fields.scalars)
          rate_fields.push_back({scalar, 1U});
        candidate->ibm_rate_donors.emplace();
        return Status{};
      });
    }
    if (status) {
      status = RemoteDonorExchangePlan::analyze(
          communicator, candidate->geometry.global_cells(), candidate->patch,
          candidate->ibm_boundary->reconstruction(),
          {rate_fields.data(), rate_fields.size()}, 161U,
          *candidate->ibm_rate_donors);
    }
    const std::array<RemoteDonorFieldSpec, 4U> force_fields{{
        {candidate->fields.velocity, 3U},
        {candidate->fields.pressure, 1U},
        {candidate->fields.velocity_gradient, 9U},
        {candidate->fields.effective_viscosity, 1U}}};
    if (status) {
      candidate->ibm_force_donors.emplace();
      status = RemoteDonorExchangePlan::analyze(
          communicator, candidate->geometry.global_cells(), candidate->patch,
          candidate->quadrature->reconstruction(),
          {force_fields.data(), force_fields.size()}, 160U,
          *candidate->ibm_force_donors);
    }
  }
  if (status && immersed && candidate->esf.enabled()) {
    std::vector<RemoteDonorFieldSpec> fields;
    status = product_local_stage(communicator, [&] {
      const bool post = candidate->spray.enabled();
      fields.push_back(
          {post ? candidate->fields.post_enthalpy : candidate->fields.enthalpy,
           1});
      for (auto id :
           post ? candidate->fields.post_scalars : candidate->fields.scalars)
        fields.push_back({id, 1});
      for (auto id : post ? candidate->fields.post_esf_fields
                          : candidate->fields.esf_fields)
        fields.push_back({id, candidate->fields.esf_components});
      fields.push_back({post ? candidate->fields.post_transport
                             : candidate->fields.esf_transport,
                        detail::ProductEsf::transport_components});
      return Status{};
    });
    if (status)
      status = candidate->esf.configure_immersed_exchange(
          communicator, candidate->geometry, candidate->patch,
          candidate->ibm_boundary->reconstruction(),
          {fields.data(), fields.size()},
          model.mesh.limits.max_memory_bytes_per_rank);
  }
  if (!status) return status;
  if (status && candidate->esf.dynamic_tcr())
    status = candidate->esf.configure_dynamic_exchange(communicator,
        candidate->geometry, candidate->patch, model.mesh.limits.max_memory_bytes_per_rank);
  if (status && candidate->spray.enabled()) {
    std::vector<RemoteDonorFieldSpec> fields;
    status = product_local_stage(communicator, [&] {
      fields = {{candidate->fields.pressure, 1},
                {candidate->fields.enthalpy, 1},
                {candidate->fields.velocity, 3}};
      for (FieldId scalar : candidate->fields.species_conserved)
        fields.push_back({scalar, 1});
      return Status{};
    });
    if (status)
      status = candidate->spray.configure_collective(
          communicator, {fields.data(), fields.size()});
  }
  if (status && candidate->spray.enabled() && candidate->esf.enabled()) {
    std::vector<RemoteDonorFieldSpec> fields;
    status = product_local_stage(communicator, [&] {
      fields.push_back({candidate->fields.post_enthalpy, 1});
      for (auto id : candidate->fields.post_scalars)
        fields.push_back({id, 1});
      for (auto id : candidate->fields.post_esf_fields)
        fields.push_back({id, candidate->fields.esf_components});
      fields.push_back({candidate->fields.post_transport, detail::ProductEsf::transport_components});
      return Status{};
    });
    if (status)
      status = candidate->spray.configure_source_transport(
          {fields.data(), fields.size()});
  }

  if (!status)
    return status;
  candidate->phases[1U] = ProductPlanPhase::capability_registration;
  std::array<std::int32_t, 3U> maximum_patch{
      candidate->patch.cells.x, candidate->patch.cells.y, candidate->patch.cells.z};
  int restart_ranks = 0;
  if (MPI_Allreduce(MPI_IN_PLACE, maximum_patch.data(), 3, MPI_INT32_T,
                     MPI_MAX, communicator) != MPI_SUCCESS ||
      MPI_Comm_size(communicator, &restart_ranks) != MPI_SUCCESS)
    return {StatusCode::mpi_failure, kProductCollective};
  status = product_local_stage(communicator, [&]() -> Status {
    candidate->schema_fingerprint = registry.fingerprint();
    // Reconstruct only the historical schema identity, not its oversized
    // arena. This frozen compatibility rule must not track future layouts.
    FieldRegistry legacy_registry = registry;
    FieldId legacy_mg_field{};
    status = legacy_registry.require_field("mg_arena", 1U, 1U, legacy_mg_field);
    if (!status) return status;
    if (legacy_mg_field != candidate->fields.mg_arena)
      return {StatusCode::invalid_plan, kProductBinding};
    candidate->legacy_mg_schema_fingerprint = legacy_registry.fingerprint();
    status =
        compile_graph(candidate->fields, ghosts, model.schemes,
                      candidate->patch.cells, local_cells,
                      candidate->ibm_pressure_donors.has_value()
                          ? candidate->ibm_pressure_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->ibm_candidate_pressure_donors.has_value()
                          ? candidate->ibm_candidate_pressure_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->ibm_candidate_velocity_donors.has_value()
                          ? candidate->ibm_candidate_velocity_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->ibm_candidate_rate_donors.has_value()
                          ? candidate->ibm_candidate_rate_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->ibm_gradient_donors.has_value()
                          ? candidate->ibm_gradient_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->ibm_momentum_donors.has_value()
                          ? candidate->ibm_momentum_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->ibm_rate_donors.has_value()
                          ? candidate->ibm_rate_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->ibm_force_donors.has_value()
                          ? candidate->ibm_force_donors->stats()
                          : RemoteDonorExchangeStats{},
                      candidate->spray.halo_stats(),
                      candidate->esf.halo_stats(), candidate->graph);
    std::vector<SnapshotFieldSpec> snapshots{{candidate->fields.velocity, 3U},
                                             {candidate->fields.pressure, 1U},
                                             {candidate->fields.enthalpy, 1U},
                                             {candidate->fields.rho, 1U},
                                             {candidate->fields.temperature, 1U}};
    for (FieldId scalar : candidate->fields.scalars)
      snapshots.push_back({scalar, 1U});
    std::size_t derived_components = 0U;
    if (model.turbulence != TurbulenceKind::none) {
      for (SnapshotSource source : {SnapshotSource::sgs_kinematic_viscosity,
                                    SnapshotSource::sgs_kinetic_energy,
                                    SnapshotSource::sgs_dissipation_volume,
                                    SnapshotSource::sgs_dissipation_specific})
        snapshots.push_back({candidate->fields.velocity, 1U, source});
      derived_components = 4U;
    }
    if (candidate->esf.implicit_transport()) {
      for (SnapshotSource source : {SnapshotSource::esf_mean_eos_density,
                                    SnapshotSource::esf_statistical_density,
                                    SnapshotSource::esf_auxiliary_density,
                                    SnapshotSource::esf_auxiliary_temperature,
                                    SnapshotSource::esf_auxiliary_enthalpy,
                                    SnapshotSource::esf_auxiliary_species})
        snapshots.push_back({candidate->fields.enthalpy,
            static_cast<std::uint8_t>(source == SnapshotSource::esf_auxiliary_species
                ? candidate->fields.esf_components - 1U : 1U), source});
      derived_components += 4U + candidate->fields.esf_components;
    }
    if (!detail::product_field_bytes(local_cells, derived_components,
            candidate->summary.derived_output_bytes))
      return {StatusCode::invalid_plan, kProductAnalysis};
    std::size_t snapshot_components = 0U;
    std::size_t snapshot_bytes = 0U;
    std::size_t coordinate_values = 0U;
    std::size_t coordinate_bytes = 0U;
    std::size_t staging_bytes = 0U;
    if (!detail::product_checked_add(
            7U + derived_components,
            candidate->fields.scalars.size(), snapshot_components) ||
        !detail::product_field_bytes(local_cells, snapshot_components,
                                     snapshot_bytes) ||
        !detail::product_checked_add(
            static_cast<std::size_t>(candidate->patch.cells.x),
            static_cast<std::size_t>(candidate->patch.cells.y),
            coordinate_values) ||
        !detail::product_checked_add(
            coordinate_values,
            static_cast<std::size_t>(candidate->patch.cells.z),
            coordinate_values) ||
        !detail::product_checked_add(coordinate_values, 3U,
                                     coordinate_values) ||
        !detail::product_checked_multiply(coordinate_values, sizeof(double),
                                          coordinate_bytes) ||
        !detail::product_checked_add(snapshot_bytes, coordinate_bytes,
                                     staging_bytes) ||
        !detail::product_checked_add(staging_bytes, 65536U, staging_bytes)) {
      return {StatusCode::invalid_plan, kProductAnalysis};
    }
    // Legacy point output carries one positive neighbour centre and full
    // coordinate triples. The cold ceiling includes field/face/file buffers.
    std::size_t visit_points=1U,visit_components=0U,visit_staging=0U;
    for(auto extent:maximum_patch)
      if(!detail::product_checked_multiply(visit_points,static_cast<std::size_t>(extent)+1U,visit_points))
        return {StatusCode::invalid_plan,kProductAnalysis};
    if(!detail::product_checked_add(snapshot_components,6U,visit_components) ||
       !detail::product_checked_multiply(visit_components,5U*sizeof(double),visit_components) ||
       !detail::product_checked_multiply(visit_points,visit_components,visit_staging) ||
       !detail::product_checked_add(visit_staging,65536U,visit_staging))
      return {StatusCode::invalid_plan,kProductAnalysis};
    std::array<RuntimeServiceCapacity, 5U> services{};
    for (std::size_t index = 0U; index < services.size(); ++index) {
      services[index] = {static_cast<RuntimeServiceKind>(index),
                         static_cast<StageId>(200U + index), snapshot_bytes,
                         staging_bytes, 8U};
    }
    services[static_cast<std::size_t>(RuntimeServiceKind::visit)].maximum_staging_bytes_per_rank=visit_staging;
    // V2: two primitive states (5+s), two rates (1+s), two face
    // histories. The (+1)^3 envelope bounds all owned faces on every rank;
    // root also holds gathered records, manifest and one verification buffer.
    std::size_t envelope = 1U, restart_components = 0U, restart_bulk = 0U;
    std::size_t root_metadata = 0U;
    for (auto extent : maximum_patch)
      if (!detail::product_checked_multiply(envelope,
            static_cast<std::size_t>(extent) + 1U, envelope))
        return {StatusCode::invalid_plan, kProductAnalysis};
    std::size_t model_components = 0U, model_record_bytes = 0U;
    std::size_t stochastic_states = 0U;
    // Each state level serializes every physical random field, independent
    // field0, and the shared transport history. Use registered component
    // widths so the staging ceiling follows the actual Restart payload.
    if (candidate->esf.enabled() &&
        (!detail::product_checked_add(candidate->fields.esf_fields.size(), 1U,
                                      stochastic_states) ||
         !detail::product_checked_multiply(
             stochastic_states, candidate->fields.esf_components,
             model_components) ||
         !detail::product_checked_add(model_components, detail::ProductEsf::transport_components,
                                      model_components) ||
         !detail::product_checked_multiply(model_components, 2U,
                                           model_components) ||
         !detail::product_checked_multiply(
             envelope, candidate->esf.tcr_history.snapshot().record_bytes,
             model_record_bytes)))
      return {StatusCode::invalid_plan, kProductAnalysis};
    if (candidate->spray.enabled()) {
      std::size_t records = 0, parcels = 0, injectors = 0;
      if (!detail::product_checked_multiply(
              envelope,
              28U + candidate->esf.tcr_history.snapshot().record_bytes,
              records) ||
          !detail::product_checked_multiply(
              model.spray->maximum_local_parcels,
              detail::ProductSprayHistory::parcel_bytes, parcels) ||
          !detail::product_checked_multiply(
              model.spray->injectors.size(),
              detail::ProductSprayHistory::injector_bytes, injectors) ||
          !detail::product_checked_add(records, parcels, records) ||
          !detail::product_checked_add(records, injectors, model_record_bytes))
        return {StatusCode::invalid_plan, kProductAnalysis};
    }
    if (!detail::product_checked_multiply(candidate->fields.scalars.size(), 4U,
                                          restart_components) ||
        !detail::product_checked_add(restart_components, model_components,
                                     restart_components) ||
        !detail::product_checked_add(restart_components, 18U,
                                     restart_components) ||
        !detail::product_field_bytes(envelope, restart_components,
                                     restart_bulk) ||
        !detail::product_checked_add(restart_bulk, model_record_bytes,
                                     restart_bulk) ||
        !detail::product_checked_multiply(
            static_cast<std::size_t>(restart_ranks), 160U, root_metadata) ||
        !detail::product_checked_add(root_metadata, 65536U, root_metadata) ||
        !detail::product_checked_add(restart_bulk, root_metadata, restart_bulk))
      return {StatusCode::invalid_plan, kProductAnalysis};
    services[static_cast<std::size_t>(RuntimeServiceKind::restart)]
        .maximum_staging_bytes_per_rank = restart_bulk;
    if (status)
      status = IoServicePlan::compile({snapshots.data(), snapshots.size()},
                                      {services.data(), services.size()},
                                      local_cells, candidate->io);
    std::uint32_t registered_capabilities =
        detail::product_fields | detail::product_structured_ghosts |
        detail::product_cache_dependencies | detail::product_exact_numeric |
        detail::product_coarse_numeric | detail::product_preconditioner |
        detail::product_workspace | detail::product_service_snapshot |
        detail::product_collective_epochs;
    if (immersed) registered_capabilities |= detail::product_ibm_donors;
    if (status)
      status = detail::validate_product_capabilities(registered_capabilities,
                                                     immersed);
    if (!status) return status;
    candidate->phases[2U] = ProductPlanPhase::logical_analysis;
    FieldRegistry schema_registry = registry;
    status = schema_registry.bind_plan(candidate->schema);
    std::vector<ArenaFieldRequest> requests;
    try {
      requests.reserve(candidate->schema.size());
      for (const FieldDescriptor& descriptor : candidate->schema) {
        Int3 interior = candidate->patch.cells;
        if (descriptor.id == candidate->fields.krylov_scalars) {
          const std::size_t scalar_doubles =
              std::max(candidate->krylov_requirements.scalar_doubles,
                       candidate->auxiliary_krylov_requirements.scalar_doubles);
          if (scalar_doubles > static_cast<std::size_t>(
                                   std::numeric_limits<std::int32_t>::max())) {
            status = {StatusCode::invalid_plan, kProductCapacity};
            break;
          }
          interior = {static_cast<std::int32_t>(scalar_doubles), 1, 1};
        } else if (descriptor.id == candidate->fields.mg_arena) {
          interior = candidate->mg_requirements.arena_shape;
        }
        requests.push_back({descriptor.id,
                            interior,
                            {0U},
                            state_field(descriptor.id, candidate->fields)
                                ? FieldLifetime::state_layer
                                : FieldLifetime::persistent_workspace});
      }
    } catch (const std::bad_alloc&) {
      status = {StatusCode::allocation_failure, kProductAllocation};
    }
    if (status)
      status = ArenaLayout::compile(candidate->schema,
                                    {requests.data(), requests.size()},
                                    candidate->layout);
    if (status && schedule == CouplingKind::outer_corrected &&
        candidate->esf.implicit_transport())
      status = FaceFluxStorage::workspace_bytes(candidate->patch.cells, 5U,
          candidate->summary.esf_energy_workspace_bytes);
    if (status && model.solver.pressure.algorithm == LinearAlgorithm::pcg &&
        !detail::product_checked_multiply(local_cells,
            sizeof(detail::ColdPressureRow)+sizeof(std::size_t)+sizeof(std::uint8_t)+sizeof(double),
            candidate->summary.iccg_workspace_bytes))
      return Status{StatusCode::allocation_failure,kProductAllocation};
    if (status && use_cn_be && std::find(candidate->fields.scalar_roles.begin(),
        candidate->fields.scalar_roles.end(),TransportedScalarRole::passive_scalar)!=candidate->fields.scalar_roles.end() &&
        !detail::product_checked_multiply(local_cells,sizeof(detail::ColdPressureRow)+sizeof(double),
            candidate->summary.passive_workspace_bytes))
      return Status{StatusCode::allocation_failure,kProductAllocation};
    if (status && model.thermophysics.mixture_diffusion) {
      std::size_t faces{};
      if (!detail::product_face_doubles(candidate->patch.cells,faces) ||
          !detail::GasDiffusion::workspace_bytes(faces,candidate->gas_phase().independent.size,
              candidate->summary.gas_diffusion_workspace_bytes))
        return Status{StatusCode::allocation_failure,kProductAllocation};
    }
    // The arena consumes memory even when every optional payload is empty.
    if (status) {
      const auto limit = model.mesh.limits.max_memory_bytes_per_rank;
      std::size_t model_bytes = 0U;
      if (!detail::product_checked_add(candidate->spray.owned_bytes(),
              candidate->esf.owned_bytes(), model_bytes) ||
          !detail::product_checked_add(model_bytes,
              candidate->summary.derived_output_bytes, model_bytes) ||
          !detail::product_checked_add(model_bytes,
              candidate->summary.esf_energy_workspace_bytes, model_bytes) ||
          !detail::product_checked_add(model_bytes,candidate->summary.iccg_workspace_bytes,model_bytes) ||
          !detail::product_checked_add(model_bytes,candidate->summary.passive_workspace_bytes,model_bytes) ||
          !detail::product_checked_add(model_bytes,candidate->summary.gas_diffusion_workspace_bytes,model_bytes) ||
          !detail::product_checked_add(model_bytes,candidate->summary.solid_heat_workspace_bytes,model_bytes))
        return Status{StatusCode::allocation_failure, kProductAllocation};
      if (model_bytes > limit || candidate->layout.total_doubles() >
              (limit - model_bytes) / sizeof(double))
        status = {StatusCode::allocation_failure, kProductAllocation};
    }
    if (status && candidate->summary.esf_energy_workspace_bytes)
      status = candidate->esf_energy_ledger.reserve(candidate->patch.cells);
    if (status && candidate->esf_energy_ledger.owned_payload_bytes() !=
                      candidate->summary.esf_energy_workspace_bytes)
      status = {StatusCode::invalid_plan, kProductCapacity};
    if (status)
      status = StateLayers::allocate(candidate->layout, candidate->layers);
    if (!status) {
      return status;
    }
    candidate->phases[3U] = ProductPlanPhase::schema_and_allocation;
    // Resolve wet support before compiling physical and homogeneous traces.
    if (status)
      status = ThermodynamicsPlan::compile(
          model.thermophysics,
          {model.transported_scalars.data(), model.transported_scalars.size()},
          candidate->thermodynamics);
    if (status)
      status = TransportPlan::compile(
          model.thermophysics, candidate->thermodynamics, candidate->transport,
          candidate->gas_phase().query);
    if (status)
      status = detail::compile_patch_inlets(model, case_root, candidate->geometry,
          candidate->patch, candidate->topology ? &*candidate->topology : nullptr,
          candidate->thermodynamics, candidate->patch_inlets);
    return status;
  });
  if (!status) return status;
  const PlanFingerprint registry_before = registry.fingerprint();
  const BoundaryWindowView windows{candidate->patch_inlets.face_patch,
                                   candidate->patch_inlets.independent_species};
  status = BoundaryCompiler::compile(
      communicator, model, candidate->geometry, candidate->patch, registry,
      candidate->boundary, candidate->schemes, candidate->time, nullptr, &windows);
  if (!status) return status;
  status = product_local_stage(communicator, [&]() -> Status {
    if (status && registry.fingerprint() != registry_before)
      status = {StatusCode::invalid_plan, kProductInstantiation};
    if (status)
      status = detail::boundary_identity_for_registry(
          model, candidate->boundary, candidate->legacy_mg_schema_fingerprint,
          candidate->legacy_mg_boundary_fingerprint);
    if (status)
      status =
          ClosedMassPlan::compile(model.pressure_reference, model.thermophysics,
                                  candidate->closed_mass);
    std::vector<FieldId> declared;
    if (status) {
      declared.reserve(candidate->schema.size());
      for (const FieldDescriptor& descriptor : candidate->schema)
        declared.push_back(descriptor.id);
      status = candidate->contributions.configure(
          {declared.data(), declared.size()},
          {candidate->esf.enabled() ? 0U : candidate->reaction.fingerprint(),
           candidate->esf.enabled() ? candidate->reaction.fingerprint() : 0U,
           candidate->spray.fingerprint()});
      if (status && candidate->spray.enabled()) {
        const FieldId reads[]{candidate->fields.rho, candidate->fields.velocity,
                              candidate->fields.pressure,
                              candidate->fields.enthalpy};
        ContributionSpec source;
        source.conserved_quantity = candidate->fields.velocity;
        source.explicit_source = candidate->fields.coupled_momentum_source;
        source.stage = 1U;
        source.units.si_exponents = {1, -2, -2, 0, 0, 0, 0};
        source.reads = {reads, 4};
        source.capability = ContributionCapability::parcel_exchange;
        source.source_identity = candidate->spray.fingerprint();
        status = candidate->contributions.register_contribution(source);
        source.conserved_quantity = candidate->fields.enthalpy;
        source.explicit_source = candidate->fields.coupled_enthalpy_source;
        source.units.si_exponents = {1, -1, -3, 0, 0, 0, 0};
        source.stage = 2U; // current exchange is excluded from stored EX2 rates
        if (status)
          status = candidate->contributions.register_contribution(source);
        if (use_cn_be)
          for (std::size_t s=0;s<candidate->fields.coupled_species_sources.size() && status;++s) {
            source.conserved_quantity=candidate->fields.species_conserved[s];
            source.explicit_source=candidate->fields.coupled_species_sources[s];
            source.units.si_exponents={1,-3,-1,0,0,0,0};
            status=candidate->contributions.register_contribution(source);
          }
      }
      if (status && candidate->reaction.enabled()) status = candidate->reaction.bind(
          {candidate->fields.species_conserved.data(), candidate->fields.species_conserved.size()},
          {candidate->fields.reaction_sources.data(), candidate->fields.reaction_sources.size()},
          std::size_t(candidate->patch.cells.x)*candidate->patch.cells.y*candidate->patch.cells.z);
      if (status && candidate->reaction.enabled()) {
        std::vector<FieldId> reads{candidate->fields.rho, candidate->fields.pressure,
                                  candidate->fields.enthalpy, candidate->fields.temperature};
        reads.insert(reads.end(), candidate->fields.species_conserved.begin(),
                     candidate->fields.species_conserved.end());
        if(candidate->esf.enabled()) {
          reads.insert(reads.end(),candidate->fields.esf_fields.begin(),candidate->fields.esf_fields.end());
          reads.push_back(candidate->fields.esf_transport);
        }
        for (std::size_t i = 0; i < candidate->fields.reaction_sources.size() && status; ++i) {
          ContributionSpec source;
          source.conserved_quantity = candidate->fields.species_conserved[i];
          source.explicit_source = candidate->fields.reaction_sources[i];
          source.stage = candidate->esf.enabled() ? 2U : 1U;
          source.units.si_exponents = {1,-3,-1,0,0,0,0};
          source.reads = {reads.data(), reads.size()};
          source.capability = candidate->esf.enabled()
                                  ? ContributionCapability::reacting
                                  : ContributionCapability::chemistry;
          source.source_identity = candidate->reaction.fingerprint();
          status = candidate->contributions.register_contribution(source);
        }
      }
      if (status && candidate->esf.enabled()) {
        const auto& fields = candidate->fields;
        if (fields.esf_transport_sources.size() != fields.species_conserved.size() + 1 ||
            fields.esf_transport_sinks.size() != fields.esf_transport_sources.size())
          return {StatusCode::invalid_plan, kProductRegistration};
        std::vector<FieldId> reads{fields.rho, fields.velocity, fields.pressure,
            fields.enthalpy, fields.esf_transport, fields.esf_mean, fields.esf_old};
        reads.push_back(fields.esf_iter);
        reads.insert(reads.end(), fields.species_conserved.begin(),
                     fields.species_conserved.end());
        reads.insert(reads.end(), fields.esf_fields.begin(), fields.esf_fields.end());
        if (candidate->spray.enabled()) {
          reads.insert(reads.end(), {fields.post_density, fields.post_enthalpy,
                                    fields.post_transport});
          reads.insert(reads.end(), fields.post_scalars.begin(), fields.post_scalars.end());
          reads.insert(reads.end(), fields.post_esf_fields.begin(), fields.post_esf_fields.end());
        }
        for (std::size_t c = 0; c < fields.esf_transport_sources.size() && status; ++c) {
          const bool heat = c == fields.species_conserved.size();
          ContributionSpec source;
          source.conserved_quantity = heat ? fields.enthalpy : fields.species_conserved[c];
          source.explicit_source = fields.esf_transport_sources[c];
          source.implicit_diagonal = fields.esf_transport_sinks[c];
          source.supplies_implicit_diagonal = true;
          source.stage = detail::ProductEsf::transport_source_stage;
          source.units.si_exponents = heat ? std::array<std::int8_t,7>{1,-1,-3,0,0,0,0}
                                           : std::array<std::int8_t,7>{1,-3,-1,0,0,0,0};
          source.reads = {reads.data(), reads.size()};
          source.capability = ContributionCapability::reacting;
          source.source_identity = candidate->reaction.fingerprint();
          status = candidate->contributions.register_contribution(source);
        }
      }
    }
    return status;
  });
  if (!status) return status;
  if (candidate->patch_inlets.prescribed_flux) {
    auto& inlets = candidate->patch_inlets;
    if (MPI_Allreduce(inlets.local_capacity.data(), inlets.global_area.data(),
                      static_cast<int>(inlets.global_area.size()), MPI_DOUBLE, MPI_SUM,
                      communicator) != MPI_SUCCESS)
      return {StatusCode::mpi_failure, kProductCollective};
    for (std::size_t i=0; i<inlets.patches.size(); ++i)
      if (inlets.patches[i].boundary.flow_kind==BoundaryKind::mass_flow_inlet &&
          !(inlets.global_area[i]>0. && std::isfinite(inlets.global_area[i])))
        return {StatusCode::invalid_case,15908U};
  }
  TurbulencePlanSpec turbulence_spec;
  turbulence_spec.kind = model.turbulence;
  if (model.turbulent_prandtl)
    turbulence_spec.turbulent_prandtl = *model.turbulent_prandtl;
  turbulence_spec.smagorinsky_coefficient = model.smagorinsky_coefficient;
  if (candidate->esf.enabled()) {
    turbulence_spec.turbulent_prandtl = model.reaction.turbulent_schmidt;
    turbulence_spec.turbulent_schmidt = model.reaction.turbulent_schmidt;
  }
  if (status)
    status = TurbulencePlan::compile(
        communicator, turbulence_spec, candidate->geometry, candidate->patch,
        candidate->fields.effective_viscosity, 20U, candidate->contributions,
        candidate->turbulence);
  std::vector<ScalarEquationSpec> scalar_specs;
  if (status)
    status = product_local_stage(communicator, [&]() -> Status {
      status = candidate->contributions.bind_plan();
      if (!status) return status;
      for (std::size_t index = 0U; index < candidate->fields.scalars.size();
           ++index) {
        scalar_specs.push_back(
            {candidate->fields.scalars[index],
             model.transported_scalars[index].role,
             model.transported_scalars[index].molecular_schmidt,
             model.transported_scalars[index].turbulent_schmidt});
      }
      return status;
    });
  if (status) {
    EquationPlanSpec equation_spec;
    equation_spec.unity_lewis_total_enthalpy = candidate->unity_lewis_enthalpy;
    equation_spec.mass_source_identity =
        candidate->spray.enabled() ? candidate->spray.fingerprint()
        : candidate->esf.enabled() ? candidate->reaction.fingerprint()
                                   : 0U;
    equation_spec.physical_inlet_material = true;
    // CN/BE mean, PaSR and stochastic chemistry share the conservative energy row already
    // used by cold flow: h - p/rho + |U|^2/2. Its kinetic storage/flux matches
    // the accepted velocity even during strong heat-driven acceleration.
    equation_spec.conservative_total_energy = (!candidate->spray.enabled() || use_cn_be) &&
        (!candidate->reaction.enabled() || candidate->reaction.interval_enabled() ||
         (use_cn_be && (candidate->reaction.mixing_enabled() || candidate->esf.implicit_transport())));
    equation_spec.density = candidate->fields.rho;
    equation_spec.velocity = candidate->fields.velocity;
    equation_spec.pressure_perturbation = candidate->fields.pressure;
    equation_spec.enthalpy = candidate->fields.enthalpy;
    equation_spec.temperature = candidate->fields.temperature;
    equation_spec.effective_viscosity = candidate->fields.effective_viscosity;
    equation_spec.velocity_gradient = candidate->fields.velocity_gradient;
    equation_spec.pressure_compressibility = candidate->fields.compressibility;
    equation_spec.pressure_reference = model.pressure_reference;
    equation_spec.closed_mass_service_stage =
        model.pressure_reference == PressureReferenceKind::closed_mass ? 11U : 0U;
    equation_spec.scalars = {scalar_specs.data(), scalar_specs.size()};
    // This value participates in the semantic equation fingerprint, so use a
    // rank-invariant conservative ceiling. It is a validation bound only; all
    // numeric storage below remains sized to the actual local patch.
    equation_spec.maximum_cells_per_rank = maximum_cells_per_rank;
    status = EquationPlanSet::compile(
        communicator, candidate->schemes, candidate->geometry,
        candidate->patch, candidate->boundary, candidate->contributions,
        candidate->thermodynamics, candidate->transport, equation_spec,
        candidate->equations);
  }
  if (status && immersed) {
    candidate->ibm_equations.emplace();
    auto pressure_gradient = IbmPressureGradientKind::quadratic_neumann;
    if (model.time.scheme == TimeScheme::cn_be)
      pressure_gradient = model.immersed_boundary->mirror_wall_pressure
          ? IbmPressureGradientKind::face_neumann
          : IbmPressureGradientKind::reference_fluid_delta;
    if (model.patch_inlets)
      status = IbmEquationInterfacePlan::compile(
          candidate->equations.kernels(), *candidate->topology,
          *candidate->ibm_boundary,
          {candidate->patch_inlets.immersed_states.data(), candidate->patch_inlets.immersed_states.size()},
          candidate->thermodynamics.independent_species_count(), *candidate->ibm_equations, pressure_gradient);
    else
      status = IbmEquationInterfacePlan::compile(
          candidate->equations.kernels(), *candidate->topology,
          *candidate->ibm_boundary, *candidate->ibm_equations, pressure_gradient);
    status = product_collective_status(communicator, status);
    if (status && candidate->esf.enabled())
      candidate->esf.bind_immersed(*candidate->ibm_equations);
    if (status) {
      candidate->ibm_physical_boundary_flux.emplace();
      status = IbmPhysicalBoundaryFluxAuthority::compile(
          communicator, candidate->geometry, candidate->patch,
          *candidate->topology, *candidate->ibm_equations,
          *candidate->ibm_physical_boundary_flux);
    }
  }
  if (status)
    status = PisoPlan::compile(communicator, candidate->equations, piso_spec,
                               candidate->piso);
  if (!status) {
    return status;
  }
  candidate->phases[4U] = ProductPlanPhase::plan_instantiation;
  status = product_local_stage(communicator, [&]() -> Status {
    std::size_t face_doubles = 0U;
    std::size_t compiled_enthalpy_cell_doubles = 0U;
    if (!detail::product_face_doubles(candidate->patch.cells, face_doubles)) {
      return {StatusCode::invalid_plan, kProductCapacity};
    }
    if (!detail::product_checked_multiply(local_cells, 2U,
                                          compiled_enthalpy_cell_doubles)) {
      return {StatusCode::invalid_plan, kProductCapacity};
    }
    try {
      candidate->pressure_face_storage.assign(face_doubles, 0.0);
      candidate->energy_assembly_face_storage.assign(face_doubles, 0.0);
      candidate->energy_fixed_enthalpy_face_storage.assign(face_doubles, 0.0);
      candidate->energy_directional_enthalpy_face_storage.assign(face_doubles,
                                                                 0.0);
      candidate->energy_compiled_enthalpy_cell_storage.assign(
          compiled_enthalpy_cell_doubles, 0.0);
      candidate->energy_compiled_enthalpy_branch_storage.assign(face_doubles,
                                                                0U);
    } catch (const std::bad_alloc&) {
      return {StatusCode::allocation_failure, kProductCapacity};
    }
    status = FaceFluxStorage::allocate_final(candidate->patch.cells,
                                             candidate->final_flux);
    if (status)
      // Four pressure/candidate fluxes can be live together.  Two additional
      // replicas retain all three momentum AFC reconstructions while their
      // common face alpha is formed, avoiding a second reconstruction pass.
      status = FaceFluxStorage::allocate_workspace(candidate->patch.cells, 6U,
                                                   candidate->phi_workspace);
    if (!status) {
      return status;
    }
    candidate->phases[5U] = ProductPlanPhase::numeric_capacity;
    return status;
  });
  if (!status) return status;
  constexpr std::array<StageId, 6U> kHaloStages{
      {10U, 15U, 20U, 30U, 40U, 60U}};
  for (std::size_t index = 0U; index < kHaloStages.size() && status; ++index) {
    status = reserve_stage_halo(
        communicator, candidate->patch, candidate->boundary.halo_topology(),
        candidate->schema, candidate->graph, kHaloStages[index],
        candidate->stage_halos[index]);
  }
  const std::array<HaloFieldSpec, 1U> predictor_donor_halo{{
      {candidate->fields.rho, 1U, 1U}}};
  if (status)
    status = candidate->predictor_donor_halo.reserve(
        communicator, candidate->patch,
        {predictor_donor_halo.data(), predictor_donor_halo.size()},
        candidate->boundary.halo_topology());
  // Stage 20 now carries U and the effective-method momentum history.  The
  // terminal rate refresh still needs only U, so retain its original narrow
  // communication payload in a separately frozen plan.
  const std::array<HaloFieldSpec, 1U> final_velocity_halo{{
      {candidate->fields.velocity, ghosts, 3U}}};
  if (status)
    status = candidate->final_velocity_halo.reserve(
        communicator, candidate->patch,
        {final_velocity_halo.data(), final_velocity_halo.size()},
        candidate->boundary.halo_topology());
  // The same-target pressure-energy loop first publishes primitive authority.
  // Effective thermal material depends on the resulting velocity ghosts and
  // therefore owns a later, narrow exchange below.
  const std::array<HaloFieldSpec, 5U> coupled_state_halo{{
      {candidate->fields.velocity, ghosts, 3U},
      {candidate->fields.rho, 1U, 1U},
      {candidate->fields.pressure, ghosts, 1U},
      {candidate->fields.enthalpy, ghosts, 1U},
      {candidate->fields.temperature, ghosts, 1U},
  }};
  if (status)
    status = candidate->coupled_state_halo.reserve(
        communicator, candidate->patch,
        {coupled_state_halo.data(), coupled_state_halo.size()},
        candidate->boundary.halo_topology());
  // Candidate residual evaluation owns an independent communication lineage.
  // It must never issue candidate field revisions through the live trial
  // coupled-state halo, even though both routes have the same geometric reach.
  std::vector<HaloFieldSpec> candidate_state_halo;
  if (status) {
    status = product_local_stage(communicator, [&] {
      candidate_state_halo.reserve(
          5U + candidate->fields.pressure_energy_candidate_species.size());
      candidate_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_velocity, ghosts, 3U});
      candidate_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_density, 1U, 1U});
      candidate_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_pressure, ghosts, 1U});
      candidate_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_enthalpy, ghosts, 1U});
      candidate_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_temperature, ghosts,
           1U});
      for (FieldId species :
           candidate->fields.pressure_energy_candidate_species)
        candidate_state_halo.push_back({species, ghosts, 1U});
      return Status{};
    });
  }
  if (status) {
    status = candidate->candidate_state_halo.reserve(
        communicator, candidate->patch,
        {candidate_state_halo.data(), candidate_state_halo.size()},
        candidate->boundary.halo_topology());
  }
  const std::array<HaloFieldSpec, 5U> coupled_thermal_halo{{
      {candidate->fields.thermal_conductivity, 1U, 1U},
      {candidate->fields.enthalpy_diffusivity, 1U, 1U},
      {candidate->fields.molecular_viscosity, 1U, 1U},
      {candidate->fields.effective_viscosity, 1U, 1U},
      {candidate->fields.velocity_gradient, 1U, 9U},
  }};
  if (status)
    status = candidate->coupled_thermal_halo.reserve(
        communicator, candidate->patch,
        {coupled_thermal_halo.data(), coupled_thermal_halo.size()},
        candidate->boundary.halo_topology());
  const std::array<HaloFieldSpec, 5U> candidate_thermal_halo{{
      {candidate->fields.pressure_energy_candidate_thermal_conductivity, 1U,
       1U},
      {candidate->fields.pressure_energy_candidate_enthalpy_diffusivity, 1U,
       1U},
      {candidate->fields.pressure_energy_candidate_molecular_viscosity, 1U, 1U},
      {candidate->fields.pressure_energy_candidate_effective_viscosity, 1U, 1U},
      {candidate->fields.pressure_energy_candidate_velocity_gradient, 1U, 9U},
  }};
  if (status)
    status = candidate->candidate_thermal_halo.reserve(
        communicator, candidate->patch,
        {candidate_thermal_halo.data(), candidate_thermal_halo.size()},
        candidate->boundary.halo_topology());
  // Physical boundary finalization consumes an exact, narrow candidate
  // primitive contract.  It must not accept the residual-state halo as
  // a superset because that would erase U/Y lineage and permit stale ghosts.
  std::vector<HaloFieldSpec> candidate_finalizer_state_halo;
  if (status) {
    status = product_local_stage(communicator, [&] {
      candidate_finalizer_state_halo.reserve(
          5U + candidate->fields.pressure_energy_candidate_species.size());
      candidate_finalizer_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_pressure, 1U, 1U});
      candidate_finalizer_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_enthalpy, 1U, 1U});
      candidate_finalizer_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_density, 1U, 1U});
      candidate_finalizer_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_temperature, 1U, 1U});
      candidate_finalizer_state_halo.push_back(
          {candidate->fields.pressure_energy_candidate_velocity, 1U, 3U});
      for (FieldId species :
           candidate->fields.pressure_energy_candidate_species)
        candidate_finalizer_state_halo.push_back({species, 1U, 1U});
      return Status{};
    });
  }
  if (status) {
    status = candidate->candidate_finalizer_state_halo.reserve(
        communicator, candidate->patch,
        {candidate_finalizer_state_halo.data(),
         candidate_finalizer_state_halo.size()},
        candidate->boundary.halo_topology());
  }
  const std::array<HaloFieldSpec, 1U> correction_halo{{
      {candidate->fields.pressure_correction, 1U, 1U}}};
  if (status)
    status = candidate->correction_halo.reserve(
        communicator, candidate->patch,
        {correction_halo.data(), correction_halo.size()},
        candidate->boundary.halo_topology());
  const std::array<HaloFieldSpec, 1U> candidate_correction_halo{{
      {candidate->fields.pressure_energy_candidate_pressure_correction, 1U,
       1U}}};
  if (status)
    status = candidate->candidate_correction_halo.reserve(
        communicator, candidate->patch,
        {candidate_correction_halo.data(), candidate_correction_halo.size()},
        candidate->boundary.halo_topology());
  const std::array<HaloFieldSpec, 2U> pressure_energy_enthalpy_halo{{
      {candidate->fields.schur_eliminated_enthalpy, 2U, 1U},
      {candidate->fields.pressure_energy_delta_temperature, 1U, 1U},
  }};
  if (status)
    status = candidate->pressure_energy_enthalpy_halo.reserve(
        communicator, candidate->patch,
        {pressure_energy_enthalpy_halo.data(),
         pressure_energy_enthalpy_halo.size()},
        candidate->boundary.halo_topology());
  const std::array<HaloFieldSpec, 1U> momentum_limiter_halo{{
      {candidate->fields.h_by_a, 1U, 3U}}};
  if (status)
    status = candidate->momentum_limiter_halo.reserve(
        communicator, candidate->patch,
        {momentum_limiter_halo.data(), momentum_limiter_halo.size()},
        candidate->boundary.halo_topology());
  const std::array<HaloFieldSpec, 1U> krylov_halo{{
      {candidate->fields.krylov_vectors, 1U, 1U}}};
  if (status)
    status = candidate->krylov_halo.reserve(
        communicator, candidate->patch,
        {krylov_halo.data(), krylov_halo.size()},
        candidate->boundary.halo_topology());
  if (status && candidate->esf.implicit_transport()) {
    const HaloFieldSpec field{candidate->fields.esf_mean,ghosts,candidate->fields.esf_components};
    status=candidate->esf_transport_halo.reserve(communicator,candidate->patch,
        {&field,1},candidate->boundary.halo_topology());
    // Jacobi's upwind donor uses only the adjacent trace. Retain the
    // wide transport plan for initialization, terminal audit and output.
    int narrow=std::getenv("HF_P4_FACE") && ghosts>1 ? 1 : 0;
    if (status && MPI_Allreduce(MPI_IN_PLACE,&narrow,1,MPI_INT,MPI_MIN,communicator)!=MPI_SUCCESS)
      status=Status{StatusCode::mpi_failure,kProductCollective};
    if (status && narrow) {
      const HaloFieldSpec adjacent{field.field,1U,field.components};
      status=candidate->flux_iteration_halo.reserve(communicator,candidate->patch,
          {&adjacent,1},candidate->boundary.halo_topology());
      candidate->use_flux_iteration_halo=bool(status);
    }
    if (status) status=product_local_stage(communicator,[&] {
      const auto stats=candidate->esf_transport_halo.plan_stats();
      const auto limit=model.mesh.limits.max_memory_bytes_per_rank;
      std::size_t doubles{},bytes{},extra{};
      if (candidate->use_flux_iteration_halo) {
        const auto small=candidate->flux_iteration_halo.plan_stats();
        if (!detail::product_checked_add(small.send_capacity_doubles,
                                        small.receive_capacity_doubles,extra))
          return Status{StatusCode::allocation_failure,kProductAllocation};
      }
      if (!detail::product_checked_add(stats.send_capacity_doubles,
              stats.receive_capacity_doubles,doubles) ||
          !detail::product_checked_add(doubles,extra,doubles) ||
          !detail::product_checked_add(doubles,candidate->layout.total_doubles(),doubles) ||
          !detail::product_checked_add(candidate->spray.owned_bytes(),
              candidate->esf.owned_bytes(),bytes) ||
          !detail::product_checked_add(bytes,candidate->summary.derived_output_bytes,bytes) ||
          !detail::product_checked_add(bytes,candidate->summary.esf_energy_workspace_bytes,bytes) ||
          !detail::product_checked_add(bytes,candidate->summary.iccg_workspace_bytes,bytes) ||
          !detail::product_checked_add(bytes,candidate->summary.passive_workspace_bytes,bytes) ||
          !detail::product_checked_add(bytes,candidate->summary.gas_diffusion_workspace_bytes,bytes) ||
          !detail::product_checked_add(bytes,candidate->summary.solid_heat_workspace_bytes,bytes) ||
          bytes>limit || doubles>(limit-bytes)/sizeof(double))
        return Status{StatusCode::allocation_failure,kProductAllocation};
      return Status{};
    });
  }
  const std::array<HaloFieldSpec, 1U> mg_halo{{
      {candidate->fields.mg_arena, 1U, 1U}}};
  if (status)
    status = candidate->mg_halo.reserve(
        communicator, candidate->mg_requirements.levels[0U].patch,
        {mg_halo.data(), mg_halo.size()},
        candidate->boundary.halo_topology());
  if (status) {
    status = product_local_stage(communicator, [&] {
      candidate->coarse_halos.resize(candidate->mg_requirements.level_count -
                                     1U);
      candidate->coarse_halo_pointers.resize(candidate->coarse_halos.size());
      return Status{};
    });
  }
  if (status) {
    for (std::size_t level = 1U;
         level < candidate->mg_requirements.level_count; ++level) {
      status = candidate->coarse_halos[level - 1U].reserve(
          communicator, candidate->mg_requirements.levels[level].patch,
          {mg_halo.data(), mg_halo.size()},
          candidate->boundary.halo_topology());
      if (!status) break;
      candidate->coarse_halo_pointers[level - 1U] =
          &candidate->coarse_halos[level - 1U];
    }
  }
  if (status && candidate->ibm_pressure_donors.has_value())
    status = candidate->ibm_pressure_donors->bind(communicator);
  if (status && candidate->ibm_candidate_pressure_donors.has_value())
    status = candidate->ibm_candidate_pressure_donors->bind(communicator);
  if (status && candidate->ibm_candidate_velocity_donors.has_value())
    status = candidate->ibm_candidate_velocity_donors->bind(communicator);
  if (status && candidate->ibm_candidate_rate_donors.has_value())
    status = candidate->ibm_candidate_rate_donors->bind(communicator);
  if (status && candidate->ibm_gradient_donors.has_value())
    status = candidate->ibm_gradient_donors->bind(communicator);
  if (status && candidate->ibm_momentum_donors.has_value())
    status = candidate->ibm_momentum_donors->bind(communicator);
  if (status && candidate->ibm_rate_donors.has_value())
    status = candidate->ibm_rate_donors->bind(communicator);
  if (status && candidate->ibm_force_donors.has_value())
    status = candidate->ibm_force_donors->bind(communicator);
  if (!status) {
    return status;
  }
  candidate->phases[6U] = ProductPlanPhase::communication_binding;
  FieldView krylov_vectors;
  FieldView krylov_scalars;
  FieldView mg_arena;
  status = candidate->layers.runtime_view(
      FieldLifetime::persistent_workspace, candidate->fields.krylov_vectors,
      krylov_vectors);
  if (status)
    status = candidate->layers.runtime_view(
        FieldLifetime::persistent_workspace, candidate->fields.krylov_scalars,
        krylov_scalars);
  if (status)
    status = candidate->layers.runtime_view(
        FieldLifetime::persistent_workspace, candidate->fields.mg_arena,
        mg_arena);
  if (status)
    status = SolverWorkspace::bind(candidate->krylov_requirements,
                                   krylov_vectors, krylov_scalars,
                                   candidate->krylov_workspace);
  if (status && piso_spec.pressure_algorithm != LinearAlgorithm::fgmres)
    status = SolverWorkspace::bind(candidate->auxiliary_krylov_requirements,
                                   krylov_vectors, krylov_scalars,
                                   candidate->auxiliary_krylov_workspace);
  if (status && (model.reaction.mode==ReactionMode::esf_tpdf || detail::split_pasr(model))) {
    LinearWorkspaceRequirements transport_requirements;
    status=make_linear_workspace_requirements(LinearAlgorithm::bicgstab,
        candidate->patch.cells,krylov_ghosts,0,ReductionMode::mpi_allreduce,1U,
        transport_requirements);
    if(status)status=SolverWorkspace::bind(transport_requirements,krylov_vectors,
        krylov_scalars,candidate->transport_krylov_workspace);
  }
  if (status)
    status = MgWorkspace::bind(candidate->mg_requirements, mg_arena,
                               candidate->mg_workspace);
  FieldView r_au;
  FieldView h_by_a;
  FieldView pressure_gradient;
  if (status)
    status = candidate->layers.runtime_view(
        FieldLifetime::persistent_workspace, candidate->fields.r_au, r_au);
  if (status)
    status = candidate->layers.runtime_view(
        FieldLifetime::persistent_workspace, candidate->fields.h_by_a,
        h_by_a);
  if (status)
    status = candidate->layers.runtime_view(
        FieldLifetime::persistent_workspace,
        candidate->fields.pressure_gradient, pressure_gradient);
  FaceFieldView x_pressure;
  FaceFieldView y_pressure;
  FaceFieldView z_pressure;
  if (status)
    status = make_pressure_face_views(candidate->pressure_face_storage,
                                      candidate->patch.cells, x_pressure,
                                      y_pressure, z_pressure);
  FaceFieldView x_energy_assembly;
  FaceFieldView y_energy_assembly;
  FaceFieldView z_energy_assembly;
  FaceFieldView x_energy_fixed;
  FaceFieldView y_energy_fixed;
  FaceFieldView z_energy_fixed;
  FaceFieldView x_energy_directional;
  FaceFieldView y_energy_directional;
  FaceFieldView z_energy_directional;
  if (status)
    status = make_pressure_face_views(
        candidate->energy_assembly_face_storage, candidate->patch.cells,
        x_energy_assembly, y_energy_assembly, z_energy_assembly);
  if (status)
    status = make_pressure_face_views(
        candidate->energy_fixed_enthalpy_face_storage,
        candidate->patch.cells, x_energy_fixed, y_energy_fixed,
        z_energy_fixed);
  if (status)
    status = make_pressure_face_views(
        candidate->energy_directional_enthalpy_face_storage,
        candidate->patch.cells, x_energy_directional, y_energy_directional,
        z_energy_directional);
  if (status) {
    const std::array<StorageIdentity, 4U> identities{{
        x_pressure.storage_identity, x_energy_assembly.storage_identity,
        x_energy_fixed.storage_identity,
        x_energy_directional.storage_identity}};
    const bool coherent_axes =
        x_pressure.storage_identity == y_pressure.storage_identity &&
        x_pressure.storage_identity == z_pressure.storage_identity &&
        x_energy_assembly.storage_identity ==
            y_energy_assembly.storage_identity &&
        x_energy_assembly.storage_identity ==
            z_energy_assembly.storage_identity &&
        x_energy_fixed.storage_identity == y_energy_fixed.storage_identity &&
        x_energy_fixed.storage_identity == z_energy_fixed.storage_identity &&
        x_energy_directional.storage_identity ==
            y_energy_directional.storage_identity &&
        x_energy_directional.storage_identity ==
            z_energy_directional.storage_identity;
    bool independent = coherent_axes;
    for (std::size_t left = 0U; left < identities.size(); ++left)
      for (std::size_t right = left + 1U; right < identities.size(); ++right)
        independent = independent && identities[left] != identities[right];
    if (!independent)
      status = {StatusCode::invalid_plan, kProductBinding};
  }
  FaceFluxView phi_h_by_a;
  if (status)
    status = candidate->phi_workspace.workspace_view(0U, 1U, phi_h_by_a);
  FaceFluxView provisional_flux_capacity;
  FaceFluxView candidate_flux_capacity;
  FaceFluxView candidate_final_flux_capacity;
  if (status)
    status = candidate->phi_workspace.workspace_view(
        1U, 1U, provisional_flux_capacity);
  if (status)
    status = candidate->phi_workspace.workspace_view(
        2U, 1U, candidate_flux_capacity);
  if (status)
    status = candidate->phi_workspace.workspace_view(
        3U, 1U, candidate_final_flux_capacity);
  if (status) {
    const bool same_storage =
        phi_h_by_a.x.storage_identity ==
            provisional_flux_capacity.x.storage_identity &&
        phi_h_by_a.x.storage_identity ==
            candidate_flux_capacity.x.storage_identity &&
        phi_h_by_a.x.storage_identity ==
            candidate_final_flux_capacity.x.storage_identity;
    const bool disjoint_replicas =
        phi_h_by_a.x.base != provisional_flux_capacity.x.base &&
        phi_h_by_a.x.base != candidate_flux_capacity.x.base &&
        provisional_flux_capacity.x.base != candidate_flux_capacity.x.base &&
        phi_h_by_a.x.base != candidate_final_flux_capacity.x.base &&
        provisional_flux_capacity.x.base !=
            candidate_final_flux_capacity.x.base &&
        candidate_flux_capacity.x.base != candidate_final_flux_capacity.x.base;
    if (!same_storage || !disjoint_replicas)
      status = {StatusCode::invalid_plan, kProductBinding};
  }
  std::size_t scalar_reduction_capacity = 0U;
  if (status)
    status = detail::ScalarMassRemap::reduction_requirement(
        {candidate->fields.scalar_roles.data(), candidate->fields.scalar_roles.size()},
        scalar_reduction_capacity);
  if (status && model.time.scheme == TimeScheme::cn_be) {
    const auto& roles = candidate->fields.scalar_roles;
    const auto species = std::count(roles.begin(), roles.end(), TransportedScalarRole::species);
    scalar_reduction_capacity = std::max(scalar_reduction_capacity,
        detail::CnReference(static_cast<std::size_t>(species)).size());
  }
  if (status && (candidate->development_mask & kPdfProjection))
    scalar_reduction_capacity = std::max(scalar_reduction_capacity,
        detail::OuterAcceleration::Gram{}.size());
  status = product_collective_status(communicator, status);
  if (status)
    status = ReductionEngine::compile(
        communicator, ReductionMode::mpi_allreduce,
        std::max<std::size_t>(
            std::max<std::size_t>(
                candidate->krylov_requirements.reduction_capacity,
                candidate->auxiliary_krylov_requirements.reduction_capacity),
            std::max<std::size_t>(candidate->patch_inlets.patches.size(),
                std::max<std::size_t>(8U, scalar_reduction_capacity))),
        candidate->reductions);
  // Freeze the incompatible-cold-start projection only after every borrowed
  // address (halos, reductions, linear/MG workspaces, cell fields, and face
  // replicas) has reached its final location.  CompiledCasePlan::Impl itself
  // is heap-owned, so these addresses remain stable when the public plan is
  // moved into ProductDriver.
  if (status) {
    FieldView fresh_chi;
    FieldView fresh_rhs;
    FieldView fresh_diagonal;
    FieldView fresh_candidate_velocity;
    status = candidate->layers.runtime_view(
        FieldLifetime::persistent_workspace,
        candidate->fields.pressure_correction, fresh_chi);
    if (status)
      status = candidate->layers.runtime_view(
          FieldLifetime::persistent_workspace, candidate->fields.pressure_rhs,
          fresh_rhs);
    if (status)
      status = candidate->layers.runtime_view(
          FieldLifetime::persistent_workspace,
          candidate->fields.pressure_diagonal, fresh_diagonal);
    if (status)
      status = candidate->layers.runtime_view(
          FieldLifetime::persistent_workspace,
          candidate->fields.pressure_energy_candidate_velocity,
          fresh_candidate_velocity);
    status = product_collective_status(communicator, status);
    if (status) {
      const MgDomainActivityView activity =
          candidate->topology.has_value()
              ? MgDomainActivityView{
                    {candidate->pressure_mg_cell_activity.data(),
                     candidate->pressure_mg_cell_activity.size()},
                    {candidate->pressure_mg_x_activity.data(),
                     candidate->pressure_mg_x_activity.size()},
                    {candidate->pressure_mg_y_activity.data(),
                     candidate->pressure_mg_y_activity.size()},
                    {candidate->pressure_mg_z_activity.data(),
                     candidate->pressure_mg_z_activity.size()},
                    candidate->pressure_mg_activity_fingerprint,
                    candidate->pressure_mg_activity_collective}
              : MgDomainActivityView{};
      SolverWorkspace* fresh_solver_workspace =
          piso_spec.pressure_algorithm == LinearAlgorithm::fgmres
              ? &candidate->krylov_workspace
              : &candidate->auxiliary_krylov_workspace;
      const std::uint32_t fresh_restart =
          piso_spec.pressure_algorithm == LinearAlgorithm::fgmres
              ? piso_spec.pressure_solve.restart
              : kAuxiliaryFgmresMaximumRestart;
      const bool fresh_capacity_valid =
          piso_spec.pressure_solve.maximum_iterations <=
          std::numeric_limits<std::uint32_t>::max() - fresh_restart;
      if (!fresh_capacity_valid)
        status = {StatusCode::invalid_plan, kProductCapacity};
      // The cold-start projection solve gets exactly one Krylov restart of
      // headroom; the regular pressure-solve budget remains the case authority.
      const std::uint32_t fresh_maximum_iterations =
          fresh_capacity_valid
              ? piso_spec.pressure_solve.maximum_iterations + fresh_restart
              : 0U;
      FreshStartKinematicProjectionSpec fresh_spec;
      fresh_spec.communicator = communicator;
      fresh_spec.geometry = &candidate->geometry;
      fresh_spec.kernels = &candidate->equations.kernels();
      fresh_spec.boundary = &candidate->boundary;
      fresh_spec.patch = candidate->patch;
      fresh_spec.activity = activity;
      fresh_spec.mirror_wall_pressure = candidate->ibm_equations &&
          candidate->ibm_equations->mirrors_wall_pressure();
      fresh_spec.route =
          FreshStartProjectionLinearRoute::native_mg_fgmres;
      fresh_spec.solve = {1.0e-13,
                          1.0e-13,
                          fresh_maximum_iterations,
                          piso_spec.pressure_solve.true_residual_interval,
                          fresh_restart};
      fresh_spec.mg_policy = mg_spec.policy;
      fresh_spec.compatibility_absolute_tolerance = 1.0e-13;
      fresh_spec.compatibility_relative_tolerance = 1.0e-12;
      // Krylov convergence uses the stricter 1e-13/1e-13 gate above, while
      // compatibility retains its separately certified 1e-13/1e-12 gate.
      // Preserve the Fresh module's independently certified physical
      // continuity gate; making it tighter here rejects the exact anchored
      // residual at the one-cell gauge row without improving the solved
      // operator.
      fresh_spec.continuity_absolute_tolerance = 1.0e-12;
      fresh_spec.continuity_relative_tolerance = 1.0e-10;
      const FreshStartKinematicProjectionServices fresh_services{
          &candidate->krylov_halo,
          kFreshProjectionOperatorStage,
          candidate->fields.krylov_vectors,
          &candidate->correction_halo,
          kFreshProjectionCorrectionStage,
          fresh_solver_workspace,
          &candidate->reductions,
          {&candidate->mg_halo,
           &candidate->reductions,
           &candidate->mg_workspace,
           {candidate->coarse_halo_pointers.data(),
            candidate->coarse_halo_pointers.size()}}};
      const FreshStartKinematicProjectionWorkspace fresh_workspace{
          fresh_chi,
          fresh_rhs,
          fresh_diagonal,
          x_energy_assembly,
          y_energy_assembly,
          z_energy_assembly,
          x_pressure,
          y_pressure,
          z_pressure,
          fresh_candidate_velocity,
          candidate_flux_capacity};
      if (status) {
        candidate->fresh_projection.emplace();
        status = FreshStartKinematicProjectionPlan::compile(
            fresh_spec, fresh_services, fresh_workspace,
            *candidate->fresh_projection);
        if (!status) candidate->fresh_projection.reset();
      }
    }
  }
  if (status) {
    const PisoCouplerWorkspace coupler_workspace{
        r_au, h_by_a, pressure_gradient, x_pressure, y_pressure, z_pressure,
        phi_h_by_a};
    PisoCouplerServices coupler_services{
        communicator,
        &candidate->geometry,
        candidate->patch,
        &candidate->boundary,
        &candidate->thermodynamics,
        &candidate->stage_halos[4U],
        40U,
        candidate->fields.rho,
        &candidate->correction_halo,
        41U,
        candidate->fields.pressure_correction,
        candidate->topology.has_value()
            ? PressureContinuityActivityView{
                  {candidate->pressure_mg_cell_activity.data(),
                   candidate->pressure_mg_cell_activity.size()},
                  {candidate->pressure_mg_x_activity.data(),
                   candidate->pressure_mg_x_activity.size()},
                  {candidate->pressure_mg_y_activity.data(),
                   candidate->pressure_mg_y_activity.size()},
                  {candidate->pressure_mg_z_activity.data(),
                   candidate->pressure_mg_z_activity.size()},
                  candidate->pressure_mg_activity_fingerprint,
                  candidate->pressure_mg_activity_collective}
            : PressureContinuityActivityView{}};
    coupler_services.pressure_correction_donors =
        candidate->ibm_pressure_donors.has_value()
            ? &*candidate->ibm_pressure_donors
            : nullptr;
    coupler_services.pressure_correction_donor_stage =
        candidate->ibm_pressure_donors.has_value()
            ? kIbmPressureCorrectionDonorStage
            : 0U;
    coupler_services.candidate_pressure_correction_donors =
        candidate->ibm_candidate_pressure_donors.has_value()
            ? &*candidate->ibm_candidate_pressure_donors
            : nullptr;
    coupler_services.candidate_pressure_correction_donor_stage =
        candidate->ibm_candidate_pressure_donors.has_value()
            ? kIbmCandidatePressureCorrectionDonorStage
            : 0U;
    coupler_services.candidate_pressure_correction_field =
        candidate->ibm_candidate_pressure_donors.has_value()
            ? candidate->fields.pressure_energy_candidate_pressure_correction
            : 0U;
    coupler_services.candidate_pressure_correction_donor_reach =
        candidate->ibm_candidate_pressure_donors.has_value()
            ? candidate->ibm_candidate_pressure_donors->reach()
            : 0U;
    coupler_services.candidate_pressure_correction_donor_fingerprint =
        candidate->ibm_candidate_pressure_donors.has_value()
            ? candidate->ibm_candidate_pressure_donors->fingerprint()
            : 0U;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    int compiler_rank = -1;
    if (MPI_Comm_rank(communicator, &compiler_rank) == MPI_SUCCESS &&
        consume_product_piso_bind_failure(compiler_rank))
      ++coupler_services.candidate_pressure_correction_donor_reach;
#endif
    coupler_services.immersed_interface =
        candidate->ibm_equations.has_value() ? &*candidate->ibm_equations
                                             : nullptr;
    status = PressureVelocityCoupler::bind(
        candidate->piso, candidate->equations, coupler_services,
        coupler_workspace, candidate->coupler);
    // PressureVelocityCoupler::bind is rank-local after its services have
    // been sealed.  A localized IBM can therefore expose a bad local
    // capability on only one rank.  Every rank that entered this block must
    // globalize the result before any successful rank enters the collective
    // candidate-finalizer bind below.
    status = candidate->reductions.consensus(status);
  }
  if (status && product_candidate_boundary_supported(candidate->boundary)) {
    std::vector<PhysicalMassFlowPatch> external_patches;
    std::vector<std::vector<Int3>> external_support;
    status = product_local_stage(communicator, [&]() -> Status {
      const auto& inlets = candidate->patch_inlets;
      external_support.resize(inlets.patches.size());
      for (std::size_t i = 0U; i < inlets.patches.size(); ++i) {
        const auto& inlet = inlets.patches[i];
        if (inlet.immersed) continue;
        const auto face = static_cast<CartesianFace>(inlet.face);
        const BoundaryFacePlan* plan = nullptr;
        Status local = candidate->boundary.face(face, plan);
        if (!local || !plan) return {StatusCode::invalid_plan, kProductBinding};
        const Int3 cells = candidate->patch.cells;
        if (plan->local_owner) {
          const int inner_count = inlet.face < 2U ? cells.y : cells.x;
          const int outer_count = inlet.face >= 4U ? cells.y : cells.z;
          const auto& map = inlets.face_patch[inlet.face];
          for (int outer = 0; outer < outer_count; ++outer)
            for (int inner = 0; inner < inner_count; ++inner) {
              if (map[static_cast<std::size_t>(outer) * inner_count + inner] !=
                  static_cast<std::int32_t>(i)) continue;
              Int3 f = boundary_owner_cell(face, cells, inner, outer);
              if (inlet.face % 2U != 0U)
                (inlet.face < 2U ? f.x : inlet.face < 4U ? f.y : f.z)++;
              external_support[i].push_back(f);
            }
        }
        external_patches.push_back({face, inlet.boundary.direction,
            inlet.boundary.mass_flow_rate,
            {external_support[i].data(), external_support[i].size()},
            inlet.boundary.temperature,
            {inlets.independent_species[i].data(),
             inlets.independent_species[i].size()}, inlet.boundary.velocity,
            inlets.inline_windows && inlet.boundary.flow_kind==BoundaryKind::mass_flow_inlet});
      }
      return {};
    });
    if (!status) return status;
    const PressureEnergyCandidateBoundaryFinalizerBinding finalizer_binding{
        communicator,
        &candidate->geometry,
        candidate->patch,
        &candidate->boundary,
        &candidate->equations.kernels(),
        &candidate->thermodynamics,
        &candidate->transport,
        &candidate->coupler,
        candidate->ibm_equations.has_value() ? &*candidate->ibm_equations
                                             : nullptr,
        candidate->ibm_physical_boundary_flux.has_value()
            ? &*candidate->ibm_physical_boundary_flux
            : nullptr,
        candidate->ibm_candidate_pressure_donors.has_value()
            ? &*candidate->ibm_candidate_pressure_donors
            : nullptr,
        candidate->ibm_candidate_pressure_donors.has_value()
            ? kIbmCandidatePressureCorrectionDonorStage
            : StageId{0U},
        candidate->ibm_candidate_pressure_donors.has_value()
            ? candidate->fields.pressure_energy_candidate_pressure_correction
            : FieldId{0U},
        candidate->ibm_candidate_pressure_donors.has_value()
            ? candidate->ibm_candidate_pressure_donors->reach()
            : std::uint8_t{0U},
        {external_patches.data(), external_patches.size()}};
    status = PressureEnergyCandidateBoundaryFinalizer::bind(
        finalizer_binding, candidate->candidate_boundary_finalizer);
  }
  std::uint64_t candidate_lineage = kFnvOffset;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  detail::PressureEnergyCandidateStorageDiagnostic storage_diagnostic;
#endif
  status = product_local_stage(communicator, [&]() -> Status {
    if (status && model.thermophysics.mixture_diffusion) {
      if (!use_cn_be || !model.thermophysics.mixture_transport || !candidate->gas_phase() ||
          !(candidate->material || candidate->reaction.interval_enabled()) ||
          candidate->esf.enabled() || candidate->unity_lewis_enthalpy ||
          candidate->midpoint_enthalpy) return {StatusCode::invalid_plan,kProductInput};
      auto diffusion=std::make_unique<detail::GasDiffusion>();
      std::array<bool,3> periodic{};
      for (unsigned a=0; a<3; ++a)
        periodic[a]=model.boundaries[2*a].flow_kind==BoundaryKind::periodic;
      status=diffusion->bind(candidate->gas_phase(),candidate->equations.species(),
          candidate->equations.kernels(),candidate->geometry.global_cells(),periodic,
          candidate->topology ? &*candidate->topology : nullptr);
      if (status) candidate->gas_diffusion=std::move(diffusion);
    }
    FieldView state_probe;
    if (status)
      status = candidate->layers.view(StateRole::trial, candidate->fields.rho,
                                      state_probe);
    if (!status) {
      // Preserve the failing subsystem detail.  Replacing it with the generic
      // product-binding tag made sealed-product diagnostics unable to identify
      // which view/coupler contract was violated.
      return status;
    }
    candidate->state_address =
        reinterpret_cast<std::uintptr_t>(state_probe.base);
    candidate->phases[7U] = ProductPlanPhase::view_and_graph_binding;
    const FaceFluxStorageCounters workspace_flux_capacity =
        candidate->phi_workspace.counters();
    const FaceFluxStorageCounters final_flux_capacity =
        candidate->final_flux.counters();
    const std::array<const HaloEngine*, 7U> independent_halos{{
        &candidate->coupled_state_halo,
        &candidate->candidate_state_halo,
        &candidate->coupled_thermal_halo,
        &candidate->candidate_thermal_halo,
        &candidate->candidate_finalizer_state_halo,
        &candidate->correction_halo,
        &candidate->candidate_correction_halo,
    }};
    bool independent_halo_lineage = true;
    for (std::size_t index = 0U;
         index < independent_halos.size() && independent_halo_lineage;
         ++index) {
      const HaloEngine& halo = *independent_halos[index];
      independent_halo_lineage = halo.ready() && halo.instance_identity() != 0U;
      for (std::size_t other = index + 1U;
           other < independent_halos.size() && independent_halo_lineage;
           ++other)
        independent_halo_lineage =
            halo.instance_identity() !=
            independent_halos[other]->instance_identity();
    }
    const bool independent_candidate_donor_lineage =
        !immersed ||
        (candidate->ibm_candidate_pressure_donors.has_value() &&
         candidate->ibm_candidate_pressure_donors->ready() &&
         candidate->ibm_candidate_pressure_donors->fingerprint() != 0U &&
         candidate->ibm_candidate_velocity_donors.has_value() &&
         candidate->ibm_candidate_velocity_donors->ready() &&
         candidate->ibm_candidate_velocity_donors->fingerprint() != 0U &&
         candidate->ibm_candidate_rate_donors.has_value() &&
         candidate->ibm_candidate_rate_donors->ready() &&
         candidate->ibm_candidate_rate_donors->fingerprint() != 0U &&
         candidate->ibm_gradient_donors.has_value() &&
         candidate->ibm_rate_donors.has_value() &&
         candidate->ibm_pressure_donors.has_value() &&
         candidate->ibm_candidate_pressure_donors->fingerprint() !=
             candidate->ibm_pressure_donors->fingerprint() &&
         candidate->ibm_candidate_velocity_donors->fingerprint() !=
             candidate->ibm_gradient_donors->fingerprint() &&
         candidate->ibm_candidate_rate_donors->fingerprint() !=
             candidate->ibm_rate_donors->fingerprint());
    if (!independent_halo_lineage || !independent_candidate_donor_lineage ||
        workspace_flux_capacity.aligned_payload_allocations != 1U ||
        workspace_flux_capacity.replicas != 6U ||
        workspace_flux_capacity.directional_blocks != 18U ||
        final_flux_capacity.aligned_payload_allocations != 1U ||
        final_flux_capacity.replicas != 3U ||
        final_flux_capacity.directional_blocks != 9U)
      return {StatusCode::invalid_plan, kProductBinding};
    const std::array<FieldId, 14U> candidate_lineage_fields{{
        candidate->fields.pressure_energy_candidate_pressure,
        candidate->fields.pressure_energy_candidate_enthalpy,
        candidate->fields.pressure_energy_candidate_density,
        candidate->fields.pressure_energy_candidate_temperature,
        candidate->fields.pressure_energy_candidate_velocity,
        candidate->fields.pressure_energy_candidate_pressure_correction,
        candidate->fields.pressure_energy_candidate_molecular_viscosity,
        candidate->fields.pressure_energy_candidate_effective_viscosity,
        candidate->fields.pressure_energy_candidate_velocity_gradient,
        candidate->fields.pressure_energy_candidate_compressibility,
        candidate->fields.pressure_energy_candidate_enthalpy_compressibility,
        candidate->fields.pressure_energy_candidate_thermal_conductivity,
        candidate->fields.pressure_energy_candidate_heat_capacity,
        candidate->fields.pressure_energy_candidate_enthalpy_diffusivity,
    }};
    for (FieldId field : candidate_lineage_fields) {
      const FieldDescriptor* descriptor =
          find_descriptor(candidate->schema, field);
      if (descriptor == nullptr)
        return {StatusCode::invalid_plan, kProductBinding};
      candidate_lineage = detail::product_mix(candidate_lineage, field);
      candidate_lineage =
          detail::product_mix(candidate_lineage, descriptor->components);
      candidate_lineage =
          detail::product_mix(candidate_lineage, descriptor->ghost_width);
    }
    // Only the four pressure/candidate flux roles belong to checkpoint plan
    // semantics.  The two extra replicas are transient AFC cache capacity and
    // must not invalidate an otherwise compatible restart.
    candidate_lineage = detail::product_mix(candidate_lineage, 4U);
    candidate_lineage = detail::product_mix(
        candidate_lineage,
        7U + candidate->fields.pressure_energy_candidate_species.size());
    candidate_lineage = detail::product_mix(candidate_lineage, 1U);
    for (FieldId species : candidate->fields.pressure_energy_candidate_species)
      candidate_lineage = detail::product_mix(candidate_lineage, species);
    if (immersed) {
      // Remote-donor fingerprints include rank-local receive/supply layouts.
      // Candidate publication certificates bind those exact local plans, while
      // the product semantic lineage must remain rank invariant.
      candidate_lineage = detail::product_mix(
          candidate_lineage, kIbmCandidatePressureCorrectionDonorStage);
      candidate_lineage = detail::product_mix(candidate_lineage,
                                              kIbmCandidateVelocityDonorStage);
      candidate_lineage = detail::product_mix(
          candidate_lineage, kIbmCandidateEnergyRateDonorStage);
    }
    if (candidate_lineage == 0U) candidate_lineage = 1U;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
    const std::array<std::pair<FieldId, FieldId>,
                     detail::kPressureEnergyCandidateFieldCount>
        primitive_pairs{{
            {candidate->fields.pressure_energy_candidate_pressure,
             candidate->fields.pressure},
            {candidate->fields.pressure_energy_candidate_enthalpy,
             candidate->fields.enthalpy},
            {candidate->fields.pressure_energy_candidate_density,
             candidate->fields.rho},
            {candidate->fields.pressure_energy_candidate_temperature,
             candidate->fields.temperature},
            {candidate->fields.pressure_energy_candidate_velocity,
             candidate->fields.velocity},
        }};
    for (std::size_t index = 0U; index < primitive_pairs.size() && status;
         ++index)
      status = capture_candidate_field_storage(
          candidate->layers, candidate->layout, primitive_pairs[index].first,
          primitive_pairs[index].second, true,
          storage_diagnostic.fields[index]);
    const std::array<std::pair<FieldId, FieldId>,
                     detail::kPressureEnergyCandidateScratchFieldCount>
        scratch_pairs{{
            {candidate->fields.pressure_energy_candidate_pressure_correction,
             candidate->fields.pressure_correction},
            {candidate->fields.pressure_energy_candidate_molecular_viscosity,
             candidate->fields.molecular_viscosity},
            {candidate->fields.pressure_energy_candidate_effective_viscosity,
             candidate->fields.effective_viscosity},
            {candidate->fields.pressure_energy_candidate_velocity_gradient,
             candidate->fields.velocity_gradient},
            {candidate->fields.pressure_energy_candidate_compressibility,
             candidate->fields.compressibility},
            {candidate->fields
                 .pressure_energy_candidate_enthalpy_compressibility,
             candidate->fields.enthalpy_compressibility},
            {candidate->fields.pressure_energy_candidate_thermal_conductivity,
             candidate->fields.thermal_conductivity},
            {candidate->fields.pressure_energy_candidate_heat_capacity,
             candidate->fields.heat_capacity},
            {candidate->fields.pressure_energy_candidate_enthalpy_diffusivity,
             candidate->fields.enthalpy_diffusivity},
        }};
    for (std::size_t index = 0U; index < scratch_pairs.size() && status;
         ++index)
      status = capture_candidate_field_storage(
          candidate->layers, candidate->layout, scratch_pairs[index].first,
          scratch_pairs[index].second, false,
          storage_diagnostic.scratch_fields[index]);
    for (std::size_t left = 0U;
         left < storage_diagnostic.fields.size() && status; ++left) {
      for (std::size_t right = left + 1U;
           right < storage_diagnostic.fields.size(); ++right)
        if (!candidate_ranges_disjoint(storage_diagnostic.fields[left],
                                       storage_diagnostic.fields[right])) {
          status = {StatusCode::invalid_plan, kProductBinding};
          break;
        }
      for (const auto& scratch : storage_diagnostic.scratch_fields)
        if (!candidate_ranges_disjoint(storage_diagnostic.fields[left],
                                       scratch)) {
          status = {StatusCode::invalid_plan, kProductBinding};
          break;
        }
    }
    for (std::size_t left = 0U;
         left < storage_diagnostic.scratch_fields.size() && status; ++left)
      for (std::size_t right = left + 1U;
           right < storage_diagnostic.scratch_fields.size(); ++right)
        if (!candidate_ranges_disjoint(
                storage_diagnostic.scratch_fields[left],
                storage_diagnostic.scratch_fields[right])) {
          status = {StatusCode::invalid_plan, kProductBinding};
          break;
        }
    std::array<FaceFluxView, detail::kPressureEnergyCandidateFluxReplicaCount>
        flux_replicas{};
    for (std::size_t replica = 0U; replica < flux_replicas.size() && status;
         ++replica)
      status = candidate->phi_workspace.workspace_view(
          replica, static_cast<RevisionToken>(replica + 1U),
          flux_replicas[replica]);
    std::uintptr_t flux_stride_bytes = 0U;
    if (status) {
      const std::uintptr_t first =
          reinterpret_cast<std::uintptr_t>(flux_replicas[0U].x.base);
      const std::uintptr_t second =
          reinterpret_cast<std::uintptr_t>(flux_replicas[1U].x.base);
      const std::uintptr_t third =
          reinterpret_cast<std::uintptr_t>(flux_replicas[2U].x.base);
      const std::uintptr_t fourth =
          reinterpret_cast<std::uintptr_t>(flux_replicas[3U].x.base);
      if (first == 0U || second <= first || third <= second ||
          fourth <= third || second - first != third - second ||
          second - first != fourth - third)
        status = {StatusCode::invalid_plan, kProductBinding};
      else
        flux_stride_bytes = second - first;
    }
    for (std::size_t replica = 0U; replica < flux_replicas.size() && status;
         ++replica) {
      const FaceFluxView& flux = flux_replicas[replica];
      auto& captured = storage_diagnostic.flux_replicas[replica];
      captured.bases = {{
          reinterpret_cast<std::uintptr_t>(flux.x.base),
          reinterpret_cast<std::uintptr_t>(flux.y.base),
          reinterpret_cast<std::uintptr_t>(flux.z.base),
      }};
      captured.replica_begin = captured.bases[0U];
      if (captured.replica_begin >
          std::numeric_limits<std::uintptr_t>::max() - flux_stride_bytes) {
        status = {StatusCode::invalid_plan, kProductBinding};
        break;
      }
      captured.replica_end = captured.replica_begin + flux_stride_bytes;
      captured.storage = flux.x.storage_identity;
      captured.revision_domain = flux.x.revision_domain;
      captured.revision = flux.revision;
      if (captured.storage == 0U || captured.revision_domain == 0U ||
          captured.revision == 0U ||
          flux.y.storage_identity != captured.storage ||
          flux.z.storage_identity != captured.storage ||
          flux.y.revision_domain != captured.revision_domain ||
          flux.z.revision_domain != captured.revision_domain ||
          captured.bases[1U] < captured.replica_begin ||
          captured.bases[1U] >= captured.replica_end ||
          captured.bases[2U] < captured.replica_begin ||
          captured.bases[2U] >= captured.replica_end)
        status = {StatusCode::invalid_plan, kProductBinding};
    }
    if (!status) return status;
    storage_diagnostic.lineage_fingerprint = candidate_lineage;
    storage_diagnostic.coupled_state_halo =
        candidate->coupled_state_halo.instance_identity();
    storage_diagnostic.candidate_state_halo =
        candidate->candidate_state_halo.instance_identity();
    storage_diagnostic.coupled_thermal_halo =
        candidate->coupled_thermal_halo.instance_identity();
    storage_diagnostic.candidate_thermal_halo =
        candidate->candidate_thermal_halo.instance_identity();
    storage_diagnostic.candidate_finalizer_state_halo =
        candidate->candidate_finalizer_state_halo.instance_identity();
    storage_diagnostic.correction_halo =
        candidate->correction_halo.instance_identity();
    storage_diagnostic.candidate_correction_halo =
        candidate->candidate_correction_halo.instance_identity();
    storage_diagnostic.coupled_state_halo_plan =
        candidate->coupled_state_halo.plan_stats();
    storage_diagnostic.candidate_state_halo_plan =
        candidate->candidate_state_halo.plan_stats();
    storage_diagnostic.coupled_thermal_halo_plan =
        candidate->coupled_thermal_halo.plan_stats();
    storage_diagnostic.candidate_thermal_halo_plan =
        candidate->candidate_thermal_halo.plan_stats();
    storage_diagnostic.candidate_finalizer_state_halo_plan =
        candidate->candidate_finalizer_state_halo.plan_stats();
    storage_diagnostic.correction_halo_plan =
        candidate->correction_halo.plan_stats();
    storage_diagnostic.candidate_correction_halo_plan =
        candidate->candidate_correction_halo.plan_stats();
    storage_diagnostic.local_ibm_reconstruction_reach =
        candidate->ibm_boundary.has_value()
            ? candidate->ibm_boundary->maximum_halo_reach()
            : std::uint8_t{0U};
    if (candidate->ibm_candidate_pressure_donors.has_value()) {
      storage_diagnostic.candidate_pressure_donor_plan =
          candidate->ibm_candidate_pressure_donors->fingerprint();
      storage_diagnostic.candidate_pressure_donor_stats =
          candidate->ibm_candidate_pressure_donors->stats();
      storage_diagnostic.candidate_pressure_donor_reach =
          candidate->ibm_candidate_pressure_donors->reach();
    }
    if (candidate->ibm_candidate_velocity_donors.has_value()) {
      storage_diagnostic.candidate_velocity_donor_plan =
          candidate->ibm_candidate_velocity_donors->fingerprint();
      storage_diagnostic.candidate_velocity_donor_stats =
          candidate->ibm_candidate_velocity_donors->stats();
    }
    if (candidate->ibm_candidate_rate_donors.has_value()) {
      storage_diagnostic.candidate_rate_donor_plan =
          candidate->ibm_candidate_rate_donors->fingerprint();
      storage_diagnostic.candidate_rate_donor_stats =
          candidate->ibm_candidate_rate_donors->stats();
    }
    storage_diagnostic.workspace_flux_capacity = workspace_flux_capacity;
    storage_diagnostic.final_flux_capacity = final_flux_capacity;
    storage_diagnostic.field_storage_capacity = candidate->layers.counters();
    storage_diagnostic.arena_doubles = candidate->layout.total_doubles();
    storage_diagnostic.execution_graph = candidate->graph.fingerprint();
    const ExecutionStage* const corrector_one_stage = candidate->graph.stage(40U);
    const ExecutionStage* const corrector_two_stage = candidate->graph.stage(50U);
    if (corrector_one_stage == nullptr || corrector_two_stage == nullptr)
      return {StatusCode::invalid_plan, kProductBinding};
    storage_diagnostic.corrector_one_resource_contract =
        corrector_one_stage->resources;
    storage_diagnostic.corrector_two_resource_contract =
        corrector_two_stage->resources;
#endif
    return status;
  });
  if (!status) return status;
  const auto finish_identity = [&](PlanFingerprint model_identity,
                                   PlanFingerprint schema,
                                   PlanFingerprint boundary,
                                   PlanFingerprint equations,
                                   PlanFingerprint piso) noexcept {
    auto value = detail::product_mix(kFnvOffset, model_identity);
    value = detail::product_mix(value, candidate->geometry.fingerprint());
    value = detail::product_mix(value, candidate->cpu_fingerprint);
    value = detail::product_mix(value, boundary);
    value = detail::product_mix(value, equations);
    value = detail::product_mix(value, piso);
    value = detail::product_mix(value, candidate->turbulence.fingerprint());
    value = detail::product_mix(value, schema);
    if (candidate->pdf_start_step) {
      value = detail::product_mix(value, UINT64_C(0x7064667374617274));
      value = detail::product_mix(value, candidate->pdf_start_step);
      if (candidate->development_mask & kPdfMatch)
        value = detail::product_mix(value, UINT64_C(0x7064666d61746369));
      if (candidate->development_mask & kPdfDonor)
        value = detail::product_mix(value, UINT64_C(0x706466646f6e6f72));
      if (candidate->development_mask & kPdfProjection)
        value = detail::product_mix(value, UINT64_C(0x70646670726f6a31));
    }
    if (candidate->development_mask & kLocalFlux)
      value = detail::product_mix(value, UINT64_C(0x6573666c6f636131));
    value = detail::product_mix(value, candidate_lineage);
    value = detail::product_mix(value, immersed ? 1U : 0U);
    if (immersed)
      value = detail::product_mix(
          value, candidate->quadrature->physical_fingerprint());
    return value == 0U ? 1U : value;
  };
  candidate->cold_stopping = model.solver.cold_stopping;
  candidate->reference_outer_iterations = model.solver.reference_outer_iterations;
  candidate->fingerprint =
      finish_identity(model.fingerprint, candidate->schema_fingerprint,
                      candidate->boundary.semantic_fingerprint(),
                      candidate->equations.semantic_fingerprint(), candidate->piso.fingerprint());
  candidate->legacy_mg_fingerprint =
      finish_identity(model.fingerprint, candidate->legacy_mg_schema_fingerprint,
                      candidate->legacy_mg_boundary_fingerprint,
                      candidate->equations.semantic_fingerprint(), candidate->piso.fingerprint());
  candidate->legacy_afc_v3_fingerprint = finish_identity(
      model.fingerprint, candidate->schema_fingerprint, candidate->boundary.semantic_fingerprint(),
      candidate->equations.legacy_afc_v3_semantic_, candidate->piso.legacy_afc_v3_fingerprint_);
  // Boundary semantics bind the full model/time identity a second time.
  // Equation/PISO semantics bind the physical schemes and boundary kinds,
  // which this time-only migration leaves unchanged. Cold Perry changes
  // the h diffusion coordinate too and requires explicit history transfer.
  if (model.time.scheme == TimeScheme::cn_be && !cold_perry) {
    status = product_local_stage(communicator, [&]() -> Status {
      if (model.legacy_time_fingerprint == 0U)
        return {StatusCode::invalid_plan, kProductInput};
      ValidatedModel legacy = model;
      legacy.fingerprint = model.legacy_time_fingerprint;
      legacy.legacy_time_fingerprint = 0U;
      legacy.time.scheme = TimeScheme::variable_bdf2;
      legacy.solver.coupling = CouplingKind::piso;
      legacy.solver.cold_stopping.reset();
      legacy.solver.reference_outer_iterations = 0U;
      PlanFingerprint legacy_boundary{};
      const auto identity_status = detail::boundary_identity_for_registry(
          legacy, candidate->boundary, candidate->schema_fingerprint,
          legacy_boundary);
      if (!identity_status) return identity_status;
      candidate->legacy_time_fingerprint = finish_identity(
          legacy.fingerprint, candidate->schema_fingerprint, legacy_boundary,
          candidate->equations.semantic_fingerprint(), candidate->piso.fingerprint());
      return {};
    });
    if (!status) return status;
  }
  status = collective_semantic(communicator, candidate->fingerprint);
  const bool auxiliary_workspace_valid =
      piso_spec.pressure_algorithm == LinearAlgorithm::fgmres ||
      candidate->auxiliary_krylov_workspace.vector_storage_address() != 0U;
  if (!status || candidate->graph.fingerprint() == 0U ||
      candidate->io.fingerprint() == 0U ||
      candidate->cpu_fingerprint == 0U ||
      candidate->state_address == 0U ||
      candidate->krylov_workspace.vector_storage_address() == 0U ||
      !auxiliary_workspace_valid ||
      candidate->mg_workspace.storage_address() == 0U) {
    if (status) status = {StatusCode::invalid_plan, kProductBinding};
  }
  status = product_collective_status(communicator, status);
  if (!status) return status;
  status = candidate->reaction.prepare_distribution(communicator,
      std::size_t(candidate->patch.cells.x)*candidate->patch.cells.y*candidate->patch.cells.z);
  if(!status)return status;
  candidate->phases[8U] = ProductPlanPhase::validation;
  candidate->phases[9U] = ProductPlanPhase::sealed;
  candidate->summary.unity_lewis_enthalpy = candidate->unity_lewis_enthalpy;
  candidate->summary.midpoint_enthalpy = candidate->midpoint_enthalpy;
  candidate->summary.pressure_algorithm = model.solver.pressure.algorithm;
  candidate->summary.conservative_total_energy = candidate->equations.enthalpy().conservative_total_energy();
  candidate->summary.turbulence = model.turbulence;
  candidate->summary.smagorinsky_coefficient = model.turbulence == TurbulenceKind::smagorinsky
      ? model.smagorinsky_coefficient : 0.0;
  candidate->summary.coupling = schedule;
  candidate->summary.time_scheme = model.time.scheme;
  candidate->summary.convective_cfl_definition = model.time.convective_cfl_definition;
  candidate->summary.reference_outer_iterations = model.solver.reference_outer_iterations;
  candidate->summary.fixed_thermodynamic_pressure = model.thermophysics.fixed_pressure_pa;
  candidate->summary.reaction_mode = model.reaction.mode;
  if(model.reaction.esf) {
    const auto &tcr=model.reaction.esf->tcr;
    candidate->summary.tcr_mode=tcr.mode;
    if (tcr.mode!=TcrMode::off) {
      const auto* entry=comb::tcr_entry(tcr.model);
      if (!entry) return {StatusCode::invalid_plan, 10519U};
      candidate->summary.tcr_model=entry->name;
    }
  }
  candidate->summary.evaporation_model = !model.spray ? "none" :
      model.spray->evaporation == spray::EvaporationModel::thick_exchange
          ? "thick_exchange" : "abramzon_sirignano";
  candidate->summary.breakup_model = !model.spray ? "none" :
      model.spray->breakup == SprayBreakupModel::stochastic_sgs ? "stochastic_sgs" :
      model.spray->breakup == SprayBreakupModel::tab ? "tab" : "none";
  candidate->summary.interval_chemistry = candidate->reaction.interval_enabled();
  candidate->summary.split_pasr = candidate->esf.deterministic();
  candidate->summary.conservative_pdf = use_cn_be && candidate->esf.implicit_transport() &&
      candidate->esf_history_mode != detail::EsfHistoryMode::standard &&
      candidate->esf_history_mode != detail::EsfHistoryMode::untagged;
  candidate->summary.reaction_model = candidate->reaction.reaction_model();
  candidate->summary.reaction_workspace_bytes = candidate->reaction.interval_workspace_bytes();
  candidate->summary.interval_source_relative_tolerance = candidate->reaction.interval_response_tolerance();
  candidate->summary.interval_source_absolute_tolerance = candidate->reaction.interval_response_absolute_tolerance();
  candidate->summary.global_cells = candidate->geometry.global_cells();
  candidate->summary.local_cells = candidate->patch.cells;
  candidate->summary.field_count = candidate->schema.size();
  candidate->summary.arena_doubles = candidate->layout.total_doubles();
  candidate->summary.graph_stage_count = candidate->graph.stages().size;
  candidate->summary.graph_node_count = candidate->graph.nodes().size;
  candidate->summary.maximum_workspace_bytes =
      candidate->graph.resources().max_live_workspace_bytes;
  candidate->summary.service_staging_bytes =
      candidate->io.maximum_staging_bytes();
  candidate->summary.pressure_correctors =
      candidate->piso.pressure_correctors();
  candidate->summary.pressure_absolute_tolerance =
      model.solver.pressure.absolute_tolerance;
  candidate->summary.pressure_relative_tolerance =
      model.solver.pressure.relative_tolerance;
  candidate->summary.pressure_maximum_iterations =
      model.solver.pressure.maximum_iterations;
  candidate->summary.pressure_true_residual_interval =
      model.solver.pressure.true_residual_interval;
  candidate->summary.pressure_krylov_restart =
      model.solver.pressure.krylov_restart;
  candidate->summary.terminal_eos_tolerance = model.solver.terminal.eos;
  candidate->summary.terminal_continuity_tolerance =
      model.solver.terminal.continuity;
  candidate->summary.terminal_closed_mass_tolerance =
      model.solver.terminal.closed_mass;
  candidate->summary.terminal_gauge_tolerance = model.solver.terminal.gauge;
  candidate->summary.immersed = immersed;
  candidate->summary.ibm_boundary_reconstruction =
      candidate->ibm_boundary_reconstruction;
  candidate->summary.ibm_surface_reconstruction =
      candidate->ibm_surface_reconstruction;
  candidate->summary.exact_numeric_certified = false;
  candidate->summary.preconditioner_setup_certified = false;
  candidate->summary.sealed = true;
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
  storage_diagnostic.plan = candidate->fingerprint;
  storage_diagnostic.valid = true;
  publish_candidate_storage_diagnostic(storage_diagnostic);
#endif
  out.release();
  out.implementation_ = candidate.release();
  return {};
} catch (const std::bad_alloc&) {
  return {StatusCode::allocation_failure, kProductAllocation};
} catch (...) {
  return {StatusCode::invalid_plan, kProductInput};
}

}  // namespace hundun
