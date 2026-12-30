// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>
#if defined(HUNDUN_ENABLE_TEST_ACCESS)
#include <atomic>
#endif

#include "data_product_detail.hpp"
#include "bc_patch_inlets_detail.hpp"
#include "app.hpp"
#include "initialization.hpp"

namespace hundun {

namespace plan_detail {

inline constexpr std::uint32_t kProductInput = 10201U;
inline constexpr std::uint32_t kProductRegistration = 10202U;
inline constexpr std::uint32_t kProductAnalysis = 10203U;
inline constexpr std::uint32_t kProductAllocation = 10204U;
inline constexpr std::uint32_t kProductInstantiation = 10205U;
inline constexpr std::uint32_t kProductCapacity = 10206U;
inline constexpr std::uint32_t kProductCommunication = 10207U;
inline constexpr std::uint32_t kProductBinding = 10208U;
inline constexpr std::uint32_t kProductCollective = 10209U;
inline constexpr std::uint32_t kProductPressureEnergy = 10210U;
inline constexpr std::uint32_t kProductConvectiveCfl = 10211U;
inline constexpr std::uint32_t kProductHistoryIncompatible = 10213U;
inline constexpr std::uint64_t kFnvOffset = UINT64_C(1469598103934665603);
inline constexpr StageId kIbmGradientDonorStage = 131U;
inline constexpr StageId kIbmPressureCorrectionDonorStage = 150U;
inline constexpr StageId kIbmCandidatePressureCorrectionDonorStage = 151U;
inline constexpr StageId kIbmCandidateVelocityDonorStage = 153U;
inline constexpr StageId kIbmCandidateEnergyRateDonorStage = 154U;
inline constexpr StageId kCoupledStateC1Stage = 147U;
inline constexpr StageId kCoupledStateC2Stage = 157U;
inline constexpr StageId kCoupledStateTerminalStage = 167U;
inline constexpr StageId kCandidateCorrectionC1Stage = 148U;
inline constexpr StageId kCandidateStateC1Stage = 149U;
inline constexpr StageId kCandidateCorrectionC2Stage = 158U;
inline constexpr StageId kCandidateStateC2Stage = 159U;
inline constexpr StageId kCandidateFinalizerStateC1Stage = 152U;
inline constexpr StageId kCandidateFinalizerStateC2Stage = 162U;
inline constexpr StageId kFreshProjectionOperatorStage = 171U;
inline constexpr StageId kFreshProjectionCorrectionStage = 172U;
inline constexpr StageId kFreshVelocityAcceptedHaloStage = 173U;
inline constexpr StageId kFreshVelocityPreviousHaloStage = 174U;
inline constexpr StageId kFreshVelocityTrialHaloStage = 175U;
inline constexpr std::uint32_t kAuxiliaryFgmresMaximumRestart = 12U;

std::uint64_t product_double_bits(double value) noexcept;

Status convective_cfl_acceptance_status(TimeControlKind control,
                                        double outward_max,
                                        double limit) noexcept;

Status refresh_effective_thermal_transport(
    const TransportPlan& transport, ConstFieldView molecular_viscosity,
    ConstFieldView effective_viscosity, ConstFieldView heat_capacity,
    FieldView conductivity, FieldView enthalpy_diffusivity,
    ConstFieldView molecular_conductivity = {}, double turbulent_prandtl = 0.) noexcept;

Status exchange_effective_thermal_ghosts(
    HaloEngine& halo, StageId stage, const BoundaryPlan& boundary,
    FieldView& conductivity, FieldView& enthalpy_diffusivity,
    FieldView& molecular_viscosity, FieldView& effective_viscosity,
    FieldView& velocity_gradient,
    Status prerequisite, bool physical_zero_gradient) noexcept;

bool product_candidate_boundary_supported(
    const BoundaryPlan& boundary) noexcept;

Status reduce_ibm_reconstruction_audit(
    MPI_Comm communicator, const IbmReconstructionAudit& local,
    IbmReconstructionAudit& global) noexcept;

std::uint64_t diagnostic_global_cell(Int3 cell, Int3 global) noexcept;

Status publish_numerical_failure_context(
    MPI_Comm communicator, const NumericalFailureContext& local,
    NumericalFailureContext& published) noexcept;

struct ProductFields {
  FieldId rho{}, velocity{}, pressure{}, enthalpy{}, temperature{};
  FieldId molecular_viscosity{}, effective_viscosity{}, compressibility{};
  FieldId enthalpy_compressibility{};
  FieldId velocity_gradient{}, thermal_conductivity{}, heat_capacity{};
  FieldId enthalpy_diffusivity{};
  std::optional<FieldId> molecular_conductivity;
  FieldId momentum_diagonal{}, momentum_rhs{}, momentum_residual{};
  FieldId pressure_diagonal{}, pressure_rhs{}, pressure_correction{};
  FieldId r_au{}, h_by_a{}, pressure_gradient{};
  FieldId predictor_density{}, predictor_accepted_advection{};
  FieldId predictor_previous_advection{}, predictor_low_bundle{}, eos_density{};
  FieldId enthalpy_nonadvective_rate{}, scalar_diffusivity{};
  FieldId pressure_energy_c_h{}, pressure_energy_c_h_row_scale{};
  FieldId pressure_energy_e_p{}, pressure_energy_e_h{};
  FieldId pressure_energy_continuity_residual{};
  FieldId pressure_energy_energy_residual{};
  FieldId enthalpy_correction{};
  FieldId pressure_energy_delta_temperature{};
  FieldId pressure_energy_candidate_pressure{};
  FieldId pressure_energy_candidate_pressure_correction{};
  FieldId pressure_energy_candidate_enthalpy{};
  FieldId pressure_energy_candidate_density{};
  FieldId pressure_energy_candidate_temperature{};
  FieldId pressure_energy_candidate_velocity{};
  FieldId pressure_energy_candidate_molecular_viscosity{};
  FieldId pressure_energy_candidate_effective_viscosity{};
  FieldId pressure_energy_candidate_velocity_gradient{};
  FieldId pressure_energy_candidate_compressibility{};
  FieldId pressure_energy_candidate_enthalpy_compressibility{};
  FieldId pressure_energy_candidate_thermal_conductivity{};
  FieldId pressure_energy_candidate_heat_capacity{};
  FieldId pressure_energy_candidate_enthalpy_diffusivity{};
  FieldId schur_continuity_response{}, schur_eliminated_enthalpy{};
  FieldId schur_energy_response{};
  FieldId krylov_vectors{}, krylov_scalars{}, mg_arena{};
  struct ScalarBinding {
    FieldId field{};
    TransportedScalarRole role{};
    std::size_t role_index{};
    std::size_t catalog_slot{};
  };
  std::vector<FieldId> esf_fields;
  FieldId esf_mean{}, esf_old{}, esf_iter{}, esf_auxiliary{};
  // One owned contribution pair per independent species, followed by h.
  // Random fields reuse these pairs sequentially with fresh revisions.
  std::vector<FieldId> esf_transport_sources, esf_transport_sinks;
  std::vector<FieldId> post_esf_fields, post_scalars, post_scalar_rates;
  FieldId post_density{}, post_enthalpy{}, post_enthalpy_rate{},
      post_transport{}, post_diffusivity{};
  std::uint8_t esf_components{};
  FieldId esf_transport{}, coupled_mass_source{}, coupled_enthalpy_source{},
      coupled_momentum_source{};
  std::vector<FieldId> coupled_species_sources, coupled_total_species_sources;
  std::vector<FieldId> species_conserved, reaction_sources;
  std::vector<FieldId> scalars;
  std::vector<ScalarBinding> scalar_bindings;
  std::vector<FieldId> pressure_energy_candidate_species;
  std::vector<FieldId> scalar_nonadvective_rates;
  std::vector<TransportedScalarRole> scalar_roles;
};

void append_scalar_halo_views(const ProductFields& fields,
                              const std::vector<FieldView>& species,
                              const std::vector<FieldView>& passive,
                              std::vector<FieldView>& halo,
                              std::size_t& count) noexcept;

void restore_scalar_halo_views(const ProductFields& fields,
                               const std::vector<FieldView>& halo,
                               std::size_t base,
                               std::vector<FieldView>& species,
                               std::vector<FieldView>& passive) noexcept;

Status register_fields(FieldRegistry& registry, ProductFields& fields,
                       const ValidatedModel& model, std::uint8_t ghosts,
                       const LinearWorkspaceRequirements& krylov,
                       const LinearWorkspaceRequirements& auxiliary_krylov,
                       const MgWorkspaceRequirements& mg);

bool state_field(FieldId field, const ProductFields& fields) noexcept;

Status compile_graph(const ProductFields &fields, std::uint8_t ghosts,
                     const SchemeSpec &schemes, Int3 local_shape,
                     std::size_t local_cells,
                     RemoteDonorExchangeStats pressure_donors,
                     RemoteDonorExchangeStats candidate_pressure_donors,
                     RemoteDonorExchangeStats candidate_velocity_donors,
                     RemoteDonorExchangeStats candidate_rate_donors,
                     RemoteDonorExchangeStats gradient_donors,
                     RemoteDonorExchangeStats momentum_donors,
                     RemoteDonorExchangeStats rate_donors,
                     RemoteDonorExchangeStats force_donors,
                     RemoteDonorExchangeStats spray_donors,
                     RemoteDonorExchangeStats esf_donors,
                     ExecutionPlanGraph &graph);

Status product_collective_status(MPI_Comm communicator, Status local) noexcept;
// The early development kernels interpret "0" as present, whereas later
// kernels test for exactly "1". Reject ambiguous values at the public plan
// boundary, before any rank can choose a different communication schedule.
inline constexpr std::array<const char*, 16> development_keys{{
    "HF_P1_TEST", "HF_P1_SPARSE", "HF_P2_COMPONENTS", "HF_P2_CARRIER",
    "HF_P3_LINEAR", "HF_P3_PDF", "HF_P3_REMAP", "HF_P4_LINES",
    "HF_P4_FACE", "HF_P4_STENCIL", "HF_P5_EXCHANGE", "HF_P5_FLOW",
    "HF_P5_THERMO", "HF_P6_MOMENTUM", "HF_P6_NORM", "HF_P6_FLUX"}};
inline constexpr PlanFingerprint kPdfMatch = UINT64_C(1) << (development_keys.size() + 1);
inline constexpr PlanFingerprint kPdfDonor = UINT64_C(1) << (development_keys.size() + 2);
inline constexpr PlanFingerprint kPdfProjection = UINT64_C(1) << (development_keys.size() + 3);
inline constexpr PlanFingerprint kLocalFlux = UINT64_C(1) << (development_keys.size() + 4);

PlanFingerprint development_options() noexcept;

Status collective_semantic(MPI_Comm communicator,
  PlanFingerprint fingerprint) noexcept;

const FieldDescriptor* find_descriptor(const FieldSchema& schema,
                                       FieldId field) noexcept;

Status reserve_stage_halo(MPI_Comm communicator, const MeshPatch& patch,
                          HaloTopology topology,
                          const FieldSchema& schema,
                          const ExecutionPlanGraph& graph, StageId stage_id,
                          HaloEngine& out) noexcept;

Status make_pressure_face_views(std::vector<double>& storage, Int3 cells,
                                FaceFieldView& x, FaceFieldView& y,
                                FaceFieldView& z) noexcept;

Status make_pressure_energy_compiled_cell_views(
    std::vector<double>& storage, Int3 cells, FieldId semantic_field,
    RevisionToken revision, FieldView& local_diagonal,
    FieldView& response_stage) noexcept;

Status make_pressure_mg_activity(
    const EBTopology& topology, Int3 cells,
    std::vector<std::uint8_t>& cell_activity,
    std::vector<std::uint8_t>& x_activity,
    std::vector<std::uint8_t>& y_activity,
    std::vector<std::uint8_t>& z_activity,
    PlanFingerprint& local_fingerprint,
    PlanFingerprint& collective_fingerprint);

void fill_field(FieldView view, Span<const double> components) noexcept;

void fill_field(FieldView view, double value) noexcept;

Int3 boundary_owner_cell(CartesianFace face, Int3 cells,
                         std::int32_t inner,
                         std::int32_t outer) noexcept;

Int3 boundary_first_ghost_cell(CartesianFace face, Int3 cells,
                               std::int32_t inner,
                               std::int32_t outer) noexcept;

Status local_pressure_outlet_closure(
    const BoundaryPlan& boundary,
    const std::array<BoundaryFaceSpec, 6U>& boundary_specs,
    ConstFieldView pressure_perturbation, double pressure_reference,
    double& maximum, std::uint64_t& samples) noexcept;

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
    bool resolve_vectors, Status prerequisite = {}, ConstFieldView pressure = {}) noexcept;

// The callback may only perform local work, never a collective-capable call.
template <class LocalWork>
Status product_local_stage(MPI_Comm communicator, LocalWork&& work) noexcept {
  Status local;
  try {
    local = work();
  } catch (const std::bad_alloc&) {
    local = {StatusCode::allocation_failure, kProductAllocation};
  } catch (...) {
    local = {StatusCode::invalid_plan, kProductInput};
  }
  return product_collective_status(communicator, local);
}

#if defined(HUNDUN_ENABLE_TEST_ACCESS)
extern std::atomic<bool> g_candidate_globalization_armed;
extern std::atomic<bool> g_candidate_globalization_published;
extern detail::PressureEnergyCandidateGlobalizationDiagnostic
    g_candidate_globalization_diagnostic;
extern std::atomic<bool> g_candidate_storage_published;
extern detail::PressureEnergyCandidateStorageDiagnostic g_candidate_storage_diagnostic;
extern std::atomic<bool> g_product_piso_bind_failure_armed;
extern std::atomic<int> g_product_piso_bind_failure_rank;
extern std::atomic<bool> g_candidate_poison_armed;
extern std::atomic<int> g_candidate_poison_rank;
extern std::atomic<std::uint8_t> g_candidate_poison_kind;
extern std::atomic<std::uint8_t> g_candidate_poison_corrector;
extern std::atomic<bool> g_final_flux_history_published;
extern detail::ProductFinalFluxHistoryDiagnostic g_final_flux_history_diagnostic;
extern std::atomic<bool> g_pressure_correction_warm_start_published;
extern std::atomic<bool> g_pressure_correction_warm_start_suppressed;
extern detail::PressureCorrectionWarmStartDiagnostic
    g_pressure_correction_warm_start_diagnostic;
extern std::atomic<bool> g_fresh_initialization_published;
extern std::atomic<bool> g_fresh_initialization_poison_armed;
extern std::atomic<int> g_fresh_initialization_poison_rank;
extern std::atomic<std::uint8_t> g_fresh_initialization_poison_kind;
extern std::atomic<RevisionToken> g_fresh_initialization_generation;
extern detail::FreshInitializationDiagnostic g_fresh_initialization_diagnostic;
extern std::atomic<bool> g_cold_velocity_dependents_published;
extern detail::ColdVelocityDependentsDiagnostic
    g_cold_velocity_dependents_diagnostic;
extern std::atomic<bool> g_restart_restore_allocation_failure_armed;
extern std::atomic<int> g_restart_restore_allocation_failure_rank;
extern std::atomic<std::uint8_t> g_restart_restore_allocation_failure_point;
extern std::atomic<int> g_restart_restore_allocation_lowest_failing_rank;
bool consume_candidate_globalization_arm() noexcept;
void publish_candidate_globalization_diagnostic(
    const detail::PressureEnergyCandidateGlobalizationDiagnostic&
        diagnostic) noexcept;
void publish_candidate_storage_diagnostic(
    const detail::PressureEnergyCandidateStorageDiagnostic& diagnostic) noexcept;
void publish_fresh_initialization_diagnostic(
    const detail::FreshInitializationDiagnostic& diagnostic) noexcept;
bool consume_restart_restore_allocation_failure(
    detail::RestartRestoreAllocationPoint point, int rank) noexcept;
bool consume_product_piso_bind_failure(int rank) noexcept;
bool candidate_field_range(const FieldView& view,
                           const ArenaFieldLayout& layout,
                           std::uintptr_t& begin,
                           std::uintptr_t& end) noexcept;
Status capture_candidate_field_storage(
    StateLayers& layers, const ArenaLayout& layout, FieldId candidate_field,
    FieldId live_field, bool live_is_trial,
    detail::PressureEnergyCandidateFieldStorageDiagnostic& out) noexcept;
bool candidate_ranges_disjoint(
    const detail::PressureEnergyCandidateFieldStorageDiagnostic& left,
    const detail::PressureEnergyCandidateFieldStorageDiagnostic& right) noexcept;
#endif

}  // namespace plan_detail

}  // namespace hundun
