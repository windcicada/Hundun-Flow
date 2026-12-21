// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "flow.hpp"
#include "ibm.hpp"
#include "data_view_interval_detail.hpp"
#include <cstdint>
#include <cstddef>

namespace hundun::piso_detail {

inline constexpr std::uint32_t kPisoCollective = 1502U;

inline constexpr std::uint32_t kPisoCoupler = 1503U;

inline constexpr std::uint32_t kPisoNumerical = 1504U;

inline constexpr std::uint32_t kPisoSolve = 1505U;

inline constexpr std::uint32_t kPisoPressureBoundary = 1506U;

inline constexpr double kPressureCorrectionSafetyFraction = 0.9;

inline constexpr std::uint64_t kFnvOffset = UINT64_C(1469598103934665603);

inline constexpr std::uint64_t kFnvPrime = UINT64_C(1099511628211);

std::uint64_t hash_mix(std::uint64_t hash, std::uint64_t value) noexcept;

std::uint64_t double_bits(double value) noexcept;

bool finite_positive(double value) noexcept;

bool same_bdf_coefficients(BdfCoefficients left,
                           BdfCoefficients right) noexcept;

bool patch_rank(MeshPatch patch, int& rank, int& count) noexcept;

std::int32_t axis_value(Int3 value, CartesianAxis axis) noexcept;

bool valid_control(LinearAlgorithm algorithm, MgCorrectionScaling scaling,
                   LinearSolveControl control) noexcept;

Status collective_status(MPI_Comm communicator, Status local, int rank,
                         int size, int& lowest) noexcept;

bool same_cells(Int3 left, Int3 right) noexcept;

std::uint64_t mix_view(std::uint64_t hash, ConstFieldView view) noexcept;

std::uint64_t mix_face(std::uint64_t hash,
                       ConstFaceFieldView view) noexcept;

bool same_field_identity(ConstFieldView left, ConstFieldView right) noexcept;

bool same_intermediate_certificate(
    const PisoIntermediateCertificate& left,
    const PisoIntermediateCertificate& right) noexcept;

PlanFingerprint scalar_reach_one_numeric_fingerprint(
    ConstFieldView field, Int3 cells) noexcept;

struct ThermophysicalBoundaryTokens {
  PlanFingerprint semantics{};
  PlanFingerprint collective_lineage{};
  RevisionToken target{};
  PlanFingerprint rank_local_lineage{};
  PlanFingerprint rank_local_binding{};

  bool valid() const noexcept {
    return semantics != 0U && collective_lineage != 0U && target != 0U &&
           rank_local_lineage != 0U && rank_local_binding != 0U;
  }
};

bool entirely_periodic(const BoundaryPlan& boundary) noexcept;

CartesianFace cartesian_face(CartesianAxis axis, bool high) noexcept;

std::uint64_t mix_complete_view_identity(std::uint64_t hash,
                                         ConstFieldView view) noexcept;

std::uint64_t mix_stable_view_lineage(std::uint64_t hash,
                                      ConstFieldView view) noexcept;

bool thermophysical_boundary_tokens(
    const BoundaryPlan& boundary, BoundaryThermophysicalGhostContext context,
    const BoundaryThermophysicalGhostUse& use, ConstFieldView density,
    PlanFingerprint expected_thermodynamics,
    PlanFingerprint expected_transport,
    bool physical_inlet_material,
    ThermophysicalBoundaryTokens& tokens) noexcept;

std::uint64_t mix_candidate_field_values(std::uint64_t hash,
                                         ConstFieldView field, Int3 cells,
                                         std::uint8_t components,
                                         std::int32_t ghost_reach) noexcept;

std::uint64_t mix_candidate_flux_values(std::uint64_t hash,
                                        ConstFaceFluxView flux) noexcept;

PlanFingerprint pressure_energy_refinement_state_numeric(
    PisoCoupledStateView state, Int3 cells) noexcept;

PlanFingerprint pressure_energy_refinement_flux_numeric(
    ConstFaceFluxView flux) noexcept;

std::uint64_t mix_candidate_flux_binding(std::uint64_t hash,
                                         ConstFaceFluxView flux) noexcept;

std::uint64_t candidate_composition_numeric_local_provenance(
    Span<const ConstFieldView> independent_species, Int3 cells) noexcept;

PlanFingerprint semantic_composition_rank_local_binding(
    Span<const ConstFieldView> independent_species) noexcept;

std::uint64_t exact_composition_identity_local(
    PlanFingerprint thermodynamics,
    Span<const ConstFieldView> independent_species, Int3 cells) noexcept;

bool same_candidate_face_identity(ConstFaceFieldView left,
                                  ConstFaceFieldView right) noexcept;

bool same_candidate_flux_identity(ConstFaceFluxView left,
                                  ConstFaceFluxView right) noexcept;

bool valid_pressure_energy_refinement_state_views(
    PisoCoupledStateView state, Int3 cells) noexcept;

bool refinement_state_flux_alias_free(PisoCoupledStateView state,
                                      ConstFaceFluxView flux) noexcept;

std::uint64_t fixed_exact_candidate_state_local_provenance(
    ConstFieldView pressure, ConstFieldView enthalpy, ConstFieldView density,
    ConstFieldView temperature, ConstFieldView velocity, Int3 cells,
    const PisoExactThermodynamicCandidateView& thermodynamic) noexcept;

std::uint64_t fixed_exact_base_state_local_provenance(
    ConstFieldView pressure, ConstFieldView enthalpy, ConstFieldView density,
    ConstFieldView temperature, ConstFieldView velocity, Int3 cells,
    double absolute_pressure_reference) noexcept;

bool same_piso_field_revision_identity(
    const PisoFieldRevisionIdentity& identity,
    ConstFieldView field) noexcept;

bool empty_field_view(ConstFieldView field) noexcept;

bool same_pressure_reference_certificate(
    const PressureReferenceCertificate& left,
    const PressureReferenceCertificate& right) noexcept;

bool empty_closed_gauge_certificate(
    const ClosedGaugeCorrectionCertificate& certificate) noexcept;

std::uint64_t mix_piso_field_revision_identity(
    std::uint64_t hash,
    const PisoFieldRevisionIdentity& identity) noexcept;

PlanFingerprint exact_eos_closure_fingerprint(
    const PisoExactEosClosureIdentity& identity) noexcept;

bool same_pressure_certificate(const PressureCorrectionCertificate& left,
                               const PressureCorrectionCertificate& right) noexcept;

bool same_state_correction_certificate(
    const PisoStateCorrectionCertificate& left,
    const PisoStateCorrectionCertificate& right) noexcept;

double face_pressure_coefficient(
    const CartesianKernelPlan& kernels, ConstFieldView density,
    ConstFieldView r_au, const CartesianGeometryPlan& geometry,
    const MeshPatch& patch,
    const PressureCorrectionBoundaryPlan& pressure_boundary,
    CartesianAxis axis, Int3 face) noexcept;

}  // namespace hundun::piso_detail
