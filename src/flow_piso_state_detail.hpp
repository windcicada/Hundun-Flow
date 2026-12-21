// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "flow.hpp"
#include "ibm.hpp"
#include <cstdint>
#include <limits>
#include <memory>

namespace hundun {

struct PressureVelocityCoupler::Impl {
  struct SealedPressureCorrectionAuthority {
    bool valid{};
    PressureCorrectionCertificate pressure{};
    LinearOperatorCertificate exact_operator{};
    ConstFieldView correction{};
    double alpha{};
  };

  struct PredecessorPressureApplication {
    bool valid{};
    double alpha{1.0};
    double maximum_depletion{};
  };

  struct CorrectedPendingAuthority {
    PisoStateCorrectionCertificate correction{};
    const PendingFaceFluxView* view{};
    FinalFaceFluxWriter* writer{};
    FaceFluxStorage* storage{};
    RevisionToken revision{};
    std::uint64_t writer_identity{};
    std::uint64_t attempt_identity{};
    PisoFieldRevisionIdentity pressure_compressibility{};
    Span<const std::uint8_t> active_cells{};
    PlanFingerprint activity_local_fingerprint{};
    PlanFingerprint activity_collective_fingerprint{};
  };

  const CartesianKernelPlan* kernels{};
  const CartesianGeometryPlan* geometry{};
  const BoundaryPlan* boundary{};
  const ThermodynamicsPlan* thermodynamics_plan{};
  const PressureReferencePlan* pressure_reference{};
  MPI_Comm communicator{MPI_COMM_NULL};
  int rank{-1};
  int size{};
  PressureCorrectionBoundaryPlan pressure_boundary{};
  HaloEngine* halo{};
  HaloEngine* correction_halo{};
  MeshPatch patch{};
  StageId halo_stage{};
  StageId correction_halo_stage{};
  FieldId density_field{};
  FieldId correction_field{};
  PisoCouplerWorkspace workspace{};
  Int3 cells{};
  PlanFingerprint plan{};
  PlanFingerprint momentum_plan{};
  PlanFingerprint predictor_plan{};
  PlanFingerprint pressure_reference_plan{};
  PlanFingerprint thermodynamics{};
  PlanFingerprint transport{};
  PressureReferenceKind pressure_reference_kind{
      PressureReferenceKind::boundary_absolute};
  PressureGauge pressure_gauge{PressureGauge::absolute_boundary_dirichlet};
  PlanFingerprint equations{};
  PlanFingerprint fingerprint{};
  CouplingKind coupling{CouplingKind::piso};
  LinearAlgorithm pressure_algorithm{LinearAlgorithm::fgmres};
  MgCorrectionScaling mg_correction_scaling{
      MgCorrectionScaling::residual_minimizing};
  double eos_tolerance{};
  double continuity_tolerance{};
  PlanFingerprint mass_source_identity{};
  ConservativeMassSourceView current_mass_source{};
  double energy_tolerance{};
  double closed_mass_tolerance{};
  double gauge_tolerance{};
  PisoIntermediateCertificate corrector_one{};
  PisoStateCorrectionCertificate corrected_c1{};
  PisoStateCorrectionCertificate current_corrected_c1{};
  PisoIntermediateCertificate refinement_root_c1{};
  PisoStateCorrectionCertificate refinement_predecessor{};
  PisoPressureEnergyRefinementStateCertificate refinement_authority{};
  PisoIntermediateCertificate current{};
  PisoIntermediateCertificate terminal_lineage_source{};
  ConstFieldView current_trial_velocity{};
  ConstFieldView current_pressure_perturbation{};
  PlanFingerprint current_pressure_perturbation_numeric_fingerprint{};
  PressureCorrectionCertificate current_pressure_work{};
  BoundaryThermophysicalGhostContext current_thermophysical_context{};
  PressureReferenceCertificate current_pressure_reference{};
  double current_absolute_pressure_reference{};
  PisoTerminalCertificate terminal{};
  const IbmEquationInterfacePlan* immersed_interface{};
  PressureContinuityActivityView continuity_activity{};
  RemoteDonorExchangePlan* pressure_correction_donors{};
  StageId pressure_correction_donor_stage{};
  RemoteDonorExchangePlan* candidate_pressure_correction_donors{};
  StageId candidate_pressure_correction_donor_stage{};
  FieldId candidate_pressure_correction_field{};
  std::uint8_t candidate_pressure_correction_donor_reach{};
  PlanFingerprint candidate_pressure_correction_donor_fingerprint{};
  PressureCorrectionInput pressure_input{};
  // Candidate boundary closure is also used at corrector 1; pressure_input
  // below is deliberately reserved for the terminal corrector-2 audit.
  PressureCorrectionInput candidate_mass_input{};
  PressureCorrectionCertificate pressure_correction{};
  SealedPressureCorrectionAuthority sealed{};
  PredecessorPressureApplication predecessor_c1{};
  CorrectedPendingAuthority corrected_pending{};
  std::unique_ptr<double[]> fixed_candidate_density_storage{};
  std::unique_ptr<double[]> fixed_candidate_face_aux_storage{};
  mutable std::unique_ptr<std::uint64_t[]>
      fixed_candidate_collective_hashes{};
  mutable std::unique_ptr<double[]> fixed_candidate_composition_values{};
  std::unique_ptr<FieldId[]> independent_species_semantic_fields{};
  std::size_t independent_species_count{};
  bool has_pressure_outlet_boundary{};
  FieldView fixed_candidate_density{};
  FaceFluxView fixed_candidate_face_aux{};
  // C1 leaves its BDF face-history offset in face_aux. A fresh SIMPLE C2
  // consumes it once before this storage becomes a candidate flux offset.
  // Pressure-only refinements never consume the storage as time history.
  BdfCoefficients c1_temporal_bdf{};
  RevisionToken c1_temporal_time{};
  BdfCoefficients fixed_candidate_bdf{};
  RevisionToken fixed_candidate_baseline{};
  PlanFingerprint fixed_candidate_numeric{};
  bool fixed_candidate_cartesian{};
  mutable PlanFingerprint current_fixed_exact_lineage{};
  mutable PlanFingerprint current_fixed_exact_scratch{};

  // The finalizer prescribes p/T/Y/U on an active backflow branch. Its mass
  // flux is fixed, not a pressure-Dirichlet flux response. Keep the linear
  // target and candidate baseline on that same physical branch.
  Status close_fixed_backflow_predictor(ConstFieldView velocity) noexcept;

  static constexpr std::size_t kCandidateProvenanceBatchCapacity = 4U;
  static constexpr std::uint8_t kCandidateProvenanceNoDependency =
      std::numeric_limits<std::uint8_t>::max();

  struct CandidateProvenanceBatchEntry {
    std::uint64_t local{};
    std::uint64_t domain{};
    std::uint8_t dependency{kCandidateProvenanceNoDependency};
    std::uint64_t suffix{};
  };

  Status collective_candidate_provenance_batch(
      const CandidateProvenanceBatchEntry* entries, std::size_t entry_count,
      PlanFingerprint* provenances) const noexcept;

  Status collective_candidate_provenance(
      std::uint64_t local, std::uint64_t domain,
      PlanFingerprint& provenance) const noexcept;

  PlanFingerprint fixed_candidate_numeric_fingerprint() const noexcept;
};

}  // namespace hundun
