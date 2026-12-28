// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "boundary.hpp"

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace hundun {
namespace portable { class GasQueryProvider; }
namespace detail {
struct GasCaloric;
template<class Plan> struct CaloricCurve;
}

inline constexpr double kUniversalGasConstant = 8314.46261815324;
inline constexpr double kNasaAirUniversalGasConstant = 8314.3;
inline constexpr double kNasaAirMolecularWeight = 28.850334;

enum class ThermodynamicsKernel : std::uint8_t { nasa7, constant_cp };

struct ThermalRevisionTuple {
  RevisionToken enthalpy{};
  RevisionToken composition{};
  StorageIdentity enthalpy_storage{};
  StorageIdentity composition_storage{};
  RevisionDomainIdentity enthalpy_revision_domain{};
  RevisionDomainIdentity composition_revision_domain{};
  PlanFingerprint patch_identity{};
};

class ThermalState {
 public:
  ThermalState() noexcept = default;

  double temperature() const noexcept { return temperature_; }
  double cp() const noexcept { return cp_; }
  double gas_constant() const noexcept { return gas_constant_; }
  double gamma() const noexcept { return gamma_; }
  double drho_dp_hY() const noexcept { return drho_dp_hY_; }
  double dpressure_compressibility_dh_hY() const noexcept {
    return dpressure_compressibility_dh_hY_;
  }
  double sound_speed() const noexcept { return sound_speed_; }
  ThermalRevisionTuple revisions() const noexcept { return revisions_; }

 private:
  friend class ThermodynamicsPlan;
  friend class ClosedMassPlan;
  double temperature_{};
  double cp_{};
  double gas_constant_{};
  double gamma_{};
  double drho_dp_hY_{};
  double dpressure_compressibility_dh_hY_{};
  double sound_speed_{};
  PlanFingerprint thermodynamics_{};
  ThermalRevisionTuple revisions_{};
  bool certified_{};
};

struct PressureThermoState {
  double rho{};
  double drho_dp_hY{};
  double drho_dh_pY{};
};

struct ThermoState {
  double rho{};
  double temperature{};
  double cp{};
  double gas_constant{};
  double gamma{};
  double drho_dp_hY{};
  double drho_dh_pY{};
  double sound_speed{};
  double mach{};
};

enum class ThermoInversionOutcome : std::uint8_t {
  not_attempted,
  invalid_input,
  enthalpy_out_of_range,
  iteration_limit,
  representable_temperature_limit,
  converged
};

// Optional, allocation-free evidence of the thermal inversion only. A later
// pressure/velocity check may still reject the complete state. Unlike state
// outputs this record is deliberately published on failure as well as success.
struct ThermoInversionDiagnostic {
  ThermoInversionOutcome outcome{ThermoInversionOutcome::not_attempted};
  std::uint32_t iterations{};
  bool accepted{};
  double input_enthalpy{};
  double minimum_enthalpy{};
  double maximum_enthalpy{};
  double lower_temperature{};
  double upper_temperature{};
  double residual{};
  double roundoff_bound{};
};

class ThermodynamicsPlan {
 public:
  ThermodynamicsPlan() noexcept = default;
  ThermodynamicsPlan(ThermodynamicsPlan&&) noexcept = default;
  ThermodynamicsPlan& operator=(ThermodynamicsPlan&&) noexcept = default;
  double fixed_pressure_pa() const noexcept { return fixed_pressure_pa_; }
  double eos_pressure(double pressure_absolute) const noexcept {
    return fixed_pressure_pa_ > 0 ? fixed_pressure_pa_ : pressure_absolute;
  }

  static Status compile(const ThermophysicalSpec& spec,
                        Span<const TransportedScalarSpec> scalar_catalog,
                        ThermodynamicsPlan& out) noexcept;

  Status evaluate(double p_abs, double h,
                  Span<const double> independent_mass_fractions,
                  Real3 velocity, ThermoState& out,
                  double temperature_hint =
                      std::numeric_limits<double>::quiet_NaN(),
                  ThermoInversionDiagnostic* diagnostic = nullptr) const noexcept;
  Status evaluate_thermal(
      double h, Span<const double> independent_mass_fractions,
      ThermalRevisionTuple revisions, ThermalState& out,
      double temperature_hint =
          std::numeric_limits<double>::quiet_NaN(),
      ThermoInversionDiagnostic* diagnostic = nullptr) const noexcept;
  Status complete_state(double p_abs, const ThermalState& thermal,
                        ThermalRevisionTuple revisions, Real3 velocity,
                        ThermoState& out) const noexcept;
  Status evaluate_pressure(double p_abs, const ThermalState& thermal,
                           ThermalRevisionTuple revisions,
                           PressureThermoState& out) const noexcept;
  Status evaluate_from_reference_pressure(
      double p_ref, double pi, double h,
      Span<const double> independent_mass_fractions, Real3 velocity,
      ThermoState& out,
      double temperature_hint =
          std::numeric_limits<double>::quiet_NaN(),
      ThermoInversionDiagnostic* diagnostic = nullptr) const noexcept;
  // Complete one ideal-gas thermophysical state from the predictor's density
  // authority.  Thermal inversion is performed once at fixed h/Y; p_abs is
  // then rebased from rho/(drho/dp)|h,Y.
  Status evaluate_from_density(
      double density, double h,
      Span<const double> independent_mass_fractions, Real3 velocity,
      double& pressure_absolute, ThermoState& out,
      double temperature_hint =
          std::numeric_limits<double>::quiet_NaN(),
      ThermoInversionDiagnostic* diagnostic = nullptr) const noexcept;
  Status mixture_enthalpy(double temperature,
                          Span<const double> independent_mass_fractions,
                          double& enthalpy, double& cp,
                          double& gas_constant) const noexcept;

  // Reference-independent thermal coordinate for common mixture face limiting.
  // Integrates each species cp with its low-temperature NASA offset removed;
  // physical energy continues to use the absolute mixture enthalpy. Signed
  // finite weights support reflected Dirichlet ghost values.
  Status transport_enthalpy_coordinate(
      double temperature, Span<const double> independent_mass_fractions,
      double& coordinate) const noexcept;
  // The same affine coordinate from transported h/Y, including reflected
  // boundary states. Removes only the compiled NASA reference offset;
  // thermodynamic range/closure validation remains with the state owner.
  Status transport_enthalpy_coordinate_from_h(
      double enthalpy, Span<const double> independent_mass_fractions,
      double& coordinate) const noexcept;

  // Returns the cached absolute NASA enthalpy for one complete species at the
  // configured temperature endpoints.  The caller intentionally forms the
  // conserved linear sum from arbitrary rho*Y_s values; no composition
  // simplex or positivity check belongs in this narrow hot-path interface.
  // The independent-species companion below applies the compiled catalog
  // mapping before forwarding to the full-species lookup.
  Status species_enthalpy_bounds(std::size_t full_species_index,
                                 double& at_minimum,
                                 double& at_maximum) const noexcept;
  Status independent_species_enthalpy_bounds(std::size_t independent_index,
                                             double& at_minimum,
                                             double& at_maximum) const noexcept;
  // Absolute species enthalpy difference at one common face temperature.
  // With J_dep = -sum(J_ind), this is the coefficient of each independent
  // species flux in the conservative mixture-enthalpy diffusion flux.
  Status independent_species_enthalpy_difference(
      std::size_t independent_index, double temperature,
      double& difference) const noexcept;
  // Partial derivative of Rmix with respect to Y_k, in J/(kg K).
  // The balance species supplies the opposite mass increment.
  Status independent_species_gas_constant_difference(
      std::size_t independent_index, double& difference) const noexcept;

  std::size_t species_count() const noexcept {
    return inverse_molecular_weight_.size();
  }
  std::size_t independent_species_count() const noexcept {
    return independent_to_species_.size();
  }
  std::size_t dependent_species_index() const noexcept {
    return dependent_species_;
  }
  ThermodynamicsKernel kernel() const noexcept { return kernel_; }
  // Interior polynomial break temperatures (K), in full species order.
  Span<const double> temperature_breaks() const noexcept {
    return {temperature_switch_.data(),temperature_switch_.size()};
  }
  double minimum_temperature() const noexcept {
    return minimum_temperature_;
  }
  double maximum_temperature() const noexcept {
    return maximum_temperature_;
  }
  PlanFingerprint fingerprint() const noexcept { return fingerprint_; }

 private:
  friend class EquationPlanSet;
  friend struct detail::GasCaloric;
  friend struct detail::CaloricCurve<ThermodynamicsPlan>;
  // Equation compilation takes an owned cold copy; the public plan remains
  // move-only. No equation hot path borrows the compiler's thermo lifetime.
  ThermodynamicsPlan(const ThermodynamicsPlan&) = default;
  ThermodynamicsPlan& operator=(const ThermodynamicsPlan&) = default;
  friend class TransportPlan;
  friend class ClosedMassPlan;
  Status evaluate_thermal_impl(
      double h, Span<const double> independent_mass_fractions,
      ThermalRevisionTuple revisions, bool require_certificate,
      ThermalState& out, double temperature_hint,
      ThermoInversionDiagnostic* diagnostic) const noexcept;
  Status evaluate_pressure_impl(double p_abs, const ThermalState& thermal,
                                ThermalRevisionTuple revisions,
                                bool require_certificate,
                                PressureThermoState& out) const noexcept;
  Status complete_state_impl(double p_abs, const ThermalState& thermal,
                             ThermalRevisionTuple revisions,
                             bool require_certificate, Real3 velocity,
                             ThermoState& out) const noexcept;
  Status composition(Span<const double> independent_mass_fractions,
                     double& dependent) const noexcept;
  std::size_t mixture_reference(Span<const double> independent_mass_fractions,
                                double dependent) const noexcept;
  template <bool reuse_gas>
  Status mixture_properties(double temperature, std::size_t reference,
                            Span<const double> independent_mass_fractions,
                            double dependent, double& enthalpy, double& cp,
                            double& gas_constant) const noexcept;
  double enthalpy_evaluation_error(
      double temperature, Span<const double> independent_mass_fractions,
      double dependent) const noexcept;

  std::vector<double> inverse_molecular_weight_;
  // A thermal query consumes one complete polynomial at a time.
  std::vector<std::array<double, 7U>> nasa_low_;
  std::vector<std::array<double, 7U>> nasa_high_;
  std::vector<double> temperature_switch_;
  std::vector<double> species_enthalpy_minimum_;
  std::vector<double> species_enthalpy_maximum_;
  std::vector<double> species_cp_minimum_;
  std::vector<double> species_cp_maximum_;
  std::vector<std::uint16_t> independent_to_species_;
  std::size_t dependent_species_{};
  double minimum_temperature_{};
  double fixed_pressure_pa_{};
  double maximum_temperature_{};
  double relative_tolerance_{};
  std::uint32_t maximum_iterations_{};
  double constant_enthalpy_offset_{};
  double universal_gas_constant_{kUniversalGasConstant};
  PlanFingerprint source_fingerprint_{};
  ThermodynamicsKernel kernel_{ThermodynamicsKernel::nasa7};
  PlanFingerprint fingerprint_{};
};

enum class TransportKernel : std::uint8_t {
  constant,
  sutherland_wilke,
  nasa_air,
  perry,
  mixture
};

struct MolecularTransportState {
  double viscosity{};
  double conductivity{};
};

class TransportPlan {
 public:
  TransportPlan() noexcept = default;
  TransportPlan(const TransportPlan&) = delete;
  TransportPlan& operator=(const TransportPlan&) = delete;
  TransportPlan(TransportPlan&&) noexcept = default;
  TransportPlan& operator=(TransportPlan&&) noexcept = default;

  static Status compile(const ThermophysicalSpec& spec,
                        const ThermodynamicsPlan& thermodynamics,
                        TransportPlan& out,
                        portable::GasQueryProvider* provider = nullptr) noexcept;
  Status evaluate(double temperature,
                  Span<const double> independent_mass_fractions,
                  MolecularTransportState& out) const noexcept;
  Status effective_enthalpy_transport(double molecular_viscosity,
                                      double effective_viscosity,
                                      double heat_capacity,
                                      double& conductivity,
                                      double& enthalpy_diffusivity) const
      noexcept;

  TransportKernel kernel() const noexcept { return kernel_; }
  double enthalpy_prandtl() const noexcept { return enthalpy_prandtl_; }
  bool has_effective_enthalpy_transport() const noexcept {
    return kernel_ == TransportKernel::nasa_air ||
           kernel_ == TransportKernel::perry;
  }
  PlanFingerprint fingerprint() const noexcept { return fingerprint_; }

 private:
  std::vector<double> molecular_weight_;
  std::vector<double> viscosity_reference_;
  std::vector<double> reference_temperature_;
  std::vector<double> sutherland_temperature_;
  std::vector<double> prandtl_;
  std::vector<double> conductivity_;
  std::array<std::vector<double>, 7U> nasa_low_;
  std::array<std::vector<double>, 7U> nasa_high_;
  std::vector<double> temperature_switch_;
  std::vector<double> molecular_weight_ratio_quarter_;
  std::vector<double> wilke_denominator_reciprocal_;
  std::vector<double> constant_wilke_phi_;
  std::vector<double> perry_temperature_;
  std::vector<double> perry_scale_;
  std::vector<std::uint8_t> kerosene_vapor_;
  std::vector<std::uint16_t> independent_to_species_;
  std::size_t dependent_species_{};
  double minimum_temperature_{};
  double maximum_temperature_{};
  double enthalpy_prandtl_{};
  // Borrow the rank-local reaction phase. The provider must outlive the
  // plan and may not be queried concurrently from another execution lane.
  portable::GasQueryProvider* provider_{};
  std::uint64_t composition_id_{};
  TransportKernel kernel_{TransportKernel::constant};
  PlanFingerprint fingerprint_{};
};

class ThermophysicalCompiler {
 public:
  static Status load_and_compile(
      MPI_Comm communicator, const ValidatedModel& model,
      ThermophysicalSpec& spec,
      ThermodynamicsPlan& thermodynamics,
      TransportPlan& transport,
      struct ThermophysicalCompileDiagnostics* diagnostics = nullptr,
      portable::GasQueryProvider* provider = nullptr) noexcept;
};

struct ThermophysicalCompileDiagnostics {
  int lowest_failing_rank{-1};
};

struct VelocityGradient {
  std::array<double, 9U> value{};
};

struct DerivedRevisionTuple {
  RevisionToken velocity{};
  RevisionToken geometry{};
  RevisionToken boundary{};
  RevisionToken turbulence{};
  StorageIdentity velocity_storage{};
  RevisionDomainIdentity velocity_revision_domain{};
  PlanFingerprint patch_identity{};
  PlanFingerprint geometry_plan_identity{};
  PlanFingerprint boundary_plan_identity{};
  PlanFingerprint turbulence_plan_identity{};
};

DerivedRevisionTuple make_derived_revision_tuple(
    ConstFieldView velocity, const CartesianGeometryPlan& geometry,
    const MeshPatch& patch, RevisionToken boundary,
    PlanFingerprint boundary_plan_identity, RevisionToken turbulence,
    PlanFingerprint turbulence_plan_identity) noexcept;

class DerivedFieldPlan {
 public:
  DerivedFieldPlan() noexcept = default;
  DerivedFieldPlan(const DerivedFieldPlan&) = delete;
  DerivedFieldPlan& operator=(const DerivedFieldPlan&) = delete;
  DerivedFieldPlan(DerivedFieldPlan&&) noexcept = default;
  DerivedFieldPlan& operator=(DerivedFieldPlan&&) noexcept = default;

  static Status compile(FieldId velocity_field,
                        Span<const FieldId> declared_fields,
                        RevisionSlotId gradient_cache_slot,
                        RevisionSourceId geometry_source,
                        RevisionSourceId boundary_source,
                        RevisionSourceId turbulence_source,
                        std::size_t cell_capacity,
                        DerivedFieldPlan& out) noexcept;
  Status prepare_velocity_gradient(
      ConstFieldView velocity, const CartesianGeometryPlan& geometry,
      const MeshPatch& patch,
      DerivedRevisionTuple revisions, AttemptTransaction& transaction,
      Span<const VelocityGradient>& out) noexcept;
  Status finalize_velocity_gradient(
      const AttemptTransaction& transaction) noexcept;
  Status velocity_gradient(DerivedRevisionTuple revisions,
                           Span<const VelocityGradient>& out) const noexcept;

  std::uint64_t gradient_compute_count() const noexcept {
    return gradient_compute_count_;
  }
  RevisionToken cache_revision() const noexcept { return cache_revision_; }

 private:
  std::vector<VelocityGradient> active_gradient_;
  std::vector<VelocityGradient> pending_gradient_;
  DerivedRevisionTuple active_revisions_{};
  DerivedRevisionTuple pending_revisions_{};
  FieldId velocity_field_{};
  RevisionSlotId cache_slot_{};
  RevisionSourceId geometry_source_{};
  RevisionSourceId boundary_source_{};
  RevisionSourceId turbulence_source_{};
  RevisionToken cache_revision_{};
  RevisionToken pending_cache_revision_{};
  RevisionToken next_cache_revision_{1U};
  std::uint64_t pending_attempt_identity_{};
  std::uint64_t gradient_compute_count_{};
  bool active_valid_{};
  bool pending_valid_{};
};

class ContributionRegistry;

class EffectiveViscosityAuthority {
 public:
  Status claim(FieldId output, StageId stage,
               ContributionRegistry& registry) noexcept;
  bool claimed() const noexcept { return claimed_; }
  FieldId output() const noexcept { return output_; }
  StageId stage() const noexcept { return stage_; }

 private:
  FieldId output_{};
  StageId stage_{};
  bool claimed_{};
};

enum class SubgridKind : std::uint8_t { none, wale, vreman, smagorinsky };
enum class WallTreatmentKind : std::uint8_t {
  resolved,
  equilibrium_wall_function
};
enum class WallSurfaceKind : std::uint8_t { external, immersed };

struct TurbulencePlanSpec {
  TurbulenceKind kind{TurbulenceKind::vreman_wall_function};
  double wale_coefficient{0.325};
  double vreman_coefficient{0.07};
  double turbulent_prandtl{0.9};
  double turbulent_schmidt{0.7};
  double smagorinsky_coefficient{0.17};
};

struct TurbulenceUpdateInput {
  ConstFieldView density{};
  ConstFieldView molecular_viscosity{};
  Span<const VelocityGradient> velocity_gradient{};
  RevisionToken gradient_revision{};
  ConstFieldView velocity_gradient_field{};
};

struct TurbulenceCandidateInput {
  ConstFieldView density{};
  ConstFieldView molecular_viscosity{};
  ConstFieldView velocity_gradient{};
  RevisionToken gradient_revision{};
};

struct TurbulenceCandidateFieldBinding {
  const double* base{};
  Int3 interior{};
  Int3 ghosts{};
  std::uint8_t components{};
  std::size_t stride_y{};
  std::size_t stride_z{};
  std::size_t component_stride{};
  std::size_t replica{};
  FieldId field{};
  RevisionToken revision{};
  StorageIdentity storage{};
  RevisionDomainIdentity revision_domain{};

  bool valid() const noexcept {
    return base != nullptr && interior.x > 0 && interior.y > 0 &&
           interior.z > 0 && ghosts.x >= 0 && ghosts.y >= 0 &&
           ghosts.z >= 0 && components != 0U && stride_y != 0U &&
           stride_z != 0U && component_stride != 0U && revision != 0U &&
           storage != 0U && revision_domain != 0U;
  }
  bool matches(ConstFieldView view) const noexcept {
    return base == view.base && interior.x == view.interior.x &&
           interior.y == view.interior.y && interior.z == view.interior.z &&
           ghosts.x == view.ghosts.x && ghosts.y == view.ghosts.y &&
           ghosts.z == view.ghosts.z && components == view.components &&
           stride_y == view.stride_y && stride_z == view.stride_z &&
           component_stride == view.component_stride &&
           replica == view.replica && field == view.field &&
           revision == view.revision && storage == view.storage_identity &&
           revision_domain == view.revision_domain;
  }
};

struct TurbulenceCandidateCertificate {
  PlanFingerprint plan{};
  TurbulenceCandidateFieldBinding density{};
  TurbulenceCandidateFieldBinding molecular_viscosity{};
  TurbulenceCandidateFieldBinding velocity_gradient{};
  TurbulenceCandidateFieldBinding effective_viscosity{};
  FieldId production_effective_viscosity_output{};
  RevisionToken state{};
  bool no_state_mutation{};
  bool allocation_free{};
  bool two_pass_commit{};

  bool valid() const noexcept {
    return plan != 0U && density.valid() && molecular_viscosity.valid() &&
           velocity_gradient.valid() && effective_viscosity.valid() &&
           velocity_gradient.components == 9U &&
           effective_viscosity.components == 1U &&
           effective_viscosity.field != production_effective_viscosity_output &&
           state != 0U && no_state_mutation && allocation_free &&
           two_pass_commit;
  }
  bool matches(PlanFingerprint expected_plan,
               const TurbulenceCandidateInput& input,
               ConstFieldView output) const noexcept {
    return valid() && plan == expected_plan &&
           input.gradient_revision == input.velocity_gradient.revision &&
           density.matches(input.density) &&
           molecular_viscosity.matches(input.molecular_viscosity) &&
           velocity_gradient.matches(input.velocity_gradient) &&
           effective_viscosity.matches(output);
  }
};

struct TurbulenceCertificate {
  PlanFingerprint plan{};
  RevisionToken density{};
  RevisionToken molecular_viscosity{};
  RevisionToken gradient{};
  RevisionToken effective_viscosity{};
  RevisionToken state{};

  bool valid() const noexcept {
    return plan != 0U && density != 0U && molecular_viscosity != 0U &&
           gradient != 0U && effective_viscosity != 0U && state != 0U;
  }
};

struct WallFunctionSample {
  WallSurfaceKind surface{WallSurfaceKind::external};
  Real3 solid_to_fluid_normal{};
  Real3 fluid_velocity{};
  Real3 wall_velocity{};
  double wall_distance{};
  double density{};
  double molecular_viscosity{};
  double heat_capacity{};
  double molecular_conductivity{};
  double fluid_temperature{};
  double wall_temperature{};
  double molecular_mass_diffusivity{};
  double fluid_scalar{};
  double wall_scalar{};
  double roughness_height{};
};

struct WallFunctionResult {
  Real3 shear_on_fluid{};
  double friction_velocity{};
  double y_plus{};
  double wall_kinematic_viscosity{};
  double heat_flux_into_fluid{};
  double scalar_flux_into_fluid{};
};

// Algebraic SGS state; dissipation includes molecular and SGS contributions.
struct SgsState {
  double kinematic_viscosity_m2_s{};
  double kinetic_energy_m2_s2{};
  double dissipation_w_m3{};
  double specific_dissipation_m2_s3{};
};

Status sgs_state_from_viscosity(const VelocityGradient& gradient,
                               double filter_width_m, double density_kg_m3,
                               double molecular_viscosity_pa_s,
                               double sgs_kinematic_viscosity_m2_s,
                               SgsState& out) noexcept;

Status smagorinsky_kinematic_viscosity(const VelocityGradient& gradient,
                                      double filter_width, double coefficient,
                                      double& out) noexcept;
Status wale_kinematic_viscosity(const VelocityGradient& gradient,
                                double filter_width, double coefficient,
                                double& out) noexcept;
Status vreman_kinematic_viscosity(const VelocityGradient& gradient,
                                  Real3 filter_widths, double coefficient,
                                  double& out) noexcept;

// The algebraic wall closure uses local material properties. A grid or
// turbulence plan is not needed when the sample has already been gathered.
Status algebraic_wall_flux(const WallFunctionSample& sample,
                           double turbulent_prandtl, double turbulent_schmidt,
                           WallFunctionResult& result) noexcept;

class TurbulencePlan {
 public:
  TurbulencePlan() noexcept = default;
  TurbulencePlan(const TurbulencePlan&) = delete;
  TurbulencePlan& operator=(const TurbulencePlan&) = delete;
  TurbulencePlan(TurbulencePlan&&) noexcept = default;
  TurbulencePlan& operator=(TurbulencePlan&&) noexcept = default;

  static Status compile(MPI_Comm communicator,
                        const TurbulencePlanSpec& spec,
                        const CartesianGeometryPlan& geometry,
                        const MeshPatch& patch,
                        FieldId effective_viscosity_output,
                        StageId update_stage,
                        ContributionRegistry& contributions,
                        TurbulencePlan& out) noexcept;
  Status update(const TurbulenceUpdateInput& input,
                FieldView effective_viscosity,
                TurbulenceCertificate& certificate) noexcept;
  Status evaluate_candidate_effective_viscosity(
      const TurbulenceCandidateInput& input, FieldView effective_viscosity,
      TurbulenceCandidateCertificate& certificate) const noexcept;
  Status evaluate_sgs_cell(Int3 cell, const VelocityGradient& gradient,
                           double density_kg_m3, double molecular_viscosity_pa_s,
                           SgsState& out) const noexcept;
  // Pure two-pass query. Activity is empty (all fluid) or one 0/1 byte per cell.
  // Outputs use x-fast owned-cell order and carry explicit SI units.
  Status evaluate_sgs_state(const TurbulenceCandidateInput& input,
                            Span<SgsState> output,
                            Span<const std::uint8_t> activity = {}) const noexcept;
  Status evaluate_wall_function(const WallFunctionSample& sample,
                                WallFunctionResult& result) const noexcept;

  TurbulenceKind kind() const noexcept { return kind_; }
  SubgridKind subgrid_kind() const noexcept { return subgrid_; }
  WallTreatmentKind wall_treatment() const noexcept { return wall_; }
  double turbulent_prandtl() const noexcept { return turbulent_prandtl_; }
  double turbulent_schmidt() const noexcept { return turbulent_schmidt_; }
  PlanFingerprint fingerprint() const noexcept { return fingerprint_; }
  std::uint64_t update_count() const noexcept { return update_count_; }

 private:
  struct FilterMetric {
    double x{};
    double y{};
    double z{};
    double isotropic{};
  };
  std::vector<FilterMetric> filter_metrics_;
  std::vector<double> pending_effective_viscosity_;
  TurbulenceCertificate active_{};
  EffectiveViscosityAuthority authority_{};
  Int3 cells_{};
  TurbulenceKind kind_{TurbulenceKind::vreman_wall_function};
  SubgridKind subgrid_{SubgridKind::vreman};
  WallTreatmentKind wall_{WallTreatmentKind::equilibrium_wall_function};
  double coefficient_{0.07};
  double turbulent_prandtl_{0.9};
  double turbulent_schmidt_{0.7};
  PlanFingerprint fingerprint_{};
  std::uint64_t update_count_{};
};

struct UnitDimension {
  std::array<std::int8_t, 7U> si_exponents{};
  friend bool operator==(UnitDimension left,
                         UnitDimension right) noexcept {
    return left.si_exponents == right.si_exponents;
  }
};

enum class ContributionCapability : std::uint8_t {
  inert_source,
  chemistry,
  reacting,
  parcel_exchange
};

// A nonzero frozen model/asset identity admits exactly that source. Empty
// admission preserves the inert-only contract used by existing flow cases.
struct ContributionAdmission {
  PlanFingerprint chemistry{};
  PlanFingerprint reacting{};
  PlanFingerprint parcel_exchange{};
};

struct ContributionSpec {
  FieldId conserved_quantity{};
  UnitDimension units{};
  StageId stage{};
  Span<const FieldId> reads{};
  FieldId explicit_source{};
  FieldId implicit_diagonal{};
  bool supplies_implicit_diagonal{};
  ContributionCapability capability{ContributionCapability::inert_source};
  PlanFingerprint source_identity{};
};

struct CompiledContribution {
  FieldId conserved_quantity{};
  UnitDimension units{};
  StageId stage{};
  std::uint32_t read_begin{};
  std::uint16_t read_count{};
  FieldId explicit_source{};
  FieldId implicit_diagonal{};
  bool supplies_implicit_diagonal{};
  std::uint32_t registration_ordinal{};
  ContributionCapability capability{ContributionCapability::inert_source};
  PlanFingerprint source_identity{};
};

class ContributionPlan {
 public:
  Span<const CompiledContribution> contributions() const noexcept {
    return {contributions_.data(), contributions_.size()};
  }
  Span<const FieldId> reads() const noexcept {
    return {reads_.data(), reads_.size()};
  }
  PlanFingerprint fingerprint() const noexcept { return fingerprint_; }
  bool valid() const noexcept { return fingerprint_ != 0U; }

 private:
  friend class ContributionRegistry;
  std::vector<CompiledContribution> contributions_;
  std::vector<FieldId> reads_;
  PlanFingerprint fingerprint_{};
};

class ContributionRegistry {
 public:
  Status configure(Span<const FieldId> declared_fields,
                   ContributionAdmission admission = {}) noexcept;
  Status register_contribution(const ContributionSpec& spec) noexcept;
  Status bind_plan() noexcept;
  Span<const CompiledContribution> contributions() const noexcept {
    return bound_state_ ? plan_.contributions()
                   : Span<const CompiledContribution>{contributions_.data(),
                                                      contributions_.size()};
  }
  Span<const FieldId> reads() const noexcept {
    return bound_state_ ? plan_.reads()
                   : Span<const FieldId>{reads_.data(), reads_.size()};
  }
  bool bound_state() const noexcept { return bound_state_; }
  PlanFingerprint fingerprint() const noexcept {
    return bound_state_ ? plan_.fingerprint() : 0U;
  }
  const ContributionPlan* plan() const noexcept {
    return bound_state_ ? &plan_ : nullptr;
  }

 private:
  friend class EffectiveViscosityAuthority;
  friend class TurbulencePlan;
  std::vector<CompiledContribution> contributions_;
  std::vector<FieldId> reads_;
  std::vector<FieldId> declared_fields_;
  ContributionAdmission admission_{};
  std::uint32_t next_ordinal_{};
  ContributionPlan plan_;
  bool bound_state_{};
  bool effective_viscosity_claimed_{};
  FieldId effective_viscosity_output_{};
  StageId effective_viscosity_stage_{};
};

struct ClosedMassCellView {
  Span<const double> pressure_perturbation;
  Span<const double> enthalpy;
  // Species-major SoA: independent species s starts at s*cell_count.
  Span<const double> independent_mass_fractions;
  Span<const double> volume;
  Span<const std::uint8_t> active;
  // Required by the Task 14 coupling wrapper; direct Task 8 solves may leave
  // it zero when no predictor authority exists yet.
  PlanFingerprint predictor_state{};
};

struct ClosedMassFieldView {
  ConstFieldView pressure_perturbation{};
  ConstFieldView enthalpy{};
  Span<const ConstFieldView> independent_mass_fractions{};
  const CartesianGeometryPlan* geometry{};
  MeshPatch patch{};
  // Empty means every local Cartesian cell is fluid-active.
  Span<const std::uint8_t> active{};
  PlanFingerprint predictor_state{};
};

struct ClosedMassDensityFieldView {
  ConstFieldView pressure_perturbation{};
  ConstFieldView density{};
  ConstFieldView pressure_compressibility{};
  const CartesianGeometryPlan* geometry{};
  MeshPatch patch{};
  // Empty means every local Cartesian cell is fluid-active.
  Span<const std::uint8_t> active{};
  PlanFingerprint predictor_state{};
};

struct ClosedMassResult {
  double pressure_reference{};
  double mass{};
  double residual{};
  std::uint32_t iterations{};
  int lowest_failing_rank{-1};
};

class ClosedMassPlan {
 public:
  static Status compile(PressureReferenceKind authority,
                        const ThermophysicalSpec& spec,
                        ClosedMassPlan& out) noexcept;
  Status solve(MPI_Comm communicator,
               const ThermodynamicsPlan& thermodynamics,
               const ClosedMassCellView& cells, double target_mass,
               double current_pressure_reference,
               ClosedMassResult& out) const noexcept;
  Status solve_fields(MPI_Comm communicator,
                      const ThermodynamicsPlan& thermodynamics,
                      const ClosedMassFieldView& cells, double target_mass,
                      double current_pressure_reference,
                      ClosedMassResult& out) const noexcept;
  Status certify_density_fields(
      MPI_Comm communicator, const ClosedMassDensityFieldView& cells,
      double target_mass, double current_pressure_reference,
      ClosedMassResult& out) const noexcept;
  PressureReferenceKind authority() const noexcept { return authority_; }
  PlanFingerprint fingerprint() const noexcept { return fingerprint_; }

 private:
  PressureReferenceKind authority_{PressureReferenceKind::boundary_absolute};
  double relative_tolerance_{};
  double maximum_relative_step_{};
  std::uint32_t maximum_iterations_{};
  PlanFingerprint fingerprint_{};
};

}  // namespace hundun
