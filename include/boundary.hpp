// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#pragma once

#include "case.hpp"
#include "execution.hpp"
#include "mesh.hpp"
#include "parallel.hpp"

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace hundun {

class ThermodynamicsPlan;
class TransportPlan;

enum class BoundaryStage : std::uint8_t {
  thermo,
  momentum,
  pressure,
  enthalpy,
  scalar,
  diagnostic
};

enum class BoundaryRelation : std::uint8_t {
  dirichlet,
  zero_gradient,
  normal_gradient,
  reflect_normal,
  convective
};

enum class BoundaryValueSource : std::uint8_t {
  none,
  compiled_scalar,
  compiled_vector,
  resolved_scalar,
  resolved_vector,
  resolved_normal_gradient
};

enum class BoundaryFlowKernel : std::uint8_t {
  ordinary,
  mass_flow_constraint,
  static_state,
  total_state,
  pressure_backflow,
  characteristic
};

enum class BoundaryParameterRole : std::uint8_t {
  flow,
  thermal,
  transported_scalar
};

enum class BoundaryScalarRole : std::uint8_t { none, species, passive_scalar };

inline constexpr std::uint32_t kInvalidBoundaryParameter = UINT32_MAX;

struct BoundaryIndexSpan {
  BoundaryStage stage{BoundaryStage::thermo};
  BoundaryRelation relation{BoundaryRelation::zero_gradient};
  CartesianFace face{CartesianFace::x_min};
  FieldId field{};
  std::uint8_t component_begin{};
  std::uint8_t component_count{1U};
  std::uint8_t ghost_layers{1U};
  std::uint32_t tangent_inner_count{};
  std::uint32_t tangent_outer_count{};
  std::uint32_t parameter{};
  std::uint32_t resolved_begin{kInvalidBoundaryParameter};
  BoundaryValueSource value_source{BoundaryValueSource::none};
  // Number of tangential face cells owned by this resolved slice. Resolved
  // values are flattened as [outer][inner] starting at resolved_begin.
  // Compiled/none sources must keep this zero.
  std::uint32_t resolved_stride{};
};

struct BoundaryKernelBatch {
  BoundaryStage stage{BoundaryStage::thermo};
  BoundaryRelation relation{BoundaryRelation::zero_gradient};
  std::uint32_t span_begin{};
  std::uint32_t span_count{};
};

struct BoundaryFacePlan {
  BoundaryKind flow_kind{BoundaryKind::symmetry};
  BoundaryKind thermal_kind{BoundaryKind::none};
  BoundaryFlowKernel flow_kernel{BoundaryFlowKernel::ordinary};
  bool local_owner{};
  bool periodic{};
  std::uint32_t flow_parameter{kInvalidBoundaryParameter};
  std::uint32_t thermal_parameter{kInvalidBoundaryParameter};
  std::uint32_t scalar_begin{};
  std::uint32_t scalar_count{};
  bool has_wall_inlets{};
  bool metered() const noexcept {
    return flow_kind == BoundaryKind::mass_flow_inlet || has_wall_inlets;
  }
};

// Both the geometry and the species order are resolved once, by the
// patch compiler. The published boundary plan owns its data.
struct BoundaryWindowView {
  const std::array<std::vector<std::int32_t>, 6>& face_patch;
  const std::vector<std::vector<double>>& species;
};

struct WindowState {
  double temperature{};
  std::vector<double> species;
};

struct BoundaryTransportedField {
  FieldId field{};
  BoundaryScalarRole role{BoundaryScalarRole::passive_scalar};
};

struct NscbcPrimitive;
struct NscbcNormalGradient;
struct NscbcTarget;
struct NscbcWaves;
struct NscbcRates;

class SchemePlan {
 public:
  ConvectionScheme momentum() const noexcept { return momentum_; }
  ConvectionScheme enthalpy() const noexcept { return enthalpy_; }
  ConvectionScheme species() const noexcept { return species_; }
  ConvectionScheme passive_scalar() const noexcept { return passive_scalar_; }
  DiffusionScheme diffusion() const noexcept { return diffusion_; }
  double limiter() const noexcept { return limiter_; }
  std::uint8_t required_ghost_width() const noexcept {
    return required_ghost_width_;
  }
  PlanFingerprint fingerprint() const noexcept { return fingerprint_; }

 private:
  friend class BoundaryCompiler;
  ConvectionScheme momentum_{ConvectionScheme::limited_central2};
  ConvectionScheme enthalpy_{ConvectionScheme::limited_central2};
  ConvectionScheme species_{ConvectionScheme::tvd2};
  ConvectionScheme passive_scalar_{ConvectionScheme::tvd2};
  DiffusionScheme diffusion_{DiffusionScheme::central2};
  double limiter_{1.0};
  std::uint8_t required_ghost_width_{2U};
  PlanFingerprint fingerprint_{};
};

class BoundaryPlan {
 public:
  BoundaryPlan() noexcept = default;
  BoundaryPlan(const BoundaryPlan&) = delete;
  BoundaryPlan& operator=(const BoundaryPlan&) = delete;
  BoundaryPlan(BoundaryPlan&&) noexcept = default;
  BoundaryPlan& operator=(BoundaryPlan&&) noexcept = default;

  Status face(CartesianFace selected,
              const BoundaryFacePlan*& out) const noexcept;
  // Complete fixed-composition inlet with Dirichlet h and extrapolated p.
  // Shared eligibility rule for physical-face closure and material consumers.
  bool has_thermophysical_inlet_face(CartesianFace selected) const noexcept;
  bool wall_background(CartesianFace f, Int3 p) const noexcept {
    return windows_.wall(static_cast<std::size_t>(f),local_cells_,p);
  }
  BoundaryKind flow_at(CartesianFace f, Int3 owner) const noexcept {
    const auto& face = faces_[static_cast<std::size_t>(f)];
    return face.has_wall_inlets && face.local_owner && !wall_background(f,owner)
        ? BoundaryKind::mass_flow_inlet : face.flow_kind;
  }
  const detail::WallWindows& wall_windows() const noexcept { return windows_; }
  const WindowState* window_state(CartesianFace face, Int3 p) const noexcept {
    const auto f = static_cast<std::size_t>(face);
    if (windows_.ids[f].empty()) return nullptr;
    const int id = windows_.index(f,local_cells_,p);
    return id < 0 ? nullptr : &window_states_[id];
  }
  Span<const BoundaryIndexSpan> spans() const noexcept {
    return {spans_.data(), spans_.size()};
  }
  Span<const BoundaryKernelBatch> batches() const noexcept {
    return {batches_.data(), batches_.size()};
  }
  Span<const BoundaryTransportedField> transported_fields() const noexcept {
    return {transported_fields_.data(), transported_fields_.size()};
  }
  Span<const double> velocity_x() const noexcept {
    return {velocity_x_.data(), velocity_x_.size()};
  }
  Span<const double> velocity_y() const noexcept {
    return {velocity_y_.data(), velocity_y_.size()};
  }
  Span<const double> velocity_z() const noexcept {
    return {velocity_z_.data(), velocity_z_.size()};
  }
  Span<const double> direction_x() const noexcept {
    return {direction_x_.data(), direction_x_.size()};
  }
  Span<const double> direction_y() const noexcept {
    return {direction_y_.data(), direction_y_.size()};
  }
  Span<const double> direction_z() const noexcept {
    return {direction_z_.data(), direction_z_.size()};
  }
  Span<const double> backflow_velocity_x() const noexcept {
    return {backflow_velocity_x_.data(), backflow_velocity_x_.size()};
  }
  Span<const double> backflow_velocity_y() const noexcept {
    return {backflow_velocity_y_.data(), backflow_velocity_y_.size()};
  }
  Span<const double> backflow_velocity_z() const noexcept {
    return {backflow_velocity_z_.data(), backflow_velocity_z_.size()};
  }
  Span<const double> scalar_targets() const noexcept {
    return {scalar_targets_.data(), scalar_targets_.size()};
  }
  Span<const double> scalar_backflow_targets() const noexcept {
    return {scalar_backflow_targets_.data(), scalar_backflow_targets_.size()};
  }
  Span<const double> pressure_targets() const noexcept {
    return {pressure_targets_.data(), pressure_targets_.size()};
  }
  Span<const double> temperature_targets() const noexcept {
    return {temperature_targets_.data(), temperature_targets_.size()};
  }
  Span<const double> total_pressure_targets() const noexcept {
    return {total_pressure_targets_.data(), total_pressure_targets_.size()};
  }
  Span<const double> total_temperature_targets() const noexcept {
    return {total_temperature_targets_.data(),
            total_temperature_targets_.size()};
  }
  Span<const double> backflow_temperature_targets() const noexcept {
    return {backflow_temperature_targets_.data(),
            backflow_temperature_targets_.size()};
  }
  Span<const double> heat_flux_targets() const noexcept {
    return {heat_flux_targets_.data(), heat_flux_targets_.size()};
  }
  Span<const double> mass_flow_targets() const noexcept {
    return {mass_flow_targets_.data(), mass_flow_targets_.size()};
  }
  Span<const double> relaxation_rates() const noexcept {
    return {relaxation_rates_.data(), relaxation_rates_.size()};
  }
  Span<const double> mach_limits() const noexcept {
    return {mach_limits_.data(), mach_limits_.size()};
  }
  bool pressure_driven_backflow() const noexcept { return pressure_driven_backflow_; }
  Span<const std::uint8_t> allow_backflow() const noexcept {
    return {allow_backflow_.data(), allow_backflow_.size()};
  }
  Span<const BoundaryParameterRole> parameter_roles() const noexcept {
    return {parameter_roles_.data(), parameter_roles_.size()};
  }
  Span<const ScalarBoundaryKind> scalar_kinds() const noexcept {
    return {scalar_kinds_.data(), scalar_kinds_.size()};
  }
  Span<const BoundaryScalarRole> scalar_roles() const noexcept {
    return {scalar_roles_.data(), scalar_roles_.size()};
  }
  Span<const double> normal_distance_1() const noexcept {
    return {normal_distance_1_.data(), normal_distance_1_.size()};
  }
  Span<const double> normal_distance_2() const noexcept {
    return {normal_distance_2_.data(), normal_distance_2_.size()};
  }
  const HaloTopology& halo_topology() const noexcept { return halo_topology_; }
  FieldId velocity_field() const noexcept { return velocity_field_; }
  FieldId pressure_field() const noexcept { return pressure_field_; }
  FieldId enthalpy_field() const noexcept { return enthalpy_field_; }
  PressureReferenceKind pressure_reference() const noexcept {
    return pressure_reference_;
  }
  Int3 local_cells() const noexcept { return local_cells_; }
  std::size_t parameter_count() const noexcept { return scalar_targets_.size(); }
  std::size_t resolved_scalar_count() const noexcept {
    return resolved_scalar_count_;
  }
  std::size_t resolved_vector_count() const noexcept {
    return resolved_vector_count_;
  }
  std::size_t resolved_normal_gradient_count() const noexcept {
    return resolved_normal_gradient_count_;
  }
  std::uint8_t required_ghost_width() const noexcept {
    return required_ghost_width_;
  }
  RevisionToken revision() const noexcept { return revision_; }
  PlanFingerprint geometry_fingerprint() const noexcept {
    return geometry_fingerprint_;
  }
  PlanFingerprint semantic_fingerprint() const noexcept {
    return semantic_fingerprint_;
  }
  PlanFingerprint local_layout_fingerprint() const noexcept {
    return local_layout_fingerprint_;
  }
  Status pressure_perturbation_target(CartesianFace face, double p_ref,
                                      double& out) const noexcept;
  Status nscbc_target(CartesianFace face, NscbcTarget& out) const noexcept;
  Status evaluate_nscbc(CartesianFace face,
                        const NscbcPrimitive& primitive,
                        const NscbcNormalGradient& gradient,
                        NscbcWaves& waves, NscbcRates& rates) const noexcept;

 private:
  friend class BoundaryCompiler;
  friend Status apply_boundary_ghosts(
      BoundaryStage, const BoundaryPlan&, Span<FieldView>,
      struct BoundaryResolvedValues) noexcept;

  std::array<BoundaryFacePlan, 6U> faces_{};
  detail::WallWindows windows_;
  std::vector<WindowState> window_states_;
  std::vector<BoundaryIndexSpan> spans_;
  std::vector<BoundaryKernelBatch> batches_;
  std::vector<BoundaryTransportedField> transported_fields_;
  std::vector<double> velocity_x_;
  std::vector<double> velocity_y_;
  std::vector<double> velocity_z_;
  std::vector<double> direction_x_;
  std::vector<double> direction_y_;
  std::vector<double> direction_z_;
  std::vector<double> backflow_velocity_x_;
  std::vector<double> backflow_velocity_y_;
  std::vector<double> backflow_velocity_z_;
  std::vector<double> scalar_targets_;
  std::vector<double> scalar_backflow_targets_;
  std::vector<double> pressure_targets_;
  std::vector<double> temperature_targets_;
  std::vector<double> total_pressure_targets_;
  std::vector<double> total_temperature_targets_;
  std::vector<double> backflow_temperature_targets_;
  std::vector<double> heat_flux_targets_;
  std::vector<double> mass_flow_targets_;
  std::vector<double> relaxation_rates_;
  std::vector<double> mach_limits_;
  bool pressure_driven_backflow_{};
  std::vector<std::uint8_t> allow_backflow_;
  std::vector<BoundaryParameterRole> parameter_roles_;
  std::vector<ScalarBoundaryKind> scalar_kinds_;
  std::vector<BoundaryScalarRole> scalar_roles_;
  std::vector<double> normal_distance_1_;
  std::vector<double> normal_distance_2_;
  HaloTopology halo_topology_{};
  FieldId velocity_field_{};
  FieldId pressure_field_{};
  FieldId enthalpy_field_{};
  PressureReferenceKind pressure_reference_{
      PressureReferenceKind::boundary_absolute};
  Int3 local_cells_{};
  std::size_t resolved_scalar_count_{};
  std::size_t resolved_vector_count_{};
  std::size_t resolved_normal_gradient_count_{};
  std::uint8_t required_ghost_width_{};
  RevisionToken revision_{};
  PlanFingerprint geometry_fingerprint_{};
  PlanFingerprint semantic_fingerprint_{};
  PlanFingerprint local_layout_fingerprint_{};
};

struct BoundaryResolvedValues {
  Span<const double> scalar;
  Span<const Real3> vector;
  Span<const double> normal_gradient;
};

Status apply_boundary_ghosts(BoundaryStage stage, const BoundaryPlan& plan,
                             Span<FieldView> fields,
                             BoundaryResolvedValues values) noexcept;

// Close the homogeneous variation of one compiled scalar boundary relation.
// `source_stage` and `source_field` select the immutable relation authority in
// `plan`.  The mutable variation may be a different, independently registered
// scalar workspace (for example delta-T using the enthalpy boundary
// relation).  Dirichlet and convective relations write
// -variation(interior), while zero- and normal-gradient relations write
// +variation(interior).  Periodic and non-owned decomposition faces remain
// halo-owned and are never written.
//
// `reach` is explicit because coupled operators can require different halo
// depths for variations of h and T.  The operation performs a complete
// authority/view/finite-value preflight before its first write.
// With boundary_velocity supplied, conditional pressure-outlet scalar/h
// targets use the frozen inflow/outflow branch of that state. An outflow
// target equals the owner value, so its derivative is not a fixed Dirichlet
// target. Branch switching itself is intentionally not differentiated.
Status apply_homogeneous_scalar_boundary_ghosts(
    BoundaryStage source_stage, const BoundaryPlan& plan,
    FieldId source_field, FieldView variation,
    std::uint8_t reach) noexcept;
Status apply_homogeneous_scalar_boundary_ghosts(
    BoundaryStage source_stage, const BoundaryPlan& plan,
    FieldId source_field, FieldView variation,
    std::uint8_t reach, ConstFieldView boundary_velocity) noexcept;

Status apply_physical_zero_gradient(const BoundaryPlan& plan,
                                    Span<FieldView> fields) noexcept;

// Evidence that the physical p/h/Y ghost values consumed by the
// thermophysical face closure belong to one completed boundary/halo state.
// Field authorities are ordered [pressure, enthalpy, independent species...].
struct BoundaryGhostFieldAuthority {
  FieldId field{};
  RevisionToken revision{};
  StorageIdentity storage{};
  RevisionDomainIdentity revision_domain{};
  // Exact view identity is optional.  Keep the original four-field
  // aggregate prefix above source compatible for legacy producers.
  const double* base{};
  std::size_t replica{};
};

inline BoundaryGhostFieldAuthority make_boundary_ghost_field_authority(
    ConstFieldView view) noexcept {
  return {view.field, view.revision, view.storage_identity,
          view.revision_domain, view.base, view.replica};
}

struct BoundaryThermophysicalGhostAuthority {
  std::uintptr_t producer{};
  RevisionToken boundary{};
  PlanFingerprint boundary_layout{};
  Int3 interior{};
  Int3 ghosts{};
  std::uint8_t reach{};
  Span<const BoundaryGhostFieldAuthority> fields{};

  bool valid() const noexcept {
    return producer != 0U && boundary != 0U && boundary_layout != 0U &&
           interior.x > 0 && interior.y > 0 && interior.z > 0 && ghosts.x > 0 &&
           ghosts.y > 0 && ghosts.z > 0 && reach != 0U &&
           fields.data != nullptr && fields.size >= 2U;
  }
};

enum class BoundaryThermophysicalClosureKind : std::uint8_t {
  ghost_state,
  physical_inlet_face
};

struct BoundaryThermophysicalGhostInput {
  double pressure_reference{};
  ConstFieldView pressure_perturbation{};
  ConstFieldView enthalpy{};
  Span<const ConstFieldView> independent_species{};
  BoundaryThermophysicalGhostAuthority authority{};
  BoundaryThermophysicalClosureKind closure_kind{
      BoundaryThermophysicalClosureKind::ghost_state};
};

struct BoundaryThermophysicalGhostOutput {
  FieldView density{};
  FieldView temperature{};
  FieldView heat_capacity_cp{};
  FieldView density_pressure_derivative{};
  FieldView density_enthalpy_derivative{};
  FieldView molecular_viscosity{};
  FieldView thermal_conductivity{};
  FieldView conductivity_over_cp{};
};

enum class BoundaryThermophysicalGhostPhase : std::uint8_t {
  invalid,
  corrector_one,
  corrector_two,
  terminal,
};

// Identity of the same target time layer at which physical p/h/Y ghosts were
// closed into rho/T/material ghosts.  The pressure-reference token may be
// rank local; the certificate keeps it out of its collective target.  The
// numeric boundary token names the BoundaryPlan revision passed to close().
struct BoundaryThermophysicalGhostContext {
  RevisionToken target_time{};
  PlanFingerprint geometry{};
  RevisionToken pressure_reference{};
  RevisionToken numeric_boundary{};
  BoundaryThermophysicalGhostPhase phase{
      BoundaryThermophysicalGhostPhase::invalid};

  bool valid() const noexcept {
    return target_time != 0U && geometry != 0U && pressure_reference != 0U &&
           numeric_boundary != 0U &&
           phase != BoundaryThermophysicalGhostPhase::invalid;
  }
};

// Call-local views used to revalidate an issued certificate immediately
// before a consumer reads a physical density ghost.  This binding may contain
// spans; the persistent certificate below deliberately does not.
struct BoundaryThermophysicalGhostBinding {
  double pressure_reference{};
  ConstFieldView pressure_perturbation{};
  ConstFieldView enthalpy{};
  Span<const ConstFieldView> independent_species{};
  ConstFieldView density{};
  BoundaryThermophysicalClosureKind closure_kind{
      BoundaryThermophysicalClosureKind::ghost_state};
};

class BoundaryThermophysicalGhostCertificate {
 public:
  BoundaryThermophysicalClosureKind closure_kind() const noexcept {
    return closure_kind_;
  }
  bool valid() const noexcept;
  bool matches(const BoundaryPlan& boundary,
               BoundaryThermophysicalGhostContext context,
               const BoundaryThermophysicalGhostBinding& binding) const
      noexcept;

  PlanFingerprint collective_semantics() const noexcept {
    return collective_semantics_;
  }
  PlanFingerprint collective_lineage() const noexcept {
    return collective_lineage_;
  }
  RevisionToken collective_target() const noexcept {
    return collective_target_;
  }
  PlanFingerprint rank_local_lineage() const noexcept {
    return rank_local_lineage_;
  }
  PlanFingerprint rank_local_binding() const noexcept {
    return rank_local_binding_;
  }
  PlanFingerprint thermodynamics() const noexcept { return thermodynamics_; }
  PlanFingerprint transport() const noexcept { return transport_; }
  RevisionToken target_time() const noexcept { return target_time_; }
  PlanFingerprint geometry() const noexcept { return geometry_; }
  RevisionToken pressure_reference() const noexcept {
    return pressure_reference_;
  }
  RevisionToken numeric_boundary() const noexcept {
    return numeric_boundary_;
  }
  BoundaryThermophysicalGhostPhase phase() const noexcept { return phase_; }

 private:
  friend class BoundaryThermophysicalFaceClosure;

  PlanFingerprint collective_semantics_{};
  PlanFingerprint collective_lineage_{};
  RevisionToken collective_target_{};
  PlanFingerprint rank_local_lineage_{};
  PlanFingerprint rank_local_binding_{};
  PlanFingerprint consumer_binding_{};
  PlanFingerprint boundary_semantic_{};
  PlanFingerprint boundary_layout_{};
  PlanFingerprint thermodynamics_{};
  PlanFingerprint transport_{};
  RevisionToken boundary_revision_{};
  RevisionToken target_time_{};
  PlanFingerprint geometry_{};
  RevisionToken pressure_reference_{};
  RevisionToken numeric_boundary_{};
  std::uint64_t pressure_reference_bits_{};
  std::uint64_t primitive_digest_{};
  std::uint64_t density_digest_{};
  BoundaryThermophysicalGhostPhase phase_{
      BoundaryThermophysicalGhostPhase::invalid};
  BoundaryThermophysicalClosureKind closure_kind_{
      BoundaryThermophysicalClosureKind::ghost_state};
};

struct BoundaryThermophysicalGhostUse {
  BoundaryThermophysicalGhostCertificate certificate{};
  BoundaryThermophysicalGhostBinding binding{};
};

// Call-local borrowed results from close(). Keep the density field and the
// supplied workspace alive until refresh_inlet_material() returns. Primitive
// content and workspace content are revalidated before reuse; this is neither
// persistent state nor a replacement for a physical-ghost certificate.
class BoundaryThermophysicalSurfaceCache {
 public:
  bool valid() const noexcept {
    return certificate_.valid() && values_.data && values_.size && digest_;
  }

 private:
  friend class BoundaryThermophysicalFaceClosure;
  BoundaryThermophysicalGhostCertificate certificate_{};
  ConstFieldView density_{};
  Span<const double> values_{};
  std::uint64_t digest_{};
};

// Rebuilds EOS and molecular-transport quantities only in locally owned,
// nonperiodic physical ghost cells. The hot call is allocation-free and
// atomic: invalid authority, shape, aliasing, or any nonphysical p/h/Y state
// leaves every output unchanged.
class BoundaryThermophysicalFaceClosure {
 public:
  // Re-publish fixed inlet material after generic halo/zero-gradient or
  // turbulence updates. Supplying outlet h/Y also refreshes cold static
  // pressure faces from their resolved primitive traces at both time levels.
  // Null output views are omitted. Temperature remains
  // 2*T_face-T_owner; material slots contain physical face values. The SGS
  // dynamic-viscosity contribution is extrapolated from the owner separately
  // from molecular viscosity. No reusable density certificate is issued.
  static Status refresh_inlet_material(
      const BoundaryPlan& boundary, const ThermodynamicsPlan& thermodynamics,
      const TransportPlan& transport, double pressure_reference,
      ConstFieldView pressure_perturbation,
      const BoundaryThermophysicalGhostOutput& output,
      FieldView effective_viscosity = {}, ConstFieldView outlet_enthalpy = {},
      Span<const ConstFieldView> outlet_species = {}) noexcept;
  // Disjoint scratch retains nine doubles per selected inlet/outlet ghost.
  // Empty or insufficient scratch preserves the original two-pass path.
  // Scratch may change on failure; output publication remains atomic.
  static Status refresh_inlet_material(
      const BoundaryPlan& boundary, const ThermodynamicsPlan& thermodynamics,
      const TransportPlan& transport, double pressure_reference,
      ConstFieldView pressure_perturbation,
      const BoundaryThermophysicalGhostOutput& output,
      FieldView effective_viscosity, ConstFieldView outlet_enthalpy,
      Span<const ConstFieldView> outlet_species,
      Span<double> surface_workspace) noexcept;
  // Reuse a matching close() result where both paths evaluate identical
  // primitive traces. Recompute the current owner SGS contribution. Empty,
  // stale or overwritten caches fall back to ordinary evaluation. Scratch
  // overlapping the cache also disables reuse without changing the contract.
  static Status refresh_inlet_material(
      const BoundaryPlan& boundary, const ThermodynamicsPlan& thermodynamics,
      const TransportPlan& transport, double pressure_reference,
      ConstFieldView pressure_perturbation,
      const BoundaryThermophysicalGhostOutput& output,
      FieldView effective_viscosity, ConstFieldView outlet_enthalpy,
      Span<const ConstFieldView> outlet_species,
      Span<double> surface_workspace,
      const BoundaryThermophysicalSurfaceCache& cache) noexcept;
  // Compatibility entry point for the original four-field authority.  It
  // performs the same numeric closure but deliberately publishes no reusable
  // physical-ghost certificate.
  static Status close(const BoundaryPlan& boundary,
                      const ThermodynamicsPlan& thermodynamics,
                      const TransportPlan& transport,
                      const BoundaryThermophysicalGhostInput& input,
                      const BoundaryThermophysicalGhostOutput& output)
      noexcept;

  static Status close(const BoundaryPlan& boundary,
                      const ThermodynamicsPlan& thermodynamics,
                      const TransportPlan& transport,
                      const BoundaryThermophysicalGhostInput& input,
                      const BoundaryThermophysicalGhostOutput& output,
                      BoundaryThermophysicalGhostContext context,
                      BoundaryThermophysicalGhostCertificate& certificate)
      noexcept;

  // Optional disjoint scratch retains eight doubles per physical ghost.
  // An empty or smaller span uses the allocation-free two-evaluation path.
  // Scratch may change on failure; physical outputs remain atomic.
  static Status close(const BoundaryPlan& boundary,
                      const ThermodynamicsPlan& thermodynamics,
                      const TransportPlan& transport,
                      const BoundaryThermophysicalGhostInput& input,
                      const BoundaryThermophysicalGhostOutput& output,
                      BoundaryThermophysicalGhostContext context,
                      BoundaryThermophysicalGhostCertificate& certificate,
                      Span<double> surface_workspace)
      noexcept;
  // Also retain a borrowed surface cache when workspace is sufficient. A
  // failed close clears the certificate and cache without publishing fields.
  // Small workspace succeeds without producing a cache.
  static Status close(const BoundaryPlan& boundary,
                      const ThermodynamicsPlan& thermodynamics,
                      const TransportPlan& transport,
                      const BoundaryThermophysicalGhostInput& input,
                      const BoundaryThermophysicalGhostOutput& output,
                      BoundaryThermophysicalGhostContext context,
                      BoundaryThermophysicalGhostCertificate& certificate,
                      Span<double> surface_workspace,
                      BoundaryThermophysicalSurfaceCache& cache) noexcept;
};

enum class TimeLimit : std::uint8_t {
  fixed,
  convective,
  viscous,
  thermal,
  species,
  acoustic,
  growth,
  retry
};
enum class StepOrigin : std::uint8_t {
  fresh_start,
  restart,
  accepted,
  retry
};

struct LocalTimeLimits {
  double convective{};
  double viscous{};
  double thermal{};
  double species{};
  double acoustic{};
  // Absolute step ceiling in seconds; zero leaves the compiled maximum.
  // This is independent of the five unit-CFL physical stability scales.
  double maximum_dt{};
  // Optional absolute final time [s] for adaptive integration. Global,
  // unlike the stability scales. It is not part of checkpoint history.
  double end_time{};
};

struct BdfCoefficients {
  double a0{};
  double a1{};
  double a2{};
  std::uint8_t order{1U};
};

struct StepTime {
  double time{};
  double dt{};
  std::uint64_t accepted_step{};
  std::uint32_t attempt{};
  StepOrigin origin{StepOrigin::fresh_start};
  BdfCoefficients bdf{};
  std::uint64_t generation{};
};

// Diagnostic only, not an active proposal or an authorization to advance.
// Remains unevaluated if input validation or a collective fails before a
// trustworthy globally agreed dt is available.
struct TimeProposalDiagnostic {
  bool evaluated{};
  double proposed_dt{};
  double minimum_dt{};
};

class TimeControllerState;

enum class TimeFinishDecision : std::uint8_t { accept, retry, fatal };

// A default-constructed value is deliberately invalid.  Only
// TimeControllerState::prepare_finish can populate a consumable certificate;
// it is bound to one controller object and one exact active proposal.
class PreparedTimeFinish {
 public:
  PreparedTimeFinish() noexcept = default;
  PreparedTimeFinish(const PreparedTimeFinish&) = delete;
  PreparedTimeFinish& operator=(const PreparedTimeFinish&) = delete;
  PreparedTimeFinish(PreparedTimeFinish&&) = delete;
  PreparedTimeFinish& operator=(PreparedTimeFinish&&) = delete;

  bool valid() const noexcept { return valid_ && !consumed_; }
  TimeFinishDecision decision() const noexcept { return decision_; }
  const StepTime& candidate() const noexcept { return candidate_; }
  Status outcome() const noexcept { return outcome_; }
  int lowest_failing_rank() const noexcept { return lowest_failing_rank_; }

 private:
  friend class TimeControllerState;
  TimeControllerState* owner_{};
  std::array<std::uint64_t, 29U> identity_{};
  StepTime proposal_{};
  StepTime candidate_{};
  Status outcome_{StatusCode::invalid_plan, 0U};
  int lowest_failing_rank_{-1};
  TimeFinishDecision decision_{TimeFinishDecision::fatal};
  bool commit_ready_{};
  bool valid_{};
  bool consumed_{};
};

class TimeSchemePlan {
 public:
  static Status compile(const TimeControlSpec& spec,
                        TimeSchemePlan& out) noexcept;
  Status local_candidate(LocalTimeLimits limits, double& dt,
                         TimeLimit& active_limit) const noexcept;
  double convective_scale(double maximum_rate, double previous_dt) const noexcept;
  const TimeControlSpec& spec() const noexcept { return spec_; }
  bool acoustic_hard_limit() const noexcept {
    return spec_.control == TimeControlKind::adaptive_acoustic;
  }
  PlanFingerprint fingerprint() const noexcept { return fingerprint_; }

 private:
  TimeControlSpec spec_{};
  PlanFingerprint fingerprint_{};
};

class TimeControllerState {
 public:
  static Status start(const TimeSchemePlan& plan, double start_time,
                      TimeControllerState& out) noexcept;
  static Status restart(const TimeSchemePlan& plan, double time,
                        double last_accepted_dt,
                        std::uint64_t accepted_step,
                        TimeControllerState& out) noexcept;
  // Exact Restart preserves a complete two-level history and therefore does
  // not insert a synthetic backward-Euler recovery seam.  The legacy
  // overload above intentionally retains its historical BE behavior.
  static Status restart_exact(const TimeSchemePlan& plan, double time,
                              double last_accepted_dt,
                              std::uint64_t accepted_step,
                              std::uint64_t next_generation,
                              TimeControllerState& out) noexcept;
  Status propose(MPI_Comm communicator, LocalTimeLimits limits, StepTime& out,
                 TimeProposalDiagnostic* diagnostic = nullptr) noexcept;
  Status prepare_finish(MPI_Comm communicator, const StepTime& step,
                        Status local_outcome,
                        PreparedTimeFinish& out) noexcept;
  void commit_accept(PreparedTimeFinish& prepared) noexcept;
  void commit_retry(PreparedTimeFinish& prepared, StepTime& next) noexcept;
  // Consume a fatal decision only after the caller has rolled back its
  // attempt-local state. A valid commit leaves accepted-time history
  // untouched, retires the failed proposal, and arms one fresh BE recovery
  // proposal. Stale, foreign, and already-consumed certificates are no-ops.
  void commit_fatal(PreparedTimeFinish& prepared) noexcept;
  Status finish(MPI_Comm communicator, const StepTime& step,
                Status local_outcome, StepTime& next) noexcept;

  double time() const noexcept { return time_; }
  double last_accepted_dt() const noexcept { return last_accepted_dt_; }
  std::uint64_t accepted_step() const noexcept { return accepted_step_; }
  std::uint64_t next_generation() const noexcept { return next_generation_; }
  std::uint32_t retry_count() const noexcept { return retry_count_; }
  int lowest_failing_rank() const noexcept { return lowest_failing_rank_; }
  bool has_active_proposal() const noexcept { return active_; }

 private:
  Status coefficients(double dt, bool force_backward_euler,
                      BdfCoefficients& out) const noexcept;
  bool matches_active(const StepTime& step) const noexcept;
  std::array<std::uint64_t, 29U> finish_identity(
      const StepTime& step) const noexcept;
  bool matches_prepared(const PreparedTimeFinish& prepared) const noexcept;

  TimeSchemePlan plan_{};
  StepTime active_step_{};
  double time_{};
  double last_accepted_dt_{};
  std::uint64_t accepted_step_{};
  std::uint64_t next_generation_{1U};
  std::uint32_t retry_count_{};
  int lowest_failing_rank_{-1};
  StepOrigin next_origin_{StepOrigin::fresh_start};
  bool force_backward_euler_{true};
  bool active_{};
};

struct NscbcPrimitive {
  double density{};
  double pressure{};
  double temperature{};
  double normal_velocity{};
  double tangent_velocity_1{};
  double tangent_velocity_2{};
  double sound_speed{};
  double gamma{};
};

struct NscbcNormalGradient {
  double density{};
  double pressure{};
  double normal_velocity{};
  double tangent_velocity_1{};
  double tangent_velocity_2{};
};

struct NscbcTarget {
  double pressure{};
  double temperature{};
  double normal_velocity{};
  double tangent_velocity_1{};
  double tangent_velocity_2{};
  double pressure_relaxation{};
  double velocity_relaxation{};
  double temperature_relaxation{};
  double mach_limit{0.95};
  double reversal_tolerance{1.0e-8};
  bool allow_backflow{};
  double backflow_temperature{};
  double backflow_normal_velocity{};
  double backflow_tangent_velocity_1{};
  double backflow_tangent_velocity_2{};
};

struct NscbcWaves {
  double acoustic_incoming{};
  double entropy{};
  double tangent_1{};
  double tangent_2{};
  double acoustic_outgoing{};
};

struct NscbcRates {
  double density{};
  double pressure{};
  double temperature{};
  double normal_velocity{};
  double tangent_velocity_1{};
  double tangent_velocity_2{};
  bool used_backflow{};
};

Status evaluate_nscbc(BoundaryKind kind, const NscbcPrimitive& primitive,
                      const NscbcNormalGradient& gradient,
                      const NscbcTarget& target, NscbcWaves& waves,
                      NscbcRates& rates) noexcept;

class BoundaryCompiler {
 public:
  static Status compile(MPI_Comm communicator, const ValidatedModel& model,
                        const CartesianGeometryPlan& geometry,
                        const MeshPatch& patch, FieldRegistry& registry,
                        BoundaryPlan& boundary, SchemePlan& schemes,
                        TimeSchemePlan& time,
                        struct BoundaryCompileDiagnostics* diagnostics = nullptr,
                        const BoundaryWindowView* windows = nullptr) noexcept;
};

struct BoundaryCompileDiagnostics {
  int lowest_failing_rank{-1};
};

}  // namespace hundun
