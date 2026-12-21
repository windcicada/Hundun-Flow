// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat:
// windcicada | Year.M: 2026.09
#pragma once

#include "pdf_ensemble_detail.hpp"
#include "io.hpp"
#include "ibm.hpp"
#include "physics.hpp"
#include "discrete_cartesian_detail.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace hundun::tcr::detail {

enum class Status : std::uint8_t {
  success,
  invalid_input,
  negative_discriminant,
  weak_denominator,
  no_admissible_root,
  branch_required,
  fold_unresolved,
  branch_crossing,
  statistics_unavailable,
  mapping_unavailable,
  stale_revision,
  scientific_evidence_unavailable
};
enum class Mode : std::uint8_t { off, shadow, experimental, validated };
struct AlgebraInput {
  double eta{}, rate_ratio{};
};
struct AlgebraReport {
  Status status{Status::invalid_input};
  double discriminant{}, signed_root{}, control{};
  std::array<double, 2> roots{}; // minus, plus
  std::array<bool, 2> admissible{};
  std::uint32_t admissible_count{};
  int selected_sign{};
};
// TCR control is in [0,1], but it controls mixing, not PaSR reaction
// increments.
AlgebraReport algebra(AlgebraInput, int accepted_sign = 0) noexcept;
struct Statistics {
  Status status{Status::statistics_unavailable};
  std::size_t count{};
  double scalar_mean{}, scalar_variance{}, rate_mean{},
      scalar_rate_covariance{};
  bool minimal_pair_limited{};
};
Statistics statistics(const double *scalar, const double *rates,
                      std::size_t count) noexcept;
inline constexpr std::uint64_t kReactantMoleFractionMappingIdentity =
    0x5443524d4f4c0001ULL;
struct MappingReport {
  Status status{Status::mapping_unavailable};
  AlgebraInput input{};
  std::uint64_t mapping_identity{};
};
class StatisticsMappingProvider {
public:
  virtual ~StatisticsMappingProvider() = default;
  virtual MappingReport map(const Statistics &) const noexcept = 0;
};
MappingReport map_statistics(const Statistics &,
                             const StatisticsMappingProvider &) noexcept;
struct ReactantMappingInput {
  portable::Revision revision{}, expected_revision{};
  std::uint64_t composition_fingerprint{}, rate_composition_fingerprint{};
  const double *mean_mass_fractions{};
  const double *molecular_weights_kg_per_kmol{};
  std::size_t species_count{};
  const std::size_t *reactant_indices{};
  std::size_t reactant_count{};
  const double
      *field_progress_rates{}; // same units and progress definition as PSR
  std::size_t field_count{};
  double psr_progress_rate{}, weak_rate_absolute_threshold{};
};
// Author theory Eq 2.80,2.88: eta=sum(X_reactants), R=mean(omega)/omega_PSR.
MappingReport
ideal_gas_reactant_mole_fraction(const ReactantMappingInput &) noexcept;
struct History {
  portable::Revision revision{};
  bool initialized{};
  AlgebraInput input{};
  double signed_root{}, control{};
  int branch_sign{};
  std::uint64_t mapping_identity{};
  int initialization_sign{};
  std::uint64_t fold_count{};
  AlgebraInput last_fold{};
  portable::Revision last_fold_base_revision{};
};
// Explicit, revision-bound fold evidence on a piecewise continuation path.
struct FoldEvent {
  bool supplied{};
  portable::Revision base_revision{};
  AlgebraInput at_fold{};
  int departure_sign{};
};
struct TrialRequest {
  portable::Revision expected_revision{};
  MappingReport mapping{};
  Mode mode{Mode::off};
  int initialization_sign{};
  FoldEvent fold{};
};
struct Trial {
  Status status{Status::invalid_input};
  AlgebraReport observed{};
  History candidate{};
  portable::Revision base_revision{};
  Mode mode{Mode::off};
  bool available{}, feedback{};
  double mixer_control{1};
  TrialRequest request{};
};
bool valid_history(const History &) noexcept;
Trial prepare(const History &, const TrialRequest &) noexcept;
// Produces accepted-value candidate; neither function mutates its inputs.
Trial accept(const History &, const Trial &, portable::Revision next) noexcept;
Trial restore(const History &snapshot, portable::Revision expected) noexcept;
struct MixReport {
  Trial tcr{};
  esf::detail::Report esf{};
  bool available{};
};
MixReport mix(const History &, const TrialRequest &, esf::detail::Request,
              esf::detail::Workspace &) noexcept;

// The native dynamic scalar model is distinct from signed-root diagnostics.
enum class SpeciesControlState : std::uint8_t { inactive, direct, projected, similar };
struct SpeciesControl {
  bool available{};
  SpeciesControlState state{SpeciesControlState::inactive};
  double effective{1}, selected{1}, rate_ratio{};
  bool neighbor_completion() const noexcept;
};
SpeciesControl cdphyso_species_control(double eta, double pdf_rate,
                                       double psr_rate, double weak_rate) noexcept;

// Test-filter moments use one common density/volume normalization. The
// caller owns coordinates, gradients, molecular-weight conversion and halos.
struct DynamicFilterMoments {
  double density{}, delta_squared{}, gradient_squared{};
  double density_delta_squared_gradient_squared{};
  double density_scalar_squared{}, scalar{};
  // Centered evaluation of the same scalar moment difference.
  double scalar_difference{};
  bool centered_scalar_difference{};
};
struct DynamicFilterDonor {
  double density{}, volume{}, scalar{};
  std::array<double, 3> gradient{};
};
// All coordinates are scalar-specific. For the mixture-fraction channel they
// are dimensionless; species molar/mass conversion is an explicit caller duty.
bool dynamic_filter_moments(const DynamicFilterDonor *donors, unsigned count,
    DynamicFilterMoments &moments) noexcept;
struct DynamicFilterProducts {
  bool available{};
  double m_squared{}, l_times_m{};
};
DynamicFilterProducts dynamic_filter_products(const DynamicFilterMoments &) noexcept;
double dynamic_cd_from_products(double m_squared, double l_times_m) noexcept;
enum class MixingGroup : std::uint8_t { product, reactant, radical };
double dynamic_group_cd(const std::array<double, 3> &groups,
                         MixingGroup group) noexcept;

// dyn711 statistics calls have their own clocks. Eight accumulation calls
// precede a separate evaluation call; Cphi updates on calls 1, 2, 9, 16, ... .
// These values belong to accepted model history, not an outer-iteration clock.
struct Dyn711Clock {
  unsigned rate_intervals{}, cphi_count{};
  bool rates_initialized{};
};
struct Dyn711Tick {
  bool available{}, evaluate_rates{}, update_cphi{};
  Dyn711Clock next{};
};
Dyn711Tick dyn711_tick(Dyn711Clock accepted) noexcept;

// Local SGS closure: k [m2/s2], epsilon [W/m3], density [kg/m3],
// dynamic molecular viscosity [Pa s]. A zero dissipation has infinite time;
// positive dissipation with zero SGS energy has zero integral/flow time.
struct Dyn711FlowTimes {
  bool available{};
  double integral{}, kolmogorov{}, flow{};
};
Dyn711FlowTimes dyn711_flow_times(double k, double epsilon, double density,
                                double molecular_viscosity) noexcept;
// Use the local k=0 limit when the SGS dynamic viscosity leaves the FP64
// equation coefficient unchanged. The SGS state itself remains intact.
Dyn711FlowTimes dyn711_resolved_flow_times(double k, double epsilon, double density,
    double molecular_viscosity, double kinematic_sgs_viscosity) noexcept;

struct Dyn711Control {
  bool available{}, upper_branch{}, linear_endpoint{};
  double ratio{}, selected{}, effective{};
};
Dyn711Control dyn711_species_control(double eta, double pdf_sum, double psr_sum,
    double chemical_time, double flow_time, double weak_sum) noexcept;

struct Dyn711RateState {
  double pdf_sum{}, psr_sum{}, selected{.2}, effective{.2};
  bool upper_branch{}, linear_endpoint{};
};
// Candidate-only operation: every retry starts from the same accepted window.
// The source's 1e5 scale is retained so weak_sum has its original units.
// On an evaluation call, that call's rates are deliberately outside the window.
bool dyn711_advance_rate(const Dyn711RateState &accepted, Dyn711Clock clock,
    double dt, double pdf_rate, double psr_rate, double eta,
    double chemical_time, double flow_time, double weak_sum,
    Dyn711RateState &candidate) noexcept;

// Unnormalized products preserve the relative weights of the second spatial
// filter. This is a separate identity from the 624CF bounded-donor products.
DynamicFilterProducts dyn711_filter_products(const DynamicFilterMoments &) noexcept;
double dyn711_filter_ratio(double m_squared, double l_times_m) noexcept;
// Ordered input: mixture fraction, fuel, OH. The source prefers an admissible
// OH coefficient, then fuel, then mixture fraction, else the nearest to four.
double dyn711_select_cphi(const std::array<double, 3> &) noexcept;
double dyn711_smooth_cphi(double centre, const std::array<double, 7> &neighbors) noexcept;

} // namespace hundun::tcr::detail

namespace hundun::detail {

// Compact cell-major history. Slots per species: PDF/PSR interval rates,
// selected/effective kappa and discrete state. Three trailing slots hold Cd.
// Byte records follow global cells through the existing native Restart owner.
class DynamicTcrHistory {
public:
  void configure(PlanFingerprint model, std::size_t cells, std::size_t species,
                 double initial_cd, std::uint64_t initial_step = 0);
  std::uint64_t owned_bytes() const noexcept;
  std::size_t species() const noexcept;
  std::size_t stride() const noexcept;
  const double *accepted(std::size_t cell) const noexcept;
  double *candidate(std::size_t cell) noexcept;
  Status begin(std::uint64_t step) noexcept;
  Status seal() noexcept;
  void discard() noexcept;
  void commit() noexcept;
  RestartCellRecordsView snapshot() const noexcept;
  RestartCellRecordsView prepared_snapshot() const noexcept;
  Status restore(Span<const std::uint8_t> bytes, std::uint64_t step) noexcept;
private:
  static Status invalid() noexcept;
  static std::uint64_t get(const std::uint8_t *p) noexcept;
  static void put(std::uint8_t *p, std::uint64_t v) noexcept;
  void encode(const std::vector<double> &values, std::uint64_t step,
               std::vector<std::uint8_t> &bytes) const noexcept;
  bool valid(const std::vector<double> &values) const noexcept;
  PlanFingerprint identity_{};
  std::size_t ns_{}, stride_{};
  std::uint32_t width_{};
  std::uint64_t step_{}, candidate_step_{};
  bool preparing_{}, pending_{};
  std::vector<double> accepted_, trial_;
  std::vector<std::uint8_t> bytes_, trial_bytes_;
};

// Independent window identity: 624CF per-step rates cannot initialize dyn711
// cumulative rates. Each cell record carries the same accepted model clocks,
// allowing the generic Restart owner to redistribute complete records.
class Dyn711History {
public:
  using Rate = tcr::detail::Dyn711RateState;
  using Clock = tcr::detail::Dyn711Clock;
  void configure(PlanFingerprint model, std::size_t cells, std::size_t species,
                 double initial_cphi, std::uint64_t initial_step = 0);
  std::uint64_t owned_bytes() const noexcept;
  const Rate &accepted(std::size_t cell, std::size_t species) const noexcept;
  std::size_t cells() const noexcept;
  std::size_t species() const noexcept;
  double cphi(std::size_t cell) const noexcept;
  Clock clock() const noexcept;
  std::uint64_t statistics_calls() const noexcept;
  Status begin(std::uint64_t step) noexcept;
  Status stage_rate(std::size_t cell, std::size_t species, double dt,
      double pdf_rate, double psr_rate, double eta, double chemical_time,
      double flow_time, double weak_sum) noexcept;
  Status stage_cphi(std::size_t cell, double value) noexcept;
  Status stage_inactive(std::size_t cell) noexcept;
  Status seal() noexcept;
  void discard() noexcept;
  void commit() noexcept;
  RestartCellRecordsView snapshot() const noexcept;
  RestartCellRecordsView prepared_snapshot() const noexcept;
  Status restore(Span<const std::uint8_t> data, std::uint64_t step) noexcept;
private:
  static Status invalid() noexcept;
  static Clock clock_at(std::uint64_t calls) noexcept;
  static std::uint64_t pack(Clock c) noexcept;
  static std::uint64_t get(const std::uint8_t *p) noexcept;
  static void put(std::uint8_t *p, std::uint64_t value) noexcept;
  static double real(const std::uint8_t *p) noexcept;
  static void put_real(std::uint8_t *p, double value) noexcept;
  void encode(const std::vector<Rate> &values, const std::vector<double> &cphi,
      std::uint64_t step, std::uint64_t calls, std::vector<std::uint8_t> &bytes) const noexcept;
  static bool valid(const std::vector<Rate> &values, const std::vector<double> &cphi) noexcept;
  PlanFingerprint identity_{};
  std::size_t ns_{};
  std::uint32_t width_{};
  std::uint64_t step_{}, calls_{}, candidate_step_{}, candidate_calls_{};
  bool preparing_{}, pending_{};
  std::vector<Rate> accepted_, trial_;
  std::vector<double> cphi_, trial_cphi_;
  std::vector<std::uint8_t> staged_, cphi_staged_, inactive_, bytes_, trial_bytes_;
};

// Typed model history and its restart bytes share the native transaction.
// Staging can fail; publishing is only a pair of preallocated buffer swaps.
class ProductTcrHistory {
public:
  static constexpr std::uint32_t record_bytes = 120U;
  void configure_dyn711(PlanFingerprint model, std::size_t cells,
                         std::size_t species, double initial_cphi);
  Dyn711History *dyn711() noexcept;
  const Dyn711History *dyn711() const noexcept;
  void configure_dynamic(PlanFingerprint model, std::size_t cells,
                          std::size_t species, double initial_cd);
  DynamicTcrHistory *dynamic() noexcept;
  const DynamicTcrHistory *dynamic() const noexcept;
  void configure(PlanFingerprint model, std::size_t cells,
                 int initialization_sign);
  std::uint64_t owned_bytes() const noexcept;
  bool enabled() const noexcept;
  RestartCellRecordsView snapshot() const noexcept;
  RestartCellRecordsView prepared_snapshot() const noexcept;
  const tcr::detail::History &accepted(std::size_t cell) const noexcept;
  bool stage(std::size_t cell, const tcr::detail::Trial &trial,
             std::uint64_t step) noexcept;
  bool stage_inactive(std::size_t cell, std::uint64_t step) noexcept;
  Status seal() noexcept;
  void discard() noexcept;
  void commit() noexcept;
  Status stage_restore(const RestartImage &image) noexcept;
  // A combined V5 owner has already checked its outer model identity/format
  // and exact native clock; this still validates every typed TCR history.
  Status stage_restore_records(Span<const std::uint8_t> records,
                               std::uint64_t step) noexcept;

private:
  static Status invalid() noexcept;
  static void put(std::uint8_t *&p, std::uint64_t v, unsigned n) noexcept;
  static std::uint64_t get(const std::uint8_t *&p, unsigned n) noexcept;
  static void real(std::uint8_t *&p, double v) noexcept;
  static double real(const std::uint8_t *&p) noexcept;
  static void revision(std::uint8_t *&p, portable::Revision v) noexcept;
  static portable::Revision revision(const std::uint8_t *&p) noexcept;
  static void encode(const tcr::detail::History &h, std::uint8_t *p) noexcept;
  static bool decode(const std::uint8_t *p, tcr::detail::History &h) noexcept;
  int initialization_sign_{};
  PlanFingerprint identity_{};
  bool pending_{};
  std::unique_ptr<DynamicTcrHistory> dynamic_;
  std::unique_ptr<Dyn711History> dyn711_;
  std::vector<tcr::detail::History> accepted_, trial_;
  std::vector<std::uint8_t> accepted_bytes_, trial_bytes_;
};

// Terminal candidate state and immutable, once-integrated reactor rates.
// Rates and molecular weights use kmol/kg/s and kg/kmol, respectively.
struct Dyn711StatisticsInput {
  ConstFieldView physical_mass_fractions, pdf_rates, psr_rates, eta;
  ConstFieldView density, molecular_viscosity, velocity_gradient;
  Span<const double> molecular_weights;
  Span<const std::uint8_t> activity;
  double dt{}, weak_rate{};
};
// Cold-owned scalar statistics exchange. Source and target identities use
// global Cartesian cells, including corners and odd MPI partitions.
class DynamicTcrPlan {
public:
  Status configure(MPI_Comm comm, const CartesianGeometryPlan &geometry,
      MeshPatch patch, std::array<bool,3> periodic, std::size_t species,
      std::array<std::size_t,3> groups, std::uint64_t maximum_bytes);
  Status finish(DynamicTcrHistory &, Span<const FieldView> fields,
      ConstFieldView auxiliary, ConstFieldView density,
      Span<const std::uint8_t> activity, std::uint64_t step) noexcept;
  // Channels are mixture fraction, fuel and OH. Both physical means and
  // field0 gradient coordinates use the same dimensionless mass convention.
  // The caller stages rates from the accepted clock before this final seal.
  Status finish(Dyn711History &, const std::array<ConstFieldView,3> &means,
      const std::array<ConstFieldView,3> &gradient_coordinates,
      ConstFieldView density, Span<const std::uint8_t> activity) noexcept;
  // Collective terminal statistics. Global per-species chemical clocks and
  // local Vreman times stage the rate window; spatial finish seals it later.
  Status stage_rates(Dyn711History &, const TurbulencePlan &,
                     const Dyn711StatisticsInput &) noexcept;
  std::uint64_t owned_bytes() const noexcept;
  RemoteDonorExchangeStats stats() const noexcept;
private:
  Status agree(Status) const noexcept;
  Status exchange() noexcept;
  Status spatial_products(bool dyn711) noexcept;
  bool canonical(Int3 local, Int3 &global) const noexcept;
  Int3 neighbor(Int3 cell, unsigned axis, int direction) const noexcept;
  double coordinate(Int3 cell, unsigned axis) const noexcept;
  template<class F> void filter(Int3 c, F consume, bool backward=false) const noexcept;
  static Status invalid() noexcept;
  MPI_Comm comm_{MPI_COMM_NULL};
  int rank_{};
  const CartesianGeometryPlan *geometry_{};
  MeshPatch patch_{};
  std::array<bool,3> periodic_{};
  std::array<std::size_t,3> groups_{};
  std::size_t ns_{}, count_{};
  std::uint64_t owned_bytes_{};
  std::vector<double> storage_;
  FieldView view_{};
  RemoteDonorExchangePlan halo_;
};

} // namespace hundun::detail
