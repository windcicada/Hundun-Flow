// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <cstddef>
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace hundun::portable {

// Values only: no field, product transaction, schema or persistence format.
struct Revision {
  std::uint64_t accepted_step{};
  std::uint64_t input_revision{};
  std::uint32_t algorithm_version{1};
};
inline bool operator==(const Revision &a, const Revision &b) noexcept {
  return a.accepted_step == b.accepted_step &&
         a.input_revision == b.input_revision &&
         a.algorithm_version == b.algorithm_version;
}
inline bool operator!=(const Revision &a, const Revision &b) noexcept {
  return !(a == b);
}

enum class Status : std::uint8_t {
  success,
  invalid_input,
  identity_mismatch,
  stale_revision,
  capacity_exceeded,
  provider_failure,
  unavailable,
  conservation_failure
};

// Construct/validate identity in preparation. Existing composition and closure
// fingerprints retain their meanings; neither substitutes for asset identity.
struct GasIdentity {
  std::string mechanism_sha256;
  std::string phase;
  std::vector<std::string> species_names;
  std::vector<std::string> element_names;
  std::vector<std::uint32_t> element_counts; // species-major [Ns, Ne]
  std::vector<double> molecular_weights_kg_per_kmol;
  std::string enthalpy_reference;
  std::uint64_t composition_fingerprint{};
  std::uint64_t closure_fingerprint{};
  // Caloric representation is distinct from the formation-enthalpy origin.
  std::string thermodynamic_model;
};
inline bool same_gas_identity(const GasIdentity &a,
                              const GasIdentity &b) noexcept {
  if (&a == &b) return true;
  return a.mechanism_sha256 == b.mechanism_sha256 && a.phase == b.phase &&
         a.species_names == b.species_names &&
         a.element_names == b.element_names &&
         a.element_counts == b.element_counts &&
         a.molecular_weights_kg_per_kmol == b.molecular_weights_kg_per_kmol &&
         a.enthalpy_reference == b.enthalpy_reference &&
         a.composition_fingerprint == b.composition_fingerprint &&
         a.closure_fingerprint == b.closure_fingerprint &&
         a.thermodynamic_model == b.thermodynamic_model;
}

enum class GasStateCoordinates : std::uint8_t {
  pressure_enthalpy,
  pressure_temperature
};
struct GasQuery {
  Revision revision{};
  std::uint64_t composition_fingerprint{};
  GasStateCoordinates coordinates{GasStateCoordinates::pressure_enthalpy};
  double pressure_pa{};
  double enthalpy_j_per_kg{};
  double temperature_k{};
  const double *mass_fractions{};
  std::size_t species_count{};
};
struct GasSample {
  Revision revision{};
  std::uint64_t composition_fingerprint{};
  double pressure_pa{}, temperature_k{}, density_kg_per_m3{};
  double enthalpy_j_per_kg{}, cp_j_per_kg_k{};
  double viscosity_pa_s{}, conductivity_w_per_m_k{};
};

// Caller-owned outputs of exactly Ns elements. Prepare all HUNDUN capacity
// before querying. On failure scalar sample is unavailable and arrays must not
// be consumed. Providers report third-party allocations separately.
struct GasQueryOutput {
  GasSample sample{};
  double *diffusivities_m2_per_s{};
  double *species_enthalpies_j_per_kg{};
  double *net_mass_rates_kg_per_m3_s{};
  std::size_t capacity{};
};
// Optional immutable caloric-model description in GasIdentity species order.
// Coefficients describe the provider's effective model, including any runtime
// enthalpy-reference/continuity adjustment. No field state or sampled fit.
struct IdealGasNasa7Species {
  double molecular_weight_kg_per_kmol{};
  double temperature_switch_k{};
  std::array<double, 7> low{}, high{};
};
struct IdealGasNasa7View {
  std::uint64_t composition_fingerprint{};
  double gas_constant_j_per_kmol_k{};
  double minimum_temperature_k{}, maximum_temperature_k{};
  const IdealGasNasa7Species* species{};
  std::size_t species_count{};
};
class GasQueryProvider {
public:
  virtual ~GasQueryProvider() = default;
  virtual const GasIdentity &gas_identity() const noexcept = 0;
  virtual Status query_gas(const GasQuery &, GasQueryOutput &) noexcept = 0;
  // A missing capability never licenses replacing the provider's EOS.
  // The view remains valid for the lifetime of this provider.
  virtual IdealGasNasa7View ideal_gas_nasa7() const noexcept { return {}; }
  // True certifies an identically zero net stoichiometric row, including all reactions.
  // An unspecified provider returns false; a zero sampled rate is insufficient.
  virtual bool chemically_invariant(std::size_t) const noexcept { return false; }
  // Sample-only requests preserve array storage; consumers read only sample.
  // Providers without a specialized implementation retain the full query.
  virtual Status query_sample(const GasQuery& q, GasQueryOutput& out) noexcept {
    return query_gas(q,out);
  }
  // Mixture-averaged transport only. Supply sample and all D_k in
  // mechanism order. Enthalpy and reaction arrays may be null.
  virtual Status query_transport(const GasQuery&, GasQueryOutput&) noexcept {
    return Status::unavailable;
  }
  // Thermodynamic closure only: transport coefficients and array contents
  // are unspecified and must not be consumed. Specialized providers may omit
  // transport entirely; the fallback preserves existing provider behavior.
  virtual Status query_thermo(const GasQuery& q, GasQueryOutput& out) noexcept {
    return query_sample(q,out);
  }
  // Optional PT resample for a pressure change only. The caller certifies
  // that the previous sample came from this same provider, revision and
  // byte-identical Y. Never returns rates, transport or species outputs.
  // False means unavailable and leaves 'out' untouched. Use query_thermo.
  virtual bool try_thermo_pressure(const GasQuery&, const GasSample&,
                                   GasSample&) noexcept { return false; }
};

struct GasAdvanceQuery {
  GasQuery state{}; // PH coordinates, full composition, revision-bound
  double start_time_s{}, duration_s{};
  bool transport{true}; // viscosity and conductivity of the returned sample
};
struct GasAdvanceOutput {
  GasSample final_sample{};
  double *final_mass_fractions{};
  double *integrated_species_density_delta_kg_per_m3{};
  std::size_t capacity{};
  double completed_duration_s{};
  std::uint32_t internal_step_count{};
  double integrated_heat_release_j_per_m3{};
};
class GasAdvanceProvider {
public:
  virtual ~GasAdvanceProvider() = default;
  virtual const GasIdentity &gas_identity() const noexcept = 0;
  virtual Status advance_gas(const GasAdvanceQuery &,
                             GasAdvanceOutput &) noexcept = 0;
};

// All exchange values are interval-integrated extensive totals, new minus old.
// A parcel exchange already includes multiplicity. Deposition weight is applied
// exactly once by the cell reduction. Rates and densities are different types
// in the consuming modules and must be converted explicitly there.
struct ExchangeDelta {
  double mass_kg{};
  double momentum_kg_m_per_s[3]{};
  double thermochemical_enthalpy_j{};
  double kinetic_energy_j{};
};

} // namespace hundun::portable
