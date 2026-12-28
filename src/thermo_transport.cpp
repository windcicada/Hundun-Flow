// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "thermo_kerosene_detail.hpp"
#include "physics.hpp"
#include "portable.hpp"

#include "thermo_input_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <type_traits>
#include <utility>

namespace hundun {
namespace {

constexpr std::uint32_t kTransportInput = 2101U;
constexpr std::uint32_t kTransportSpecies = 2102U;
constexpr std::uint32_t kTransportComposition = 2103U;
constexpr std::uint32_t kTransportTemperature = 2104U;
constexpr std::uint32_t kTransportNumerical = 2105U;
constexpr std::size_t kMaximumSpecies = 65U;
constexpr std::uint64_t kFnvOffset = UINT64_C(14695981039346656037);
constexpr std::uint64_t kFnvPrime = UINT64_C(1099511628211);
constexpr double kNasaAirPrandtl = 0.70;
constexpr std::array<double, 2U> kNasaAirMoleFraction{0.21, 0.79};
constexpr std::array<double, 2U> kNasaAirSpeciesMolecularWeight{
    31.9988, 28.0134};
constexpr std::array<double, 2U> kNasaAirCriticalPressure{49.7, 33.5};
constexpr std::array<double, 2U> kNasaAirCriticalTemperature{154.4,
                                                                    126.2};

static_assert(std::is_nothrow_move_assignable_v<TransportPlan>,
              "transport plan publication must not throw");
static_assert(sizeof(double) == sizeof(std::uint64_t) &&
                  std::numeric_limits<double>::is_iec559,
              "transport identity requires IEEE-754 binary64");

class Hash64 {
 public:
  void bytes(const void* data, std::size_t size) noexcept {
    const auto* input = static_cast<const unsigned char*>(data);
    for (std::size_t index = 0U; index < size; ++index) {
      value_ ^= static_cast<std::uint64_t>(input[index]);
      value_ *= kFnvPrime;
    }
  }

  template <class Integer>
  void integer(Integer value) noexcept {
    using Unsigned = std::make_unsigned_t<Integer>;
    Unsigned bits = static_cast<Unsigned>(value);
    for (std::size_t byte = 0U; byte < sizeof(bits); ++byte) {
      const auto part = static_cast<unsigned char>(
          (bits >> (byte * 8U)) & static_cast<Unsigned>(0xffU));
      bytes(&part, 1U);
    }
  }

  void real(double value) noexcept {
    std::uint64_t bits = 0U;
    std::memcpy(&bits, &value, sizeof(bits));
    integer(bits);
  }

  PlanFingerprint finish() const noexcept { return value_ == 0U ? 1U : value_; }

 private:
  std::uint64_t value_{kFnvOffset};
};

bool finite_positive(double value) noexcept {
  return std::isfinite(value) && value > 0.0;
}

bool composition(Span<const double> independent,
                 Span<const std::uint16_t> mapping,
                 std::size_t dependent_species, std::size_t species_count,
                 std::array<double, kMaximumSpecies>& mass_fraction) noexcept {
  if (species_count == 0U || species_count > kMaximumSpecies ||
      independent.size != mapping.size ||
      (independent.size != 0U && independent.data == nullptr)) {
    return false;
  }
  mass_fraction.fill(0.0);
  double sum = 0.0;
  for (std::size_t index = 0U; index < independent.size; ++index) {
    const double value = independent.data[index];
    const std::size_t species = mapping.data[index];
    if (!std::isfinite(value) || value < 0.0 || species >= species_count ||
        species == dependent_species || value > 1.0) {
      return false;
    }
    sum += value;
    // Match ThermodynamicsPlan's represented simplex. A major fraction can
    // round to one while a positive radical remains below its half-ULP;
    // comparing that radical with 1-sum rejects an otherwise admitted state.
    if (!std::isfinite(sum) || sum > 1.0) {
      return false;
    }
    mass_fraction[species] = value;
  }
  const double dependent = 1.0 - sum;
  if (!std::isfinite(dependent) || dependent < 0.0) {
    return false;
  }
  mass_fraction[dependent_species] = dependent;
  return true;
}

double species_cp(const std::array<std::vector<double>, 7U>& nasa_low,
                  const std::array<std::vector<double>, 7U>& nasa_high,
                  Span<const double> temperature_switch,
                  Span<const double> molecular_weight, std::size_t species,
                  double temperature,
                  double universal_gas_constant =
                      kUniversalGasConstant) noexcept {
  const auto& coefficients = temperature <= temperature_switch.data[species]
                                 ? nasa_low
                                 : nasa_high;
  double cp_over_r = coefficients[4U][species];
  for (std::size_t coefficient = 4U; coefficient-- > 0U;) {
    cp_over_r = coefficients[coefficient][species] + cp_over_r * temperature;
  }
  return universal_gas_constant * cp_over_r /
         molecular_weight.data[species];
}

// Independent implementation of the published Yoon--Thodos corresponding-
// states low-pressure gas-viscosity correlation, followed by Wilke gas-
// mixture weighting.  Tc is in K, Pc in atm, M in g/mol, the
// correlation result is in micropoise, and 1 micropoise = 1e-7 Pa s.
double nasa_air_species_viscosity(std::size_t species,
                                          double temperature) noexcept {
  const double critical_temperature =
      kNasaAirCriticalTemperature[species];
  const double critical_pressure = kNasaAirCriticalPressure[species];
  const double molecular_weight =
      kNasaAirSpeciesMolecularWeight[species];
  const double c1 =
      std::pow(critical_temperature, 1.0 / 6.0) /
      (std::sqrt(molecular_weight) *
       std::pow(critical_pressure, 2.0 / 3.0));
  const double reduced_temperature = temperature / critical_temperature;
  const double viscosity_micro_poises =
      4.610 * std::pow(reduced_temperature, 0.618) -
      2.04 * std::exp(-0.449 * reduced_temperature) +
      1.94 * std::exp(-4.058 * reduced_temperature) + 0.1;
  return viscosity_micro_poises / c1 * 1.0e-7;
}

double nasa_air_viscosity(double temperature) noexcept {
  std::array<double, 2U> viscosity{};
  for (std::size_t species = 0U; species < viscosity.size(); ++species) {
    viscosity[species] =
        nasa_air_species_viscosity(species, temperature);
  }
  double mixture = 0.0;
  for (std::size_t first = 0U; first < viscosity.size(); ++first) {
    double denominator = 0.0;
    for (std::size_t second = 0U; second < viscosity.size(); ++second) {
      const double phi =
          (1.0 / std::sqrt(8.0)) /
          std::sqrt(1.0 + kNasaAirSpeciesMolecularWeight[first] /
                              kNasaAirSpeciesMolecularWeight[second]) *
          std::pow(1.0 +
                       std::sqrt(viscosity[first] / viscosity[second]) *
                           std::pow(
                               kNasaAirSpeciesMolecularWeight[second] /
                                   kNasaAirSpeciesMolecularWeight[first],
                               0.25),
                   2.0);
      denominator += kNasaAirMoleFraction[second] * phi;
    }
    mixture += kNasaAirMoleFraction[first] * viscosity[first] /
               denominator;
  }
  return mixture;
}

double species_viscosity(Span<const double> viscosity_reference,
                         Span<const double> reference_temperature,
                         Span<const double> sutherland_temperature,
                         std::size_t species, double temperature) noexcept {
  if (reference_temperature.data[species] == 0.0) {
    return viscosity_reference.data[species];
  }
  const double reference = reference_temperature.data[species];
  const double sutherland = sutherland_temperature.data[species];
  const double ratio = temperature / reference;
  return viscosity_reference.data[species] * ratio * std::sqrt(ratio) *
         (reference + sutherland) / (temperature + sutherland);
}

double species_conductivity(
    const std::array<std::vector<double>, 7U>& nasa_low,
    const std::array<std::vector<double>, 7U>& nasa_high,
    Span<const double> temperature_switch,
    Span<const double> molecular_weight,
    Span<const double> reference_temperature, Span<const double> prandtl,
    Span<const double> constant_conductivity, std::size_t species,
    double temperature, double viscosity) noexcept {
  if (reference_temperature.data[species] == 0.0) {
    return constant_conductivity.data[species];
  }
  return viscosity *
         species_cp(nasa_low, nasa_high, temperature_switch,
                    molecular_weight, species, temperature) /
         prandtl.data[species];
}

}  // namespace

Status TransportPlan::compile(const ThermophysicalSpec& spec,
                              const ThermodynamicsPlan& thermodynamics,
                              TransportPlan& out,
                              portable::GasQueryProvider* provider) noexcept {
  const std::size_t count = spec.species.size();
  PlanFingerprint source_fingerprint = 0U;
  const Status identity_status =
      detail::thermophysical_spec_fingerprint(spec, source_fingerprint);
  if (!identity_status) return identity_status;
  if (count == 0U || count > kMaximumSpecies ||
      thermodynamics.fingerprint_ == 0U ||
      thermodynamics.source_fingerprint_ == 0U ||
      source_fingerprint != thermodynamics.source_fingerprint_ ||
      thermodynamics.inverse_molecular_weight_.size() != count ||
      thermodynamics.temperature_switch_.size() != count ||
      thermodynamics.dependent_species_ >= count ||
      thermodynamics.independent_to_species_.size() + 1U != count) {
    return {StatusCode::invalid_plan, kTransportInput};
  }
  ThermophysicalSpec canonical_spec;
  try {
    canonical_spec = spec;
  } catch (const std::bad_alloc&) {
    return {StatusCode::allocation_failure, kTransportInput};
  } catch (...) {
    return {StatusCode::invalid_plan, kTransportInput};
  }
  if (!detail::canonicalize_thermophysical_spec(canonical_spec)) {
    return {StatusCode::invalid_plan, kTransportInput};
  }
  const bool perry = reference_mixture_transport(canonical_spec.species.front().transport_law);
  std::array<std::uint8_t, kMaximumSpecies> seen{};
  seen[thermodynamics.dependent_species_] = 1U;
  for (const std::uint16_t mapped :
       thermodynamics.independent_to_species_) {
    const std::size_t index = static_cast<std::size_t>(mapped);
    if (index >= count || seen[index] != 0U) {
      return {StatusCode::invalid_plan, kTransportInput};
    }
    seen[index] = 1U;
  }
  if (!std::all_of(seen.begin(), seen.begin() + count,
                   [](std::uint8_t value) { return value == 1U; })) {
    return {StatusCode::invalid_plan, kTransportInput};
  }

  TransportPlan candidate;
  if (spec.mixture_transport) {
    // Use the same phase that consumes the reaction source. Do not build
    // Wilke pair tables for a provider-backed mixture.
    if (!provider) return {StatusCode::invalid_plan, kTransportInput};
    const auto& gas = provider->gas_identity();
    if (gas.composition_fingerprint == 0 || gas.species_names.size() != count ||
        gas.molecular_weights_kg_per_kmol.size() != count)
      return {StatusCode::invalid_plan, kTransportSpecies};
    for (std::size_t i = 0; i < count; ++i) {
      const auto& s = canonical_spec.species[i];
      const auto weight = gas.molecular_weights_kg_per_kmol[i];
      if (!s.source_cp_over_r || s.transport_law != TransportLaw::constant ||
          s.stable_name != gas.species_names[i] || !finite_positive(weight) ||
          std::abs(weight - s.molecular_weight) > 1.e-12 * s.molecular_weight)
        return {StatusCode::invalid_plan, kTransportSpecies};
    }
    try {
      candidate.independent_to_species_ = thermodynamics.independent_to_species_;
    } catch (const std::bad_alloc&) {
      return {StatusCode::allocation_failure, kTransportInput};
    } catch (...) {
      return {StatusCode::invalid_plan, kTransportInput};
    }
    candidate.dependent_species_ = thermodynamics.dependent_species_;
    candidate.minimum_temperature_ = thermodynamics.minimum_temperature_;
    candidate.maximum_temperature_ = thermodynamics.maximum_temperature_;
    candidate.provider_ = provider;
    candidate.composition_id_ = gas.composition_fingerprint;
    candidate.kernel_ = TransportKernel::mixture;
    Hash64 hash;
    hash.integer(static_cast<std::uint8_t>(candidate.kernel_));
    hash.integer(thermodynamics.fingerprint_);
    hash.integer(gas.composition_fingerprint);
    hash.bytes(gas.mechanism_sha256.data(), gas.mechanism_sha256.size());
    candidate.fingerprint_ = hash.finish();
    out = std::move(candidate);
    return {};
  }
  try {
    if (perry) {
      candidate.perry_temperature_.resize(count);
      candidate.perry_scale_.resize(count);
      if (std::any_of(canonical_spec.species.begin(), canonical_spec.species.end(), [](const auto& item) {
            return item.transport_law == TransportLaw::kerosene_vapor;
          })) candidate.kerosene_vapor_.resize(count);
    }
    candidate.molecular_weight_.resize(count);
    candidate.viscosity_reference_.resize(count);
    candidate.reference_temperature_.resize(count);
    candidate.sutherland_temperature_.resize(count);
    candidate.prandtl_.resize(count);
    candidate.conductivity_.resize(count);
    candidate.temperature_switch_.resize(count);
    candidate.molecular_weight_ratio_quarter_.resize(count * count);
    candidate.wilke_denominator_reciprocal_.resize(count * count);
    candidate.independent_to_species_ =
        thermodynamics.independent_to_species_;
    for (auto& coefficients : candidate.nasa_low_) {
      coefficients.resize(count);
    }
    for (auto& coefficients : candidate.nasa_high_) {
      coefficients.resize(count);
    }
  } catch (const std::bad_alloc&) {
    return {StatusCode::allocation_failure, kTransportInput};
  } catch (...) {
    return {StatusCode::invalid_plan, kTransportInput};
  }

  bool any_sutherland = false;
  bool nasa_air = false;
  for (std::size_t species = 0U; species < count; ++species) {
    const SpeciesThermophysicalSpec& input =
        canonical_spec.species[species];
    if (!finite_positive(input.molecular_weight) ||
        (input.transport_law != TransportLaw::nasa_air &&
         !reference_mixture_transport(input.transport_law) &&
         !finite_positive(input.viscosity_reference)) ||
        !finite_positive(input.temperature_switch) ||
        std::abs(input.molecular_weight *
                     thermodynamics.inverse_molecular_weight_[species] -
                 1.0) >
            4.0 * std::numeric_limits<double>::epsilon() ||
        input.temperature_switch !=
            thermodynamics.temperature_switch_[species]) {
      return {StatusCode::invalid_plan, kTransportSpecies};
    }
    candidate.molecular_weight_[species] = input.molecular_weight;
    candidate.viscosity_reference_[species] = input.viscosity_reference;
    candidate.temperature_switch_[species] = input.temperature_switch;
    for (std::size_t coefficient = 0U; coefficient < 7U; ++coefficient) {
      const double low = input.nasa7_low[coefficient];
      const double high = input.nasa7_high[coefficient];
      if (!std::isfinite(low) || !std::isfinite(high)) {
        return {StatusCode::invalid_plan, kTransportSpecies};
      }
      candidate.nasa_low_[coefficient][species] = low;
      candidate.nasa_high_[coefficient][species] = high;
    }

    switch (input.transport_law) {
      case TransportLaw::constant:
        if (!finite_positive(input.conductivity)) {
          return {StatusCode::invalid_plan, kTransportSpecies};
        }
        candidate.reference_temperature_[species] = 0.0;
        candidate.sutherland_temperature_[species] = 0.0;
        candidate.prandtl_[species] = 0.0;
        candidate.conductivity_[species] = input.conductivity;
        break;
      case TransportLaw::sutherland:
        if (!finite_positive(input.transport_reference_temperature) ||
            !std::isfinite(input.sutherland_temperature) ||
            input.sutherland_temperature < 0.0 ||
            !finite_positive(input.prandtl)) {
          return {StatusCode::invalid_plan, kTransportSpecies};
        }
        candidate.reference_temperature_[species] =
            input.transport_reference_temperature;
        candidate.sutherland_temperature_[species] =
            input.sutherland_temperature;
        candidate.prandtl_[species] = input.prandtl;
        candidate.conductivity_[species] = 0.0;
        any_sutherland = true;
        break;
      case TransportLaw::perry:
        candidate.perry_temperature_[species] = input.critical_temperature;
        candidate.perry_scale_[species] =
            std::sqrt(input.molecular_weight) * std::pow(input.critical_pressure, 2.0 / 3.0) /
            std::pow(input.critical_temperature, 1.0 / 6.0) * 1e-7;
        if (!finite_positive(candidate.perry_scale_[species]))
          return {StatusCode::invalid_plan, kTransportSpecies};
        candidate.reference_temperature_[species] = 0.0;
        candidate.sutherland_temperature_[species] = 0.0;
        candidate.prandtl_[species] = 0.70;
        candidate.conductivity_[species] = 0.0;
        break;
      case TransportLaw::kerosene_vapor:
        candidate.kerosene_vapor_[species] = 1U;
        candidate.perry_temperature_[species] = 1.0;
        candidate.perry_scale_[species] = 0.0;
        candidate.reference_temperature_[species] = 0.0;
        candidate.sutherland_temperature_[species] = 0.0;
        candidate.prandtl_[species] = 0.70;
        candidate.conductivity_[species] = 0.0;
        break;
      case TransportLaw::nasa_air:
        if (count != 1U || input.viscosity_reference != 0.0 ||
            input.transport_reference_temperature != 0.0 ||
            input.sutherland_temperature != 0.0 || input.prandtl != 0.0 ||
            input.conductivity != 0.0) {
          return {StatusCode::invalid_plan, kTransportSpecies};
        }
        candidate.reference_temperature_[species] = 0.0;
        candidate.sutherland_temperature_[species] = 0.0;
        candidate.prandtl_[species] = 0.0;
        candidate.conductivity_[species] = 0.0;
        nasa_air = true;
        break;
      default:
        return {StatusCode::invalid_plan, kTransportSpecies};
    }
  }

  candidate.dependent_species_ = thermodynamics.dependent_species_;
  candidate.minimum_temperature_ = thermodynamics.minimum_temperature_;
  candidate.maximum_temperature_ = thermodynamics.maximum_temperature_;
  candidate.kernel_ = perry ? TransportKernel::perry : nasa_air
                          ? TransportKernel::nasa_air
                          : (any_sutherland
                                 ? TransportKernel::sutherland_wilke
                                 : TransportKernel::constant);
  candidate.enthalpy_prandtl_ =
      (perry || nasa_air) ? kNasaAirPrandtl : 0.0;
  if (candidate.kernel_ == TransportKernel::constant) {
    try {
      candidate.constant_wilke_phi_.resize(count * count);
    } catch (const std::bad_alloc&) {
      return {StatusCode::allocation_failure, kTransportInput};
    } catch (...) {
      return {StatusCode::invalid_plan, kTransportInput};
    }
  }
  for (std::size_t first = 0U; first < count; ++first) {
    for (std::size_t second = 0U; second < count; ++second) {
      const std::size_t interaction = first * count + second;
      const double molecular_weight_ratio =
          candidate.molecular_weight_[second] /
          candidate.molecular_weight_[first];
      const double ratio_quarter =
          std::sqrt(std::sqrt(molecular_weight_ratio));
      const double denominator_reciprocal =
          1.0 / std::sqrt(8.0 * (1.0 + 1.0 / molecular_weight_ratio));
      if (!finite_positive(ratio_quarter) ||
          !finite_positive(denominator_reciprocal)) {
        return {StatusCode::invalid_plan, kTransportSpecies};
      }
      candidate.molecular_weight_ratio_quarter_[interaction] = ratio_quarter;
      candidate.wilke_denominator_reciprocal_[interaction] =
          denominator_reciprocal;
      if (candidate.kernel_ == TransportKernel::constant) {
        const double numerator =
            1.0 +
            std::sqrt(candidate.viscosity_reference_[first] /
                      candidate.viscosity_reference_[second]) *
                ratio_quarter;
        const double phi =
            numerator * numerator * denominator_reciprocal;
        if (!finite_positive(phi)) {
          return {StatusCode::invalid_plan, kTransportSpecies};
        }
        candidate.constant_wilke_phi_[interaction] = phi;
      }
    }
  }
  Hash64 hash;
  hash.integer(static_cast<std::uint8_t>(candidate.kernel_));
  hash.integer(thermodynamics.fingerprint_);
  hash.integer(static_cast<std::uint64_t>(count));
  hash.integer(static_cast<std::uint64_t>(candidate.dependent_species_));
  hash.real(candidate.minimum_temperature_);
  hash.real(candidate.maximum_temperature_);
  hash.real(candidate.enthalpy_prandtl_);
  hash.integer(static_cast<std::uint64_t>(
      candidate.constant_wilke_phi_.size()));
  for (std::size_t first = 0U; first < count; ++first) {
    for (std::size_t second = 0U; second < count; ++second) {
      const std::size_t interaction = first * count + second;
      hash.real(candidate.molecular_weight_ratio_quarter_[interaction]);
      hash.real(candidate.wilke_denominator_reciprocal_[interaction]);
      if (candidate.kernel_ == TransportKernel::constant) {
        hash.real(candidate.constant_wilke_phi_[interaction]);
      }
    }
  }
  for (std::size_t species = 0U; species < count; ++species) {
    if (perry) {
      hash.real(candidate.perry_temperature_[species]);
      hash.real(candidate.perry_scale_[species]);
    }
    hash.real(candidate.molecular_weight_[species]);
    hash.real(candidate.viscosity_reference_[species]);
    hash.real(candidate.reference_temperature_[species]);
    hash.real(candidate.sutherland_temperature_[species]);
    hash.real(candidate.prandtl_[species]);
    hash.real(candidate.conductivity_[species]);
    hash.real(candidate.temperature_switch_[species]);
    for (std::size_t coefficient = 0U; coefficient < 7U; ++coefficient) {
      hash.real(candidate.nasa_low_[coefficient][species]);
      hash.real(candidate.nasa_high_[coefficient][species]);
    }
  }
  for (const std::uint16_t mapped : candidate.independent_to_species_) {
    hash.integer(mapped);
  }
  if (!candidate.kerosene_vapor_.empty()) {
    constexpr char model[] = "kerosene-vapor-viscosity-v1";
    hash.bytes(model, sizeof(model) - 1U);
    for (auto value : candidate.kerosene_vapor_) hash.integer(value);
  }
  candidate.fingerprint_ = hash.finish();
  out = std::move(candidate);
  return {};
}

Status TransportPlan::evaluate(
    double temperature, Span<const double> independent_mass_fractions,
    MolecularTransportState& out) const noexcept {
  const std::size_t count = molecular_weight_.size();
  if (!finite_positive(temperature) || temperature < minimum_temperature_ ||
      temperature > maximum_temperature_) {
    return {StatusCode::numerical_failure, kTransportTemperature};
  }
  if (kernel_ == TransportKernel::mixture) {
    const auto n = independent_to_species_.size() + 1U;
    if (!provider_ || n > kMaximumSpecies || dependent_species_ >= n)
      return {StatusCode::invalid_plan, kTransportInput};
    std::array<double, kMaximumSpecies> y;
    if (!composition(independent_mass_fractions,
                     {independent_to_species_.data(), n - 1U},
                     dependent_species_, n, y))
      return {StatusCode::numerical_failure, kTransportComposition};

    // Only mu(T,Y) and lambda(T,Y) of the dilute ideal gas are consumed.
    // The reference pressure is never used for the EOS or diffusivity.
    portable::GasQuery query{{0, 1, 1}, composition_id_,
        portable::GasStateCoordinates::pressure_temperature,
        101325., 0., temperature, y.data(), n};
    std::array<double, 3U * kMaximumSpecies> scratch;
    portable::GasQueryOutput result{{}, scratch.data(), scratch.data() + n,
                                   scratch.data() + 2U * n, n};
    if (provider_->query_sample(query, result) != portable::Status::success ||
        result.sample.composition_fingerprint != composition_id_ ||
        !finite_positive(result.sample.viscosity_pa_s) ||
        !finite_positive(result.sample.conductivity_w_per_m_k))
      return {StatusCode::numerical_failure, kTransportNumerical};
    out = {result.sample.viscosity_pa_s, result.sample.conductivity_w_per_m_k};
    return {};
  }
  if (count == 0U || count > kMaximumSpecies ||
      viscosity_reference_.size() != count ||
      reference_temperature_.size() != count ||
      sutherland_temperature_.size() != count || prandtl_.size() != count ||
      conductivity_.size() != count || temperature_switch_.size() != count ||
      molecular_weight_ratio_quarter_.size() != count * count ||
      wilke_denominator_reciprocal_.size() != count * count ||
      constant_wilke_phi_.size() !=
          (kernel_ == TransportKernel::constant ? count * count : 0U) ||
      perry_temperature_.size() != (kernel_ == TransportKernel::perry ? count : 0U) ||
      perry_scale_.size() != perry_temperature_.size() ||
      (!kerosene_vapor_.empty() && kerosene_vapor_.size() != count) ||
      independent_to_species_.size() + 1U != count ||
      dependent_species_ >= count) {
    return {StatusCode::invalid_plan, kTransportInput};
  }

  std::array<double, kMaximumSpecies> mass_fraction{};
  if (!composition(independent_mass_fractions,
                   {independent_to_species_.data(),
                    independent_to_species_.size()},
                   dependent_species_, count, mass_fraction)) {
    return {StatusCode::numerical_failure, kTransportComposition};
  }

  if (kernel_ == TransportKernel::nasa_air) {
    const double viscosity = nasa_air_viscosity(temperature);
    const double cp = species_cp(
        nasa_low_, nasa_high_,
        {temperature_switch_.data(), temperature_switch_.size()},
        {molecular_weight_.data(), molecular_weight_.size()}, 0U,
        temperature, kNasaAirUniversalGasConstant);
    const double conductivity =
        cp * viscosity / kNasaAirPrandtl;
    if (!finite_positive(viscosity) || !finite_positive(cp) ||
        !finite_positive(conductivity)) {
      return {StatusCode::numerical_failure, kTransportNumerical};
    }
    out = {viscosity, conductivity};
    return {};
  }

  std::array<double, kMaximumSpecies> mole_fraction{};
  std::array<double, kMaximumSpecies> viscosity{};
  std::array<double, kMaximumSpecies> conductivity{};
  double mole_sum = 0.0;
  double mixture_cp = 0.0;
  const bool perry = kernel_ == TransportKernel::perry;
  for (std::size_t species = 0U; species < count; ++species) {
    const double moles = mass_fraction[species] / molecular_weight_[species];
    const double reduced = perry ? temperature / perry_temperature_[species] : 0.0;
    const bool kerosene = !kerosene_vapor_.empty() && kerosene_vapor_[species];
    const double mu = kerosene ? detail::kerosene_vapor_viscosity(temperature) : perry ?
        (4.610 * std::pow(reduced, 0.618) - 2.04 * std::exp(-0.449 * reduced) +
         1.94 * std::exp(-4.058 * reduced) + 0.1) * perry_scale_[species] : species_viscosity(
        {viscosity_reference_.data(), viscosity_reference_.size()},
        {reference_temperature_.data(), reference_temperature_.size()},
        {sutherland_temperature_.data(), sutherland_temperature_.size()},
        species, temperature);
    const double cp = perry ? species_cp(
        nasa_low_, nasa_high_, {temperature_switch_.data(), temperature_switch_.size()},
        {molecular_weight_.data(), molecular_weight_.size()}, species, temperature) : 0.0;
    const double lambda = perry ? mu * cp / enthalpy_prandtl_ : species_conductivity(
        nasa_low_, nasa_high_,
        {temperature_switch_.data(), temperature_switch_.size()},
        {molecular_weight_.data(), molecular_weight_.size()},
        {reference_temperature_.data(), reference_temperature_.size()},
        {prandtl_.data(), prandtl_.size()},
        {conductivity_.data(), conductivity_.size()}, species, temperature,
        mu);
    if (!std::isfinite(moles) || moles < 0.0 || !finite_positive(mu) ||
        !finite_positive(lambda)) {
      return {StatusCode::numerical_failure, kTransportNumerical};
    }
    mole_fraction[species] = moles;
    viscosity[species] = mu;
    conductivity[species] = lambda;
    mole_sum += moles;
    if (perry) mixture_cp += mass_fraction[species] * cp;
  }
  if (!finite_positive(mole_sum)) {
    return {StatusCode::numerical_failure, kTransportComposition};
  }
  for (std::size_t species = 0U; species < count; ++species) {
    mole_fraction[species] /= mole_sum;
  }

  double mixture_viscosity = 0.0;
  double mixture_conductivity = 0.0;
  if (kernel_ == TransportKernel::constant) {
    for (std::size_t first = 0U; first < count; ++first) {
      if (mole_fraction[first] == 0.0) continue;
      double wilke_denominator = 0.0;
      for (std::size_t second = 0U; second < count; ++second) {
        wilke_denominator +=
            mole_fraction[second] *
            constant_wilke_phi_[first * count + second];
      }
      if (!finite_positive(wilke_denominator)) {
        return {StatusCode::numerical_failure, kTransportNumerical};
      }
      mixture_viscosity +=
          mole_fraction[first] * viscosity[first] / wilke_denominator;
      mixture_conductivity +=
          mole_fraction[first] * conductivity[first] / wilke_denominator;
    }
  } else {
    for (std::size_t first = 0U; first < count; ++first) {
      // Absent species contribute exactly zero to Wilke mixing. Keep every
      // nonzero trace and the original summation order of active species.
      // Species material data above are still evaluated and validated.
      if (mole_fraction[first] == 0.0) continue;
      double wilke_denominator = 0.0;
      for (std::size_t second = 0U; second < count; ++second) {
        if (mole_fraction[second] == 0.0) continue;
        const std::size_t interaction = first * count + second;
        const double numerator =
            1.0 + std::sqrt(viscosity[first] / viscosity[second]) *
                      molecular_weight_ratio_quarter_[interaction];
        const double phi = numerator * numerator *
                           wilke_denominator_reciprocal_[interaction];
        wilke_denominator += mole_fraction[second] * phi;
      }
      if (!finite_positive(wilke_denominator)) {
        return {StatusCode::numerical_failure, kTransportNumerical};
      }
      mixture_viscosity +=
          mole_fraction[first] * viscosity[first] / wilke_denominator;
      // Generic conductivity shares the Wilke weights; Perry uses the
      // mass-weighted heat capacity and the common enthalpy Prandtl number.
      if (!perry) mixture_conductivity +=
          mole_fraction[first] * conductivity[first] / wilke_denominator;
    }
  }
  if (perry)
    mixture_conductivity = mixture_cp * mixture_viscosity / enthalpy_prandtl_;
  if (!finite_positive(mixture_viscosity) ||
      !finite_positive(mixture_conductivity)) {
    return {StatusCode::numerical_failure, kTransportNumerical};
  }
  out = {mixture_viscosity, mixture_conductivity};
  return {};
}

Status TransportPlan::effective_enthalpy_transport(
    double molecular_viscosity, double effective_viscosity,
    double heat_capacity, double& conductivity,
    double& enthalpy_diffusivity) const noexcept {
  if (!has_effective_enthalpy_transport() ||
      enthalpy_prandtl_ != kNasaAirPrandtl) {
    return {StatusCode::invalid_plan, kTransportInput};
  }
  if (!finite_positive(molecular_viscosity) ||
      !finite_positive(effective_viscosity) ||
      effective_viscosity < molecular_viscosity ||
      !finite_positive(heat_capacity)) {
    return {StatusCode::numerical_failure, kTransportNumerical};
  }
  const double candidate_diffusivity =
      effective_viscosity / enthalpy_prandtl_;
  const double candidate_conductivity =
      heat_capacity * candidate_diffusivity;
  if (!finite_positive(candidate_diffusivity) ||
      !finite_positive(candidate_conductivity)) {
    return {StatusCode::numerical_failure, kTransportNumerical};
  }
  conductivity = candidate_conductivity;
  enthalpy_diffusivity = candidate_diffusivity;
  return {};
}

}  // namespace hundun
