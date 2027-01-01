// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chemistry.hpp"
#include "chem_activation.hpp"
#include "combustion.hpp"
#include "portable.hpp"

#include <filesystem>

#include <cstddef>
#include <memory>
#include <string_view>

namespace hundun::detail { class GasPhase; class GasMechanism; }

namespace hundun::chemistry {
namespace detail { struct KeroseneRates; }

// Backend-local values, not a product case schema. No flow/field/checkpoint
// state.
struct CanteraMechanismConfig final {
  std::filesystem::path file;
  std::string sha256;
  std::string phase;
};
struct ChemistrySolverConfig final {
  double relative_tolerance{};
  double absolute_tolerance{};
  int maximum_internal_steps{};
  bool molar_reference_controls{};
  // COAST split: integrate Y/W at the interval-start temperature and density.
  // Without molar_reference_controls, transform configured Y tolerances to Y/W.
  bool fixed_material_interval{};
  bool mass_tolerances{}; // Keep the material closure but apply case tolerances in Y.
};
// Validated phase-order rates for a fixed-temperature material interval.
// The shared library is immutable. Each workspace owns its coefficient table.
struct MaterialRates final {
  // Phase order. Rate coordinates are T [K], C and total [kmol/m3],
  // and wdot [kmol/m3/s]. Thermal outputs are cp [J/(kg K)] and h [J/kg].
  using Kinetics = int (*)(double, const double*, double*, double);
  using Thermal = int (*)(double, double*, double*);
  using Prepare = int (*)(double, const double*, double*);
  using Evaluate = int (*)(const double*, const double*, double, double*);
  std::shared_ptr<void> library;
  Kinetics kinetics{};
  Thermal thermal{};
  Prepare prepare{};
  Evaluate evaluate{};
  std::string phase, mechanism_sha256, key, binary_sha256;
  std::vector<std::string> species;
  std::vector<double> molecular_weights;
  std::size_t reactions{};
};
struct CanteraBackendConfig final {
  CanteraMechanismConfig mechanism;
  ChemistrySolverConfig chemistry;
  std::vector<std::string> species_names;
  bool continuous_enthalpy{false};
  // Zero uses the mechanism interval. An explicit pair uses the case's
  // thermodynamic admission interval with the same source polynomials.
  double minimum_temperature{};
  double maximum_temperature{};
  std::shared_ptr<const MaterialRates> rates;
  std::size_t dependent{static_cast<std::size_t>(-1)};
};

// Runtime/pool construction may throw. Each backend owns one exclusive lane;
// the pool must outlive its backends. No method publishes product state.
// Thermodynamic/transport errors throw; integrate also returns typed failures.
// Vector allocation can throw and must be contained by the eventual caller.
class CanteraBackend;
class CanteraWorkspacePool;

class CanteraBackendRuntime final {
public:
  explicit CanteraBackendRuntime(const CanteraBackendConfig &);
  ~CanteraBackendRuntime() noexcept;
  CanteraBackendRuntime(const CanteraBackendRuntime &) = delete;
  CanteraBackendRuntime &operator=(const CanteraBackendRuntime &) = delete;

  const CompositionIdentity &composition() const noexcept;
  std::string_view mechanism_sha256() const noexcept;
  std::string_view mechanism_phase() const noexcept;
  // A static model label, also suitable for a detached plan summary.
  std::string_view reaction_model() const noexcept;

private:
  bool matches(const CanteraBackendConfig &) const;
  struct Impl;
  std::unique_ptr<Impl> impl_;
  friend class CanteraWorkspacePool;
  friend class CanteraBackend;
  friend std::unique_ptr<CanteraBackend>
  make_cantera_backend(const CanteraBackendConfig &, CanteraWorkspacePool &);
};

class CanteraWorkspacePool final {
public:
  CanteraWorkspacePool(std::shared_ptr<const CanteraBackendRuntime>,
                       std::size_t workspace_count);
  ~CanteraWorkspacePool() noexcept;
  CanteraWorkspacePool(const CanteraWorkspacePool &) = delete;
  CanteraWorkspacePool &operator=(const CanteraWorkspacePool &) = delete;

  std::size_t workspace_count() const noexcept;
  bool workspaces_are_distinct() const noexcept;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
  friend class CanteraBackend;
  friend std::unique_ptr<CanteraBackend>
  make_cantera_backend(const CanteraBackendConfig &, CanteraWorkspacePool &);
};

class CanteraBackend final : public ThermodynamicsService,
                             public TransportPropertyService,
                             public ChemistryBackend,
                             public portable::GasQueryProvider,
                             public portable::GasAdvanceProvider {
public:
  ~CanteraBackend() override;
  CanteraBackend(const CanteraBackend &) = delete;
  CanteraBackend &operator=(const CanteraBackend &) = delete;

  std::size_t lane_index() const noexcept;
  const portable::GasIdentity &gas_identity() const noexcept override;
  portable::IdealGasNasa7View ideal_gas_nasa7() const noexcept override;
  bool chemically_invariant(std::size_t) const noexcept override;
  portable::Status query_gas(const portable::GasQuery &,
                             portable::GasQueryOutput &) noexcept override;
  // Scalar transport and mixture diffusivities only. Does not evaluate
  // chemistry or write species enthalpy/rate buffers.
  portable::Status query_transport(const portable::GasQuery &,portable::GasQueryOutput &) noexcept override;
  // Mass production [kg/(m^3 s)] only. No diffusivity or enthalpy arrays.
  portable::Status query_rates(const portable::GasQuery &,portable::GasQueryOutput &) noexcept;
  portable::Status query_sample(const portable::GasQuery &,portable::GasQueryOutput &) noexcept override;
  portable::Status query_thermo(const portable::GasQuery &,portable::GasQueryOutput &) noexcept override;
  bool try_thermo_pressure(const portable::GasQuery&, const portable::GasSample&,
                           portable::GasSample&) noexcept override;
  const combustion::ChemistryIdentity &closure_identity() const noexcept;
  portable::Status advance_gas(const portable::GasAdvanceQuery &,
                               portable::GasAdvanceOutput &) noexcept override;
  const CompositionIdentity &composition() const noexcept override;
  ThermodynamicProperties evaluate(const ThermochemicalPoint &) const override;
  TransportProperties evaluate(const ThermochemicalPoint &,
                               const ThermodynamicProperties &) const override;
  ChemistryIntervalReport integrate(const ChemistryIntervalRequest &) override;

private:
  struct Impl;
  explicit CanteraBackend(std::unique_ptr<Impl>) noexcept;
  friend class hundun::detail::GasPhase;
  friend class hundun::detail::GasMechanism;
  bool bind_volume_rates();
  bool kerosene_four_step() const noexcept;
  portable::Status advance_conditioned(const portable::GasAdvanceQuery&,
                                       portable::GasAdvanceOutput&,const ReactionRange*) noexcept;
  enum class Query { full, transport, sample, thermo, rates };
  portable::Status query_impl(const portable::GasQuery &,portable::GasQueryOutput &,Query,
                              detail::KeroseneRates* = nullptr) noexcept;
  std::unique_ptr<Impl> impl_;
  friend std::unique_ptr<CanteraBackend>
  make_cantera_backend(const CanteraBackendConfig &, CanteraWorkspacePool &);
};

std::unique_ptr<CanteraBackend>
make_cantera_backend(const CanteraBackendConfig &, CanteraWorkspacePool &);

} // namespace hundun::chemistry
