// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "physics.hpp"
#include "portable.hpp"

#include <filesystem>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#ifdef HUNDUN_REACTING_CANTERA
namespace Cantera { class Solution; }
namespace hundun::chemistry { struct CanteraBackendConfig; }
#endif

namespace hundun::chemistry::detail { struct KeroseneRates; }

namespace hundun::detail {

// Non-owning view of one plan-owned gas phase. Transport, droplet
// exchange and balance writers need the gas, not a chemical integrator.
// independent maps transported scalars to mechanism slots.
struct GasPhaseView {
  portable::GasQueryProvider* query{};
  const portable::GasIdentity* identity{};
  Span<const std::size_t> independent{};
  std::size_t closure{SIZE_MAX};

  explicit operator bool() const noexcept {
    return query && identity && independent.data && independent.size>0 &&
           identity->species_names.size()==independent.size+1 && closure<=independent.size;
  }
  // Solver order on entry and return. Both full-length scratch spans
  // are owned by the caller and are in mechanism order.
  Status sample_diffusion(double p, double t, Span<const double> independent_y,
                          Span<double> mass, Span<double> raw_d, Span<double> ordered_d,
                          portable::GasSample& sample) const noexcept;
  std::size_t transport_slot(std::size_t mechanism_slot) const noexcept {
    if(!*this) return SIZE_MAX;
    if(mechanism_slot==closure) return independent.size;
    for(std::size_t i=0;i<independent.size;++i)
      if(independent.data[i]==mechanism_slot) return i;
    return SIZE_MAX;
  }
};

// Controls shared by new reacting gas decks, independent of reactor
// constraint. Older native reaction types retain their own defaults.
struct GasTolerances {
  double relative{1.e-9},absolute{1.e-15};
  int steps{5000};
  bool valid() const noexcept {
    return relative>0. && relative<1. && absolute>0. && absolute<1. && steps>0;
  }
  bool defaults() const noexcept {
    const GasTolerances d;
    return relative==d.relative && absolute==d.absolute && steps==d.steps;
  }
};

#ifdef HUNDUN_REACTING_CANTERA
// Bind the original species order and dependent species once, before any
// solver-specific thermal convention or reactor constraint is applied.
std::shared_ptr<Cantera::Solution> open_phase(chemistry::CanteraBackendConfig& config,
                                              const std::string& closure);
#endif

struct ProgressPlan;

// The policy is part of the endpoint cache key. Keep the two JL4
// values (also their substep counts) and the BDF default unchanged.
inline constexpr unsigned kerosene_short=2u;
inline unsigned progress_limit(std::string_view name) noexcept {
  return name=="jl4_progress"?1u:name=="jl4_substeps"?4u:
         name=="kerosene_short"?kerosene_short:0u;
}
inline const char* integrator_name(unsigned policy) noexcept {
  return policy==1?"jl4_progress":policy==4?"jl4_substeps":
         policy==kerosene_short?"kerosene_short":"cvode_bdf";
}

// Per-rank, single-lane provider. Public buffers use transported species
// followed by the dependent species. Provider arrays stay in mechanism order.
class GasMechanism {
 public:
  Status open(const std::filesystem::path& path,const std::string& phase,
              const std::string& digest,const std::string& closure,ThermophysicalSpec& spec);
  // Ideal-gas state only. Does not evaluate rates or transport.
  Status sample(double pressure,double temperature,Span<const double> fractions,
                portable::GasSample& out) noexcept;
  // The film and mixture-averaged mass flux need all D_k. A Schmidt
  // closure needs only dynamic viscosity, conductivity and density.
  Status evaluate(double pressure,double temperature,Span<const double> fractions,
                  MolecularTransportState& out,double& density,bool with_diffusion=true) noexcept;
  Status production(double pressure,double temperature,Span<const double> fractions,
                    double* source,chemistry::detail::KeroseneRates* columns=nullptr) const noexcept;
  // Copy transported fractions into caller-owned, full mechanism order.
  Status composition(Span<const double> fractions, Span<double> full) const noexcept;
  bool planned_rates() const noexcept;
  bool kerosene_four_step() const noexcept;
  const ProgressPlan* progress_plan() const noexcept;
  portable::GasQueryProvider* provider() const noexcept;
  GasPhaseView phase_view() const noexcept;
  const std::vector<std::string>& names() const noexcept { return names_; }
  const std::vector<double>& elements() const noexcept { return elements_; }
  const std::vector<std::string>& element_names() const noexcept { return element_names_; }
  const std::vector<double>& reference_h() const noexcept { return reference_h_; }
  double reference_temperature() const noexcept { return reference_temperature_; }
  const std::vector<double>& weights() const noexcept { return weights_; }
  const std::vector<double>& diffusivities() const noexcept { return diffusivities_; }

 private:
  struct Model;
  std::shared_ptr<Model> model_;
  std::vector<std::string> names_,element_names_;
  std::vector<double> reference_h_;
  double reference_temperature_{};
  std::vector<double> weights_,diffusivities_,elements_;
};

}  // namespace hundun::detail
