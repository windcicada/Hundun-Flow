// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "physics.hpp"
#include "portable.hpp"

#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#ifdef HUNDUN_REACTING_CANTERA
namespace Cantera { class Solution; }
namespace hundun::chemistry { struct CanteraBackendConfig; }
#endif

namespace hundun::detail {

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
                    double* source) const noexcept;
  // Copy transported fractions into caller-owned, full mechanism order.
  Status composition(Span<const double> fractions, Span<double> full) const noexcept;
  portable::GasQueryProvider* provider() const noexcept;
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
