// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic.hpp"

#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace hundun::detail {

// Per-rank, single-lane provider. Public buffers use transported species
// followed by the dependent species. Provider arrays stay in mechanism order.
class GasMechanism {
 public:
  Status open(const std::filesystem::path& path,const std::string& phase,
              const std::string& digest,const std::string& closure,ThermophysicalSpec& spec);
  Status evaluate(double pressure,double temperature,Span<const double> fractions,
                  MolecularTransportState& out,double& density) noexcept;
  Status production(double pressure,double temperature,Span<const double> fractions,
                    double* source) const noexcept;
  const std::vector<double>& elements() const noexcept { return elements_; }
  const std::vector<double>& weights() const noexcept { return weights_; }
  const std::vector<double>& diffusivities() const noexcept { return diffusivities_; }

 private:
  struct Model;
  std::shared_ptr<Model> model_;
  std::vector<double> weights_,diffusivities_,elements_;
};

}  // namespace hundun::detail
