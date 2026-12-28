// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_gas_detail.hpp"
#include "supersonic_step.hpp"

namespace hundun::detail {

struct GasTolerances {
  double relative{1.e-9},absolute{1.e-15};
  int steps{5000};
};

class GasReaction {
 public:
  static constexpr double minimum_k=600., maximum_k=3200.;
  Status prepare(const GasMechanism& model,GasTolerances controls);
  Status integrate(const SupersonicGas& gas,const GasGrid& grid,const GasConserved* source,
                   GasConserved* target,std::size_t count,double dt,GasStepReport& step) noexcept;
  // Optional net source per species, including the closure, in kg/(m3 s).
  Status heat_rate(const SupersonicGas& gas,const GasPrimitive& q,double& watts_m3,
                   Span<double> net={}) const noexcept;

 private:
  struct Reactor;
  std::shared_ptr<Reactor> reactor_;
};

}  // namespace hundun::detail
