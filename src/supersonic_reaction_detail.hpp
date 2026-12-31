// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_material_detail.hpp"
#include "supersonic_step.hpp"

#include <optional>

namespace hundun::detail {

class ReactionWindow;

struct ReactionSite {
  const GasTransport* transport{};
  double volume{},density{},eddy{};  // m3, kg/m3, Pa s
};
struct ReactionRate {
  double finite_rate{},fraction{};   // W/m3 before closure, dimensionless
};

class GasReaction {
 public:
  static constexpr double minimum_k=600., maximum_k=3200.;
  static constexpr bool enabled(double t) noexcept {
    return t>=minimum_k && t<=maximum_k;
  }
  Status prepare(const GasMechanism& model,GasTolerances controls,
                 std::optional<double> mixing=std::nullopt,double max_mixing_step_s=0.);
  // Complete constant-volume integrations shared in the last successful batch.
  std::uint64_t reused_intervals() const noexcept { return reused_intervals_; }
  bool pasr() const noexcept { return mixing_.has_value(); }
  double coefficient() const noexcept { return mixing_.value_or(0.); }
  Status integrate(const SupersonicGas& gas,const GasGrid& grid,const GasConserved* source,
                   GasConserved* target,std::size_t count,double dt,GasStepReport& step,
                   Span<const double> volumes={},Span<const double> eddy={},
                   std::size_t fields_per_cell=1,ReactionWindow* window=nullptr) noexcept;
  // Optional net source per species, including the closure, in kg/(m3 s).
  Status heat_rate(const SupersonicGas& gas,const GasPrimitive& q,double& watts_m3,
                   Span<double> net={},ReactionSite site={},ReactionRate* raw=nullptr) const noexcept;

 private:
  std::optional<double> mixing_;
  double max_mixing_step_s_{};
  std::uint64_t reused_intervals_{};
  struct Reactor;
  std::shared_ptr<Reactor> reactor_;
};

}  // namespace hundun::detail
