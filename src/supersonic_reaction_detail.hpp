// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_activation.hpp"
#include "chem_material_detail.hpp"
#include "supersonic_step.hpp"

#include <cstdint>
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

struct ReactionInput {
  ReactionRange range{};
  bool min_explicit{},max_explicit{};
  unsigned progress{}; // Zero for BDF, otherwise the maximum number of equal substeps.
};

// Last integrate call, not cumulative. Excludes inactive, stationary,
// donor and cached states. Rejected probe RHS already count in evaluations.
struct ProgressWork {
  std::uint64_t checked{};   // Fresh, active nonzero intervals screened.
  std::uint64_t accepted{};  // Committed progress endpoints.
  std::uint64_t retried{};   // Failed probes that evaluated internal stages.
  std::uint64_t extra_rhs{}; // Failed stage calls including the seed restore.
};

// Optional local diagnostics. A negative field denotes setup before a
// field was selected. Populated only on a rejected integration.
struct ReactionRejection {
  const char* cause{};
  int field{-1};
  std::uint64_t hits{};
};

class GasReaction {
 public:
  const ReactionRange& range() const noexcept { return input_.range; }
  bool enabled(double t) const noexcept { return range().enabled(t); }
  bool min_explicit() const noexcept { return input_.min_explicit; }
  bool max_explicit() const noexcept { return input_.max_explicit; }
  bool from_restart() const noexcept { return from_restart_; }

  // Restore the recorded endpoint convention before evaluating any sources.
  // An explicit temperature in the case must agree with the stored value.
  bool bind_restart_range(ReactionRange stored) noexcept {
    if(!stored.valid() || (min_explicit() && stored.minimum_k!=range().minimum_k) ||
       (max_explicit() && stored.maximum_k!=range().maximum_k)) return false;
    input_.range=stored;
    from_restart_=true;
    return true;
  }
  Status prepare(const GasMechanism& model,GasTolerances controls,
                 std::optional<double> mixing=std::nullopt,double max_mixing_step_s=0.,
                 ReactionInput input={});
  // Complete constant-volume integrations shared in the last successful batch.
  std::uint64_t reused_intervals() const noexcept { return reused_intervals_; }
  bool progress() const noexcept { return input_.progress!=0; }
  const char* integrator() const noexcept { return integrator_name(input_.progress); }
  ProgressWork progress_work() const noexcept { return progress_work_; }
  bool pasr() const noexcept { return mixing_.has_value(); }
  double coefficient() const noexcept { return mixing_.value_or(0.); }
  Status integrate(const SupersonicGas& gas,const GasGrid& grid,const GasConserved* source,
                   GasConserved* target,std::size_t count,double dt,GasStepReport& step,
                   Span<const double> volumes={},Span<const double> eddy={},
                   std::size_t fields_per_cell=1,ReactionWindow* window=nullptr,
                   ReactionRejection* rejection=nullptr) noexcept;
  // Optional net source per species, including the closure, in kg/(m3 s).
  Status heat_rate(const SupersonicGas& gas,const GasPrimitive& q,double& watts_m3,
                   Span<double> net={},ReactionSite site={},ReactionRate* raw=nullptr) const noexcept;

 private:
  ReactionInput input_{};
  ProgressWork progress_work_{};
  bool from_restart_{};
  std::optional<double> mixing_;
  double max_mixing_step_s_{};
  std::uint64_t reused_intervals_{};
  struct Reactor;
  std::shared_ptr<Reactor> reactor_;
};

}  // namespace hundun::detail
