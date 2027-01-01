// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_guard_detail.hpp"

#include <algorithm>
#include <cmath>

namespace hundun::detail {

// Eligibility checks for three consecutive midpoint intervals. All inputs
// are collective maxima from ONE state. No MPI, geometry or field storage.
// The caller retains the macro time, actual sound speed and all original
// pressure, material, aperture and source acceptance tests.
class IntervalGuard {
public:
  // Conservative cap on the full-step signal for this particular
  // three-segment split. It does not replace the aperture/transport
  // restrictions or the tests at the physical segment endpoints.
  static constexpr double envelope=1.35;
  enum Point : unsigned { initial,u0,w1,v1,w2,v2,w3,v3,source,done };

  // x is the complete, reduced OpeningStep::peak from a fresh passive
  // audit. Outside the audited configuration return zero (use the old
  // integrator and its old limit). This never chooses the algorithm.
  [[nodiscard]] static double proposal(const PressureWindow& window,
                                       const BlockRates& rate,const double* x,
                                       double cfl,double ceiling) noexcept {
    using O=OpeningStep;
    if(!window.imex || window.hybrid || !x ||
       !(window.frequency_hz>=0. && std::isfinite(window.frequency_hz)) ||
       !positive(cfl) || !positive(ceiling) ||
       !positive(rate.full) || !positive(rate.wave) ||
       !nonnegative(rate.transport) || !nonnegative(rate.diffusion) ||
       rate.guard!=imex::unclassified) return 0.;
    for(int i=0;i<O::count;++i) if(!nonnegative(x[i])) return 0.;
    if(!x[O::trigger] || !x[O::supply] || O::veto(x) || x[O::passive_veto] ||
       !(x[O::ring]>0. && x[O::ring]<=rate.full)) return 0.;
    const double band=x[O::ring_wave]+x[O::ring_diffusion];
    const double bound=std::max(rate.wave+rate.diffusion,x[O::wave_excess]+rate.transport);
    if(!positive(band) || !positive(bound) || band<x[O::ring] || bound<rate.full) return 0.;
    const double c=std::min(.42,cfl);
    // Keep the macro aperture/transport tests. Gamma is the old trust
    // bound retained as an extra ceiling; the new implicit time is H/6.
    const double limit=std::min({envelope/bound,envelope/rate.full,
        1./band,c/(ark::gamma_ark*band),c/(ark::gamma_ark*rate.full),
        3./rate.full,6.*c/rate.full});
    if(!positive(limit)) return 0.;
    return window.step(std::min(ceiling,std::nextafter(limit,0.)),
                       rate.transport,cfl);
  }

  // New object per attempt. Never allow a failed attempt to resume.
  [[nodiscard]] bool begin(const PressureWindow& window,
                           const BlockRates& rate,const double* x,double cfl,
                           double ceiling,double H) noexcept {
    if(started_ || !positive(H) ||
       !(H<=proposal(window,rate,x,cfl,ceiling))) return fail();
    started_=true;
    cfl_=cfl;
    return audit(initial,H*rate.full,H*rate.transport,H*x[OpeningStep::ring],
                 rate.guard,false) && close(initial);
  }

  // Provisional inner residual. The argument is H times the measured
  // rate, never the subinterval CFL. It confers no permission to commit.
  [[nodiscard]] bool raw(double full,double flow,double guard) noexcept {
    pending_=false;
    const double c=std::min(.42,cfl_);
    if(!started_ || failed_ || next_>=done || guard!=imex::unclassified ||
       !positive(full) || !nonnegative(flow) || full>envelope ||
       !PressureWindow::transport_ok(flow) || flow>cfl_ ||
       full/3.>1. || full/6.>c || ark::gamma_ark*full>c) return fail();
    return true;
  }

  // Only a complete physical evaluation may arm close(). veto must be
  // independently reduced, never inferred from guard==unclassified.
  // A failed full trial or changed direction rejects the whole attempt.
  [[nodiscard]] bool audit(Point point,double full,double flow,double ring,
                           double guard,bool veto) noexcept {
    if(point!=next_ || veto || !positive(ring) || !raw(full,flow,guard) ||
       !OpeningStep::accepts(true,ring,flow,cfl_)) return fail();
    pending_=true;
    return true;
  }

  // For a midpoint call only AFTER pressure_sweeps and the physical
  // budget have passed. A fresh full audit is required after every inner.
  [[nodiscard]] bool close(Point point) noexcept {
    if(!pending_ || failed_ || next_!=point || next_>=done) return fail();
    pending_=false;
    ++next_;
    return true;
  }

  [[nodiscard]] bool complete() const noexcept {
    return started_ && !failed_ && next_==done;
  }

private:
  static bool positive(double x) noexcept { return x>0. && std::isfinite(x); }
  static bool nonnegative(double x) noexcept { return x>=0. && std::isfinite(x); }
  bool fail() noexcept { failed_=true; pending_=false; return false; }
  unsigned next_{initial};
  bool started_{},failed_{},pending_{};
  double cfl_{};
};

}  // namespace hundun::detail
