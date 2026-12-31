// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "supersonic_step.hpp"
#include "discrete_acoustic_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {

// On a uniform resting gas the pressure mobility at wave number k
// interpolates inertia and the collocated filter with cos^2(k dx/2)
// and sin^2(k dx/2). Use their larger bound in the compact Schur
// approximation. Both arguments use the same face metric, if any.
inline double compact_mobility(double inertia,double filter) noexcept {
  return std::max(inertia,filter);
}

// A frequency bounds temporal resolution, independently of stability.
// Cartesian acoustics and the block DIRK method share this restriction
// and the full-step bound on the remaining transport. The latter also
// keeps the pressure stage inside the compact corrector's trust region.
struct PressureWindow {
  double frequency_hz{};
  // A hybrid flux always retains the whole-step wave guard. A requested
  // observation band can tighten its cap, never switch the pressure path.
  bool hybrid{};
  // An IMEX step also uses pressure prediction and post-source checks
  // without an observation band. Unknown face status keeps the full bound.
  bool imex{};
  bool staged_waves() const noexcept { return (frequency_hz>0. || imex) && !hybrid; }

  double interval() const noexcept {
    return frequency_hz>0.?.05/frequency_hz:std::numeric_limits<double>::infinity();
  }
  double step(double cap,double transport,double cfl) const noexcept {
    const auto bound=std::min(cap,interval());
    return transport>0.?std::min(bound,cfl/transport):bound;
  }
  double wave_step(double cfl,double full,double guard=1.) const noexcept {
    if(imex && !hybrid)
      return guard==0.?std::numeric_limits<double>::infinity():cfl/full;
    return staged_waves()?std::min(.42,cfl)/(ark::gamma_ark*full):cfl/full;
  }
  bool wave_ok(double full_cfl,double guard=1.) const noexcept {
    if(imex && !hybrid)
      return full_cfl>=0. && std::isfinite(full_cfl) && std::isfinite(guard) &&
             (guard==0. || full_cfl<=1.);
    return staged_waves()?ark::gamma_ark*full_cfl<=.5:full_cfl<=1.;
  }
  static bool transport_ok(double cfl) noexcept {
    return cfl>=0. && cfl<=1.;
  }
  static bool stable(double dt,double rate) noexcept {
    return transport_ok(dt*rate);
  }
};

// Absolute pressure on a physical face. Use the same trace for traction
// and total energy. Divide by the actual mass donor density only once.
struct PressureFace {
  double pa;
  double enthalpy(double specific_energy,double density) const noexcept {
    return specific_energy+pa/density;
  }
  double volume_energy(double volume,double energy_density) const noexcept {
    return volume*(energy_density+pa);
  }
  double mass_energy(double mass,double specific_energy,double specific_volume) const noexcept {
    return mass*(specific_energy+pa*specific_volume);
  }
};

// Both pressure unknowns have units Pa. Keep the small increment separate
// when it is available, including when forming the true EOS residual.
struct PressureStage {
  double initial;
  double at(double increment,double weight) const noexcept {
    return initial+weight*increment;
  }
  double residual(double eos,double increment) const noexcept {
    return (eos-initial)-increment;
  }
  double relative(double defect) const noexcept { return std::abs(defect)/initial; }
};

// The Krylov residual may drift. Only a fresh operator application can
// certify a correction. The block solver supplies its own absolute limit.
inline constexpr double pressure_relative=1.e-9;
inline constexpr double pressure_relative2=pressure_relative*pressure_relative;

inline void record_pressure(PressureAudit& audit,double relative) noexcept {
  ++audit.solves;
  audit.relative=std::max(audit.relative,relative);
}

inline bool check_pressure(PressureAudit& audit,double error2,double start2) noexcept {
  if(!(start2>0. && std::isfinite(start2) && error2>=0. && std::isfinite(error2) &&
       error2<=start2*pressure_relative2)) return false;
  record_pressure(audit,std::sqrt(error2/start2));
  return true;
}

inline constexpr unsigned pressure_sweep_limit=16;
inline constexpr double pressure_sweep_tolerance=2.e-12;
inline constexpr double pressure_refresh_threshold=2.e-10;

// A successful prediction can drive a correction. Only a freshly
// assembled full residual may certify a stage and its integrated flux.
struct PressureTrial {
  Status status;
  bool complete;
  bool rebuild;
  constexpr PressureTrial(Status result,bool full=true,bool again=false)
    :status(result),complete(full),rebuild(again) {}
};

// Start a DIRK stage with the preceding accepted flux, refresh after at
// most two inner corrections, then alternate. Leave room for a real
// residual even when an inner predictor has already reached tolerance.
struct PressureRefresh {
  unsigned available{2},inner{};
  bool predict(const GasStepReport& step,unsigned pass) noexcept {
    const double error=std::max({step.pressure_error,step.predictor_error,step.conserved_error});
    if(available && pass<pressure_sweep_limit &&
       (pass==1 || error>pressure_refresh_threshold)) {
      --available;
      ++inner;
      return true;
    }
    available=1;
    return false;
  }
};

// Each evaluate() rebuilds the trial from the fixed stage base, reduces
// the EOS and predictor defects over all ranks, and enforces its CFL and
// physical admissibility constraints. The linear solve is a correction,
// never an acceptance criterion. A predictor-only pass needs no solve.
template<class Evaluate,class Correct>
Status pressure_sweeps(GasStepReport& report,Status reject,Evaluate evaluate,Correct correct,
                       unsigned used=0) {
  for(unsigned pass=used;pass<pressure_sweep_limit;++pass) {
    ++report.pressure_updates;
    const PressureTrial trial=evaluate();
    if(!trial.status) return trial.status;
    // An inadmissible deferred predictor consumes a pass but must never
    // supply a correction. The next pass reassembles the physical flux.
    if(trial.rebuild && !trial.complete) continue;
    if(!std::isfinite(report.pressure_error) || !std::isfinite(report.predictor_error) ||
       !std::isfinite(report.conserved_error))
      return reject;
    if(report.pressure_error<=pressure_sweep_tolerance) {
      if(trial.complete && report.predictor_error<=pressure_sweep_tolerance &&
         report.conserved_error<=pressure_sweep_tolerance) return {};
      continue;
    }
    const auto status=correct();
    if(!status) return status;
  }
  return reject;
}

}  // namespace hundun::detail
