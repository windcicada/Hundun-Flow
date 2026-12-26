// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "physics.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace hundun::detail {

// Parallel equilibrium layer in the wall frame. The matching speed is
// tangential. Properties are supplied at the matching pressure and composition.
struct WallMaterial {
  double rho{},mu{},lambda{},cp{};
};

struct WallLayer {
  double h{},speed{},temperature{},wall_temperature{},prandtl{.9};
};

struct WallSolution {
  double stress{},heat{},temperature{};  // shear magnitude, heat into gas, Tw
  double friction{},y_plus{};
  double momentum_rate{},thermal_rate{}; // Pa/(m/s), W/(m^2 K)
  unsigned iterations{};
};

// dU/dy = tau/mu_eff,  dT/dy = (Q-tau*U)/lambda_eff.
// The unknown shear is common to the entire column. A Newton update uses
// the derivative of the velocity integral at fixed temperature. The second
// integral imposes either the wall temperature or Q=0 at each iteration.
// See https://wmles.umd.edu/wall-stress-models/wall-model-ode/
template<unsigned intervals=48,class Material>
Status equilibrium_wall(const WallLayer& layer,Material&& material,
                        WallSolution& result) noexcept {
  constexpr Status failure{StatusCode::numerical_failure,878U};
  constexpr double kappa=.41, damping=17.;
  const auto h=layer.h, u=layer.speed, t=layer.temperature, tw=layer.wall_temperature;
  const bool fixed=tw>0.;
  if(!(h>0. && u>=0. && t>0. && tw>=0. && layer.prandtl>0.)) return failure;
  WallMaterial gas{};
  auto status=material(t,gas);
  if(!status) return status;
  double tau=gas.mu*u/h;
  // Geometric wall-normal mesh. With 48 intervals and h+ <= 2000 the
  // first interval is <= 0.67 wall units. The last node is exactly h.
  static const auto nodes=[] {
    std::array<double,intervals+1> value{};
    for(unsigned j=1;j<=intervals;++j)
      value[j]=std::expm1(6.*j/intervals)/std::expm1(6.);
    return value;
  }();
  std::array<double,intervals+1> temp{},momentum{},thermal{},work{};
  for(unsigned j=0;j<=intervals;++j)
    temp[j]=fixed?tw+(t-tw)*nodes[j]:t;
  for(unsigned iteration=1;iteration<=40;++iteration) {
    double derivative{};
    for(unsigned j=1;j<=intervals;++j) {
      const auto ym=.5*h*(nodes[j]+nodes[j-1]), dy=h*(nodes[j]-nodes[j-1]);
      status=material(.5*(temp[j]+temp[j-1]),gas);
      if(!status) return status;
      const double a=ym*std::sqrt(gas.rho*tau), z=a/(damping*gas.mu);
      const double d=-std::expm1(-z);
      const double mut=kappa*a*d*d;
      const double mu=gas.mu+mut;
      const double lambda=gas.lambda+gas.cp*mut/layer.prandtl;
      if(!(mu>0. && lambda>0.)) return failure;
      const double du=dy/mu, dt=dy/lambda;
      momentum[j]=momentum[j-1]+du;
      thermal[j]=thermal[j-1]+dt;
      work[j]=work[j-1]+dt*.5*(momentum[j-1]+momentum[j]);
      derivative+=du*(1.-(.5*mut+kappa*a*d*z*(1.-d))/mu);
    }
    const double speed_error=u-tau*momentum.back();
    const double stress=u/momentum.back();
    const double heat=fixed?(tw-t-stress*stress*work.back())/thermal.back():0.;
    double change{};
    for(unsigned j=0;j<intervals;++j) {
      const double next=fixed && !j?tw:
          t+heat*(thermal.back()-thermal[j])+stress*stress*(work.back()-work[j]);
      if(!std::isfinite(next) || !(next>0.)) return failure;
      change=std::max(change,std::abs(temp[j]-next)/next);
      temp[j]=next;
    }
    if(change<1.e-9 && std::abs(speed_error)<1.e-9*std::max(u,1.e-12)) {
      status=material(temp[0],gas);
      if(!status) return status;
      const double friction=std::sqrt(stress/gas.rho);
      const double height=h*gas.rho*friction/gas.mu;
      if(!std::isfinite(height+heat+stress)) return failure;
      result={stress,heat,temp[0],friction,height,1./momentum.back(),
              fixed?1./thermal.back():0.,iteration};
      return {};
    }
    const double candidate=derivative>0.?tau+speed_error/derivative:stress;
    tau=candidate>0. && std::isfinite(candidate)?candidate:stress;
  }
  return failure;
}

}  // namespace hundun::detail
