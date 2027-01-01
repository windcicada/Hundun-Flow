// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_activation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace hundun::detail {

// Immutable after binding. Species indices refer to transported order with
// N2 last. Concentrations and progress use kmol/m3 and kmol/kg respectively.
struct ProgressPlan {
  struct Arrhenius {
    double a{},b{},theta_k{};
    double rate(double t) const { return a*std::exp(b*std::log(t)-theta_k/t); }
  };
  Arrhenius oxidation,dissociation;
  std::size_t ch4{},o2{},co2{},co{},h2o{},h2{},n2{};
  double fractional_floor{},negative_floor{},split_k{};

  // At fixed T, the two one-way hydrogen terms can have a small net rate
  // but a large derivative. This is a veto, never a replacement source.
  bool slow(double t,double oxygen,double hydrogen,double water,
            double dt,double limit) const {
    if(!(oxygen>=2.*fractional_floor && hydrogen>=2.*negative_floor && water>=0.))
      return false;
    const double slope=dt*(.25*oxidation.rate(t)*std::pow(oxygen,1.5)*std::pow(hydrogen,-.75)
                           +.75*dissociation.rate(t)*oxygen*water*std::pow(hydrogen,-1.75));
    return slope>=0. && slope<=limit;
  }

  // One embedded step at constant density, momentum and total energy. Every
  // stage uses the original caloric inversion and all five reactions. No
  // persistent state is updated here except probe scratch and RHS counts.
  template<class Reactor>
  bool trial(Reactor& cv,double dt,const ReactionRange& range) const {
    using State=std::array<double,7>;
    using Progress=std::array<double,3>;
    const auto& initial=cv.initial;
    const auto& w=cv.model.weights();
    const auto& source=cv.source;
    const double rho=cv.point.density,t0=cv.sample.primitive.temperature_k;
    if(!(dt>0. && std::isfinite(dt)) || !range.enabled(t0) ||
       !std::all_of(initial.begin(),initial.end(),[](double u){return u>=0. && u<=1.;}))
      return false;

    // Stay well inside the C1 continuation. For strictly absent fuel require
    // exactly zero fuel production at every stage. No log or division by zero.
    const double fuel=initial[ch4];
    if(!(rho*fuel/w[ch4]<=1.e-4*fractional_floor && (fuel==0. || fuel>=1.e-60) &&
         source[ch4]<=0. && (fuel==0. ? source[ch4]==0. : -dt*source[ch4]<=150.*rho*fuel)))
      return false;
    const auto mild=[&](const double* y,double t,double limit) {
      return slow(t,rho*y[o2]/w[o2],rho*y[h2]/w[h2],rho*y[h2o]/w[h2o],dt,limit);
    };
    if(!mild(initial.data(),t0,.05)) return false;
    for(std::size_t j=0;j<7;++j)
      if(j!=ch4 && !(dt*std::abs(source[j])<=.05*rho*(initial[j]+1.e-6))) return false;

    // The independent columns are methane partial oxidation, hydrogen
    // oxidation and water-gas shift. Steam reforming equals the first minus
    // the second. Store logarithmic methane depletion and two molar extents.
    const auto convert=[&](const double* y,const double* om,Progress& k) {
      if(!(om[ch4]<=0. && (fuel==0. ? om[ch4]==0. : y[ch4]>0.))) return false;
      const double a=-om[ch4]/w[ch4],b=om[h2o]/w[h2o]+om[co2]/w[co2],c=om[co2]/w[co2];
      State back{};
      back[ch4]=-w[ch4]*a;
      back[o2]=-.5*w[o2]*(a+b);
      back[co2]=w[co2]*c;
      back[co]=w[co]*(a-c);
      back[h2o]=w[h2o]*(b-c);
      back[h2]=w[h2]*(2.*a-b+c);
      double scale{},gap{};
      for(std::size_t j=0;j<7;++j) {
        if(!std::isfinite(om[j]) || !std::isfinite(back[j])) return false;
        scale=std::max(scale,std::abs(om[j]));
        gap=std::max(gap,std::abs(back[j]-om[j]));
      }
      if(gap>256.*std::numeric_limits<double>::epsilon()*scale) return false;
      k={fuel==0. ? 0. : -dt*om[ch4]/(rho*y[ch4]),dt*b/rho,dt*c/rho};
      return k[0]>=0. && k[0]<=160. && std::isfinite(k[1]) && std::isfinite(k[2]);
    };
    const auto expand=[&](const Progress& z,State& u) {
      if(!(z[0]>=0. && z[0]<=160. && (fuel>0. || z[0]==0.))) return false;
      const double a=-fuel*std::expm1(-z[0])/w[ch4],b=z[1],c=z[2];
      u[ch4]=fuel*std::exp(-z[0]);
      u[o2]=initial[o2]-.5*w[o2]*(a+b);
      u[co2]=initial[co2]+w[co2]*c;
      u[co]=initial[co]+w[co]*(a-c);
      u[h2o]=initial[h2o]+w[h2o]*(b-c);
      u[h2]=initial[h2]+w[h2]*(2.*a-b+c);
      u[n2]=initial[n2];
      double sum{};
      for(std::size_t j=0;j<7;++j) {
        if(!(u[j]>=0. && u[j]<=1.)) return false;
        if(j!=ch4 && !(std::abs(u[j]-initial[j])<=.05*(initial[j]+1.e-6))) return false;
        sum+=u[j];
      }
      return std::abs(sum-1.)<=32.*std::numeric_limits<double>::epsilon() &&
             rho*u[h2]/w[h2]>=2.*negative_floor && rho*u[o2]/w[o2]>=2.*fractional_floor &&
             rho*u[ch4]/w[ch4]<=1.e-4*fractional_floor;
    };

    // Dormand-Prince 5(4). The last two rows give the two endpoints.
    constexpr double table[7][7]={
      {1./5.},
      {3./40.,9./40.},
      {44./45.,-56./15.,32./9.},
      {19372./6561.,-25360./2187.,64448./6561.,-212./729.},
      {9017./3168.,-355./33.,46732./5247.,49./176.,-5103./18656.},
      {35./384.,0.,500./1113.,125./192.,-2187./6784.,11./84.},
      {5179./57600.,0.,7571./16695.,393./640.,-92097./339200.,187./2100.,1./40.}
    };
    std::array<Progress,7> k{};
    if(!convert(initial.data(),source.data(),k[0])) return false;
    State high{};
    double high_x{};
    for(std::size_t i=0;i<7;++i) {
      Progress z{};
      for(std::size_t j=0;j<=i;++j)
        for(std::size_t l=0;l<3;++l) z[l]+=table[i][j]*k[j][l];
      State y{};
      if(!expand(z,y)) return false;
      if(i==6) {
        // Enforce 5% of the local tolerance per physical mass fraction,
        // including closure, plus an independent log-depletion check.
        if(!(std::abs(high_x-z[0])<=1.e-4)) return false;
        for(std::size_t l=0;l<7;++l) {
          const double limit=cv.controls.absolute+cv.controls.relative*std::min(initial[l],high[l]);
          if(!(std::abs(y[l]-high[l])/limit<=.05)) return false;
        }
        break;
      }
      State omega{};
      if(!cv.rates(y.data(),omega.data(),t0)) return false;
      const double t=cv.sample.primitive.temperature_k;
      if(!range.enabled(t) || std::abs(t-t0)>.01*t0 || (t<=split_k)!=(t0<=split_k)) return false;
      if(!convert(y.data(),omega.data(),k[i+1])) return false;
      if(i==5) {
        if(!mild(y.data(),t,.06)) return false;
        high=y;
        high_x=z[0];
      }
    }

    // Check the ordinary endpoint without a temperature hint before writing
    // the candidate. The caller still applies all common acceptance checks.
    if(!cv.recover(high.data()) || !range.enabled(cv.sample.primitive.temperature_k)) return false;
    const auto& elements=cv.model.elements();
    for(std::size_t e=0;e<elements.size();e+=7) {
      double change{};
      for(std::size_t j=0;j<6;++j)
        change+=(cv.fractions[j]-initial[j])*(elements[e+j]-elements[e+n2]);
      if(!(std::abs(change)<=128.*7*std::numeric_limits<double>::epsilon())) return false;
    }
    std::copy(high.begin(),high.end(),cv.source.begin());
    return true;
  }
};

}  // namespace hundun::detail
