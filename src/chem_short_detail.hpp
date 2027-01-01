// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_activation.hpp"
#include "chem_material_detail.hpp"
#include "chem_kerosene_detail.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace hundun::detail {

// Explicit trial for one constant-volume interval of the native four-step
// kerosene material. All stages use the ordinary temperature inversion and
// production path. No stage changes the input or publishes a partial endpoint.
struct KeroseneTrial {
  using Rates=chemistry::detail::KeroseneRates;
  using State=std::array<double,7>;
  // Indices in the transport vector, not mechanism slots.
  enum Species : unsigned { H, W, CO, CO2, O, F, N };
  std::array<std::size_t,7> index{};
  State mw{};
  double split{};

  static bool supports(ReactionRange range) noexcept {
    return range.valid() && !range.upper_inclusive;
  }

  bool bind(const GasMechanism& model) noexcept {
    const auto view=model.phase_view();
    const auto& order=model.names();
    if(!model.kerosene_four_step() || model.progress_plan() || model.planned_rates() ||
       !view || view.independent.size!=6 || order.size()!=7 || order.back()!="N2" ||
       model.weights().size()!=7 || model.elements().size()!=28 ||
       view.identity->thermodynamic_model!="continuous-nasa7-v1") return false;
    const auto table=view.query->ideal_gas_nasa7();
    if(!table.species || table.species_count!=7 ||
       table.composition_fingerprint!=view.identity->composition_fingerprint ||
       !(table.gas_constant_j_per_kmol_k>0. && std::isfinite(table.gas_constant_j_per_kmol_k)))
      return false;
    split=table.species[0].temperature_switch_k;
    if(!(table.minimum_temperature_k<split && split<table.maximum_temperature_k)) return false;
    const char* names[]{"H2","H2O","CO","CO2","O2","C12H23","N2"};
    for(unsigned i=0;i<7;++i) {
      const auto found=std::find(order.begin(),order.end(),names[i]);
      if(found==order.end()) return false;
      index[i]=std::size_t(found-order.begin());
      const auto slot=i==N?view.closure:view.independent.data[index[i]];
      mw[i]=model.weights()[index[i]];
      if(slot>=7 || view.identity->species_names[slot]!=names[i] ||
         view.query->chemically_invariant(slot)!=(i==N) || !(mw[i]>0. && std::isfinite(mw[i])) ||
         table.species[slot].molecular_weight_kg_per_kmol!=mw[i] ||
         table.species[slot].temperature_switch_k!=split) return false;
    }
    return true;
  }

  // Preserve the branch of the actual H2/H2O and fuel denominators and
  // carbon correction. All f entries are in kmol/kg.
  static int domain(const State& f,double wf,double edge) noexcept {
    if(!(edge>0. && std::isfinite(edge))) return -1;
    const double eq=(f[CO]+f[CO2]+12.*f[F])*wf/12.;
    if(!std::isfinite(eq) || eq==.07 || eq==.12) return -1;
    int mask=eq<.07?0:eq<.12?1:2;
    for(auto i:{H,W,F}) {
      if(f[i]>.5*edge && f[i]<2.*edge) return -1;
      mask=2*mask+int(f[i]>edge);
    }
    return mask;
  }

  // Veto only. For fixed T, rho, threshold and correction, estimate the
  // sum of absolute self-relaxation slopes along the four reaction columns.
  // The full coupled Jacobian also contains cross terms and thermal feedback.
  // Use this same production call's directional rates in kmol/(kg s).
  // A small net source need not imply slow forward and reverse reactions.
  static bool slow(const State& f,double edge,double dt,const Rates& rates) noexcept {
    const double r1=rates.r1,rb1=rates.rb1,r2=rates.r2,rb2=rates.rb2;
    const double r3=rates.r3,r4=rates.r4;
    for(double r:{r1,rb1,r2,rb2,r3,r4}) if(!(r>=0. && std::isfinite(r))) return false;
    const double s1=(f[H]<edge?r1:.5*(r1+rb1))/f[H]+
                    (f[W]<edge?rb1:r1)/f[W]+.5*(1.9*r1+1.4*rb1)/f[O];
    const double s2=r2*(1./f[CO]+1./f[W])+rb2*(1./f[CO2]+1./f[H]);
    const double s3=r3*(1./f[F]+12./f[W]);
    const double s4=r4*((f[F]<edge?1.:.5)/f[F]+6.*.9/f[O]);
    return dt*(s1+s2+s3+s4)<=.05;
  }

  template<class Reactor>
  bool trial(Reactor& cv,double dt,double entered,const ReactionRange& range,
             const Rates& inlet) const {
    const double rho=cv.point.density;
    const auto& initial=cv.initial;
    // Only the trial uses the calibrated interval. The user's reaction
    // range still decides which intervals must be integrated by BDF.
    constexpr ReactionRange calibrated{800.,3200.,false};
    if(!calibrated.enabled(entered) ||
       !(dt>0. && std::isfinite(dt) && rho>0. && std::isfinite(rho))) return false;
    const auto positive=[&](const double* y) {
      double sum{};
      for(unsigned j=0;j<7;++j) {
        if(!(y[j]>0. && y[j]<=1. && std::abs(y[j]-initial[j])<=.05*initial[j])) return false;
        sum+=y[j];
      }
      return std::abs(sum-1.)<=32.*std::numeric_limits<double>::epsilon();
    };
    if(!positive(initial.data())) return false;

    int entry=-1;
    // Check the projected state actually passed to production as well as
    // each unprojected stage. Use this lane's original source unchanged.
    const auto inspect=[&](const double* om,const Rates* rates) {
      const auto t=cv.sample.primitive.temperature_k;
      if(!range.enabled(t) || !calibrated.enabled(t) || std::abs(t-entered)>.01*entered ||
         (t<=split)!=(entered<=split)) return false;
      State y{},f{};
      double sum{};
      for(unsigned j=0;j<6;++j) {
        y[j]=cv.fractions[j];
        sum+=y[j];
      }
      y[6]=1.-sum;
      if(!positive(y.data())) return false;
      for(unsigned j=0;j<7;++j) {
        f[j]=y[index[j]]/mw[j];
        if(!(f[j]>0. && std::isfinite(f[j]))) return false;
      }
      const double edge=1.e-5*(f[H]+f[W]+f[CO]+f[CO2]+f[O]+f[N]+f[F]);
      const int key=domain(f,mw[F],edge);
      if(key<0 || (entry>=0 && key!=entry)) return false;
      entry=key;
      if(!om) return true;
      if(om[index[N]]!=0. || !(om[index[F]]<=0.)) return false;
      for(unsigned j=0;j<7;++j)
        if(!(dt*std::abs(om[j])<=.05*rho*y[j])) return false;
      return rates && slow(f,edge,dt,*rates);
    };
    if(!inspect(cv.source.data(),&inlet)) return false;

    // Dormand-Prince 5(4) in the seven mass fractions, including closure.
    // k[0] uses the entrance production already charged by Reactor::cell.
    constexpr double table[7][7]={
      {1./5.},
      {3./40.,9./40.},
      {44./45.,-56./15.,32./9.},
      {19372./6561.,-25360./2187.,64448./6561.,-212./729.},
      {9017./3168.,-355./33.,46732./5247.,49./176.,-5103./18656.},
      {35./384.,0.,500./1113.,125./192.,-2187./6784.,11./84.},
      {5179./57600.,0.,7571./16695.,393./640.,-92097./339200.,187./2100.,1./40.}
    };
    std::array<State,7> k{};
    for(unsigned j=0;j<7;++j) k[0][j]=dt*(cv.source[j]/rho);
    State high{},low{};
    for(unsigned i=0;i<7;++i) {
      State y{};
      for(unsigned j=0;j<7;++j) {
        y[j]=initial[j];
        for(unsigned l=0;l<=i;++l) y[j]+=table[i][l]*k[l][j];
      }
      if(!positive(y.data())) return false;
      if(i==6) {
        low=y;
        break;
      }
      State omega{};
      Rates stage{};
      if(!cv.rates(y.data(),omega.data(),entered,&stage)) return false;
      if(!inspect(omega.data(),&stage)) return false;
      for(unsigned j=0;j<7;++j) k[i+1][j]=dt*(omega[j]/rho);
      if(i==5) high=y;
    }
    // Limit the embedded difference to 5% of each original error scale.
    for(unsigned j=0;j<7;++j) {
      const double scale=cv.controls.absolute+cv.controls.relative*
          std::min({initial[j],high[j],low[j]});
      if(!(std::abs(high[j]-low[j])<=.05*scale)) return false;
    }
    // Both estimates must recover independently. The real endpoint and
    // its projected element balance must pass before replacing the seed.
    for(const auto* y:{low.data(),high.data()}) {
      if(!cv.recover(y)) return false;
      if(!inspect(nullptr,nullptr)) return false;
    }
    const auto& elements=cv.model.elements();
    for(std::size_t e=0;e<elements.size();e+=7) {
      double change{};
      for(unsigned j=0;j<6;++j)
        change+=(cv.fractions[j]-initial[j])*(elements[e+j]-elements[e+6]);
      if(!(std::abs(change)<=128.*7*std::numeric_limits<double>::epsilon())) return false;
    }
    std::copy(high.begin(),high.end(),cv.source.begin());
    return true;
  }
};
}  // namespace hundun::detail
