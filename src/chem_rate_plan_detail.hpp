// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_orders_detail.hpp"
#include "portable.hpp"
#include "cantera/kinetics/StoichManager.h"
#include "cantera/thermo/NasaPoly2.h"
#include "cantera/thermo/Species.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <typeinfo>
#include <vector>

namespace hundun::chemistry::detail {

// Private to one fixed, continuous-enthalpy ideal-gas lane. Use the
// installed polynomial objects in phase order, including individual splits.
struct RateThermo {
  std::vector<std::shared_ptr<const Cantera::NasaPoly2>> species;
  std::vector<double> h,cp,g;
  std::array<double,6> terms{};

  // The provider owns these immutable phase-order rows. Accept only the
  // coefficients installed in this lane, including its enthalpy adjustment.
  const portable::IdealGasNasa7Species* rows{};
  static constexpr std::size_t count=7;

  bool matches(portable::IdealGasNasa7View table) const {
    if(species.size()!=count || !table.species || table.species_count!=count) return false;
    for(std::size_t k=0;k<count;++k) {
      const auto& row=table.species[k];
      if(row.temperature_switch_k!=table.species[0].temperature_switch_k) return false;
      std::array<double,15> a{};
      std::size_t index{};
      int type{};
      double lo{},hi{},pressure{};
      species[k]->NasaPoly2::reportParameters(index,type,lo,hi,pressure,a.data());
      for(double x:a) if(!std::isfinite(x)) return false;
      if(row.temperature_switch_k!=a[0] ||
         std::memcmp(row.high.data(),a.data()+1,7*sizeof(double)) ||
         std::memcmp(row.low.data(),a.data()+8,7*sizeof(double))) return false;
    }
    return true;
  }

  bool bind(const Cantera::ThermoPhase& phase,portable::IdealGasNasa7View table={}) {
    const auto n=phase.nSpecies();
    for(std::size_t k=0;k<n;++k) {
      const auto entry=phase.species(k)->thermo;
      if(!entry) return false;
      const auto& poly=*entry;
      if(typeid(poly)!=typeid(Cantera::NasaPoly2) || poly.temperaturePolySize()!=terms.size())
        return false;
      species.push_back(std::static_pointer_cast<const Cantera::NasaPoly2>(entry));
    }
    h.resize(n);
    cp.resize(n);
    g.resize(n);
    rows=matches(table)?table.species:nullptr;
    return n!=0;
  }

  // Cantera 3.2 NasaPoly1 dimensionless cp/R, h/RT and g/RT. Retain the
  // original term and summation order, distinct from the energy inversion.
  template<bool high>
  void evaluate() noexcept {
    for(std::size_t k=0;k<count;++k) {
      const auto& a=high?rows[k].high:rows[k].low;
      const double c1=a[1]*terms[0],c2=a[2]*terms[1],c3=a[3]*terms[2],c4=a[4]*terms[3];
      const double heat_capacity=a[0]+c1+c2+c3+c4;
      const double enthalpy=a[0]+.5*c1+(1./3.)*c2+.25*c3+.2*c4+a[5]*terms[4];
      const double entropy=a[0]*terms[5]+c1+.5*c2+(1./3.)*c3+.25*c4+a[6];
      cp[k]=heat_capacity;
      h[k]=enthalpy;
      g[k]=enthalpy-entropy;
    }
  }

  void update(double t) {
    if(t==terms[0]) return;
    // MultiSpeciesThermo shares one tuple per type. This lane has one
    // type, and OrderData needs precisely the same 1/T and log(T).
    species.front()->NasaPoly2::updateTemperaturePoly(t,terms.data());
    if(rows) {
      if(t<=rows[0].temperature_switch_k) evaluate<false>();
      else evaluate<true>();
      return;
    }
    for(std::size_t k=0;k<species.size();++k) {
      double entropy;
      species[k]->NasaPoly2::updateProperties(terms.data(),&cp[k],&h[k],&entropy);
      g[k]=h[k]-entropy;
    }
  }

  // Cantera 3.2.0 NASA7 polynomial order: T, T^2, T^3, T^4, 1/T, log(T).
  // Temperature is shared, concentrations always belong to the current gas.
  void temperature(OrderData& data) const noexcept {
    data.temperature=terms[0];
    data.logT=terms[5];
    data.recipT=terms[4];
  }
};

// Built only for the exact linked reaction topology identified by jl4_trials.
// Own the named gas lane's working arrays; never retain a reactor endpoint.
class RatePlan {
  struct Channel {
    std::shared_ptr<const Cantera::ArrheniusRate> plain;
    std::shared_ptr<const OrderRate> ordered;
  };
  Cantera::ThermoPhase& phase;
  Cantera::Kinetics& kinetics;
  OrderData data;
  std::vector<Channel> channels;
  std::vector<std::size_t> reverse;
  struct Factor {
    std::size_t reaction,species;
    double order;
  };
  std::vector<Factor> factors;
  // Preserve the original species accumulators. Concentration products and
  // reversible potentials need only their own subsets of the same entries.
  Cantera::StoichManagerN left,right,back,ordinary,reversible_left;
  std::vector<double> potential,delta,inverse,qf,qr,net;
  double previous_t{},previous_rho{};

  void add(Cantera::StoichManagerN& terms,std::size_t i,const Cantera::Composition& side,
           const Cantera::Composition& powers) {
    std::vector<std::size_t> species;
    std::vector<double> orders,stoich;
    for(const auto& [name,count]:side) {
      const auto k=phase.speciesIndex(name);
      if(k==Cantera::npos) throw std::invalid_argument("missing reaction species");
      species.push_back(k);
      auto it=powers.find(name);
      orders.push_back(it==powers.end()?count:it->second);
      stoich.push_back(count);
    }
    terms.add(i,species,orders,stoich);
  }

public:
  RatePlan(Cantera::ThermoPhase& gas,Cantera::Kinetics& kin)
      : phase(gas),kinetics(kin),channels(kin.nReactions()),potential(gas.nSpecies()),
        delta(channels.size()),inverse(channels.size()),qf(channels.size()),qr(channels.size()),net(channels.size()) {
    if(kinetics.nPhases()!=1 || kinetics.kineticsType()!="bulk" || phase.type()!="ideal-gas" ||
       &kinetics.thermo()!=&phase)
      throw std::invalid_argument("unsupported bulk kinetics");
    data.resize(phase.nSpecies(),channels.size(),1);
    for(std::size_t i=0;i<channels.size();++i) {
      const auto r=kinetics.reaction(i);
      auto& a=channels[i];
      a.plain=std::dynamic_pointer_cast<Cantera::ArrheniusRate>(r->rate());
      a.ordered=std::dynamic_pointer_cast<OrderRate>(r->rate());
      if(kinetics.multiplier(i)!=1. || r->thirdBody() || (!a.plain && !a.ordered) || (a.ordered && r->reversible))
        throw std::invalid_argument("unsupported rate in reaction plan");
      for(const auto& [name,power]:r->orders)
        if(!r->reactants.count(name) || !(power>=0. && std::isfinite(power)))
          throw std::invalid_argument("unsupported mass-action order");
      add(left,i,r->reactants,r->orders);
      add(right,i,r->products,{});
      if(a.ordered) {
        // OrderRate has moved a nonzero reactant's order into its signed
        // evaluator. Its rewritten zero guarantees Cantera's C_AnyN rule:
        // skip zero powers, multiply all other terms in reactant order.
        for(const auto& [name,count]:r->reactants) {
          const auto it=r->orders.find(name);
          const double order=it==r->orders.end()?count:it->second;
          if(order!=0.) factors.push_back({i,phase.speciesIndex(name),order});
        }
      } else add(ordinary,i,r->reactants,r->orders);
      if(r->reversible) {
        double change{};
        for(const auto& p:r->products) change+=p.second;
        for(const auto& p:r->reactants) change-=p.second;
        if(change!=0.) throw std::invalid_argument("nonzero change in mole count");
        reverse.push_back(i);
        add(back,i,r->products,{});
        add(reversible_left,i,r->reactants,r->orders);
      }
    }
  }

  void production(double* out,const std::vector<double>* current_gibbs,const RateThermo* table,
                  double sampled_density,double sampled_pressure) {
    if(table) {
      table->temperature(data);
      phase.getConcentrations(data.concentrations.data());
    } else data.update(phase,kinetics);
    // In a native IdealGasPhase the physical and activity concentrations coincide.
    const double* c=data.concentrations.data();
    // BulkKinetics::updateROP keys the inverse Kc only on T and density.
    // The bound reversible channels have exactly zero mole change.
    // Only the bound TP lane has a table. Its concentration read leaves
    // the just-validated phase unchanged. Reuse its actual rounded state.
    const double t=table?data.temperature:phase.temperature();
    const double rho=table?sampled_density:phase.density();
    if(t!=previous_t || rho!=previous_rho) {
      if(current_gibbs) {
        // Preserve IdealGasPhase::getGibbs_ref followed by the pressure
        // shift for every species, even for a zero net change in moles.
        const double scale=phase.RT();
        for(std::size_t k=0;k<potential.size();++k)
          potential[k]=(*current_gibbs)[k]*scale;
        const double p=table?sampled_pressure:phase.pressure();
        const double shift=std::log(p/phase.refPressure())*scale;
        for(auto& value:potential) value+=shift;
      } else phase.getStandardChemPotentials(potential.data());
      // Only reversible entries are read. Use the original product-first
      // sum (including grouped pair operations), never a net stoichiometry.
      for(const auto i:reverse) delta[i]=0.;
      back.incrementReactions(potential.data(),delta.data());
      reversible_left.decrementReactions(potential.data(),delta.data());
      const double rt=1./phase.RT();
      for(const auto i:reverse)
        inverse[i]=std::min(std::exp(delta[i]*rt),Cantera::BigNumber);
      previous_t=t;
      previous_rho=rho;
    }
    for(std::size_t i=0;i<channels.size();++i) {
      const auto& a=channels[i];
      qf[i]=a.ordered ? a.ordered->evalFromStruct(data) :
                        a.plain->evalRate(data.logT,data.recipT);
      qr[i]=qf[i]*inverse[i];
    }
    ordinary.multiply(c,qf.data());
    for(const auto& term:factors) {
      const double x=c[term.species];
      auto& q=qf[term.reaction];
      if(x>0.) q*=term.order==1. ? x : std::pow(x,term.order);
      else q=0.;
    }
    back.multiply(c,qr.data());
    for(std::size_t i=0;i<channels.size();++i) {
      if(!std::isfinite(qf[i]) || !std::isfinite(qr[i]))
        throw std::runtime_error("nonfinite reaction progress");
      net[i]=qf[i]-qr[i];
    }
    std::fill_n(out,potential.size(),0.);
    right.incrementSpecies(net.data(),out);
    left.decrementSpecies(net.data(),out);
  }
};

} // namespace hundun::chemistry::detail
