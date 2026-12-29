// SPDX-License-Identifier: Apache-2.0
#include "supersonic_reaction_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#ifdef HUNDUN_REACTING_CANTERA
#include "chem_roundoff_detail.hpp"
#include "chem_pasr_detail.hpp"
#include "discrete_inline_detail.hpp"
#include "cantera/numerics/FuncEval.h"
#include "cantera/numerics/Integrator.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#endif

namespace hundun::detail {
namespace {
constexpr Status kReactor{StatusCode::invalid_plan,873U};
#ifdef HUNDUN_REACTING_CANTERA
constexpr Status kReaction{StatusCode::rejected_step,874U};
#endif
}  // namespace

#ifdef HUNDUN_REACTING_CANTERA
namespace {
bool enabled(double t) noexcept {
  return t>=GasReaction::minimum_k && t<=GasReaction::maximum_k;
}
}  // namespace

// CVODE evolves the full Y vector. Temperature and pressure are algebraic
// functions of (rho, rho*u, rho*E, Y) at every RHS, including Jacobian trials.
struct GasReaction::Reactor final : Cantera::FuncEval {
  const GasMechanism& model;
  const GasTolerances controls;
  const SupersonicGas* gas{};
  GasConserved point{};
  GasRecovery sample{};
  std::vector<double> initial,partial,fractions,source;
  std::unique_ptr<Cantera::Integrator> solver;
  std::uint64_t evaluations{};
  bool ready{};
  bool first_rate{};

  Reactor(const GasMechanism& m,GasTolerances settings)
      : model(m),controls(settings),initial(m.weights().size()),partial(initial.size()-1),
        fractions(partial.size()),source(initial.size()),solver(Cantera::newIntegrator("CVODE")) {
    solver->setMethod(Cantera::BDF_Method);
    solver->setLinearSolverType("DENSE");
    solver->setTolerances(controls.relative,controls.absolute);
    solver->setMaxSteps(controls.steps);
    suppressErrors(true);
    sample.primitive.fractions={fractions.data(),fractions.size()};
  }

  std::size_t neq() const override { return initial.size(); }
  void getState(double* y) override { std::copy(initial.begin(),initial.end(),y); }

  // Extend the RHS to signed Newton probes without changing the ODE vector.
  // Accepted endpoints must satisfy separate mass and element checks below.
  bool recover(const double* y) {
    point::FractionSum norm{};
    for(std::size_t k=0;k<neq();++k) {
      if(!std::isfinite(y[k])) return false;
      norm.add(std::max(y[k],0.));
    }
    const double sum=norm.value();
    if(!(sum>0. && std::isfinite(sum))) return false;
    for(std::size_t k=0;k<partial.size();++k)
      partial[k]=point.density*(std::max(y[k],0.)/sum);
    return bool(gas->recover(point,sample));
  }

  bool rates(const double* y, double* dy) {
    ++evaluations;
    const auto& q=sample.primitive;
    return recover(y) && model.production(q.pressure_pa,q.temperature_k,
                                          {fractions.data(),fractions.size()},dy);
  }

  void eval(double t,double* y,double* dy,double*) override {
    // Reuse only the first RHS of this cell, never an internal Jacobian probe.
    const bool hit=first_rate && t==0. && std::equal(initial.begin(),initial.end(),y);
    first_rate=false;
    if(hit) std::copy(source.begin(),source.end(),dy);
    else if(!rates(y,dy))
      throw std::runtime_error("constant-volume RHS outside the gas domain");
    for(std::size_t k=0;k<neq();++k) dy[k]/=point.density;
  }

  bool cell(const GasConserved& in,GasConserved& out,double dt,ReactionSite site,
            GasStepReport& step,double mixing) {
    const double volume=site.volume;
    auto& stats=step.reaction;
    const auto ns=partial.size();
    point=in;
    point.species_density={partial.data(),ns};
    if(!gas->recover(in,sample)) return false;
    const auto start=sample.primitive.temperature_k;
    const auto storage=out.species_density;
    out=in;
    out.species_density=storage;
    // Check the start of each chemical half-step. Never clamp temperature.
    if(!enabled(start)) {
      if(start<minimum_k) ++stats.low; else ++stats.high;
      if(&in!=&out) std::copy_n(in.species_density.data,ns,storage.data);
      return true;
    }
    double sum{};
    for(std::size_t k=0;k<ns;++k) {
      initial[k]=fractions[k];
      sum+=initial[k];
    }
    initial[ns]=1.-sum;
    evaluations=0;
    first_rate=false;
    if(!rates(initial.data(),source.data())) return false;
    // rho, momentum and total energy are fixed in this autonomous substep.
    // Check every mass source, including closure, before dividing by rho.
    // A signed Newton extension is never a certificate of stationarity.
    if(std::all_of(source.begin(),source.end(),[](double v){return v==0.;}) &&
       std::all_of(initial.begin(),initial.end(),[](double v){return v>=0.;})) {
      if(&in!=&out) std::copy_n(in.species_density.data,ns,storage.data);
      ++stats.active;
      ++stats.stationary;
      stats.evaluations+=evaluations;
      return true;
    }
    // Sample the current half-step before CVODE reuses the source buffer.
    double fraction=1.;
    if(mixing>0. && !reacting_fraction(site,sample.primitive,source.data(),mixing,fraction))
      return false;
    first_rate=true;
    if(ready) solver->reinitialize(0.,*this);
    else { solver->initialize(0.,*this); ready=true; }
    solver->integrate(dt);
    stats.evaluations+=evaluations;
    double total{},negative{};
    for(std::size_t k=0;k<neq();++k) {
      const double value=solver->solution(k);
      total+=value;
      negative=std::max(negative,-value);
      source[k]=value;
    }
    const double eps=std::numeric_limits<double>::epsilon();
    const double tol=std::max(128.*neq()*eps,std::min(1.e-10,10.*controls.absolute));
    if(std::abs(total-1.)>tol ||
       !chemistry::detail::bound_chemistry_roundoff(source,controls.absolute) ||
       !recover(source.data())) return false;
    stats.mass_error=std::max(stats.mass_error,std::abs(total-1.));
    stats.roundoff=std::max(stats.roundoff,negative);
    const auto balanced=[&]() {
      const auto& table=model.elements();
      for(std::size_t e=0;e<table.size();e+=neq()) {
        double change{};
        for(std::size_t k=0;k<ns;++k)
          change+=(fractions[k]-initial[k])*(table[e+k]-table[e+ns]);
        stats.element_error=std::max(stats.element_error,std::abs(change));
        if(std::abs(change)>tol) return false;
      }
      return true;
    };
    if(!balanced()) return false;
    // The complete integration above must pass independently. At fixed
    // mass, momentum and total energy only the partial densities mix.
    // Evaluate the convex endpoints directly for depleted species.
    if(mixing>0.) {
      stats.sampled_mass_kg+=volume*in.density;
      stats.reacting_mass_kg+=volume*in.density*fraction;
      for(std::size_t k=0;k<ns;++k) {
        double dh{};
        if(!gas->thermo().independent_species_enthalpy_difference(k,start,dh)) return false;
        stats.complete_heat_j-=dh*((partial[k]-in.species_density.data[k])*volume);
        partial[k]=(1.-fraction)*in.species_density.data[k]+fraction*partial[k];
      }
      if(!gas->recover(point,sample,start) || !balanced()) return false;
    }
    ++stats.active;
    if(!enabled(sample.primitive.temperature_k)) ++stats.crossed;
    for(std::size_t k=0;k<ns;++k) {
      double dh{};
      if(!gas->thermo().independent_species_enthalpy_difference(k,start,dh)) return false;
      const double kg=(partial[k]-in.species_density.data[k])*volume;
      step.production[k]+=kg;
      stats.heat_j-=dh*kg;
      storage.data[k]=partial[k];
    }
    return true;
  }
};

Status GasReaction::prepare(const GasMechanism& model,GasTolerances ctl,std::optional<double> mixing) {
  if(mixing && !(*mixing>0. && std::isfinite(*mixing))) return kReactor;
  mixing_=mixing;
  if(model.weights().size()<2 || model.elements().empty() || !ctl.valid()) return kReactor;
  reactor_=std::make_shared<Reactor>(model,ctl);
  return {};
}

Status GasReaction::integrate(const SupersonicGas& gas,const GasGrid& grid,const GasConserved* src,
                               GasConserved* dst,std::size_t count,double dt,GasStepReport& step,
                               Span<const double> volumes,Span<const double> eddy) noexcept {
  if(pasr() && (!grid.transport || volumes.size!=count ||
       (grid.transport->les() && eddy.size!=count))) return kReactor;
  if(eddy.size && (!eddy.data || eddy.size!=count)) return kReactor;
  if(volumes.data && volumes.size!=count) return kReactor;
  if(!reactor_ || reactor_->partial.size()!=gas.thermo().independent_species_count() ||
      step.production.size()!=reactor_->partial.size()) return kReactor;
  reactor_->gas=&gas;
  try {
    for(std::size_t i=0;i<count;++i) {
      if(grid.solid(i)) {
        if(src!=dst) {
          const auto storage=dst[i].species_density;
          dst[i]=src[i];
          dst[i].species_density=storage;
          std::copy_n(src[i].species_density.data,storage.size,storage.data);
        }
        continue;
      }
      const ReactionSite site{grid.transport,volumes.data?volumes.data[i]:gas_volume(grid,i),
                              src[i].density,eddy.size?eddy.data[i]:0.};
      if(!reactor_->cell(src[i],dst[i],dt,site,step,coefficient())) return kReaction;
    }
    return {};
  } catch(...) {
    reactor_->ready=false;
    return kReaction;
  }
}

Status GasReaction::heat_rate(const SupersonicGas& gas,const GasPrimitive& q,double& rate,
                               Span<double> net,ReactionSite site,ReactionRate* raw) const noexcept {
  if(raw) *raw={};
  rate=0.;
  if(net.size && (!net.data || net.size!=q.fractions.size+1)) return kReactor;
  if(!enabled(q.temperature_k)) {
    if(net.size) std::fill_n(net.data,net.size,0.);
    return {};
  }
  if(!reactor_) return kReactor;
  auto* source=net.size?net.data:reactor_->source.data();
  if(!reactor_->model.production(q.pressure_pa,q.temperature_k,
      {q.fractions.data,q.fractions.size},source)) return kReactor;
  for(std::size_t k=0;k<q.fractions.size;++k) {
    double dh{};
    if(!gas.thermo().independent_species_enthalpy_difference(k,q.temperature_k,dh)) return kReactor;
    rate-=dh*source[k];
  }
  if(pasr()) {
    double fraction{};
    if(!reacting_fraction(site,q,source,coefficient(),fraction)) return kReactor;
    if(raw) *raw={rate,fraction};
    rate*=fraction;
    for(std::size_t k=0;k<net.size;++k) net.data[k]*=fraction;
  }
  return std::isfinite(rate)?Status{}:kReactor;
}
#else
Status GasReaction::prepare(const GasMechanism&,GasTolerances,std::optional<double>) { return kReactor; }
Status GasReaction::integrate(const SupersonicGas&,const GasGrid&,const GasConserved*,GasConserved*,
                               std::size_t,double,GasStepReport&,Span<const double>,Span<const double>) noexcept { return kReactor; }
Status GasReaction::heat_rate(const SupersonicGas&,const GasPrimitive&,double&,
                               Span<double>,ReactionSite,ReactionRate*) const noexcept {
  return kReactor;
}
#endif
}  // namespace hundun::detail
