// SPDX-License-Identifier: Apache-2.0
#include "supersonic_reaction_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#ifdef HUNDUN_REACTING_CANTERA
#include "chem_bracket_detail.hpp"
#include "chem_progress_detail.hpp"
#include "chem_short_detail.hpp"
#include "chem_roundoff_detail.hpp"
#include "chem_endpoints_detail.hpp"
#include "pdf_count_detail.hpp"
#include <array>
#include <cstring>
#include "chem_pasr_detail.hpp"
#include "supersonic_recover_detail.hpp"
#include "discrete_inline_detail.hpp"
#include "cantera/numerics/FuncEval.h"
#include "cantera/numerics/Integrator.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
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
// Compare every input of the autonomous constant-volume reactor. The gas,
// duration and tolerances are invariant within this call. No lookup survives
// the group, and no endpoint may become the key of the next field.
struct FieldReaction {
  std::size_t donor;
  double start;
  bool crossed;
  unsigned samples{};
  double reacting{};
};

bool identical(const GasConserved& a,const GasConserved& b,std::size_t n) noexcept {
  const auto x=a.momentum_density,y=b.momentum_density;
  return a.energy_density==b.energy_density && a.density==b.density &&
         x.x==y.x && x.y==y.y && x.z==y.z &&
         a.species_density.size==n && b.species_density.size==n &&
         a.species_density.data && b.species_density.data &&
         std::memcmp(a.species_density.data,b.species_density.data,n*sizeof(double))==0;
}

// One call has one gas, integration interval, solver and tolerance set.
// Keep owned copies: packed input can alias output. The raw CVODE endpoint
// precedes bounding, closure and any PaSR blend; replay each of those
// operations separately at the actual site, with its own volume and mu_t.
struct EndpointTable {
  static constexpr std::size_t capacity=64;
  // The reactor keeps rho, rho E and velocity fixed. Only kinetic
  // energy (including the inversion range check) depends on velocity.
  // Direction still belongs to the individual transport state.
  struct Entry {
    double density,energy,kinetic;
    double* values;
  };
  std::array<Entry,capacity> start{};
  std::vector<double> data;
  std::size_t used{},next{};

  void begin(std::size_t independent) {
    used=next=0;
    data.resize(capacity*(2*independent+1));
  }

  bool fetch(const GasConserved& in,double kinetic,std::vector<double>& endpoint) const noexcept {
    const auto n=endpoint.size()-1;
    for(std::size_t j=0;j<used;++j) {
      const auto& state=start[j];
      if(state.energy!=in.energy_density || state.density!=in.density ||
         state.kinetic!=kinetic ||
         std::memcmp(state.values,in.species_density.data,n*sizeof(double))!=0) continue;
      std::copy_n(state.values+n,n+1,endpoint.data());
      return true;
    }
    return false;
  }

  void insert(const GasConserved& in,double kinetic,const std::vector<double>& endpoint) noexcept {
    const auto n=endpoint.size()-1;
    auto* values=data.data()+next*(2*n+1);
    start[next]={in.density,in.energy_density,kinetic,values};
    std::copy_n(in.species_density.data,n,values);
    std::copy_n(endpoint.data(),n+1,values+n);
    if(used<capacity) ++used;
    next=(next+1)%capacity;
  }
};
}  // namespace

// BDF evolves the full Y vector. Temperature and pressure are algebraic
// functions of (rho, rho*u, rho*E, Y) at every RHS, including Jacobian trials.
struct GasReaction::Reactor final : Cantera::FuncEval {
  const GasMechanism& model;
  const GasTolerances controls;
  const SupersonicGas* gas{};
  GasConserved point{};
  GasRecovery sample{};
  std::vector<double> initial,partial,fractions,source,checked;
  std::unique_ptr<Cantera::Integrator> solver,accurate,depletion;
  std::uint64_t evaluations{};
  bool ready{},accurate_ready{},depletion_ready{};
  bool first_rate{};
  double initial_temperature{};
  EndpointTable endpoints;
  ReactionBracket bracket;
  KeroseneTrial kerosene;
  std::uint64_t hits{};

  Reactor(const GasMechanism& m,GasTolerances settings)
      : model(m),controls(settings),initial(m.weights().size()),partial(initial.size()-1),
        fractions(partial.size()),source(initial.size()),solver(make_solver(1.,1.)) {
    suppressErrors(true);
    sample.primitive.fractions={fractions.data(),fractions.size()};
  }

  std::unique_ptr<Cantera::Integrator> make_solver(double relative,double absolute) const {
    std::unique_ptr<Cantera::Integrator> cv(Cantera::newIntegrator("CVODE"));
    cv->setMethod(Cantera::BDF_Method);
    cv->setLinearSolverType("DENSE");
    cv->setTolerances(controls.relative*relative,controls.absolute*absolute);
    cv->setMaxSteps(controls.steps);
    return cv;
  }

  void advance(Cantera::Integrator& cv,bool& initialized,double dt) {
    initial_temperature=sample.primitive.temperature_k;
    first_rate=true;
    if(initialized) cv.reinitialize(0.,*this);
    else { cv.initialize(0.,*this); initialized=true; }
    cv.integrate(dt);
    for(std::size_t k=0;k<neq();++k) source[k]=cv.solution(k);
  }

  std::size_t neq() const override { return initial.size(); }
  void getState(double* y) override { std::copy(initial.begin(),initial.end(),y); }

  // Extend the RHS to signed Newton probes without changing the ODE vector.
  // Accepted endpoints must satisfy separate mass and element checks below.
  bool recover(const double* y,double hint=0.) {
    point::FractionSum norm{};
    for(std::size_t k=0;k<neq();++k) {
      if(!std::isfinite(y[k])) return false;
      norm.add(std::max(y[k],0.));
    }
    const double sum=norm.value();
    if(!(sum>0. && std::isfinite(sum))) return false;
    for(std::size_t k=0;k<partial.size();++k)
      partial[k]=point.density*(std::max(y[k],0.)/sum);
    // Only an internal probe carries its own interval's temperature.
    if(bracket.enabled && hint>0.)
      return bool(detail::point::recover(bracket,bracket.tolerance,bracket.iterations,
                                         point,sample,hint));
    return bool(gas->recover(point,sample,hint));
  }

  bool rates(const double* y,double* dy,double hint=0.,KeroseneTrial::Rates* directed=nullptr) {
    ++evaluations;
    const auto& q=sample.primitive;
    return recover(y,hint) && model.production(q.pressure_pa,q.temperature_k,
                                            {fractions.data(),fractions.size()},dy,directed);
  }

  void eval(double t,double* y,double* dy,double*) override {
    // Reuse only the first RHS of this cell, never an internal Jacobian probe.
    const bool hit=first_rate && t==0. && std::equal(initial.begin(),initial.end(),y);
    first_rate=false;
    if(hit) std::copy(source.begin(),source.end(),dy);
    else if(!rates(y,dy,initial_temperature))
      throw std::runtime_error("constant-volume RHS outside the gas domain");
    for(std::size_t k=0;k<neq();++k) dy[k]/=point.density;
  }

  // A null result is success. Keep the reason local until a real
  // rejection, after all existing interval refinements have failed.
  const char* cell(const GasConserved& in,GasConserved& out,double dt,ReactionSite site,
                   GasStepReport& step,double mixing,FieldReaction& result,bool first,
                   ReactionWindow* window,const ReactionRange& range,
                   const ProgressPlan* plan,unsigned policy,ProgressWork& work) {
    result.start=0.;
    const double volume=site.volume;
    auto& stats=step.reaction;
    const auto ns=partial.size();
    point=in;
    point.species_density={partial.data(),ns};
    if(!gas->recover(in,sample)) return "input_eos";
    const auto start=sample.primitive.temperature_k;
    const auto storage=out.species_density;
    out=in;
    out.species_density=storage;
    // Select at each interval entrance, never inside a CVODE trial.
    if(!range.enabled(start)) {
      if(start<range.minimum_k) ++stats.low; else ++stats.high;
      if(&in!=&out) std::copy_n(in.species_density.data,ns,storage.data);
      return nullptr;
    }
    double sum{};
    for(std::size_t k=0;k<ns;++k) {
      initial[k]=fractions[k];
      sum+=initial[k];
    }
    initial[ns]=1.-sum;
    evaluations=0;
    // Charge the interval once, including failed RHS calls and solver exceptions.
    struct RateCount {
      std::uint64_t& total;
      const std::uint64_t& calls;
      ~RateCount() { total+=calls; }
    } charge{stats.evaluations,evaluations};
    first_rate=false;
    const double kinetic=point::kinetic_energy(sample.primitive.velocity);
    PasrGas material{};
    double fraction=1.;
    // This site's initial RHS alone owns these rates. Never store them
    // in the endpoint table or reuse them for Newton probes.
    std::optional<KeroseneTrial::Rates> inlet;
    const bool saved=window && mixing>0. && window->fetch(in,kinetic,source,material);
    if(saved) {
      // Rebuild the mixing time even when the gas and the interval match.
      if(!reacting_fraction(site,material,mixing,fraction)) return "mixing";
    } else {
      auto* directed=policy==kerosene_short?&inlet.emplace():nullptr;
      if(!rates(initial.data(),source.data(),0.,directed)) return "initial_rate";
      // rho, momentum and total energy are fixed in this autonomous substep.
      // Check every mass source, including closure, before dividing by rho.
      // A signed Newton extension is never a certificate of stationarity.
      if(std::all_of(source.begin(),source.end(),[](double v){return v==0.;}) &&
         std::all_of(initial.begin(),initial.end(),[](double v){return v>=0.;})) {
        if(&in!=&out) std::copy_n(in.species_density.data,ns,storage.data);
        if(first) {
          ++stats.active;
          ++stats.stationary;
        }
        return nullptr;
      }
      // Sample the current half-step before CVODE reuses the source buffer.
      if(mixing>0. && !reacting_fraction(site,sample.primitive,source.data(),mixing,
                                        fraction,&material)) return "mixing";
    }
    const double eps=std::numeric_limits<double>::epsilon();
    const double tol=std::max(128.*neq()*eps,std::min(1.e-10,10.*controls.absolute));
    const bool local=!saved && endpoints.fetch(in,kinetic,source);
    const bool shared=!saved && !local && window && mixing==0. &&
                      window->fetch(in,kinetic,source,material);
    const bool fresh=!saved && !local && !shared;
    bool trial=false;
    if(fresh) {
      if(plan || inlet) {
        ++work.checked;
        const auto before=evaluations;
        // Only JL4 uses its policy as the number of permitted substeps.
        trial=plan?plan->trial(*this,dt,range,policy):kerosene.trial(*this,dt,start,range,*inlet);
        // A failed stage may have changed the temperature hint and provider.
        // Restore both from the original Y before reinitializing BDF. Keep
        // the initial source unchanged and bill every probe plus restoration.
        if(!trial && evaluations>before) {
          ++work.retried;
          std::array<double,7> restored{};
          const bool ok=rates(initial.data(),restored.data());
          work.extra_rhs+=evaluations-before;
          if(!ok || std::memcmp(restored.data(),source.data(),sizeof(double)*7)!=0)
            return "restore_rate";
        }
      }
      if(!trial) advance(*solver,ready,dt);
    } else ++hits;

    double total{},negative{};
    // Keep the unmodified solver endpoint for exact reuse. Check the same
    // mass and component budgets after either integration.
    auto bounded=[&]() -> const double* {
      total=0.;
      for(const double value:source) total+=value;
      if(!std::isfinite(total)) return nullptr;
      negative=0.;
      for(const double value:source) negative=std::max(negative,-value);
      if(std::abs(total-1.)>tol) return nullptr;
      auto* candidate=&source;
      if(negative>0. || total>1.) {
        checked=source;
        candidate=&checked;
      }
      if(!chemistry::detail::bound_chemistry_roundoff(*candidate,controls.absolute))
        return nullptr;
      return candidate->data();
    };
    const double* candidate=bounded();
    // The integrator is persistent, but this history belongs to this interval.
    bool refined=false,used_depletion=false;
    const auto retry_depletion=[&]() {
      used_depletion=true;
      if(!depletion) depletion=make_solver(.01,.001);
      if(!rates(initial.data(),source.data())) return false;
      advance(*depletion,depletion_ready,dt);
      candidate=bounded();
      // The tighter solve can fix a depleted component but miss the
      // mass budget. Retry either finite defect from the original state
      // with the same acceptance tests before rejecting the entire step.
      if(!candidate && std::isfinite(total)) {
        auto precise=make_solver(.001,.0001);
        bool initialized=false;
        if(!rates(initial.data(),source.data())) return false;
        advance(*precise,initialized,dt);
        candidate=bounded();
      }
      return true;
    };
    if(!candidate && fresh && std::isfinite(total)) {
      ++stats.refined;
      refined=true;
      const double budget=chemistry::detail::roundoff_budget(controls.absolute);
      if(std::abs(total-1.)>tol && negative<=budget) {
        if(!accurate) accurate=make_solver(.1,.1);
        if(!rates(initial.data(),source.data())) return "initial_rate";
        advance(*accurate,accurate_ready,dt);
        candidate=bounded();
      }
      // Use the complete bound check, including the sum of corrections
      // and the upper limit, not only the single most negative component.
      if(!candidate && std::isfinite(total) && !retry_depletion()) return "initial_rate";
    }
    const auto check_endpoint=[&]() -> const char* {
      if(!candidate) {
        if(!std::isfinite(total)) return "endpoint_nonfinite";
        return std::abs(total-1.)>tol?"endpoint_mass":"endpoint_range";
      }
      return recover(candidate)?nullptr:"endpoint_eos";
    };
    if(const char* error=check_endpoint()) return error;
    double element_error{};
    const auto balanced=[&]() {
      const auto& table=model.elements();
      for(std::size_t e=0;e<table.size();e+=neq()) {
        double change{};
        for(std::size_t k=0;k<ns;++k)
          change+=(fractions[k]-initial[k])*(table[e+k]-table[e+ns]);
        element_error=std::max(element_error,std::abs(change));
        if(std::abs(change)>tol) return false;
      }
      return true;
    };
    if(!balanced()) {
      // Mass closure alone does not certify the elemental composition.
      // Reintegrate from the original state, never from a failed endpoint.
      if(!fresh || used_depletion) return "elements";
      if(!refined) ++stats.refined;
      if(!retry_depletion()) return "initial_rate";
      if(const char* error=check_endpoint()) return error;
      element_error=0.;
      if(!balanced()) return "elements";
    }
    // The complete integration above must pass independently. At fixed
    // mass, momentum and total energy only the partial densities mix.
    // Evaluate the convex endpoints directly for depleted species.
    if(mixing>0.) {
      ++result.samples;
      result.reacting+=fraction;
      for(std::size_t k=0;k<ns;++k) {
        double dh{};
        if(!gas->thermo().independent_species_enthalpy_difference(k,start,dh)) return "mixing_enthalpy";
        stats.complete_heat_j-=dh*((partial[k]-in.species_density.data[k])*volume);
        partial[k]=(1.-fraction)*in.species_density.data[k]+fraction*partial[k];
      }
      if(!gas->recover(point,sample,start)) return "mixing_eos";
      if(!balanced()) return "mixing_elements";
    }
    // Cache the unmixed endpoint only after all local checks pass.
    if(fresh && window) window->insert(in,kinetic,source,material);
    if(fresh || shared) endpoints.insert(in,kinetic,source);
    const bool crossed=!range.enabled(sample.primitive.temperature_k);
    result.start=start;
    result.crossed=crossed;
    if(!commit(in,storage,partial.data(),volume,start,crossed,step,first)) return "enthalpy";
    if(trial && !refined && !used_depletion) ++work.accepted;
    stats.mass_error=std::max(stats.mass_error,std::abs(total-1.));
    stats.roundoff=std::max(stats.roundoff,negative);
    stats.element_error=std::max(stats.element_error,element_error);
    return nullptr;
  }

  bool commit(const GasConserved& in,Span<double> storage,const double* endpoint,
              double volume,double start,bool crossed,GasStepReport& step,bool first=true) const {
    auto& stats=step.reaction;
    if(first) ++stats.active;
    if(crossed) ++stats.crossed;
    for(std::size_t k=0;k<partial.size();++k) {
      double dh{};
      if(!gas->thermo().independent_species_enthalpy_difference(k,start,dh)) return false;
      const double kg=(endpoint[k]-in.species_density.data[k])*volume;
      step.production[k]+=kg;
      stats.heat_j-=dh*kg;
      storage.data[k]=endpoint[k];
    }
    return true;
  }
};

Status GasReaction::prepare(const GasMechanism& model,GasTolerances ctl,std::optional<double> mixing,
                            double interval,ReactionInput input) {
  if(!input.range.valid() || input.range.upper_inclusive) return kReactor;
  if(interval!=0. && (!mixing || !(interval>0.) || !std::isfinite(interval))) return kReactor;
  if(input.progress && (mixing || !ctl.defaults())) return kReactor;
  KeroseneTrial kerosene;
  if(input.progress==kerosene_short) {
    if(!KeroseneTrial::supports(input.range) || !kerosene.bind(model)) return kReactor;
  } else if(input.progress && ((input.progress!=1 && input.progress!=4) ||
                               !model.progress_plan())) return kReactor;
  max_mixing_step_s_=interval;
  if(mixing && !(*mixing>0. && std::isfinite(*mixing))) return kReactor;
  mixing_=mixing;
  if(model.weights().size()<2 || model.elements().empty() || !ctl.valid()) return kReactor;
  reactor_=std::make_shared<Reactor>(model,ctl);
  if(input.progress==kerosene_short) reactor_->kerosene=kerosene;
  input_=input;
  progress_work_={};
  from_restart_=false;
  return {};
}

Status GasReaction::integrate(const SupersonicGas& gas,const GasGrid& grid,const GasConserved* src,
                               GasConserved* dst,std::size_t count,double dt,GasStepReport& step,
                               Span<const double> volumes,Span<const double> eddy,std::size_t fields,
                               ReactionWindow* window,ReactionRejection* rejection) noexcept {
  progress_work_={};
  if(!fields || fields>esf::maximum_fields || count%fields || (fields>1 && pasr())) return kReactor;
  if(pasr() && (!grid.transport || volumes.size!=count ||
       (grid.transport->les() && eddy.size!=count))) return kReactor;
  if(eddy.size && (!eddy.data || eddy.size!=count)) return kReactor;
  if(volumes.data && volumes.size!=count) return kReactor;
  if(!reactor_ || reactor_->partial.size()!=gas.thermo().independent_species_count() ||
      step.production.size()!=reactor_->partial.size()) return kReactor;
  // A restored range must also satisfy the selected integration policy.
  const bool kerosene=input_.progress==kerosene_short;
  if(kerosene && !KeroseneTrial::supports(range())) return kReactor;
  const bool jl4=progress() && !kerosene;
  const auto* plan=jl4?reactor_->model.progress_plan():nullptr;
  if(jl4 && !plan) return kReactor;
  unsigned parts=1;
  if(max_mixing_step_s_>0. && dt>max_mixing_step_s_) {
    const auto n=std::ceil(dt/max_mixing_step_s_);
    if(n>std::numeric_limits<unsigned>::max()) return kReactor;
    parts=static_cast<unsigned>(n);
  }
  const double interval=dt/parts;
  reactor_->gas=&gas;
  std::array<FieldReaction,esf::maximum_fields> group;
  std::size_t f=fields;
  auto reject=[&](const char* cause) {
    if(rejection) *rejection={cause,f<fields?int(f):-1,reactor_->hits};
    return kReaction;
  };
  try {
    reactor_->hits=0;
    reactor_->bracket.bind(gas);
    if(window) window->bind(gas,reactor_->model,reactor_->controls,interval,
                            reactor_->partial.size(),pasr()?grid.transport:nullptr,input_.progress,range());
    reactor_->endpoints.begin(reactor_->partial.size());
    for(std::size_t begin=0;begin<count;begin+=fields) {
      // The packed input can alias the output. Choose donors before solving.
      for(f=0;f<fields;++f) {
        group[f]={f,0.,false};
        for(std::size_t j=0;j<f;++j) {
          if(identical(src[begin+j],src[begin+f],reactor_->partial.size())) {
            group[f].donor=j;
            break;
          }
        }
      }
      for(f=0;f<fields;++f) {
        const auto i=begin+f;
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
        const auto& donor=group[group[f].donor];
        if(donor.start>0.) {
          const auto storage=dst[i].species_density;
          dst[i]=src[i];
          dst[i].species_density=storage;
          const auto endpoint=dst[begin+group[f].donor].species_density.data;
          if(!reactor_->commit(src[i],storage,endpoint,site.volume,donor.start,donor.crossed,step))
            return reject("shared_enthalpy");
          ++step.reaction.reused;
        } else {
          // Only algebraic PaSR can request multiple intervals. Keep
          // volume and eddy viscosity fixed during this split source,
          // then evaluate the new mixture and rates at each endpoint.
          for(unsigned part=0;part<parts;++part) {
            const auto& start=part?dst[i]:src[i];
            if(const char* cause=reactor_->cell(start,dst[i],interval,site,step,coefficient(),
                                               group[f],part==0,window,range(),plan,input_.progress,progress_work_))
              return reject(cause);
            if(!group[f].start || group[f].crossed) break;
          }
          // Equal-duration exposure, entered into each extensive ledger
          // once per cell. Production and enthalpy changes are increments.
          const auto& outcome=group[f];
          if(outcome.samples) {
            const double mass=site.volume*site.density;
            step.reaction.sampled_mass_kg+=mass*(double(outcome.samples)/parts);
            step.reaction.reacting_mass_kg+=mass*(outcome.reacting/parts);
          }
        }
      }
    }
    reused_intervals_=reactor_->hits;
    return {};
  } catch(...) {
    reactor_->ready=reactor_->accurate_ready=reactor_->depletion_ready=false;
    return reject("reactor_exception");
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
Status GasReaction::prepare(const GasMechanism&,GasTolerances,std::optional<double>,double,
                            ReactionInput) { return kReactor; }
Status GasReaction::integrate(const SupersonicGas&,const GasGrid&,const GasConserved*,GasConserved*,
                               std::size_t,double,GasStepReport&,Span<const double>,Span<const double>,std::size_t,
                               ReactionWindow*,ReactionRejection*) noexcept { return kReactor; }
Status GasReaction::heat_rate(const SupersonicGas&,const GasPrimitive&,double&,
                               Span<double>,ReactionSite,ReactionRate*) const noexcept {
  return kReactor;
}
#endif
}  // namespace hundun::detail
