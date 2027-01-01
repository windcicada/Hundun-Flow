// SPDX-License-Identifier: Apache-2.0
#include "chem_material_detail.hpp"

#ifdef HUNDUN_REACTING_CANTERA
#include "cantera.hpp"
#include "chem_orders_detail.hpp"
#include "chem_progress_detail.hpp"
#include "cantera/base/Solution.h"
#include "cantera/thermo/ThermoPhase.h"
#include "cantera/thermo/Species.h"
#include "cantera/thermo/SpeciesThermoInterpType.h"
#include "thermo_input_detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#endif

namespace hundun::detail {
namespace {
constexpr Status kGas{StatusCode::invalid_case,871U};
constexpr Status kSample{StatusCode::numerical_failure,872U};
}  // namespace

Status GasPhaseView::sample_diffusion(
    double p, double t, Span<const double> y, Span<double> mass,
    Span<double> raw, Span<double> ordered, portable::GasSample& sample) const noexcept {
  const std::size_t n=independent.size+1;
  if (!*this || !y.data || y.size!=independent.size || !mass.data || mass.size!=n ||
      !raw.data || raw.size!=n || !ordered.data || ordered.size!=n) return kSample;
  double sum{};
  for (std::size_t k=0; k<y.size; ++k) {
    mass.data[independent.data[k]]=y.data[k];
    sum+=y.data[k];
  }
  mass.data[closure]=1.-sum;
  const portable::GasQuery state{{0,1,1},identity->composition_fingerprint,
      portable::GasStateCoordinates::pressure_temperature,p,0.,t,mass.data,n};
  portable::GasQueryOutput out{{},raw.data,nullptr,nullptr,n};
  if (query->query_transport(state,out)!=portable::Status::success) return kSample;
  for (std::size_t k=0; k<y.size; ++k) ordered.data[k]=raw.data[independent.data[k]];
  ordered.data[y.size]=raw.data[closure];
  sample=out.sample;
  return {};
}

#ifdef HUNDUN_REACTING_CANTERA
std::shared_ptr<Cantera::Solution> open_phase(chemistry::CanteraBackendConfig& config,
                                              const std::string& closure) {
  const auto& phase=config.mechanism.phase;
  auto source=Cantera::newSolution(config.mechanism.file.string(),phase,"mixture-averaged");
  const auto& gas=*source->thermo();
  if(phase.empty() || gas.name()!=phase || gas.type()!="ideal-gas" || gas.nSpecies()<2)
    throw std::invalid_argument("expected a named ideal-gas phase with at least two species");
  config.species_names=gas.speciesNames();
  const auto& names=config.species_names;
  const auto it=std::find(names.begin(),names.end(),closure);
  if(it==names.end()) throw std::invalid_argument("unknown gas closure species "+closure);
  config.dependent=std::size_t(it-names.begin());
  return source;
}

namespace {
// Inspect the same original phase used to prepare the linked-order backend.
// Only the derivative veto uses the two stored hydrogen coefficients.
bool bind_progress(ProgressPlan& dest,const std::vector<std::string>& names,
                   Cantera::Solution& source,const ThermophysicalSpec& spec) {
  if(names.size()!=7 || names.back()!="N2" || spec.species.size()!=7 ||
     chemistry::detail::jl4_trials(source).empty()) return false;
  auto slot=[&](const char* name) {
    return std::size_t(std::find(names.begin(),names.end(),name)-names.begin());
  };
  dest.ch4=slot("CH4");
  dest.o2=slot("O2");
  dest.co2=slot("CO2");
  dest.co=slot("CO");
  dest.h2o=slot("H2O");
  dest.h2=slot("H2");
  dest.n2=slot("N2");
  if(std::max({dest.ch4,dest.o2,dest.co2,dest.co,
               dest.h2o,dest.h2,dest.n2})>=names.size()) return false;
  dest.split_k=spec.species.front().temperature_switch;
  for(const auto& s:spec.species)
    if(!(s.temperature_switch>0.) || s.temperature_switch!=dest.split_k) return false;
  const auto kinetics=source.kinetics();
  // jl4_trials has already identified exact stoichiometry, orders, reverse
  // directions and regularization flags without assuming channel order.
  for(std::size_t i=0;i<kinetics->nReactions();++i) {
    const auto r=kinetics->reaction(i);
    const auto k=std::dynamic_pointer_cast<Cantera::ArrheniusRate>(r->rate());
    if(!k) return false;
    const ProgressPlan::Arrhenius p{k->preExponentialFactor(),k->temperatureExponent(),
                                 k->activationEnergy()/Cantera::GasConstant};
    if(!(p.a>0. && std::isfinite(p.a) && std::isfinite(p.b) &&
         p.theta_k>=0. && std::isfinite(p.theta_k))) return false;
    constexpr const char* key="hundun-order-regularization";
    if(!r->input.hasKey(key)) continue;
    const auto& settings=r->input.at(key).as<Cantera::AnyMap>();
    if(settings.at("model").asString()!="concentration_c1_v1") return false;
    const double n=settings.convert("negative-floor","kmol/m^3");
    const double f=settings.convert("fractional-floor","kmol/m^3");
    if(!(f>0. && std::isfinite(f) && n>=f && std::isfinite(n))) return false;
    if(dest.fractional_floor>0. && (dest.fractional_floor!=f || dest.negative_floor!=n))
      return false;
    dest.negative_floor=n;
    dest.fractional_floor=f;
    const auto h=r->orders.find("H2");
    if(h!=r->orders.end() && h->second==.25) dest.oxidation=p;
    if(h!=r->orders.end() && h->second==-.75) dest.dissociation=p;
  }
  return dest.oxidation.a>0. && dest.dissociation.a>0. && dest.fractional_floor>0.;
}
}  // namespace

struct GasMechanism::Model {
  std::unique_ptr<chemistry::CanteraWorkspacePool> pool;
  std::unique_ptr<chemistry::CanteraBackend> backend;
  bool planned{},has_progress{};
  ProgressPlan progress{};
  std::vector<std::size_t> map;
  std::vector<double> mass,diffusion,rates;

  // Per mechanism and workspace. Only the constant-Schmidt query has
  // no ordered diffusion vector to restore. Bound storage for large gases.
  struct Transport {
    double pressure{},temperature{},density{};
    MolecularTransportState values{};
  };
  std::vector<Transport> states;
  std::vector<double> fractions;

  void reserve_transport(std::size_t independent) {
    std::size_t slots=512;
    while(slots && independent>32768/slots) slots/=2;
    states.resize(slots);
    fractions.resize(independent*slots);
  }

  std::size_t slot(double p,double t) const noexcept {
    std::uint64_t a{},b{};
    static_assert(sizeof(a)==sizeof(p));
    std::memcpy(&a,&p,sizeof(a));
    std::memcpy(&b,&t,sizeof(b));
    // Preserve the low bits of nearly equal pressures as well as their
    // exponents. Collisions only displace a slot, never identify states.
    const auto bits=a*0x9e3779b97f4a7c15ULL+b*0xbf58476d1ce4e5b9ULL;
    return (bits>>55)&(states.size()-1);
  }

  void expand(Span<const double> y,double* target) const noexcept {
    double sum{};
    for(std::size_t k=0;k<y.size;++k) {
      sum+=y.data[k];
      target[map[k]]=y.data[k];
    }
    target[map.back()]=1.-sum;
  }

  portable::GasQuery query(double p,double t,Span<const double> y) {
    expand(y,mass.data());
    return {{0,1,1},backend->composition().fingerprint,
            portable::GasStateCoordinates::pressure_temperature,p,0.,t,mass.data(),mass.size()};
  }
};

bool GasMechanism::planned_rates() const noexcept { return model_ && model_->planned; }

bool GasMechanism::kerosene_four_step() const noexcept {
  return model_ && model_->backend->kerosene_four_step();
}

const ProgressPlan* GasMechanism::progress_plan() const noexcept {
  return model_ && model_->has_progress ? &model_->progress : nullptr;
}

portable::GasQueryProvider* GasMechanism::provider() const noexcept {
  return model_ ? model_->backend.get() : nullptr;
}

GasPhaseView GasMechanism::phase_view() const noexcept {
  auto* gas=provider();
  if(!gas || model_->map.size()<2) return {};
  const auto& map=model_->map;
  return {gas,&gas->gas_identity(),{map.data(),map.size()-1},map.back()};
}

Status GasMechanism::open(const std::filesystem::path& path,const std::string& phase,
                          const std::string& digest,const std::string& closure,
                          ThermophysicalSpec& spec) {
  try {
    chemistry::CanteraBackendConfig cfg;
    cfg.mechanism={path,digest,phase};
    cfg.chemistry={1.e-10,1.e-14,5000};
    cfg.continuous_enthalpy=true;
    auto source=open_phase(cfg,closure);
    auto& thermo=*source->thermo();
    const auto n=cfg.species_names.size();
    if(n>kGasSpeciesLimit)
      throw std::invalid_argument("gas phase contains " + std::to_string(n) +
          " species, native material limit including closure is " +
          std::to_string(kGasSpeciesLimit));
    auto runtime=std::make_shared<chemistry::CanteraBackendRuntime>(cfg);
    auto m=std::make_shared<Model>();
    m->pool=std::make_unique<chemistry::CanteraWorkspacePool>(runtime,1);
    m->backend=chemistry::make_cantera_backend(cfg,*m->pool);
    auto table=m->backend->ideal_gas_nasa7();
    if(!table.species || table.species_count!=n) return kGas;
    m->planned=m->backend->bind_volume_rates();
    spec.minimum_temperature=table.minimum_temperature_k;
    spec.maximum_temperature=table.maximum_temperature_k;
    spec.temperature_relative_tolerance=1.e-12;
    spec.maximum_temperature_iterations=64;
    spec.closed_mass_relative_tolerance=1.e-12;
    spec.maximum_closed_mass_iterations=32;
    spec.maximum_closed_mass_relative_step=.2;
    spec.species.resize(n);
    m->mass.resize(n);
    m->diffusion.resize(n);
    m->rates.resize(n);
    std::vector<double> enthalpies(n),pure_h(n);
    reference_temperature_=std::clamp(300.,spec.minimum_temperature,spec.maximum_temperature);
    for(std::size_t i=0;i<n;++i) {
      const auto& p=table.species[i];
      auto& s=spec.species[i];
      s.stable_name=cfg.species_names[i];
      s.molecular_weight=p.molecular_weight_kg_per_kmol;
      s.temperature_switch=p.temperature_switch_k;
      s.nasa7_low=p.low;
      s.nasa7_high=p.high;
      // The shared gas range is the intersection of the species ranges.
      // A single NASA7 interval can be reported with its switch at the
      // species maximum, outside that intersection. Store the one active
      // polynomial twice so both table entries use the same coefficients.
      if(s.temperature_switch>=spec.maximum_temperature ||
         s.temperature_switch<=spec.minimum_temperature) {
        if(s.temperature_switch>=spec.maximum_temperature) s.nasa7_high=s.nasa7_low;
        else s.nasa7_low=s.nasa7_high;
        s.temperature_switch=.5*(spec.minimum_temperature+spec.maximum_temperature);
      }
      // Read the two derivatives from the unmodified source phase. The
      // integrated enthalpy in the solver still has a single continuous join.
      const auto fit=thermo.species(i)->thermo;
      std::array<double,2> cp{};
      double h{},entropy{};
      fit->updatePropertiesTemp(std::nextafter(s.temperature_switch,spec.minimum_temperature),
                                &cp[0],&h,&entropy);
      fit->updatePropertiesTemp(std::nextafter(s.temperature_switch,spec.maximum_temperature),
                                &cp[1],&h,&entropy);
      s.source_cp_over_r=cp;
      // The shared material descriptor requires finite pure reference values.
      // Face transport uses the mixture provider at the actual state.
      const double ref=reference_temperature_;
      m->mass[i]=1.;
      portable::GasQuery q{{0,1,1},m->backend->composition().fingerprint,
          portable::GasStateCoordinates::pressure_temperature,101325.,0.,ref,m->mass.data(),n};
      // A pure reference has no mixture gradient. Asking for diffusivities
      // here would evaluate a vanishing denominator for the bulk species.
      portable::GasQueryOutput props{{},m->diffusion.data(),enthalpies.data(),m->rates.data(),n};
      if(m->backend->query_sample(q,props)!=portable::Status::success) return kGas;
      pure_h[i]=props.sample.enthalpy_j_per_kg;
      s.viscosity_reference=props.sample.viscosity_pa_s;
      s.conductivity=props.sample.conductivity_w_per_m_k;
      m->mass[i]=0.;
      if(i!=cfg.dependent) m->map.push_back(i);
    }
    m->map.push_back(cfg.dependent);
    m->reserve_transport(n-1);
    weights_.resize(n);
    diffusivities_.resize(n);
    names_.resize(n);
    reference_h_.resize(n);
    for(std::size_t k=0;k<n;++k) {
      const auto& species=spec.species[m->map[k]];
      weights_[k]=species.molecular_weight;
      names_[k]=species.stable_name;
      reference_h_[k]=pure_h[m->map[k]];
    }
    element_names_.resize(thermo.nElements());
    for(std::size_t e=0;e<thermo.nElements();++e) element_names_[e]=thermo.elementName(e);
    elements_.resize(n*thermo.nElements());
    for(std::size_t e=0;e<thermo.nElements();++e)
      for(std::size_t k=0;k<n;++k)
        elements_[e*n+k]=thermo.nAtoms(m->map[k],e)*thermo.atomicWeight(e)/weights_[k];
    if(m->planned) m->has_progress=bind_progress(m->progress,names_,*source,spec);
    model_=std::move(m);
    return canonicalize_thermophysical_spec(spec);
  } catch(const std::exception& e) {
    std::fprintf(stderr,"Gas mechanism: %s\n",e.what());
    return kGas;
  }
}

Status GasMechanism::composition(Span<const double> y,Span<double> full) const noexcept {
  if(!model_ || !y.data || !full.data || y.size+1!=weights_.size() || full.size!=weights_.size())
    return kSample;
  model_->expand(y,full.data);
  return {};
}

Status GasMechanism::sample(double p,double t,Span<const double> y,
                            portable::GasSample& out) noexcept {
  if(!model_ || y.size+1!=weights_.size() || !y.data) return kSample;
  auto& m=*model_;
  portable::GasQueryOutput values{{},m.diffusion.data(),diffusivities_.data(),
                                  m.rates.data(),weights_.size()};
  if(m.backend->query_thermo(m.query(p,t,y),values)!=portable::Status::success)
    return kSample;
  out=values.sample;
  return {};
}

Status GasMechanism::evaluate(double p,double t,Span<const double> y,
                              MolecularTransportState& out,double& density,bool with_diffusion) noexcept {
  if(!model_ || y.size+1!=weights_.size() || !y.data) return kSample;
  auto& m=*model_;
  const auto n=weights_.size();
  portable::GasSample sample;
  const bool reuse=!with_diffusion && !m.states.empty();
  const auto index=reuse?m.slot(p,t):0;
  if(reuse) {
    const auto& entry=m.states[index];
    if(entry.density>0. && entry.pressure==p && entry.temperature==t &&
       std::memcmp(m.fractions.data()+index*y.size,y.data,y.size*sizeof(double))==0) {
      out=entry.values;
      density=entry.density;
      return {};
    }
  }
  if (with_diffusion) {
    const auto status=phase_view().sample_diffusion(p,t,y,{m.mass.data(),n},
        {m.diffusion.data(),n},{diffusivities_.data(),n},sample);
    if (!status) return status;
  } else {
    portable::GasQueryOutput v{{},m.diffusion.data(),diffusivities_.data(),m.rates.data(),n};
    if (m.backend->query_sample(m.query(p,t,y),v)!=portable::Status::success) return kSample;
    sample=v.sample;
  }
  out={sample.viscosity_pa_s,sample.conductivity_w_per_m_k};
  density=sample.density_kg_per_m3;
  if(reuse) {
    std::copy_n(y.data,y.size,m.fractions.data()+index*y.size);
    m.states[index]={p,t,density,out};
  }
  return {};
}
Status GasMechanism::production(double p,double t,Span<const double> y,double* rate,
                                chemistry::detail::KeroseneRates* columns) const noexcept {
  if(!model_ || y.size+1!=weights_.size() || !y.data || !rate) return kSample;
  auto& m=*model_;
  const auto n=weights_.size();
  // The backend publishes only after checking the entire rate vector.
  portable::GasQueryOutput v{{},nullptr,nullptr,rate,n};
  if(m.backend->query_impl(m.query(p,t,y),v,chemistry::CanteraBackend::Query::rates,columns)
     !=portable::Status::success) return kSample;
  // open() keeps mechanism order except for moving the closure species last.
  const auto closure=m.map.back();
  if(closure+1<n) {
    const double saved=rate[closure];
    for(std::size_t k=closure;k+1<n;++k) rate[k]=rate[k+1];
    rate[n-1]=saved;
  }
  return {};
}
#else
Status GasMechanism::composition(Span<const double>,Span<double>) const noexcept {return kSample;}
bool GasMechanism::planned_rates() const noexcept { return false; }
bool GasMechanism::kerosene_four_step() const noexcept { return false; }
const ProgressPlan* GasMechanism::progress_plan() const noexcept { return nullptr; }
portable::GasQueryProvider* GasMechanism::provider() const noexcept {return nullptr;}
GasPhaseView GasMechanism::phase_view() const noexcept {return {};}
Status GasMechanism::open(const std::filesystem::path&,const std::string&,const std::string&,
                          const std::string&,ThermophysicalSpec&) { return kGas; }
Status GasMechanism::sample(double,double,Span<const double>,portable::GasSample&) noexcept {
  return kSample;
}
Status GasMechanism::evaluate(double,double,Span<const double>,MolecularTransportState&,
                              double&,bool) noexcept { return kSample; }
Status GasMechanism::production(double,double,Span<const double>,double*,
                                chemistry::detail::KeroseneRates*) const noexcept {
  return kSample;
}
#endif
}  // namespace hundun::detail
