// SPDX-License-Identifier: Apache-2.0
#include "chem_phase_detail.hpp"

#include <stdexcept>
#include <utility>

#ifdef HUNDUN_REACTING_CANTERA
#include "cantera.hpp"
#include "chem_gas_detail.hpp"
#include "chem_source_detail.hpp"
#include "data_case_hash_detail.hpp"

#include "cantera/base/Solution.h"
#include "cantera/kinetics/Kinetics.h"
#include "cantera/thermo/ThermoPhase.h"
#include "cantera/transport/Transport.h"
#include <algorithm>
#include <array>
#include <string_view>
#include <cmath>
#include <cstdio>
#endif

namespace hundun::detail {

#ifdef HUNDUN_REACTING_CANTERA
namespace {
// Retain the COAST thermodynamic domain and the existing split-CN
// integration controls. The chemical activation test belongs to the caller.
constexpr double lower=273.15f, upper=6000.;
constexpr chemistry::ChemistrySolverConfig controls{0.,GasPhase::molar_tolerance,5000,true,true,false};

GasPoint point(const portable::GasSample& sample) noexcept {
  return {sample.temperature_k,sample.density_kg_per_m3,sample.enthalpy_j_per_kg,
          sample.cp_j_per_kg_k,sample.viscosity_pa_s,sample.conductivity_w_per_m_k};
}
} // namespace

struct GasPhase::Impl {
  std::shared_ptr<Cantera::Solution> solution;
  std::shared_ptr<Cantera::ThermoPhase> thermo;
  std::shared_ptr<Cantera::Transport> transport;
  std::shared_ptr<chemistry::CanteraBackendRuntime> runtime;
  std::unique_ptr<chemistry::CanteraWorkspacePool> pool;
  std::unique_ptr<chemistry::CanteraBackend> backend;
  ProductReactionSources source;
  std::uint64_t key{},composition{};
  std::vector<double> formation,diffusion,enthalpy,rates,delta;

  // Never change the thermochemistry to match a different input schema.
  // The external source binding reuses the existing material reactor and
  // its element, mass, closure-species and energy accounting.
  void bind(const chemistry::CanteraBackendConfig& config,unsigned fields) {
    runtime=std::make_shared<chemistry::CanteraBackendRuntime>(config);
    pool=std::make_unique<chemistry::CanteraWorkspacePool>(runtime,1);
    backend=chemistry::make_cantera_backend(config,*pool);
    const auto& id=backend->gas_identity();
    const auto& ref=backend->closure_identity();
    const auto n=id.species_names.size();
    if (id.species_names!=config.species_names ||
        id.molecular_weights_kg_per_kmol!=thermo->molecularWeights() ||
        ref.species.size()!=n || backend->ideal_gas_nasa7().species_count!=n)
      throw std::invalid_argument("gas phase requires matching ideal-gas NASA7 data");

    ValidatedModel model;
    auto& reaction=model.reaction;
    reaction.mode=fields ? ReactionMode::esf_tpdf : ReactionMode::finite_rate_mean;
    if (fields) reaction.esf.emplace().fields=fields;
    reaction.phase=id.phase;
    reaction.mechanism_sha256=id.mechanism_sha256;
    model.time.scheme=TimeScheme::cn_be;
    model.thermophysics.species.resize(n);
    formation.resize(n);
    diffusion.resize(n);
    enthalpy.resize(n);
    rates.resize(n);
    delta.resize(n);
    for (std::size_t k=0;k<n;++k) {
      auto& entry=model.thermophysics.species[k];
      entry.stable_name=id.species_names[k];
      entry.molecular_weight=id.molecular_weights_kg_per_kmol[k];
      formation[k]=ref.species[k].formation_enthalpy_j_per_kg;
      if (k!=config.dependent) model.transported_scalars.push_back(
          {entry.stable_name,TransportedScalarRole::species});
    }
    if (!source.configure(model,{backend.get(),backend.get(),&ref},{}) ||
        source.dependent_index()!=config.dependent)
      throw std::invalid_argument("gas phase source and transported species disagree");

    composition=id.composition_fingerprint;
    case_input::Hash64 hash;
    hash.integer(source.fingerprint());
    hash.integer(config.dependent);
    hash.real(controls.relative_tolerance);
    hash.real(controls.absolute_tolerance);
    hash.integer(controls.maximum_internal_steps);
    hash.text("fixed-T-rho;mixture-averaged");
    hash.text(runtime->reaction_model());
    if (config.rates) {
      hash.text(config.rates->key);
      hash.text(config.rates->binary_sha256);
    }
    key=hash.finish();
  }

  bool sample(portable::GasStateCoordinates coordinate,double p,double h,double t,
              const double* y,GasPoint& out,bool with_transport) noexcept {
    portable::GasQuery query{{0,1,1},composition,coordinate,p,h,t,y,formation.size()};
    portable::GasQueryOutput result{{},diffusion.data(),enthalpy.data(),rates.data(),formation.size()};
    auto* gas=source.gas_query();
    const auto status=with_transport ? gas->query_sample(query,result) :
                                       gas->query_thermo(query,result);
    if (status!=portable::Status::success) return false;
    out=point(result.sample);
    return true;
  }
};
#else
struct GasPhase::Impl {};
#endif

GasPhase::GasPhase()=default;
GasPhase::~GasPhase()=default;
GasPhase::GasPhase(GasPhase&&) noexcept=default;
GasPhase& GasPhase::operator=(GasPhase&&) noexcept=default;

#ifdef HUNDUN_REACTING_CANTERA

void GasPhase::open(MPI_Comm comm,const std::filesystem::path& root,const std::string& file,
                    const std::string& sha256,const std::string& phase,
                    const std::string& closure,const std::string& rates,
                    const std::string& thermo,unsigned fields) {
  int rank{},size{};
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);
  struct Choice {const char* rates; const char* thermo;};
  // Keep a working accelerated component when its partner fails. The
  // explicit axis of a mixed request is fixed throughout this search.
  constexpr Choice candidates[]={
    {"kinetix","kinetix"}, {"kinetix","source_nasa7"},
    {"generated","kinetix"}, {"direct","kinetix"},
    {"generated","source_nasa7"}, {"direct","source_nasa7"}
  };
  auto requested=[&](Choice c) {
    return (rates=="auto" || rates==c.rates) && (thermo=="auto" || thermo==c.thermo);
  };
  if (!rank) std::printf("GAS_REQUEST rates=%s thermo=%s phase=%s\n",
                         rates.c_str(),thermo.c_str(),phase.c_str());
  const double start=MPI_Wtime();
  for (const auto& candidate:candidates) {
    if (!requested(candidate)) continue;
    const bool direct=std::string_view(candidate.rates)=="direct" &&
                      std::string_view(candidate.thermo)=="source_nasa7";
    std::unique_ptr<Impl> state;
    int failure=size;
    std::array<char,512> reason{};
    try {
      chemistry::CanteraBackendConfig config;
      if (!direct)
        config.rates=load_rates(comm,root,file,phase,sha256,candidate.rates,candidate.thermo);
      config.mechanism={root/file,sha256,phase};
      config.chemistry=controls;
      config.minimum_temperature=lower;
      config.maximum_temperature=upper;
      config.continuous_enthalpy=false;
      state=std::make_unique<Impl>();
      state->solution=Cantera::newSolution(config.mechanism.file.string(),phase,"mixture-averaged");
      state->thermo=state->solution->thermo();
      state->transport=state->solution->transport();
      const auto& gas=*state->thermo;
      if (phase.empty() || gas.name()!=phase || gas.type()!="ideal-gas" ||
          gas.nSpecies()<2 || !state->solution->kinetics()->nReactions() || !state->transport)
        throw std::invalid_argument("expected a named reacting ideal-gas phase with transport data");
      config.species_names=gas.speciesNames();
      const auto i=std::find(config.species_names.begin(),config.species_names.end(),closure);
      if (i==config.species_names.end()) throw std::invalid_argument("unknown gas closure species");
      config.dependent=std::size_t(i-config.species_names.begin());
      state->bind(config,fields);
    } catch (const std::exception& e) {
      failure=rank;
      std::snprintf(reason.data(),reason.size(),"%s",e.what());
    }
    // A loader, the species map or the host library can fail on a single
    // rank. No rank may enter the next collective with a different choice.
    if (MPI_Allreduce(MPI_IN_PLACE,&failure,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS)
      throw std::runtime_error("material selection collective failed");
    if (failure!=size) {
      if (MPI_Bcast(reason.data(),int(reason.size()),MPI_CHAR,failure,comm)!=MPI_SUCCESS)
        throw std::runtime_error("material diagnostic broadcast failed");
      for (auto& c:reason) if (c=='\r' || c=='\n') c=' ';
      if (!rank) std::fprintf(stderr,"GAS_UNAVAILABLE rates=%s thermo=%s rank=%d reason=%s\n",
          candidate.rates,candidate.thermo,failure,reason.data());
      continue;
    }
    unsigned long long id=state->key,lo{},hi{};
    if (MPI_Allreduce(&id,&lo,1,MPI_UNSIGNED_LONG_LONG,MPI_MIN,comm)!=MPI_SUCCESS ||
        MPI_Allreduce(&id,&hi,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm)!=MPI_SUCCESS || lo!=hi)
      throw std::runtime_error("material runtime identities differ across ranks");
    const auto& gas=*state->thermo;
    if (!rank && direct) std::printf(
        "GAS_RATES backend=direct integrator=cvode constraint=fixed_T_rho thermo=source_nasa7 "
        "phase=%s species=%zu reactions=%zu key=none sha256=none cache=none build_s=0 cache_s=0\n",
        phase.c_str(),gas.nSpecies(),state->solution->kinetics()->nReactions());
    if (!rank) std::printf(
        "GAS_PHASE phase=%s mechanism_sha256=%s species=%zu closure=%s rates=%s "
        "thermo=%s transport=mixture-averaged fit_K=[%.10g,%.10g] "
        "admit_K=[%.10g,%.10g] integrator=cvode fixed_T_rho=1 rtol=%.10g atol_kmol_kg=%.10g "
        "max_steps=%d identity=%llu load_s=%.6g\n",
        phase.c_str(),sha256.c_str(),gas.nSpecies(),closure.c_str(),candidate.rates,candidate.thermo,
        gas.minTemp(),gas.maxTemp(),lower,upper,controls.relative_tolerance,controls.absolute_tolerance,
        controls.maximum_internal_steps,id,MPI_Wtime()-start);
    impl_=std::move(state);
    return;
  }
  throw std::runtime_error("no compatible material implementation for "+rates+"/"+thermo);
}

const portable::GasIdentity& GasPhase::identity() const {
  if (!impl_) throw std::logic_error("gas phase not open");
  return impl_->source.gas_identity();
}

const std::vector<double>& GasPhase::formation() const {
  if (!impl_) throw std::logic_error("gas phase not open");
  return impl_->formation;
}

std::size_t GasPhase::closure() const {
  if (!impl_) throw std::logic_error("gas phase not open");
  return impl_->source.dependent_index();
}

std::uint64_t GasPhase::fingerprint() const {
  return impl_ ? impl_->key : 0;
}

bool GasPhase::pt(double p,double t,const double* y,GasPoint& out,bool transport) noexcept {
  return impl_ && impl_->sample(portable::GasStateCoordinates::pressure_temperature,p,0.,t,y,out,transport);
}

bool GasPhase::ph(double p,double h,const double* y,GasPoint& out,bool transport) noexcept {
  return impl_ && impl_->sample(portable::GasStateCoordinates::pressure_enthalpy,p,h,0.,y,out,transport);
}

bool GasPhase::viscosity(double p,double t,const double* y,double& mu) noexcept {
  if (!impl_ || !y || !(p>0.) || !std::isfinite(p) || !(t>=lower && t<=upper)) return false;
  double total=0.;
  for (std::size_t i=0;i<impl_->formation.size();++i) {
    if (!(y[i]>=0. && y[i]<=1.)) return false;
    total+=y[i];
  }
  if (std::abs(total-1.)>1.e-12*impl_->formation.size()) return false;
  try {
    impl_->thermo->setMassFractions_NoNorm(y);
    impl_->thermo->setState_TP(t,p);
    mu=impl_->transport->viscosity();
    return mu>0. && std::isfinite(mu);
  } catch (...) {
    return false;
  }
}

bool GasPhase::react(double p,double h,const double* y,double dt,double* result,
                     GasPoint& out,double& heat,unsigned& steps) noexcept {
  if (!impl_ || !(dt>0.) || !result) return false;
  const auto n=impl_->formation.size();
  portable::GasAdvanceQuery query{{{0,1,1},impl_->composition,
      portable::GasStateCoordinates::pressure_enthalpy,p,h,0.,y,n},0.,dt,false};
  portable::GasAdvanceOutput output{{},result,impl_->delta.data(),n};
  if (impl_->source.gas_advance()->advance_gas(query,output)!=portable::Status::success ||
      output.completed_duration_s!=dt) return false;
  out=point(output.final_sample);
  heat=output.integrated_heat_release_j_per_m3;
  steps=output.internal_step_count;
  return true;
}

#else

void GasPhase::open(MPI_Comm,const std::filesystem::path&,const std::string&,
                    const std::string&,const std::string&,const std::string&,const std::string&,
                    const std::string&,unsigned) {
  throw std::runtime_error("gas phase requires HUNDUN_ENABLE_REACTING_CANTERA");
}
const portable::GasIdentity& GasPhase::identity() const {
  throw std::logic_error("gas phase unavailable");
}
const std::vector<double>& GasPhase::formation() const {
  throw std::logic_error("gas phase unavailable");
}
std::size_t GasPhase::closure() const { throw std::logic_error("gas phase unavailable"); }
std::uint64_t GasPhase::fingerprint() const { return 0; }
bool GasPhase::pt(double,double,const double*,GasPoint&,bool) noexcept { return false; }
bool GasPhase::ph(double,double,const double*,GasPoint&,bool) noexcept { return false; }
bool GasPhase::viscosity(double,double,const double*,double&) noexcept { return false; }
bool GasPhase::react(double,double,const double*,double,double*,GasPoint&,double&,unsigned&) noexcept {
  return false;
}

#endif
} // namespace hundun::detail
