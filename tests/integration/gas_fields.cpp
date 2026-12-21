// SPDX-License-Identifier: Apache-2.0
// A reacting block with the supplied GTMC input. No flow driver, no imported
// checkpoint and no change to the parent case. Compare identical PH/Y tasks.
#include "chem_batch_detail.hpp"
#include "chem_fuel_detail.hpp"
#include "chem_gas_detail.hpp"
#include "chem_source_detail.hpp"
#include "linsys_equation_detail.hpp"
#include "pdf_step_detail.hpp"
#include "gas_fields_transport.hpp"
#include "gas_fields_io.hpp"
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hundun;
using namespace hundun::detail;
void require(bool test,const char* operation) {
  if (!test) throw std::runtime_error(operation);
}
void check(hundun::Status status, const char* operation) {
  if (!status) throw std::runtime_error(std::string(operation)+" code="+
      std::to_string(int(status.code))+" detail="+std::to_string(status.detail));
}
std::size_t index(const portable::GasIdentity& gas,const std::string& name) {
  auto it=std::find(gas.species_names.begin(),gas.species_names.end(),name);
  require(it!=gas.species_names.end(),"test species");
  return static_cast<std::size_t>(it-gas.species_names.begin());
}
void check_streams(ValidatedModel model,const portable::GasIdentity& gas) {
  const auto h=index(gas,"H2"),c=index(gas,"CH4"),n=index(gas,"N2"),o=index(gas,"O2");
  FuelMap map;
  require(!map.bind(model,gas,SIZE_MAX,true,false) && map.components.size()==1 &&
          map.contains(c),"original pure endpoint");
  require(!map.bind(model,gas,c,true,false) && map.components.size()==1 &&
          map.contains(c),"one fuel in two phases");
  require(map.bind(model,gas,h,true,false),"ambiguous pilot and vapor");
  FuelStream feed;
  feed.basis="mole";
  feed.composition={{"H2",.8},{"N2",.2}};
  feed.combustibles={"H2"};
  feed.minimum_kmol_per_kg=1e-12;
  model.reaction.fuels={feed};
  model.reaction.esf->tcr.fuel="CH4";
  require(!map.bind(model,gas,SIZE_MAX,true,true),"hydrogen binding");
  std::vector<double> y(gas.species_names.size());
  y[c]=y[n]=y[o]=.3;
  require(!map.active(y.data()),"methane, inert and oxidizer must not activate");
  y[h]=2e-12*gas.molecular_weights_kg_per_kmol[h];
  require(map.active(y.data()),"hydrogen selection");
  feed.composition.push_back({"CH4",.25});
  feed.combustibles.push_back("CH4");
  model.reaction.fuels={feed};
  require(!map.bind(model,gas,h,true,false) && map.components.size()==2,"mixed stream");
  y[c]=0.;
  require(map.active(y.data()),"hydrogen in mixed fuel");
  y[h]=0.;y[c]=.1;
  require(map.active(y.data()),"methane in mixed fuel");
  std::vector<double> weights;
  double offset=2*.23/gas.molecular_weights_kg_per_kmol[o];
  require(map.bilger(gas,weights,offset),"Bilger binding");
  const double z=std::inner_product(weights.begin(),weights.end(),map.reference.begin(),offset);
  require(std::abs(z-1.)<1e-13 && std::abs(weights[o]*.23+offset)<1e-13 &&
          map.reference[n]>0. && !map.contains(n),"diluted endpoints");
  std::cout<<"FUEL_CHECK legacy=CH4 hydrogen_only=H2 tracked=CH4 blend=H2,CH4 diluent=N2 z_f="<<z<<'\n';
}
using Row=std::vector<double>;
Row batch(ProductReactionSources& provider,const ValidatedModel& model,
          const char* name,int rank) {
  const auto& gas=provider.gas_identity();
  const auto ns=gas.species_names.size(),o=index(gas,"O2"),n=index(gas,"N2");
  const auto fields=model.reaction.esf->fields;
  ProductEsf esf;
  int ranks=0;
  MPI_Comm_size(MPI_COMM_WORLD,&ranks);
  const MeshPatch patch{{3*rank,0,0},{3,3,3},{ranks,1,1},{rank,0,0}};
  check(esf.configure(model,provider,patch,{3*ranks,3,3}),"PDF plan");
  ThermodynamicsPlan thermo;
  check(ThermodynamicsPlan::compile(model.thermophysics,
      {model.transported_scalars.data(),model.transported_scalars.size()},thermo),"thermodynamics");
  const auto& fuel=esf.fuels();
  require(!fuel.reference.empty(),"missing fuel reference");
  if (!rank) {
    esf.describe_fuel(gas);
    std::cout<<"GAS_PLAN backend="<<name<<" identity="<<provider.fingerprint()
             <<" closure="<<gas.species_names.at(provider.dependent_index())<<'\n';
  }
  const portable::Revision rev{0,1,1};
  constexpr double p=100000.;
  const double dt=model.time.initial_dt;
  ChemistryBatch work(*provider.gas_advance());
  const auto count=3*3*3*fields;
  Row state(ns*count),h(count),d(ns),sp(ns),wdot(ns),delta(ns),out(ns),result;
  std::vector<portable::GasSample> samples(count);
  std::size_t selected{};
  double max_delta=0;
  const bool transport=std::getenv("HUNDUN_TEST_TRANSPORT");
  for (unsigned i=0;i<count;++i) {
    auto* y=state.data()+i*ns;
    const double f=i%7 ? .018+.002*((i+rank)%8) : 0.;
    for (std::size_t k=0;k<ns;++k) y[k]=f*fuel.reference[k];
    y[o]+=.2329*(1-f); y[n]+=.7671*(1-f);
    if (fuel.active(y)) ++selected;
    portable::GasQuery q{rev,gas.composition_fingerprint,
        portable::GasStateCoordinates::pressure_temperature,p,0,1400.+20.*(i%13),y,ns};
    portable::GasQueryOutput a{{},d.data(),sp.data(),wdot.data(),ns};
    require(provider.gas_query()->query_gas(q,a)==portable::Status::success,"thermodynamic sample");
    samples[i]=a.sample;
    h[i]=a.sample.enthalpy_j_per_kg;
    result.insert(result.end(),wdot.begin(),wdot.end());
  }
  require(selected>0 && selected<count,"activation coverage");
  if (transport) {
    gas_fields_transport(patch,model,provider,state,h,samples);
    result.clear();
    selected=0;
    for (unsigned i=0;i<count;++i) {
      const auto* y=state.data()+i*ns;
      selected+=fuel.active(y);
      portable::GasQuery q{rev,gas.composition_fingerprint,
          portable::GasStateCoordinates::pressure_enthalpy,p,h[i],0,y,ns};
      portable::GasQueryOutput a{{},d.data(),sp.data(),wdot.data(),ns};
      require(provider.gas_query()->query_gas(q,a)==portable::Status::success,"transported PH");
      samples[i]=a.sample;
      result.insert(result.end(),wdot.begin(),wdot.end());
    }
  }
  result.reserve(count*(3*ns+3));
  Row viscosity(count);
  double start=MPI_Wtime();
  work.reset(ns,rev,0.,dt,count);
  for (unsigned i=0;i<count;++i) {
    const auto* y=state.data()+i*ns;
    work.add(p,h[i],y,fuel.active(y),&samples[i]);
  }
  check(work.execute(MPI_COMM_WORLD),"MPI chemistry");
  for (unsigned i=0;i<count;++i) {
    const auto* y=state.data()+i*ns;
    portable::GasAdvanceQuery q{{rev,gas.composition_fingerprint,
        portable::GasStateCoordinates::pressure_enthalpy,p,h[i],0,y,ns},0.,dt};
    portable::GasAdvanceOutput a{{},out.data(),delta.data(),ns};
    require(work.advance_gas(q,a)==portable::Status::success,"task return");
    double sum=0;
    for (std::size_t k=0;k<ns;++k) {
      require(std::isfinite(out[k]) && out[k]>=0. && std::isfinite(delta[k]),"bounded result");
      if (!fuel.active(y)) require(out[k]==y[k],"inactive row changed");
      max_delta=std::max(max_delta,std::abs(out[k]-y[k]));
      sum+=out[k];
    }
    require(std::abs(sum-1.)<2e-12,"species closure");
    result.insert(result.end(),out.begin(),out.end());
    result.insert(result.end(),delta.begin(),delta.end());
    viscosity[i]=a.final_sample.viscosity_pa_s;
    result.push_back(a.final_sample.temperature_k);
    result.push_back(a.final_sample.density_kg_per_m3);
    result.push_back(a.final_sample.enthalpy_j_per_kg);
  }
  require(max_delta>0.,"zero chemical response");
  if (!rank) std::cout<<"GAS_BLOCK backend="<<name<<" per_rank="<<count<<" selected="<<selected
      <<" dt="<<dt<<" max_delta_y="<<max_delta<<" local_s="<<MPI_Wtime()-start<<'\n';
  // Rebuild the native field layout outside the timed batch. The block
  // has no unresolved eddy viscosity and starts from the four-field mean.
  const auto cells=count/fields;
  const auto stride=ns+1;
  std::vector<RestartImageField> image(fields+2);
  for (unsigned f=0;f<fields;++f) {
    image[f].role=RestartFieldRole::stochastic_field;
    image[f].components=static_cast<std::uint8_t>(stride);
    image[f].values.resize(cells*stride);
  }
  auto& cache=image[fields];
  cache.role=RestartFieldRole::stochastic_transport;
  cache.components=4;
  cache.values.resize(cells*4);
  auto& aux=image[fields+1];
  aux.role=RestartFieldRole::stochastic_auxiliary;
  aux.components=static_cast<std::uint8_t>(stride);
  aux.values.resize(cells*stride);
  const auto mapping=provider.species_indices();
  require(mapping.size==ns-1,"species layout");
  Row mean(ns-1);
  for (unsigned cell=0;cell<cells;++cell) {
    for (unsigned f=0;f<fields;++f) {
      auto i=cell*fields+f;
      auto row=image[f].values.data()+cell*stride;
      const auto state_out=result.data()+count*ns+i*(2*ns+3);
      std::copy_n(state_out,ns,row);
      row[ns]=state_out[2*ns+2];
      for (std::size_t k=0;k<stride;++k) aux.values[cell*stride+k]+=row[k]/fields;
      cache.values[4*cell+2]+=viscosity[i]/fields;
    }
    cache.values[4*cell]=cache.values[4*cell+2]/model.transported_scalars.front().molecular_schmidt;
  }
  if (const char* dir=std::getenv("HUNDUN_TEST_RESTART"))
    gas_fields_io(std::filesystem::path(dir)/(std::to_string(model.fingerprint)+"-"+name),
                  patch,{3*ranks,3,3},model,provider,image,p,dt);
  for (unsigned cell=0;cell<cells;++cell) {
    const double* accepted=aux.values.data()+cell*stride;
    for (std::size_t s=0;s<mapping.size;++s) mean[s]=accepted[mapping.data[s]];
    check(esf.validate_restart_cell(image,0,cell,{mean.data(),mean.size()},accepted[ns],
        p,provider,thermo,rev),"native material restore");
  }
  if (!rank) std::cout<<"GAS_FIELDS backend="<<name<<" species="<<ns<<" fields="<<fields
      <<" stride="<<stride<<" validated_cells_per_rank="<<cells<<'\n';
  return result;
}
void run(const std::filesystem::path& root,int rank) {
  ValidatedModel model;
  check(CaseCompiler::load_and_compile(MPI_COMM_WORLD,root,model),"case load");
  if (!rank) std::cout<<"INPUT fingerprint="<<model.fingerprint<<" phase="<<model.reaction.phase<<'\n';
  auto& r=model.reaction;
  const bool generated=r.generated_rates;
  r.generated_rates=false;
  ProductReactionSources direct;
  check(direct.configure(model,{},root),"direct gas");
  if (!generated) {
    check_streams(model,direct.gas_identity());
    return;
  }
  if (!rank) std::cout<<"CONTROL basis="<<(r.mass_tolerances ? "mass_fraction" : "reference_molar")
      <<" rtol="<<(r.mass_tolerances ? r.relative_tolerance : 0.)
      <<" atol="<<(r.mass_tolerances ? r.absolute_tolerance : 1.e-10)<<'\n';
  const auto reference=batch(direct,model,"direct",rank);
  r.generated_rates=true;
  auto rates=load_rates(MPI_COMM_WORLD,root,r.mechanism_file,r.phase,r.mechanism_sha256);
  ProductReactionSources generated_gas;
  check(generated_gas.configure(model,{},root,rates),"generated gas");
  const auto result=batch(generated_gas,model,"generated",rank);
  require(result.size()==reference.size(),"size");
  const auto ns=direct.gas_identity().species_names.size();
  const auto rows=3*3*3*r.esf->fields; const auto first=std::size_t(rows)*ns;
  double maxima[6]{};
  double worst=0;
  std::size_t at=0;
  for (std::size_t i=0;i<result.size();++i) {
    require(std::isfinite(reference[i]) && std::isfinite(result[i]),"nonfinite response");
    const auto c=i<first ? 0 : (i-first)%(2*ns+3);
    const auto group=i<first ? 0 : c<ns ? 1 : c<2*ns ? 2 : 3+c-2*ns;
    const double error=std::abs(result[i]-reference[i]);
    maxima[group]=std::max(maxima[group],error);
    if (error/(1.+std::abs(reference[i]))>worst) {
      worst=error/(1.+std::abs(reference[i]));
      at=i;
    }
  }
  std::fprintf(stdout,"GAS_ERROR rank=%d rate=%g y=%g delta=%g T=%g rho=%g h=%g worst_i=%zu ref=%.16g generated=%.16g\n",
      rank,maxima[0],maxima[1],maxima[2],maxima[3],maxima[4],maxima[5],at,reference[at],result[at]);
  MPI_Allreduce(MPI_IN_PLACE,&worst,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
  if (!rank) std::cout<<"GAS_COMPARE max_scaled_error="<<worst<<'\n';
  require(worst<1.e-8,"gas response difference");
}
}
int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank{};
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  try {
    std::cout<<std::setprecision(15);
    require(argc>1,"expected gas case directories");
    for(int n=1;n<argc;++n) run(argv[n],rank);
  } catch (const std::exception& e) {
    std::cerr<<"gas check rank="<<rank<<' '<<e.what()<<'\n';
    MPI_Abort(MPI_COMM_WORLD,1);
    return 1;
  }
  MPI_Finalize();
}
