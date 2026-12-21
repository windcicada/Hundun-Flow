// SPDX-License-Identifier: Apache-2.0
#ifdef HUNDUN_COAST_RUNTIME

#include "data_remap_detail.hpp"
#include "chem_phase_detail.hpp"
#include "chem_fuel_detail.hpp"
#include "io_coast_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include "turb_vreman_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace hundun::detail {
namespace {

using Jl=JlSpecies;
constexpr int flow=PdfPlan::flow;
using Indices=std::array<int,Jl::count>;

Indices indices(const PdfPlan& plan) {
  Indices result{};
  for (int j=0;j<Jl::count;++j) {
    const auto i=std::find(plan.names.begin(),plan.names.end(),Jl::names[j]);
    if (i==plan.names.end())
      throw std::runtime_error(std::string("missing source species ")+Jl::names[j]);
    result[j]=int(i-plan.names.begin());
  }
  return result;
}

// Keep the equation-specific settings of all transported variables. Only
// new species inherit the group transport control from the physical deck.
template<class T>
void extend(BlockArray& array,const PdfPlan& next,const Indices& order,int tail) {
  auto* src=array.get<T>(flow+Jl::slots+tail);
  BlockArray dest;
  auto* out=dest.allocate<T>(flow+next.scalars+tail);
  std::copy_n(src,flow,out);
  for (int i=0;i<next.groups;++i) {
    const auto* from=src+flow+i*Jl::components;
    auto* to=out+flow+i*next.components;
    std::fill_n(to,next.species,from[0]);
    for (int j=0;j<Jl::count;++j) to[order[j]]=from[j];
    to[next.species]=from[Jl::count];
  }
  std::copy_n(src+flow+Jl::slots,tail,out+flow+next.scalars);
  array=std::move(dest);
}

void controls(CoastBlock& a,const PdfPlan& next,const Indices& order) {
  extend<int>(a.arrays.at("tvd"),next,order,3);
  extend<int>(a.arrays.at("icycl"),next,order,0);
  extend<float>(a.arrays.at("tol"),next,order,0);
  a.arrays["rnorm"].allocate<float>(flow+next.scalars);
  *a.arrays["nvt"].allocate<int>(1)=next.patch_width()-2;
  *a.arrays["nvp"].allocate<int>(1)=next.patch_width()-1;
  *a.arrays["nvma"].allocate<int>(1)=next.patch_width()+3;
  if (a.has("nfo")) {
    auto* base=a.arrays.at("nfo").allocate<int>(2*next.state_width());
    for (int i=0;i<2*next.state_width();++i) base[i]=i*a.n;
  }
  for (auto key:{"fold","fbar"}) a.arrays[key].allocate<float>((flow+next.scalars)*a.n);
  a.arrays["stochastic_source"].allocate<float>(next.scalars*a.n);
  // Keep the incoming pressure work, face fluxes and random stream. Rates
  // and previously sampled fields belong to the old mechanism.
  const int lo=-a.sy-a.sz;
  for (auto key:{"fsc","fsc2","rdot","prev_rdot"}) {
    auto& field=a.arrays[key];
    if (std::string_view(key)=="rdot") field.allocate<double>(next.components*a.n);
    else field.allocate<float>(next.components*a.n);
    field.shape={field.shape[0],2,1,next.components,lo,lo+a.n-1};
  }
  for (auto key:{"sumn","heat_fg"}) {
    auto& field=a.arrays[key];
    field.allocate<float>(a.n);
    field.shape={4,1,lo,lo+a.n-1};
  }
  std::fill_n(a.f("field_hdot"),next.groups*a.n,0.f);
  std::fill_n(a.f("drhodt"),a.n,0.f);
}

// The source record contains specific moles [kmol/kg] on the linked JL4
// transport weights. Preserve mass fractions, not these mole numbers, when
// the target mechanism has slightly different molecular weights.
struct Seed {
  GasPhase& phase;
  const PdfPlan& plan;
  const double* source;
  const double* weight;
  Indices map;
  std::vector<double> y;
  double defect{},dy{},dh{},target_defect{};
  long long samples{};

  Seed(CoastBlock& a,GasPhase& gas,const PdfPlan& next)
    : phase(gas),plan(next),source(a.d("wm")),
      weight(gas.identity().molecular_weights_kg_per_kmol.data()),
      map(indices(next)),y(next.species) {}

  void convert(const float* q,int stride,int cell) {
    // Only the seven mapped entries can be nonzero at import.
    double sum=0.;
    constexpr double roundoff=32.*std::numeric_limits<float>::epsilon();
    for (int j=0;j<Jl::count;++j) {
      const double mass=source[j]*q[j*stride];
      if (!(mass>=-roundoff))
        throw std::runtime_error(std::string("negative JL4 mass ")+Jl::names[j]+
                                 " at cell "+std::to_string(cell)+" Y="+std::to_string(mass));
      sum+=y[map[j]]=std::max(mass,0.);
    }
    defect=std::max(defect,std::abs(sum-1.));
    if (!(std::abs(sum-1.)<=roundoff))
      throw std::runtime_error("invalid JL4 mass sum at cell "+std::to_string(cell)+
                               " sum="+std::to_string(sum));
    for (int j:map) y[j]/=sum;
  }

  GasPoint state(double p,double t,int cell) {
    GasPoint result;
    if (!phase.pt(p,t,y.data(),result))
      throw std::runtime_error("gas p,T recovery failed at cell "+std::to_string(cell)+
                               " p="+std::to_string(p)+" T="+std::to_string(t));
    return result;
  }

  void fuel(CoastBlock& a) {
    // A methane-only partition archive does not carry a blend record.
    // A physical deck can also supply the already converted CH4/H2 stream.
    if (a.has("inlet_blend")) convert(a.arrays.at("inlet_blend").get<float>(Jl::count),1,-1);
    else y[map[Jl::ch4]]=1.;
    const auto point=state(*a.f("inlet_pressure"),*a.f("inlet_temp"),-1);
    auto* blend=a.arrays["inlet_blend"].allocate<float>(plan.components+1);
    for (int j:map) blend[j]=float(y[j]/weight[j]);
    blend[plan.species]=float(point.h);
    blend[plan.components]=float(point.rho);
    *a.f("f_c1")=blend[map[Jl::ch4]];
    *a.f("f_h1")=4.f*blend[map[Jl::ch4]]+2.f*blend[map[Jl::h2]];
  }

  void boundaries(CoastBlock& a) {
    const char* masks[]={"ibs","ibn","ibw","ibe","ibl","ibr"};
    const char* patches[]={"fsth","fnth","fwst","fest","flft","frht"};
    const int bounds[]={a.nx+4,a.ny+4,a.nz+4};
    float oxygen=0.f;
    for (int side=0;side<6;++side) {
      const int nj=bounds[(side/2+1)%3],nk=bounds[(side/2+2)%3];
      const auto* marker=a.i(masks[side]);
      auto& array=a.arrays.at(patches[side]);
      const auto* data=array.get<float>(Jl::patch*nj*nk);
      BlockArray dest;
      auto* values=dest.allocate<float>(plan.patch_width()*nj*nk);
      dest.shape={4,3,1,plan.patch_width(),1,nj,1,nk};
      for (int i=0;i<nj*nk;++i) {
        const auto* src=data+i*Jl::patch;
        auto* row=values+i*plan.patch_width();
        std::copy_n(src,flow,row);
        std::copy_n(src+flow+Jl::slots,3,row+flow+plan.scalars);
        if (marker[i]!=-1 || i%nj<1 || i%nj>nj-4 || i/nj<1 || i/nj>nk-4) continue;
        convert(src+a.pdf.first_physical(),1,-1);
        const auto air=state(row[flow+plan.scalars+1],row[flow+plan.scalars],-1);
        auto& rho=row[plan.patch_width()-1];
        if (!(rho>0.f)) throw std::runtime_error("missing air density in JL4 inlet");
        for (int d=0;d<3;++d) row[d]=float(row[d]*rho/air.rho);
        rho=float(air.rho);
        row[4]=0.f;
        row[5]=float(air.h);
        for (int g=0;g<plan.groups;++g) {
          auto* q=row+flow+g*plan.components;
          for (int j:map) q[j]=float(y[j]/weight[j]);
          q[plan.species]=row[5];
        }
        const float value=2.f*row[flow+map[Jl::o2]];
        if (!(value>0.f) || (oxygen>0.f && oxygen!=value))
          throw std::runtime_error("ambiguous oxidizer stream in JL4 deck");
        oxygen=value;
      }
      array=std::move(dest);
    }
    *a.f("f_o2")=oxygen;
  }

  void fields(CoastBlock& a,bool resume) {
    const int n=a.n,nc=plan.components,ns=plan.species,nf=plan.fields,ng=plan.groups;
    BlockArray dest;
    auto* f=dest.allocate<float>(plan.state_width()*n);
    const int lo=-a.sy-a.sz;
    dest.shape={4,1,lo,lo+plan.state_width()*n-1};
    if (resume) {
      a.arrays.at("f")=std::move(dest);
      return;
    }
    auto* old=a.f("f");
    auto* pressure=a.f("p");
    auto *rho=a.f("rho"),*t=a.f("temp"),*derivative=a.f("drhodp");
    auto *tf=a.f("field_temperature"),*rf=a.f("field_density");
    auto *mean=a.f("fsc"),*variance=a.f("fsc2");
    const auto *fluid=a.i("imbflag"),*owner=a.i("inlet");
    const auto *blend=a.f("inlet_blend");
    const float pin=*a.f("inlet_pressure"),tin=*a.f("inlet_temp");
    std::copy_n(old,flow*n,f);
    std::copy_n(old+(flow+Jl::slots)*n,n,f+(flow+plan.scalars)*n);

    a.each([&](int p,int,int,int) {
      if (fluid[p]!=1) return; // masked cells take the global air end in sync_gas
      const int offset=ng*p;
      if (owner[p]) {
        pressure[p]=pin;
        for (int i=0;i<ng;++i) {
          for (int j=0;j<nc;++j) f[(flow+i*nc+j)*n+p]=blend[j];
          tf[offset+i]=tin;
          rf[offset+i]=blend[nc];
        }
        std::copy_n(blend,nc,mean+p*nc);
        f[5*n+p]=blend[ns];
        t[p]=tin;
        rho[p]=blend[nc];
        derivative[p]=rho[p]/pin;
        return;
      }

      double volume=0.,weighted=0.;
      for (int i=1;i<=nf;++i) {
        const auto* from=old+(flow+i*Jl::components)*n+p;
        auto* to=f+(flow+i*nc)*n+p;
        convert(from,n,p);
        const auto point=state(pressure[p],tf[offset+i],p);
        double mass=0.;
        for (int k=0;k<Jl::count;++k) {
          const int j=map[k];
          to[j*n]=float(y[j]/weight[j]);
          mass+=to[j*n]*weight[j];
          dy=std::max(dy,std::abs(to[j*n]*weight[j]-from[k*n]*source[k]));
        }
        to[ns*n]=float(point.h);
        target_defect=std::max(target_defect,std::abs(mass-1.));
        dh=std::max(dh,std::abs(point.h-from[Jl::count*n]));
        ++samples;
        rf[offset+i]=float(point.rho);
        volume+=1./point.rho;
        weighted+=point.t/point.rho;
      }
      t[p]=float(weighted/volume);
      rho[p]=float(nf/volume);
      derivative[p]=rho[p]/pressure[p];

      // No JL4 auxiliary increment survives a change of mechanism. Seed
      // the noise-reduction field with the physical moments and recover
      // its own temperature from the mean specific enthalpy.
      auto* m=mean+p*nc;
      double total=0.;
      for (int j=0;j<nc;++j) {
        double sum=0.,square=0.;
        for (int g=1;g<=nf;++g) {
          const double x=f[(flow+g*nc+j)*n+p];
          sum+=x;
          square+=x*x;
        }
        const double value=sum/nf;
        m[j]=f[(flow+j)*n+p]=float(value);
        variance[p*nc+j]=float(std::max(0.,square/nf-value*value));
        if (j<ns) total+=y[j]=m[j]*weight[j];
      }
      f[5*n+p]=m[ns];
      for (double& v:y) v/=total;
      GasPoint aux;
      if (!phase.ph(pressure[p],m[ns],y.data(),aux))
        throw std::runtime_error("gas mean p,h recovery failed at cell "+std::to_string(p));
      rf[offset]=float(aux.rho);
      tf[offset]=float(aux.t);
    });
    a.arrays.at("f")=std::move(dest);
  }
};

struct Initial {
  CoastBlock& a;
  int n=a.n,ns=a.pdf.species,nc=a.pdf.components,ng=a.pdf.groups;
  float *f=a.f("f"),*pressure=a.f("p"),*rho=a.f("rho"),*t=a.f("temp");
  float *tf=a.f("field_temperature"),*rf=a.f("field_density");
  float *mean=a.f("fsc"),*variance=a.f("fsc2"),*derivative=a.f("drhodp");

  void impose(int p,const float* q,float pres,float temp,float den) const {
    pressure[p]=pres;
    t[p]=temp;
    rho[p]=den;
    f[5*n+p]=q[ns];
    std::copy_n(q,nc,mean+nc*p);
    std::fill_n(variance+nc*p,nc,0.f);
    for (int g=0;g<ng;++g) {
      tf[ng*p+g]=temp;
      rf[ng*p+g]=den;
      for (int j=0;j<nc;++j) f[(flow+g*nc+j)*n+p]=q[j];
    }
  }

  void halos() const {
    // Use valid local values even for the unused second physical edge
    // layer. The exchanges below overwrite both processor overlap layers.
    for (int k=0;k<a.nz+4;++k)
      for (int j=0;j<a.ny+4;++j)
        for (int i=0;i<a.nx+4;++i) {
          const int p=i+j*a.sy+k*a.sz;
          const int q=std::clamp(i,2,a.nx+1)+std::clamp(j,2,a.ny+1)*a.sy+
                      std::clamp(k,2,a.nz+1)*a.sz;
          if (p==q) continue;
          // The pressure outlet has a prescribed absolute pressure. Keep
          // the incoming physical ghost pressure when it exists. At fixed
          // T,Y the ideal-gas density is linear in pressure.
          if (!(pressure[p]>0.f && std::isfinite(pressure[p]))) pressure[p]=pressure[q];
          const float ratio=pressure[p]/pressure[q];
          rho[p]=rho[q]*ratio;
          t[p]=t[q];
          derivative[p]=derivative[q];
          for (auto* v:{mean,variance}) std::copy_n(v+q*nc,nc,v+p*nc);
          std::copy_n(tf+q*ng,ng,tf+p*ng);
          for (int g=0;g<ng;++g) rf[p*ng+g]=rf[q*ng+g]*ratio;
          for (int jv=5;jv<flow+a.pdf.scalars;++jv) f[jv*n+p]=f[jv*n+q];
        }
    const auto bc=predictor_boundary(a);
    bc.faces([&](int side,int i,int p,int q,int marker) {
      if (marker!=-1) return;
      const auto* row=bc.data[side]+bc.fields*i;
      const auto* end=row+bc.fields;
      for (int cell:{q,q+(q-p)}) {
        impose(cell,row+flow,end[-2],end[-3],end[-1]);
        for (int d=0;d<3;++d) f[d*n+cell]=row[d];
        derivative[cell]=rho[cell]/pressure[cell];
      }
    });
    std::vector<float*> channels={pressure,rho,t,derivative,f+5*n};
    channels.reserve(2*nc);
    a.linear().exchange(channels.data(),int(channels.size()),2,2,true);
    // Bound persistent MPI buffers to a tuple pair, independent of how
    // many stochastic fields are present.
    for (int g=0;g<ng;++g) {
      channels.clear();
      for (int j=0;j<nc;++j) channels.push_back(f+(flow+g*nc+j)*n);
      a.linear().exchange(channels.data(),nc,2,2,true);
    }
    const auto pair=[&](float* first,float* second,int stride) {
      channels.clear();
      for (auto* v:{first,second})
        for (int j=0;j<stride;++j) channels.push_back(v+j);
      a.linear().exchange(channels.data(),int(channels.size()),2,2,true,stride);
    };
    pair(mean,variance,nc);
    pair(tf,rf,ng);
  }
};

} // namespace

void remap_gas(CoastBlock& a,const ReactingModel& model,GasPhase& phase,bool resume) {
  if (a.variable_gas || a.pdf.species!=Jl::count || a.pdf.fields!=Jl::fields ||
      !(model.reference_pressure>0.) || a.n<=0)
    throw std::runtime_error("expected a recovered physical JL4 start");
  PdfPlan next;
  next.bind(phase.identity().species_names,a.pdf.fields);
  if (a.n>INT32_MAX/next.state_width()/2 ||
      phase.identity().molecular_weights_kg_per_kmol.size()!=next.names.size() ||
      phase.formation().size()!=next.names.size())
    throw std::runtime_error("material state dimensions");

  Seed seed(a,phase,next);
  controls(a,next,seed.map);
  seed.fuel(a);
  seed.boundaries(a);
  seed.fields(a,resume);
  auto* weights=a.arrays.at("wm").allocate<double>(next.components);
  auto* h=a.arrays.at("enth_fg").allocate<double>(next.components);
  for (int j=0;j<next.species;++j) {
    weights[j]=seed.weight[j];
    h[j]=phase.formation()[j]*weights[j]; // J/kmol
  }
  auto* info=a.arrays["gas_seed"].allocate<double>(7);
  info[0]=seed.defect; info[1]=seed.target_defect; info[2]=seed.dy; info[3]=seed.dh;
  info[4]=double(seed.samples); info[5]=model.reference_pressure;
  info[6]=resume ? 1. : 0.;
  a.pdf=std::move(next);
}

void sync_gas(CoastBlock& a,GasPhase& phase) {
  const auto* info=a.d("gas_seed");
  const float local=*a.f("f_o2");
  const float low=a.minimum(local>0.f ? local : std::numeric_limits<float>::max());
  const float high=a.maximum(local);
  if (!(high>0.f) || low!=high)
    throw std::runtime_error("missing or inconsistent oxidizer across partitions");
  *a.f("f_o2")=high;
  // The native checkpoint overwrites the entire saved state, including
  // halo cells. Reconstruct only its static mesh, controls and inlet data.
  const float resume=float(info[6]);
  if (a.minimum(resume)!=a.maximum(resume))
    throw std::runtime_error("inconsistent material restart selection");
  if (resume>0.f) {
    a.arrays.erase("gas_seed");
    return;
  }

  Initial state{a};
  const auto map=indices(a.pdf);
  const auto& id=phase.identity();
  const auto* weight=a.d("wm");
  const auto* inlet=a.f("inlet_blend");
  FuelMap fuel;
  for (int j=0;j<state.ns;++j) fuel.reference.push_back(inlet[j]*weight[j]);
  double offset=high;
  std::vector<double> beta;
  if (!fuel.bilger(id,beta,offset))
    throw std::runtime_error("invalid inlet elemental balance");
  for (int j=0;j<state.ns;++j) beta[j]*=weight[j];

  // Preserve the masked-cell temperature convention of the linked deck.
  // Use the actual air inlet instead of an uninitialized solid PDF.
  const int o=map[Jl::o2],nitrogen=map[Jl::n2];
  std::vector<double> y(state.ns);
  y[o]=.5*high*weight[o];
  y[nitrogen]=1.-y[o];
  GasPoint air;
  if (!a.minimum(phase.pt(info[5],300.,y.data(),air) ? 1.f : 0.f))
    throw std::runtime_error("cannot initialize masked cells with inlet air");
  std::vector<float> q(state.nc);
  q[o]=float(y[o]/weight[o]);
  q[nitrogen]=float(y[nitrogen]/weight[nitrogen]);
  q[state.ns]=float(air.h);
  const auto* fluid=a.i("imbflag");
  a.each([&](int p,int,int,int) {
    if (fluid[p]==1) return;
    state.impose(p,q.data(),float(info[5]),float(air.t),float(air.rho));
    state.derivative[p]=0.f;
  });
  state.halos();
  auto* total=a.f("sumn");
  for (int p=0;p<a.n;++p) {
    const auto* m=state.mean+p*state.nc;
    total[p]=std::accumulate(m,m+state.ns,0.f);
    state.f[4*a.n+p]=float(std::inner_product(beta.begin(),beta.end(),m,offset));
  }
  std::copy_n(state.pressure,a.n,a.f("pold"));
  for (auto key:{"rhobar","rhold"}) std::copy_n(state.rho,a.n,a.f(key));
  for (auto key:{"fold","fbar"})
    std::copy_n(state.f,(flow+a.pdf.scalars)*a.n,a.f(key));

  double peaks[4],samples{};
  MPI_Allreduce(info,peaks,4,MPI_DOUBLE,MPI_MAX,a.comm);
  MPI_Allreduce(info+4,&samples,1,MPI_DOUBLE,MPI_SUM,a.comm);
  if (!a.rank)
    std::printf("GAS_SEED source=jl4 mode=new_initial_condition species=%d fields=%d "
                "physical_noninlet_tuples=%.0f source_mass_defect=%.9g target_mass_defect=%.9g "
                "max_dY=%.9g max_dh_J_kg=%.9g oxidizer_O_kmol_kg=%.9g\n",
                state.ns,a.pdf.fields,samples,peaks[0],peaks[1],peaks[2],peaks[3],high);
  a.arrays.erase("gas_seed");
}

} // namespace hundun::detail
#endif
