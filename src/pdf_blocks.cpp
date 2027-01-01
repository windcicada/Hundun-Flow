// SPDX-License-Identifier: Apache-2.0
#include "pdf_blocks_detail.hpp"
#include "pdf_material_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace hundun::detail {
namespace {
constexpr Status reject{StatusCode::rejected_step,892U};
constexpr Status invalid{StatusCode::invalid_case,892U};
}  // namespace

void BlockSamples::allocate(GasRun& a) {
  const auto& plan=a.input.block_pdf;
  const auto& b=*a.blocks;
  const auto size=b.wet.size();
  width=int(a.ledger.boundary.size());
  stride=plan.extra(width);
  material=plan.fields*(width-4);
  work.allocate(plan,width);
  outgoing.resize(size);
  stage.resize(6*size);
  weighted.resize(stage.size());
  a.samples.resize(size*stride);
  trial.resize(a.samples.size());
  specific.resize(b.slots*stride);
  if(a.input.grid.transport->les()) gradients.resize(b.slots*material);
  // Bound batch memory independently of the grid and field count.
  const auto cells=std::min<std::size_t>(size,1+1024/plan.fields);
  batch.allocate(cells*plan.fields,width-5);
  volume.resize(batch.cells.size());
}

Status BlockSamples::initialize(GasRun& a,bool restart) {
  const auto& opt=a.input.block_pdf;
  const BlockView u{a.states.data(),a.samples.data(),width,stride};
  const SamplePhysics physics{a.input,opt,work,width,false,1};
  const bool physical=!restart && a.input.blocks && a.input.blocks->physical.has_value();
  if(!restart && !physical) for(std::size_t i=0;i<a.states.size();++i) physics.seed(u,i);
  if(!check(a,a.states.data(),a.samples.data(),physical)) return invalid;
  if(!a.rank) std::fprintf(stdout,"GAS block_pdf fields=%d model=%s fuel=%s oxidizer=%s "
    "seed=%llu history=%s\n",opt.fields,opt.root?"reactant_root_v1":"iem",
    a.input.names[opt.fuel].c_str(),a.input.names[opt.oxidizer].c_str(),
    static_cast<unsigned long long>(opt.seed),restart?"restored":physical?"physical":"initial");
  return {};
}

void BlockSamples::reset(const GasRun& a) {
  work.reset();
  deposits=0.;
  phase={};
  spread=defect=two_way=through=0.;
  trial=a.samples;
  if(!a.blocks->projection) clear_flux();
}

// Field densities share one cell density and one momentum. Keep the
// signed internal-energy deviation and the root record on the mesh owner.
void BlockSamples::expand(std::size_t i,const GasConserved& from,GasConserved* fields) const {
  const int ns=width-5,n=material/(ns+1);
  for(int f=0;f<n;++f) {
    const auto* offset=trial.data()+i*stride+f*(ns+1);
    auto& v=fields[f];
    const auto y=v.species_density;
    v=from;
    v.species_density=y;
    v.energy_density+=offset[ns];
    for(int k=0;k<ns;++k) y.data[k]=from.species_density.data[k]+offset[k];
  }
}

void BlockSamples::collect(std::size_t i,const GasConserved& from,GasConserved& cell,
                           const double* species) {
  const int ns=width-5,n=material/(ns+1);
  const auto y=cell.species_density;
  cell=from;
  cell.species_density=y;
  for(int k=0;k<ns;++k) {
    double sum{};
    for(int f=0;f<n;++f) sum+=species[f*ns+k];
    y.data[k]=sum/n;
    for(int f=0;f<n;++f)
      trial[i*stride+f*(ns+1)+k]=species[f*ns+k]-y.data[k];
  }
}

// Never update the gas until all samples at this location have reacted.
// Each equal-mass field contributes V/N to the exact same production ledger.
Status BlockSamples::react(GasRun& a,const GasConserved* from,GasBuffer& dst,double dt,unsigned half) {
  const auto& c=a.input;
  const auto n=std::size_t(c.block_pdf.fields);
  const auto ns=std::size_t(width-5);
  const auto chunk=batch.cells.size()/n;
  const GasGrid grid{};
  for(std::size_t j=0;j<a.states.size();j+=chunk) {
    const auto m=std::min(chunk,a.states.size()-j);
    for(std::size_t t=0;t<m;++t) {
      const auto i=j+t;
      expand(i,from[i],batch.cells.data()+t*n);
      std::fill_n(volume.data()+t*n,n,a.volumes[i]/n);
    }
    auto* data=batch.cells.data();
    const auto result=c.grid.reaction->integrate(c.gas,grid,data,data,m*n,dt,a.step,
                                                  {volume.data(),m*n},{},n);
    if(a.trace) a.blocks->cost.chemistry[half].observe(*c.grid.reaction);
    if(!result) return result;
    if(a.trace) a.blocks->cost.hits+=c.grid.reaction->reused_intervals();
    for(std::size_t t=0;t<m;++t) {
      const auto i=j+t;
      collect(i,from[i],dst.cells[i],batch.partial.data()+t*n*ns);
    }
  }
  return {};
}

// A parcel sees the carrier once. Giving every equal-density sample the
// same conservative source leaves all stored density deviations unchanged.
// Reconstruct the deposited material before the noise and mixing stages.
// Only the vapor slot changes directly. An omitted vapor follows from rho.
bool BlockSamples::deposit(GasRun& a,std::size_t i,const GasConserved& old,double old_vapor) {
  const auto& c=a.input;
  const auto n=c.block_pdf.fields,ns=width-5;
  const BlockView u{a.blocks->stage.cells.data(),trial.data(),width,stride};
  const auto& current=u.cells[i];
  const int vapor=c.vapor_slot;
  const auto dv=pdf_component(u,i,5,ns,vapor,current.density);
  const double v=a.volumes[i];
  ++deposits;
  phase[0]+=v*(current.density-old.density);
  phase[1]+=v*(current.momentum_density.x-old.momentum_density.x);
  phase[2]+=v*(current.momentum_density.y-old.momentum_density.y);
  phase[3]+=v*(current.momentum_density.z-old.momentum_density.z);
  GasRecovery q{};
  q.primitive.fractions={work.sample.data()+ns,std::size_t(ns)};
  for(int f=0;f<n;++f) {
    const auto k=width+f*(ns+1);
    const auto x=pdf_sample(u,i,k,{work.sample.data(),std::size_t(ns)});
    if(!c.gas.recover(x,q)) return false;
    const double offset=pdf_component(u,i,k,ns,vapor,0.);
    phase[4]+=(v/n)*(x.energy_density-(old.energy_density+u(i,k+ns)));
    phase[5]+=(v/n)*((dv+offset)-(old_vapor+offset));
  }
  return true;
}

// Never repair a saved ensemble or an accepted post-chemistry state.
Status BlockSamples::check(GasRun& a,GasConserved* states,double* samples,bool importing) {
  const auto& plan=a.input.block_pdf;
  const auto n=plan.fields,ns=width-5;
  const BlockView u{states,samples,width,stride};
  minimum=1.; maximum=0.; spread=defect=0.;
  GasRecovery state{};
  state.primitive.fractions={work.sample.data()+ns,std::size_t(ns)};
  const auto bad=[&](std::size_t row,int field,int component,const char* why) {
    if(importing)
      std::fprintf(stderr,"PHYSICAL rank=%d wet_row=%zu field=%d component=%d %s\n",
                   a.rank,row,field,component,why);
    return reject;
  };
  for(std::size_t i=0;i<a.states.size();++i) {
    const auto rho=u(i,0);
    const double var=field_variance(u,i,plan,width,width);
    spread+=rho*a.volumes[i]*var;
    maximum=std::max(maximum,var);
    for(int k=0;k<=ns;++k) {
      double sum{};
      for(int f=0;f<n;++f) sum+=u(i,width+f*(ns+1)+k);
      const double ref=k==ns?std::max(rho,std::abs(u(i,4))):rho;
      if(!std::isfinite(sum) || std::abs(sum)>2.e-12*ref*n)
        return bad(i,-1,k,"sample mean mismatch");
      defect=std::max(defect,std::abs(sum)/(ref*n));
    }
    for(int f=0;f<n;++f) {
      const auto v=pdf_sample(u,i,width+f*(ns+1),{work.sample.data(),std::size_t(ns)});
      if(!a.input.gas.recover(v,state)) return bad(i,f,-1,"invalid sample gas");
      double rest=1.;
      for(int k=0;k<ns;++k) {
        const auto y=state.primitive.fractions.data[k];
        minimum=std::min(minimum,y);
        rest-=y;
      }
      minimum=std::min(minimum,rest);
      if(importing && minimum < -2.e-13) return bad(i,f,-1,"negative mass fraction");
    }
    if(plan.root) {
      const auto* z=samples+i*stride+material;
      for(int k=0;k<4;++k) if(!std::isfinite(z[k])) return bad(i,-1,k,"nonfinite root");
      if(z[0]==0.) {
        if(z[1]!=0. || z[2]!=0. || z[3]!=0.) return bad(i,-1,-1,"nonempty initial root");
      } else if(z[0]!=rho || std::abs(z[1])>rho || z[3]<0.) return bad(i,-1,-1,"invalid root");
    }
  }
  return minimum>=-2.e-13?Status{}:reject;
}

}  // namespace hundun::detail
