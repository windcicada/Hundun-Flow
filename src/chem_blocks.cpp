// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "chem_endpoints_detail.hpp"
#include "data_striped_batch.hpp"
#include "io_output_detail.hpp"

#include <algorithm>

namespace hundun::detail {

// Scratch only. Mesh ownership, face histories and restart order stay local.
// No reactor endpoint cache survives a half-step or a rejected attempt.
struct BlockChemistry {
  StripedBatch batch;
  std::vector<std::size_t> active;
  std::vector<double> input,output,partial;
  GasStepReport work;
};

Status distribute_reaction(GasRun& a,const GasConserved* from,GasBuffer& into,double dt,
                           Span<const double> eddy) {
  auto& s=*a.blocks;
  const auto& c=a.input;
  const auto ns=a.step.production.size();
  const auto ni=7+ns,no=2*ns;
  const auto ready=output_collective_stage(a.comm,[&]() -> Status {
    if(!s.chemistry) s.chemistry=std::make_shared<BlockChemistry>();
    auto& w=*s.chemistry;
    w.active.clear();
    w.partial.resize(ns);
    w.work.production.resize(ns);
    for(std::size_t i=0;i<s.wet.size();++i) {
      const auto& src=from[i];
      auto& dst=into.cells[i];
      const auto storage=dst.species_density;
      dst=src;
      dst.species_density=storage;
      const double t=s.face[s.wet[i]].temperature_k;
      if(GasReaction::enabled(t)) w.active.push_back(i);
      else {
        if(t<GasReaction::minimum_k) ++a.step.reaction.low;
        else ++a.step.reaction.high;
        std::copy_n(src.species_density.data,ns,storage.data);
      }
    }
    w.work.reaction=a.step.reaction;
    w.input.resize(w.active.size()*ni);
    for(std::size_t j=0;j<w.active.size();++j) {
      const auto i=w.active[j];
      const auto& cell=from[i];
      const auto v=cell.momentum_density;
      double* p=w.input.data()+j*ni;
      p[0]=cell.density; p[1]=v.x; p[2]=v.y; p[3]=v.z; p[4]=cell.energy_density;
      p[5]=a.volumes[i]; p[6]=eddy.size?eddy.data[i]:0.;
      std::copy_n(cell.species_density.data,ns,p+7);
    }
    return {};
  });
  if(!ready) return ready;
  auto& w=*s.chemistry;
  GasGrid grid{};
  grid.transport=c.grid.transport;
  ReactionWindow cache;
  const auto status=w.batch.run(a.comm,w.input,ni,no,w.output,[&](const double* p,double* result) {
    std::copy_n(p+7,ns,w.partial.data());
    const GasConserved src{p[0],{p[1],p[2],p[3]},p[4],{w.partial.data(),ns}};
    GasConserved dst;
    dst.species_density={result,ns};
    auto& net=w.work.production;
    std::fill(net.begin(),net.end(),0.);
    const auto ok=c.grid.reaction->integrate(c.gas,grid,&src,&dst,1,dt,w.work,
                                              {p+5,1},{p+6,1},1,&cache);
    if(ok) {
      std::copy_n(net.data(),ns,result+ns);
      if(a.trace) s.cost.hits+=c.grid.reaction->reused_intervals();
    }
    return ok;
  });
  if(!status) return status;
  // Execution counters and heat diagnostics reduce globally. Return every
  // extensive species increment to its original owner in wet-cell order.
  a.step.reaction=w.work.reaction;
  for(std::size_t j=0;j<w.active.size();++j) {
    const auto* p=w.output.data()+j*no;
    std::copy_n(p,ns,into.cells[w.active[j]].species_density.data);
    for(std::size_t k=0;k<ns;++k) a.step.production[k]+=p[ns+k];
  }
  return {};
}

}  // namespace hundun::detail
