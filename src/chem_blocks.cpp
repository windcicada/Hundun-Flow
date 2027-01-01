// SPDX-License-Identifier: Apache-2.0
#include "supersonic_blocks_detail.hpp"
#include "pdf_blocks_detail.hpp"
#include "supersonic_reaction_detail.hpp"
#include "chem_endpoints_detail.hpp"
#include "data_striped_batch.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <cstdio>

namespace hundun::detail {

namespace {
// Trace one representative of the first globally rejected chemical half.
// Each worker stops at its first failed site. Choose the lowest owner/slot
// among them, then ask that owner to map its active slot to a wet row.
struct Incident {
  std::uint64_t key{UINT64_MAX};
  ReactionRejection rejection;
  std::uint64_t rhs{},batch_rhs{};

  void locate(int owner,std::size_t slot) noexcept {
    key=(std::uint64_t(owner)<<32)|std::uint64_t(slot);
  }

  Status report(const GasRun& a,Status status,unsigned half,double dt,std::size_t start=0,
                const std::vector<std::size_t>* active=nullptr) const noexcept {
    if(!a.trace || status.code!=StatusCode::rejected_step) return status;
    auto chosen=key;
    if(MPI_Allreduce(MPI_IN_PLACE,&chosen,1,MPI_UINT64_T,MPI_MIN,a.comm)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,10360U};
    if(chosen==UINT64_MAX) return status;
    const int owner=int(chosen>>32);
    const auto slot=std::uint32_t(chosen);
    // Only the owner contributes the wet row. All evaluators contribute
    // calls, even when the attempt never reaches an accepted-step trace.
    std::uint64_t totals[]{0,rhs,batch_rhs};
    if(a.rank==owner) totals[0]=active?(*active)[start+slot]:slot;
    if(MPI_Allreduce(MPI_IN_PLACE,totals,3,MPI_UINT64_T,MPI_SUM,a.comm)!=MPI_SUCCESS)
      return {StatusCode::mpi_failure,10360U};
    if(key==chosen)
      std::fprintf(stdout,"GAS chemistry_reject time_s=%.17g half=%u pass=%u half_dt_s=%.17g "
                   "worker=%d owner=%d row=%llu field=%d cause=%s detail=%u "
                   "half_rhs=%llu batch_rhs=%llu\n",
                   a.input.control.time_s,half,a.step.halvings,dt,a.rank,owner,
                   static_cast<unsigned long long>(totals[0]),rejection.field,
                   rejection.cause,unsigned(status.detail),static_cast<unsigned long long>(totals[1]),
                   static_cast<unsigned long long>(totals[2]));
    return status;
  }
};
}  // namespace

// Scratch only. Mesh ownership, face histories and restart order stay local.
// One site holds every field in that cell in its original order.
struct BlockChemistry {
  StripedBatch batch;
  std::vector<std::size_t> active;
  std::vector<double> input,output,volume,fractions;
  GasBuffer site;
  GasStepReport work;

  void expand(BlockSamples* pdf,std::size_t i,const GasConserved& from) {
    if(pdf) pdf->expand(i,from,site.cells.data());
    else {
      const auto y=site.cells[0].species_density;
      site.cells[0]=from;
      site.cells[0].species_density=y;
      std::copy_n(from.species_density.data,y.size,y.data);
    }
  }

  void collect(BlockSamples* pdf,std::size_t i,const GasConserved& from,GasConserved& dst,
               const double* partial) {
    if(pdf) pdf->collect(i,from,dst,partial);
    else {
      const auto y=dst.species_density;
      dst=from;
      dst.species_density=y;
      std::copy_n(partial,y.size,y.data);
    }
  }

  // The carrier's temperature is valid only for an identical field. In
  // particular, a cold mean may hide a hot sample. Send the complete group
  // if ANY field is active; the reactor then accounts for each member.
  Status screen(GasRun& a,const GasConserved* from,GasBuffer& dst,Incident& issue) {
    auto& s=*a.blocks;
    auto* pdf=s.pdf.get();
    const auto& range=a.input.reaction.range();
    const auto ns=a.step.production.size();
    const auto n=pdf?std::size_t(a.input.block_pdf.fields):1;
    active.clear();
    site.allocate(n,ns);
    fractions.resize(ns);
    volume.resize(n);
    work.production.resize(ns);
    GasRecovery recovered;
    recovered.primitive.fractions={fractions.data(),ns};
    for(std::size_t i=0;i<s.wet.size();++i) {
      const auto& src=from[i];
      const double mean=s.face[s.wet[i]].temperature_k;
      if(!pdf && range.enabled(mean)) {
        active.push_back(i);
        continue;
      }
      expand(pdf,i,src);
      std::size_t below{},above{};
      for(const auto& v:site.cells) {
        double t=mean;
        const auto y=v.species_density;
        if(pdf && (v.energy_density!=src.energy_density ||
                   !std::equal(y.data,y.data+ns,src.species_density.data))) {
          if(!a.input.gas.recover(v,recovered)) {
            issue.locate(a.rank,i);
            issue.rejection={"screen_eos",int(&v-site.cells.data()),0};
            return {StatusCode::rejected_step,874U};
          }
          t=recovered.primitive.temperature_k;
        }
        if(range.enabled(t)) break;
        if(t<range.minimum_k) ++below; else ++above;
      }
      if(below+above!=n) active.push_back(i);
      else {
        a.step.reaction.low+=below;
        a.step.reaction.high+=above;
        collect(pdf,i,src,dst.cells[i],site.partial.data());
      }
    }
    work.reaction=a.step.reaction;
    return {};
  }
};

Span<const std::size_t> reaction_sites(const BlockChemistry& batch) noexcept {
  return {batch.active.data(),batch.active.size()};
}

Status distribute_reaction(GasRun& a,const GasConserved* from,GasBuffer& into,double dt,
                           Span<const double> eddy,unsigned half) {
  auto& s=*a.blocks;
  const auto& c=a.input;
  const auto ns=a.step.production.size();
  auto* pdf=s.pdf.get();
  const auto n=pdf?std::size_t(c.block_pdf.fields):1;
  const auto ni=6+n*(ns+1),no=n*ns+(pdf?0:ns);
  // Bound buffers by the actual record width. Ranks without work join
  // every exchange, including the last partial batch of another rank.
  const auto capacity=std::max<std::size_t>(1,(1U<<20)/std::max(ni,no));
  Incident issue;
  const auto ready=output_collective_stage(a.comm,[&]() -> Status {
    if(!s.chemistry) s.chemistry=std::make_shared<BlockChemistry>();
    auto& w=*s.chemistry;
    const auto ok=w.screen(a,from,into,issue);
    if(ok) w.input.reserve(ni*std::min(capacity,w.active.size()));
    return ok;
  });
  if(!ready) return issue.report(a,ready,half,dt);
  auto& w=*s.chemistry;
  std::uint64_t count=w.active.size();
  if(MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_UINT64_T,MPI_MAX,a.comm)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10360U};
  GasGrid grid{};
  grid.transport=c.grid.transport;
  ReactionWindow cache;
  auto* rejection=a.trace?&issue.rejection:nullptr;
  auto solve=[&](const double* p,double* result) {
    for(std::size_t f=0;f<n;++f) {
      const auto* x=p+6+f*(ns+1);
      auto& state=w.site.cells[f];
      state.density=p[0];
      state.momentum_density={p[1],p[2],p[3]};
      state.energy_density=x[0];
      std::copy_n(x+1,ns,state.species_density.data);
      w.volume[f]=p[4];
    }
    auto& net=w.work.production;
    std::fill(net.begin(),net.end(),0.);
    auto* fields=w.site.cells.data();
    const Span<const double> mu=pdf?Span<const double>{}:Span<const double>{p+5,1};
    const auto ok=c.grid.reaction->integrate(c.gas,grid,fields,fields,n,dt,w.work,
                                              {w.volume.data(),n},mu,n,&cache,rejection);
    if(a.trace) s.cost.chemistry[half].observe(*c.grid.reaction);
    if(ok) {
      std::copy_n(w.site.partial.data(),n*ns,result);
      if(!pdf) std::copy_n(net.data(),ns,result+ns);
      if(a.trace) s.cost.hits+=c.grid.reaction->reused_intervals();
    } else if(a.trace && ok.code==StatusCode::rejected_step) {
      const auto origin=w.batch.origin(p,ni,a.rank);
      issue.locate(origin.rank,origin.slot);
      s.cost.hits+=issue.rejection.hits;
    }
    return ok;
  };
  for(std::size_t start=0;start<count;start+=capacity) {
    const auto end=std::min(start+capacity,w.active.size());
    w.input.resize(end>start?ni*(end-start):0);
    for(std::size_t j=start;j<end;++j) {
      const auto i=w.active[j];
      const auto& cell=from[i];
      const auto v=cell.momentum_density;
      double* p=w.input.data()+(j-start)*ni;
      p[0]=cell.density; p[1]=v.x; p[2]=v.y; p[3]=v.z;
      p[4]=a.volumes[i]/n; p[5]=eddy.size?eddy.data[i]:0.;
      w.expand(pdf,i,cell);
      for(const auto& field:w.site.cells) {
        p[6]=field.energy_density;
        std::copy_n(field.species_density.data,ns,p+7);
        p+=ns+1;
      }
    }
    const auto before=w.work.reaction.evaluations;
    const auto ok=w.batch.run(a.comm,w.input,ni,no,w.output,solve);
    if(!ok) {
      // screen() copied the half-step baseline into work. No batch has
      // published it yet. Charge completed batches and all local work in
      // this failing batch, even on peers whose own jobs succeeded.
      if(a.trace) {
        s.cost.chemistry[half].add(a.step.reaction,w.work.reaction);
        issue.rhs=w.work.reaction.evaluations-a.step.reaction.evaluations;
        issue.batch_rhs=w.work.reaction.evaluations-before;
      }
      return issue.report(a,ok,half,dt,start,&w.active);
    }
    for(std::size_t j=start;j<end;++j) {
      const auto i=w.active[j];
      const auto* p=w.output.data()+(j-start)*no;
      if(pdf) {
        // One CV interval per field, with no PaSR. Reproduce the local
        // per-field summation order before replacing the offsets.
        w.expand(pdf,i,from[i]);
        const auto volume=a.volumes[i]/n;
        for(std::size_t f=0;f<n;++f)
          for(std::size_t k=0;k<ns;++k)
            a.step.production[k]+=(p[f*ns+k]-w.site.partial[f*ns+k])*volume;
      } else {
        // PaSR may have several subintervals. Use the integrator's sum.
        for(std::size_t k=0;k<ns;++k) a.step.production[k]+=p[ns+k];
      }
      w.collect(pdf,i,from[i],into.cells[i],p);
    }
  }
  a.step.reaction=w.work.reaction;
  return {};
}

}  // namespace hundun::detail
