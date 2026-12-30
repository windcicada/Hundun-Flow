// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "chem_endpoints_detail.hpp"

#include <AMReX_ParallelDescriptor.H>

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <climits>
#include <functional>
#include <numeric>
#include <queue>

namespace hundun::detail {

// Only the transient chemistry scratch changes owner. The per-rank
// production ledger follows this mapping, not the transport mapping.
void GasHierarchy::map_reactors(const ax::Vector<int>& owners) {
  const auto& top=levels[finestLevel()];
  distributed.reset();
  if(owners!=top.state.DistributionMap().ProcessorMap())
    distributed=std::make_unique<ax::MultiFab>(top.state.boxArray(),ax::DistributionMapping(owners),
                                               columns+int(top.mixing.isDefined()),0);
}

// A block is indivisible. Keep the masked coarse work on its mesh rank
// and distribute the finest valid cells only. The two half steps must
// both belong to the last accepted attempt. No timings enter the plan.
void GasHierarchy::assign_reactors(bool changed) {
  if(changed) {
    distributed.reset();
    return;
  }
  if(batch_work.empty()) return;
  const auto start=MPI_Wtime();
  const auto& layout=levels[finestLevel()].state;
  const auto& boxes=layout.boxArray();
  const int n=int(boxes.size());
  ax::ParallelDescriptor::ReduceRealSum(batch_work.data(),int(batch_work.size()));
  reduction(start);
  const auto& current=distributed?distributed->DistributionMap():layout.DistributionMap();
  ax::Vector<double> work(batch_work.begin()+n,batch_work.end());
  for(int i=0;i<n;++i) work[current[i]]+=batch_work[i];
  const auto peak=*std::max_element(work.begin(),work.end());
  const double average=std::accumulate(batch_work.begin(),batch_work.begin()+n,0.)/n;
  const double mean=std::accumulate(work.begin(),work.end(),0.)/run.size;
  // Avoid a new block layout when the excess is less than half a batch.
  if(peak-mean>.5*average) {
    using Worker=std::pair<double,int>;
    std::priority_queue<Worker,std::vector<Worker>,std::greater<Worker>> queue;
    for(int r=0;r<run.size;++r) queue.emplace(batch_work[n+r],r);
    ax::Vector<int> order(n),owners(n);
    std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](int i,int j) {
      return batch_work[i]>batch_work[j];
    });
    double predicted=*std::max_element(batch_work.begin()+n,batch_work.end());
    for(int i:order) {
      const auto [load,r]=queue.top();
      queue.pop();
      owners[i]=r;
      queue.emplace(load+batch_work[i],r);
      predicted=std::max(predicted,load+batch_work[i]);
    }
    if(peak-predicted>.5*average) map_reactors(owners);
  }
  if(input.amr.profile) profile.assign+=MPI_Wtime()-start;
}

void GasHierarchy::record_eddy(int lev,const ax::MFIter& m,const MeshBlock& view,int half) {
  const auto mu=levels[lev].mixing.array(m);
  for(ax::BoxIterator it(m.validbox());it.ok();++it)
    mu(it(),half)=solid(lev,it())?0.:input.transport.eddy[view.offset(tuple(it()))];
}

// The first half reuses the step limit pass. After transport and spray,
// refresh the gradients from the candidate, not the last pressure sweep.
// Output uses the accepted state, including any new grid distribution.
bool GasHierarchy::refresh_eddy(unsigned s,double time) {
  int failed{};
  for(int l=0;l<=finestLevel();++l) {
    fill(l,s,time);
    for(ax::MFIter m(levels[l].stage(s));m.isValid();++m) {
      MeshBlock view{};
      GasGrid grid{};
      if(!decode(l,s,m,view,grid)) {failed=1;break;}
      record_eddy(l,m,view,s?1:0);
    }
  }
  const auto start=MPI_Wtime();
  ax::ParallelDescriptor::ReduceIntMax(failed);
  reduction(start);
  return !failed;
}

void GasHierarchy::copy_reactors(ax::MultiFab& to,const ax::MultiFab& from,bool gather,int half) {
  const auto start=MPI_Wtime();
  to.ParallelCopy(from,0,0,columns);
  if(!gather && to.nComp()>columns)
    to.ParallelCopy(levels[finestLevel()].mixing,half,columns,1);
  const auto elapsed=MPI_Wtime()-start;
  communication+=elapsed;
  if(input.amr.profile) (gather?profile.gather:profile.scatter)+=elapsed;
}

// CVODE accepts batches of contiguous per-cell species. Gather only the
// current local box and skip every covered coarse cell, even for counters.
// First half lives in a distinct base until the whole transport is accepted.
bool GasHierarchy::chemistry(double dt,bool first,double time) {
  int failure{};
  const int half=first?0:1;
  std::uint64_t shared{};
  ReactionWindow window;
  const auto begun=input.amr.profile?MPI_Wtime():0.;
  const std::size_t ns=width-5;
  const int fields=std::max(1,input.amr.pdf.fields);
  const bool coupled=fields>1 && input.amr.thermal_moment;
  auto& top=levels[finestLevel()];
  const bool pasr=input.reaction.pasr(),eddy=top.mixing.isDefined();
  if(eddy && !first && !refresh_eddy(3,time)) return false;
  const auto boxes=top.state.boxArray().size();
  if(first) {
    if(run.size>1 && boxes>=run.size && boxes<=INT_MAX-run.size)
      batch_work.assign(boxes+run.size,0.);
    else batch_work.clear();
  }
  if(distributed) copy_reactors(*distributed,first?top.state:top.stage(3),false,half);
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    const bool remapped=distributed && l==finestLevel();
    const auto& from=remapped?*distributed:(first?level.state:level.stage(3));
    auto& target=remapped?*distributed:(first?level.reacted:level.stage(3));
    GasGrid batch;
    batch.spacing=spacing(Geom(l));
    // Each equal-mass sample has the common density and weight V/N.
    batch.spacing.x/=fields;
    if(pasr) batch.transport=input.grid.transport;
    const double volume=batch.spacing.x*batch.spacing.y*batch.spacing.z;
    const bool masked=l<finestLevel();
    for(ax::MFIter m(from);m.isValid();++m) {
      if(failure) break;
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      const auto a=from.const_array(m);
      const auto b=target.array(m);
      const auto size=m.validbox().numPts()*fields;
      reactors.resize(size);
      if(coupled) pdf.reserves.resize(m.validbox().numPts());
      composition.resize(size*ns);
      if(pasr) reaction_volume.assign(size,volume);
      if(eddy) reaction_eddy.resize(size);
      const auto mu=eddy && !remapped?level.mixing.const_array(m):ax::Array4<const double>{};
      std::size_t count{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if(masked && !active(it())) continue;
        if(!input.fluid_marker.empty() && solid(l,it())) {
          if(first && !remapped) for(int k=0;k<columns;++k) b(it(),k)=a(it(),k);
          continue;
        }
        double reserve{};
        if(coupled) {
          if(!sample_reserve(input,a,it(),{pdf.sample.data(),ns},{pdf.sample.data()+ns,ns},reserve)) {
            failure=1;
            break;
          }
          pdf.reserves[count/fields]=reserve;
        }
        for(int f=0;f<fields;++f) {
          const Span<double> y{composition.data()+count*ns,ns};
          if(eddy) reaction_eddy[count]=remapped?a(it(),columns):mu(it(),half);
          reactors[count]=fields==1?cell(a,it(),y,input.amr.thermal_moment):
            pdf_sample(a,it(),sample_begin()+f*(width-4),y,reserve);
          ++count;
        }
      }
      if(failure) break;
      if(!count) continue;
      const auto start=MPI_Wtime();
      const auto active_before=run.step.reaction.active;
      const auto rhs_before=run.step.reaction.evaluations;
      const Span<const double> volumes{reaction_volume.data(),pasr?count:0};
      const Span<const double> viscosity{reaction_eddy.data(),eddy?count:0};
      const bool ok=bool(input.reaction.integrate(input.gas,batch,reactors.data(),reactors.data(),
                                                  count,dt,run.step,volumes,viscosity,std::size_t(fields),&window));
      if(ok) shared+=input.reaction.reused_intervals();
      const auto elapsed=MPI_Wtime()-start;
      const auto calls=run.step.reaction.evaluations-rhs_before;
      // A sample still needs preparation if no rate evaluation was active.
      if(!batch_work.empty()) batch_work[masked?boxes+run.rank:m.index()]+=count+calls;
      if(input.amr.profile) {
        if(remapped && level.state.DistributionMap()[m.index()]!=run.rank) profile.remote+=count;
        auto& w=profile.level[l].chemistry[half];
        w.seconds+=elapsed;
        w.cells+=count;
        w.active+=run.step.reaction.active-active_before;
        w.rhs+=calls;
      }
      if(!ok) {failure=1;break;}
      peak_batch_seconds=std::max(peak_batch_seconds,elapsed);
      count=0;
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if((masked && !active(it())) || (!input.fluid_marker.empty() && solid(l,it()))) continue;
        if(first && !remapped) {
          for(int k=0;k<5;++k) b(it(),k)=a(it(),k);
          for(int k=width;k<columns;++k) b(it(),k)=a(it(),k);
        }
        for(int k=5;k<width;++k) {
          double sum{};
          for(int f=0;f<fields;++f) sum+=reactors[count+f].species_density.data[k-5];
          const double mean=sum/fields;
          b(it(),k)=mean;
          if(fields>1) for(int f=0;f<fields;++f)
            b(it(),sample_begin()+f*(width-4)+k-5)=reactors[count+f].species_density.data[k-5]-mean;
        }
        if(coupled && !pdf_moment(b,it(),pdf.reserves[count/fields])) {failure=1;break;}
        count+=fields;
      }
    }
    if(first) level.after_reaction=true;
  }
  const auto t=MPI_Wtime();
  ax::ParallelDescriptor::ReduceIntMax(failure);
  reduction(t);
  if(input.amr.profile) {
    profile.waiting[half]+=MPI_Wtime()-t;
  }
  // Failed batches never publish a partial result. All ranks have agreed
  // before entering the reverse copy, even those with no local blocks.
  if(distributed && !failure)
    copy_reactors(first?top.reacted:top.stage(3),*distributed,true,half);
  if(input.amr.profile) profile.chemistry[half]+=MPI_Wtime()-begun;
  if(failure) return false;
  if(input.amr.profile && run.trace)
    std::printf("AMR reactors rank=%d half=%d dt_s=%.17g shared_intervals=%llu\n",
                run.rank,half+1,dt,static_cast<unsigned long long>(shared));
  if(finestLevel() && !average(first?0:3,!first)) return false;
  if((finestLevel() || fields>1) && !std::isfinite(rate(0,first?0:3))) return false;
  if(fields>1 && finestLevel() && !std::isfinite(rate(1,first?0:3))) return false;
  return true;
}
}  // namespace hundun::detail
