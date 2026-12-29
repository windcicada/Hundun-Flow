// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"

#include <AMReX_ParallelDescriptor.H>

#include <cmath>
#include <algorithm>
#include <climits>
#include <functional>
#include <numeric>
#include <queue>

namespace hundun::detail {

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
    if(peak-predicted>.5*average) {
      distributed.reset();
      if(owners!=layout.DistributionMap().ProcessorMap())
        distributed=std::make_unique<ax::MultiFab>(boxes,ax::DistributionMapping(owners),columns,0);
    }
  }
  if(input.amr.profile) profile.assign+=MPI_Wtime()-start;
}

void GasHierarchy::copy_reactors(ax::MultiFab& to,const ax::MultiFab& from,bool gather) {
  const auto start=MPI_Wtime();
  to.ParallelCopy(from,0,0,columns);
  const auto elapsed=MPI_Wtime()-start;
  communication+=elapsed;
  if(input.amr.profile) (gather?profile.gather:profile.scatter)+=elapsed;
}

// CVODE accepts batches of contiguous per-cell species. Gather only the
// current local box and skip every covered coarse cell, even for counters.
// First half lives in a distinct base until the whole transport is accepted.
bool GasHierarchy::chemistry(double dt,bool first) {
  int failure{};
  const int half=first?0:1;
  const auto begun=input.amr.profile?MPI_Wtime():0.;
  const std::size_t ns=width-5;
  const int fields=std::max(1,input.amr.pdf.fields);
  const bool coupled=fields>1 && input.amr.thermal_moment;
  auto& top=levels[finestLevel()];
  const auto boxes=top.state.boxArray().size();
  if(first) {
    if(run.size>1 && boxes>=run.size && boxes<=INT_MAX-run.size)
      batch_work.assign(boxes+run.size,0.);
    else batch_work.clear();
  }
  if(distributed) copy_reactors(*distributed,first?top.state:top.stage(3),false);
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    const bool remapped=distributed && l==finestLevel();
    const auto& from=remapped?*distributed:(first?level.state:level.stage(3));
    auto& target=remapped?*distributed:(first?level.reacted:level.stage(3));
    GasGrid batch;
    batch.spacing=spacing(Geom(l));
    // The local CV interface only uses the grid for physical volume.
    // Each equal-mass sample has the common density and weight V/N.
    batch.spacing.x/=fields;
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
      const bool ok=bool(input.reaction.integrate(input.gas,batch,reactors.data(),reactors.data(),
                                                  count,dt,run.step));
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
    copy_reactors(first?top.reacted:top.stage(3),*distributed,true);
  if(input.amr.profile) profile.chemistry[half]+=MPI_Wtime()-begun;
  if(failure) return false;
  if(finestLevel() && !average(first?0:3,!first)) return false;
  if((finestLevel() || fields>1) && !std::isfinite(rate(0,first?0:3))) return false;
  if(fields>1 && finestLevel() && !std::isfinite(rate(1,first?0:3))) return false;
  return true;
}
}  // namespace hundun::detail
