// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"

#include <AMReX_ParallelDescriptor.H>

#include <cmath>
#include <algorithm>

namespace hundun::detail {

// CVODE accepts batches of contiguous per-cell species. Gather only the
// current local box and skip every covered coarse cell, even for counters.
// First half lives in a distinct base until the whole transport is accepted.
bool GasHierarchy::chemistry(double dt,bool first) {
  int failure{};
  const int half=first?0:1;
  const auto begun=input.amr.profile?MPI_Wtime():0.;
  const std::size_t ns=width-5;
  const int fields=std::max(1,input.amr.pdf.fields);
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    const auto& from=first?level.state:level.stage(3);
    auto& target=first?level.reacted:level.stage(3);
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
      composition.resize(size*ns);
      std::size_t count{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if(masked && !active(it())) continue;
        for(int f=0;f<fields;++f) {
          const Span<double> y{composition.data()+count*ns,ns};
          reactors[count]=fields==1?cell(a,it(),y,input.amr.thermal_moment):
            pdf_sample(a,it(),sample_begin()+f*(width-4),y);
          ++count;
        }
      }
      if(!count) continue;
      const auto start=MPI_Wtime();
      const auto active_before=run.step.reaction.active;
      const auto rhs_before=run.step.reaction.evaluations;
      const bool ok=bool(input.reaction.integrate(input.gas,batch,reactors.data(),reactors.data(),
                                                  count,dt,run.step));
      const auto elapsed=MPI_Wtime()-start;
      if(input.amr.profile) {
        auto& w=profile.level[l].chemistry[half];
        w.seconds+=elapsed;
        w.cells+=count;
        w.active+=run.step.reaction.active-active_before;
        w.rhs+=run.step.reaction.evaluations-rhs_before;
      }
      if(!ok) {failure=1;break;}
      peak_batch_seconds=std::max(peak_batch_seconds,elapsed);
      count=0;
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if(masked && !active(it())) continue;
        if(first) {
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
        count+=fields;
      }
    }
    if(first) level.after_reaction=true;
  }
  const auto t=MPI_Wtime();
  ax::ParallelDescriptor::ReduceIntMax(failure);
  reduction(t);
  if(input.amr.profile) {
    const double end=MPI_Wtime();
    profile.chemistry[half]+=end-begun;
    profile.waiting[half]+=end-t;
  }
  if(failure) return false;
  if(finestLevel() && !average(first?0:3)) return false;
  if((finestLevel() || fields>1) && !std::isfinite(rate(0,first?0:3))) return false;
  if(fields>1 && finestLevel() && !std::isfinite(rate(1,first?0:3))) return false;
  return true;
}
}  // namespace hundun::detail
