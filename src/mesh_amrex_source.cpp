// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"

#include <AMReX_ParallelDescriptor.H>

#include <cmath>
#include <algorithm>

namespace hundun::detail {

// CVODE accepts batches of contiguous per-cell species. Gather only the
// current local box and skip every covered coarse cell, even for counters.
// First half lives in a distinct base until the whole transport is accepted.
bool GasHierarchy::chemistry(double dt,bool first) {
  int failure{};
  const std::size_t ns=width-5;
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    const auto& from=first?level.state:level.stage(3);
    auto& target=first?level.reacted:level.stage(3);
    GasGrid batch;
    batch.spacing=spacing(Geom(l));
    const bool masked=l<finestLevel();
    for(ax::MFIter m(from);m.isValid();++m) {
      if(failure) break;
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      const auto a=from.const_array(m);
      const auto b=target.array(m);
      const auto size=m.validbox().numPts();
      reactors.resize(size);
      composition.resize(size*ns);
      std::size_t count{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if(masked && !active(it())) continue;
        reactors[count]=cell(a,it(),{composition.data()+count*ns,ns});
        ++count;
      }
      if(!count) continue;
      const auto start=MPI_Wtime();
      if(!input.reaction.integrate(input.gas,batch,reactors.data(),reactors.data(),
                                    count,dt,run.step)) {
        failure=1;
        break;
      }
      peak_batch_seconds=std::max(peak_batch_seconds,MPI_Wtime()-start);
      count=0;
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        if(masked && !active(it())) continue;
        const auto& x=reactors[count++];
        if(first) for(int k=0;k<5;++k) b(it(),k)=a(it(),k);
        for(int k=5;k<width;++k) b(it(),k)=x.species_density.data[k-5];
      }
    }
    if(first) level.after_reaction=true;
  }
  const auto t=MPI_Wtime();
  ax::ParallelDescriptor::ReduceIntMax(failure);
  reduction(t);
  if(failure) return false;
  if(correction) {
    average(first?0:3);
    if(!std::isfinite(rate(0,first?0:3))) return false;
  }
  return true;
}
}  // namespace hundun::detail
