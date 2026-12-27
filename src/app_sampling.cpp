// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)

#include "app_resident_detail.hpp"
#include "app_collective_detail.hpp"
#include "io_coast_case_detail.hpp"

namespace hundun::detail {
namespace {

std::size_t values(const CoastBlock& a) {
  return std::size_t(a.nx)*a.ny*a.nz*SampleRow::stride;
}

bool bind_block(GasBlock& b,CoastBlock& a,const CoastSamples& obs,
                const std::vector<int>& cells,const double* prior) {
  device::Arena arena{*b.run};
  auto& s=b.sampling;
  s.absolute=b.gas.absolute;
  s.error=arena.make<int>(1);
  s.fuel_weight=a.d("wm")[0];  // Supported resident mechanism has CH4 in slot zero.
  if(prior)s.moments=arena.init(prior,values(a));
  std::vector<int> local;
  for(std::size_t i=0;i<cells.size();++i) {
    if(obs.locations[i].owner!=a.rank)continue;
    if(cells[i]<0 || cells[i]>=a.n)return false;
    local.push_back(cells[i]);
    b.probe_index.push_back(i);
  }
  b.points.resize(local.size());
  s.count=int(local.size());
  if(s.count) {
    s.cells=arena.init(local);
    s.points=arena.make<ProbeReading>(s.count);
  }
  return s.absolute && s.error && (!prior || s.moments) && (!s.count || (s.cells && s.points));
}

}  // namespace

bool GasRun::bind_samples(CoastBlock& a,const CoastCase& in,const CoastSamples& obs) {
  std::vector<int> cells,owners;
  if(!slab::together(a,"sample layout",[&]{
    if(in.turbread || a.has("inlet_blend") || a.has("heat_fg") ||
       !a.has("sample_clock") || in.turbstat!=a.has("sample_cells") ||
       obs.locations.size()>INT_MAX/sizeof(ProbeReading))return false;
    readings.resize(obs.locations.size());
    cells.resize(readings.size(),-1);
    for(std::size_t i=0;i<cells.size();++i) {
      const auto& p=obs.locations[i];
      if(p.owner==a.rank)cells[i]=p.cell;
    }
    if(grouped && !a.rank) {
      owners.resize(cells.size());
      if(in.turbstat)for(auto& p:peers)p.moments.resize(values(*p.mesh));
    }
    return true;
  }))return false;
  if(grouped) {
    // Only the owning reader knows the local fluid index of a probe.
    if(!cells.empty() && MPI_Reduce(cells.data(),owners.data(),int(cells.size()),MPI_INT,
                                    MPI_MAX,0,a.comm)!=MPI_SUCCESS)return false;
    if(!a.rank)cells.swap(owners);
    if(in.turbstat) {
      if(a.rank) {
        if(!slab::transfer(a,a.d("sample_cells"),values(a),a.rank,false))return false;
      } else for(auto& p:peers)
        if(!slab::transfer(a,p.moments.data(),p.moments.size(),p.mesh->rank,false))return false;
    }
  }
  return slab::together(a,"sample upload",[&]{
    if(a.rank)return true;
    if(!bind_block(*this,a,obs,cells,in.turbstat ? a.d("sample_cells") : nullptr))return false;
    auto total=probe_index.size();
    for(auto& p:peers) {
      if(!bind_block(p,*p.mesh,obs,cells,in.turbstat ? p.moments.data() : nullptr))return false;
      total+=p.probe_index.size();
    }
    return total==readings.size();
  });
}

bool GasRun::take_samples(CoastBlock& a,const CoastCase& in,const CaseConfig& c) {
  const auto* clock=a.d("sample_clock");
  const bool stats=in.turbstat && c.step>=in.statistics_start_step;
  const bool probes=in.probe && c.step==clock[CoastSamples::next_probe];
  if(!stats && !probes)return true;
  const double elapsed=clock[CoastSamples::duration]+a.dt;
  auto collect=[&](GasBlock& b){
    if(device::committed(*b.run)!=c.step ||
       !device::sample(*b.run,b.sampling,a.dt,elapsed,stats,probes ? b.points.data() : nullptr))
      return false;
    if(probes)for(std::size_t i=0;i<b.points.size();++i)readings[b.probe_index[i]]=b.points[i];
    return true;
  };
  if(!slab::together(a,"sample",[&]{
    if(a.rank)return true;
    if(!collect(*this))return false;
    for(auto& p:peers)if(!collect(p))return false;
    return true;
  }))return false;
  return !grouped || !probes || slab::share(readings.data(),readings.size(),0,a.comm);
}

// Only explicit output requests need the full, unnormalised moments.
bool GasRun::output_samples(CoastBlock& a) {
  if(!slab::together(a,"sample publish",[&]{
    if(a.rank)return true;
    if(!device::inspect(*run,a.d("sample_cells"),sampling.moments,values(a)*sizeof(double)))return false;
    for(auto& p:peers)
      if(!device::inspect(*p.run,p.moments.data(),p.sampling.moments,
                          p.moments.size()*sizeof(double)))return false;
    return true;
  }))return false;
  if(a.rank)return slab::transfer(a,a.d("sample_cells"),values(a),a.rank,true);
  for(auto& p:peers)
    if(!slab::transfer(a,p.moments.data(),p.moments.size(),p.mesh->rank,true))return false;
  return true;
}

}  // namespace hundun::detail
#endif
