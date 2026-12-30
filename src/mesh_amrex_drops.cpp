// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "spray_events_detail.hpp"
#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <limits>
#include <utility>
#include <type_traits>
#include <tuple>

namespace hundun::detail {
namespace {
void add(DropBalance& sum,const DropBalance& delta) {
  for(int b=0;b<5;++b) sum[b]+=delta[b];
}
bool agreed(int failed) {
  ax::ParallelDescriptor::ReduceIntMax(failed);
  return !failed;
}

// An accepted liquid interval travels at most half a leaf spacing
// along each axis, so there is at most one parent plane per axis.
// Test them in ray order: two wet endpoints can straddle a dry corner.
bool internal_contact(const GasHierarchy& grid,const spray::Vector3& a,const spray::Vector3& b,
                      double t0,double t1,spray::detail::ParcelEventQueryReport& out) {
  const auto& g=grid.Geom(0);
  ax::IntVect cell;
  std::array<double,3> times{2.,2.,2.},planes{};
  for(int d=0;d<3;++d) {
    const double dx=g.CellSize(d),delta=b[d]-a[d];
    if(!(std::abs(delta)<dx)) return false; // unaccepted long predictor
    const double mid=(a[d]+.5*delta-g.ProbLo(d))/dx;
    if(!std::isfinite(mid) || mid< -1. || mid>g.Domain().length(d)+1.) return false;
    const int k=int(std::round(mid));
    const double edge=k==g.Domain().length(d)?g.ProbHi(d):g.ProbLo(d)+k*dx;
    cell[d]=k-int(a[d]<edge || (a[d]==edge && delta>0.));
    if(delta==0. || edge<std::min(a[d],b[d]) || edge>std::max(a[d],b[d])) continue;
    planes[d]=edge;
    times[d]=(edge-a[d])/delta;
  }
  for(;;) {
    const double f=*std::min_element(times.begin(),times.end());
    if(f>1.) return true;
    const bool wet=!grid.solid(0,cell);
    int hit=-1;
    auto next=cell;
    for(int d=0;d<3;++d) {
      if(times[d]!=f) continue;
      times[d]=2.;
      auto adjacent=cell;
      adjacent[d]+=b[d]>a[d]?1:-1;
      if(!g.isPeriodic(d) && (adjacent[d]<0 || adjacent[d]>g.Domain().bigEnd(d)))
        return true; // exterior event already registered
      next[d]=adjacent[d];
      if(!wet || !grid.solid(0,adjacent)) continue;
      if(hit>=0) return false; // unresolved simultaneous wall normals
      hit=d;
    }
    if(hit<0) {
      if(grid.solid(0,next)) return false; // no unique face at a corner
      cell=next;
      continue;
    }
    auto& e=out.events[out.count++];
    e.kind=spray::detail::ParcelEventKind::wall_collision;
    e.elapsed_time_s=f==1.?t1:t0+f*(t1-t0);
    e.identity=6+2*hit+unsigned(b[hit]>a[hit]);
    e.wall_normal[hit]=b[hit]>a[hit]?-1.:1.;
    e.has_contact_position=true;
    for(int j=0;j<3;++j) e.contact_position_m[j]=j==hit?planes[j]:a[j]+f*(b[j]-a[j]);
    return true;
  }
}

// Select the same coarse window as the gas boundary, at the first
// contact point. A tangential trajectory can leave a window within dt.
class FlightGeometry final : public spray::detail::ParcelEventGeometryProvider {
 public:
  FlightGeometry(const GasHierarchy& grid,bool markers): hierarchy(grid),marked(markers) {}
  spray::detail::ParcelEventQueryReport query(
      const spray::SprayParcelState& a,const spray::SprayParcelState& b,
      double t0,double t1,spray::detail::ParcelPass,portable::Revision rev) const noexcept override {
    using namespace spray::detail;
    ParcelEventQueryReport out;
    out.revision=rev;
    const auto& g=hierarchy.Geom(0);
    for(int d=0;d<3;++d) {
      if(g.isPeriodic(d)) continue;
      const double start=a.position_m[d],end=b.position_m[d];
      const bool high=end>start;
      const double stop=high?g.ProbHi(d):g.ProbLo(d);
      if(start==end || (high?end<stop:end>stop)) continue;
      const double f=std::clamp((stop-start)/(end-start),0.,1.);
      const unsigned side=2*d+unsigned(high);
      auto& e=out.events[out.count++];
      e.elapsed_time_s=f==1.?t1:t0+f*(t1-t0);
      e.identity=side;
      e.has_contact_position=true;
      ax::IntVect owner;
      for(int j=0;j<3;++j) {
        const double p=j==d?stop:a.position_m[j]+f*(b.position_m[j]-a.position_m[j]);
        e.contact_position_m[j]=p;
        double u=p-g.ProbLo(j);
        if(g.isPeriodic(j)) {
          const double length=g.ProbHi(j)-g.ProbLo(j);
          u-=length*std::floor(u/length);
        }
        const double cell=u/g.CellSize(j);
        if(!std::isfinite(cell)) return {};
        owner[j]=int(std::clamp(cell,0.,double(g.Domain().bigEnd(j))));
      }
      const auto& port=hierarchy.external_port(0,side,owner);
      e.kind=gas_wall(port.kind)?ParcelEventKind::wall_collision:ParcelEventKind::physical_outlet;
      e.wall_normal[d]=high?-1.:1.;
    }
    if(marked && !internal_contact(hierarchy,a.position_m,b.position_m,t0,t1,out)) return {};
    out.available=true;
    return out;
  }
 private:
  const GasHierarchy& hierarchy;
  bool marked;
};
}

// Finest valid box wins. A fixed observer may sit on the high boundary;
// a particle reaching the same coordinate has left the fluid domain.
GasHierarchy::Location GasHierarchy::locate(const std::array<double,3>& x,bool include_upper) const {
  for(int l=finestLevel();l>=0;--l) {
    const auto& g=Geom(l);
    ax::IntVect i;
    for(int d=0;d<3;++d) {
      if(!(x[d]>=g.ProbLo(d) && (include_upper?x[d]<=g.ProbHi(d):x[d]<g.ProbHi(d)))) return {};
      i[d]=std::min(g.Domain().bigEnd(d),int((x[d]-g.ProbLo(d))/g.CellSize(d)));
    }
    const auto all=boxArray(l).intersections(ax::Box(i,i),true,0);
    if(all.empty()) continue;
    if(!include_upper && solid(l,i)) return {};
    const int b=all.front().first;
    return {l,b,DistributionMap(l)[b],i};
  }
  return {};
}

// Ownership is derived, never restored from the historical rank. Keep
// one physical copy and deterministic ID order for the next deposition.
bool GasHierarchy::relocate(DropState& state) {
  static_assert(std::is_trivially_copyable_v<GasDrop>);
  const int n=run.size,bytes=sizeof(GasDrop);
  auto& parcels=state.parcels;
  if(!agreed(parcels.size()>std::size_t(INT_MAX/bytes))) return false;
  std::vector<int> send(n),recv(n),dest;
  dest.reserve(parcels.size());
  int failed{};
  for(auto& p:parcels) {
    const auto slot=locate(p);
    if(slot.owner<0) {failed=1;break;}
    auto& grain=p.state;
    grain.owner_global_cell=Geom(slot.level).Domain().index(slot.cell)+
        (slot.level?Geom(0).Domain().numPts():0);
    if(slot.owner!=run.rank) ++state.migrated;
    dest.push_back(slot.owner);
    send[slot.owner]+=bytes;
  }
  if(!agreed(failed) || MPI_Alltoall(send.data(),1,MPI_INT,recv.data(),1,MPI_INT,run.comm)!=MPI_SUCCESS)
    return false;
  std::vector<int> so(n),ro(n);
  int total{};
  for(int j=0;j<n;++j) {
    if(j) so[j]=so[j-1]+send[j-1];
    ro[j]=total;
    if(recv[j]>INT_MAX-total) {failed=1;break;}
    total+=recv[j];
  }
  const auto limit=input.amr.spray.capacity;
  if(limit && std::size_t(total/bytes)>limit) failed=1;
  if(!agreed(failed)) return false;
  auto at=so;
  std::vector<GasDrop> ordered(parcels.size());
  for(std::size_t j=0;j<parcels.size();++j) {
    auto& target=at[dest[j]];
    ordered[target/bytes]=parcels[j];
    target+=bytes;
  }
  parcels.resize(total/bytes);
  if(MPI_Alltoallv(ordered.data(),send.data(),so.data(),MPI_BYTE,parcels.data(),recv.data(),
                   ro.data(),MPI_BYTE,run.comm)!=MPI_SUCCESS) return false;
  std::sort(parcels.begin(),parcels.end(),[](const GasDrop& a,const GasDrop& b) {
    return a.state.id<b.state.id;
  });
  for(std::size_t j=1;j<parcels.size();++j)
    if(parcels[j-1].state.id==parcels[j].state.id) failed=1;
  return agreed(failed);
}

bool GasHierarchy::spray_start() {
  const auto& cfg=input.amr.spray;
  int failed{};
  spray.counters.resize(cfg.injectors.size());
  for(const auto& p:cfg.initial) {
    const auto where=locate(p);
    if(where.owner<0) {failed=1;break;}
    if(where.owner!=run.rank) continue;
    spray.parcels.push_back(p);
    add(spray[Pool::initial],cfg.totals(p));
  }
  return agreed(failed) && relocate(spray);
}

bool GasHierarchy::land(GasDrop parcel,bool tracked) {
  auto& p=parcel.state;
  const auto& g=Geom(0);
  for(int d=0;d<3;++d) {
    const double lo=g.ProbLo(d),hi=g.ProbHi(d);
    auto& x=p.position_m[d];
    if(x>=lo && x<hi) continue;
    if(g.isPeriodic(d)) {
      x+=x<lo?hi-lo:lo-hi;
    } else if(tracked) {
      // The event driver already integrated the remaining interval.
      // An exactly timed contact on the high wall needs an interior owner.
      if(x!=hi || p.velocity_m_per_s[d]>0.) return false;
    } else if(gas_wall(input.grid.ports[2*d+(x>=hi)].kind)) {
      x=2.*(x<lo?lo:hi)-x;
      p.velocity_m_per_s[d]*=-1.;
      flight[Pool::wall][1+d]+=2.*p.velocity_m_per_s[d]*p.multiplicity*p.droplet_mass_kg;
    } else {
      add(flight[Pool::escaped],input.amr.spray.totals(parcel));
      ++flight.departed;
      return true;
    }
    if(x==hi) x=std::nextafter(hi,lo);
    if(!(x>=lo && x<hi)) return false;
  }
  // At an exact end-time rebound the half-open box convention can
  // select the blocked neighbour. Use only the outgoing, wet side.
  if(tracked && !input.fluid_marker.empty()) {
    for(int d=0;d<3;++d) {
      auto& x=p.position_m[d];
      const double lo=g.ProbLo(d),hi=g.ProbHi(d),dx=g.CellSize(d);
      const int k=int(std::round((x-lo)/dx));
      if(x!=lo+k*dx || p.velocity_m_per_s[d]==0.) continue;
      ax::IntVect right;
      for(int j=0;j<3;++j) right[j]=int((p.position_m[j]-g.ProbLo(j))/g.CellSize(j));
      right[d]=k;
      auto left=right;
      --left[d];
      if(solid(0,left)==solid(0,right)) continue;
      const bool lower=p.velocity_m_per_s[d]<0.;
      if(solid(0,lower?left:right)) return false;
      const double eps=4.*std::numeric_limits<double>::epsilon()*(hi-lo);
      x=lower?((k==0 && g.isPeriodic(d)?hi:x)-eps):x+eps;
    }
  }
  flight.parcels.push_back(parcel);
  return true;
}

bool GasHierarchy::spray_trial(double dt,std::uint64_t step) {
  const auto& cfg=input.amr.spray;
  const auto ns=std::size_t(width-5);
  if(pure_vapor.empty()) {
    pure_vapor.resize(ns);
    if(std::size_t(cfg.vapor)<ns) pure_vapor[cfg.vapor]=1.;
  }
  unsigned parts=1;
  if(cfg.max_exchange_step_s>0. && dt>cfg.max_exchange_step_s) {
    const double count=std::ceil(dt/cfg.max_exchange_step_s);
    if(count>UINT_MAX) return false;
    parts=static_cast<unsigned>(count);
  }
  const double interval=dt/parts;
  DropResult result{};
  const bool marked=!input.fluid_marker.empty();
  const FlightGeometry boundary(*this,marked);
  const bool resolved=input.amr.pressure && input.pressure_window().staged_waves();
  if(resolved || marked) result.geometry=&boundary;
  for(const auto& p:input.patches)
    if(input.grid.ports[p.side].kind==GasPortKind::no_slip) result.geometry=&boundary;
  result.active.reserve(2);
  // Keep the accepted inventory immutable. Retrying starts at the same
  // ordinal and mass remainder, even after intermediate MPI migrations.
  DropState previous;
  run.step.vapor_mass_kg=0.;
  for(unsigned j=0;j<parts;++j) {
    if(j) {
      if(!relocate(flight)) return false;
      std::swap(previous,flight);
    }
    if(!spray_interval(interval,step,j?previous:spray,result)) return false;
    if(finestLevel() && !average(3)) return false;
    // The gas has already advanced. Even with subcycled particle motion
    // its acceptance bound uses the full fluid step and end boundary.
    if(resolved) {
      if(!pressure_endpoint(dt,input.control.time_s+dt,"spray")) return false;
    } else {
      for(int l=0;l<=finestLevel();++l) if(!(dt*rate(l,3)<=1.)) return false;
    }
  }
  flight.conversion=result.conversion;
  flight.split+=result.conversion.event_count;
  flight.terminal+=result.evaporated;
  if(run.trace && !run.rank && parts>1)
    std::printf("AMR spray_trial intervals=%u exchange_dt=%.17g fluid_dt=%.17g\n",parts,interval,dt);
  return true;
}

bool GasHierarchy::spray_interval(double dt,std::uint64_t step,const DropState& base,
                                  DropResult& result) {
  const auto& cfg=input.amr.spray;
  const auto ns=std::size_t(width-5);
  flight.parcels.clear();
  flight.log=base.log;
  flight.counters=base.counters;
  flight.processed=base.processed;
  flight.split=base.split;
  flight.terminal=base.terminal;
  flight.injected=base.injected;
  flight.departed=base.departed;
  flight.migrated=base.migrated;
  struct Source {Location where; DropBalance value;};
  std::vector<Source> pending;
  pending.reserve(base.parcels.size()+cfg.jet.count);
  const auto sample=[&](const GasDrop& p,bool injected) {
    const auto where=locate(p);
    if(where.owner!=run.rank) return injected && where.owner>=0;
    if(injected) {add(flight[Pool::feed],cfg.totals(p));++flight.injected;}
    const auto& g=Geom(where.level);
    const auto a=levels[where.level].stage(3).const_array(where.box);
    GasRecovery gas{};
    gas.primitive.fractions={scratch.data()+ns,ns};
    const auto u=cell(a,where.cell,{scratch.data(),ns},input.amr.thermal_moment);
    if(!input.gas.recover(u,gas)) return false;
    result.active.clear();
    // Disk jets use a midpoint release. A mass-quantized injector supplies
    // parcels at the beginning of the interval, as in the pressure driver.
    const double elapsed=injected && cfg.injectors.empty() ? .5*dt : dt;
    if(!advance_drop(input,p,u,gas,elapsed,step,pure_vapor,result)) return false;
    for(int d=0;d<3;++d)
      if(std::abs(result.reach[d])>cfg.cfl*g.CellSize(d)) return false;
    for(const auto& child:result.active) if(!land(child,result.geometry!=nullptr)) return false;
    if(result.geometry) {
      add(flight[Pool::escaped],result.escaped);
      add(flight[Pool::wall],result.wall);
      flight.departed+=result.departed;
    }
    ++flight.processed;
    if(!cfg.film) {
      flight.split+=result.active.size()==2;
      flight.terminal+=result.active.empty();
    }
    pending.push_back({where,result.gas});
    return true;
  };
  int failed{};
  for(const auto& p:base.parcels) if(!sample(p,false)) {failed=1;break;}
  for(int j=0;j<cfg.jet.count && !failed;++j) if(!sample(cfg.inject(step,j,dt),true)) failed=1;
  // Only the owner materializes a parcel. The two scalar counters travel
  // with the accepted solution, independent of partitioning and regrids.
  if(!step || base.counters.size()!=cfg.injectors.size()) failed=1;
  for(std::size_t i=0;i<cfg.injectors.size() && !failed;++i) {
    const auto& source=cfg.injectors[i];
    const auto release=spray::detail::injection_interval(
        source,base.counters[i],step-1,dt,cfg.capacity);
    if(!release.succeeded()) {failed=1;break;}
    flight.counters[i]={release.residual_mass_after_kg,release.next_ordinal};
    if(!release.parcel_count) continue;
    GasDrop item;
    item.state.position_m=source.origin_m;
    const auto slot=locate(item);
    if(slot.owner<0) {failed=1;break;}
    if(slot.owner!=run.rank) continue;
    if(pending.size()>cfg.capacity || release.parcel_count>cfg.capacity-pending.size()) {
      failed=1;break;
    }
    for(std::size_t j=0;j<release.parcel_count;++j) {
      item.state=spray::detail::injected_parcel(source,step-1,release.first_ordinal+j);
      if(spray::validate_parcel_state(item.state)!=spray::ParcelStateStatus::success ||
         !sample(item,true)) {failed=1;break;}
    }
  }
  if(!agreed(failed)) return false;
  // The whole cohort sees the same departure gas. Only after all ranks
  // succeed can the next cohort sample these deposits.
  // A common source changes the carrier and the sampled pressures, even
  // when all density and internal-energy deviations are unchanged. Keep
  // B per unit volume, not C. Reconstruct C once per affected leaf.
  const bool coupled=input.amr.thermal_moment;
  auto key=[](const Source& s) {
    const auto& w=s.where;
    return std::make_tuple(w.level,w.box,w.cell[0],w.cell[1],w.cell[2]);
  };
  if(coupled) std::stable_sort(pending.begin(),pending.end(),
        [&](const Source& a,const Source& b){return key(a)<key(b);});
  double change{},defect{};
  std::size_t touched{};
  for(std::size_t j=0;j<pending.size();) {
    const auto& first=pending[j];
    const auto& loc=first.where;
    const auto& g=Geom(loc.level);
    const auto a=levels[loc.level].stage(3).array(loc.box);
    const double volume=g.CellSize(0)*g.CellSize(1)*g.CellSize(2);
    auto reserve_at=[&](double& value) {
      return sample_reserve(input,a,loc.cell,{scratch.data(),ns},{scratch.data()+ns,ns},value);
    };
    double reserve{};
    if(coupled && !reserve_at(reserve)) {failed=1;break;}
    do {
      const auto& value=pending[j++].value;
      for(int k=0;k<5;++k) a(loc.cell,k)+=value[k]/volume;
      if(std::size_t(cfg.vapor)<ns) a(loc.cell,5+cfg.vapor)+=value[0]/volume;
      run.step.vapor_mass_kg+=value[0];
      add(flight[Pool::gas],value);
    } while(coupled && j<pending.size() && key(pending[j])==key(first));
    if(!coupled) continue;
    const double before=a(loc.cell,width);
    if(!pdf_moment(a,loc.cell,reserve)) {failed=1;break;}
    if(run.trace) {
      double back{};
      if(!reserve_at(back)) back=HUGE_VAL;
      change=std::max(change,std::abs(a(loc.cell,width)-before));
      defect=std::max(defect,std::abs(back-reserve));
      ++touched;
    }
  }
  if(coupled && !agreed(failed)) return false;
  if(touched) std::printf("AMR spray_moment rank=%d cells=%zu deliveries=%zu "
      "max_change_J_m3=%.9g reserve_error_J_m3=%.9g\n",run.rank,touched,pending.size(),change,defect);
  return true;
}
} // namespace hundun::detail
