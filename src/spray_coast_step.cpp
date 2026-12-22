// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#ifdef HUNDUN_COAST_RUNTIME
#include "spray_coast_step_detail.hpp"

#include "io_coast_detail.hpp"
#include "spray.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <type_traits>

namespace hundun::detail {
namespace {
using coast_drops::Drop;
using Index=std::array<int,3>;
using Vec=std::array<double,3>;
static_assert(std::is_trivially_copyable_v<Drop>);

void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

template<class Fn>
bool stage(CoastBlock& a, const char* name, Fn f) {
  int good=1;
  try { f(); }
  catch (const std::exception& e) {
    std::fprintf(stderr,"COAST spray %s rank=%d: %s\n",name,a.rank,e.what());
    good=0;
  }
  return MPI_Allreduce(MPI_IN_PLACE,&good,1,MPI_INT,MPI_MIN,a.comm)==MPI_SUCCESS && good;
}

double dot(const Vec& a,const Vec& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec cross(const Vec& a,const Vec& b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

// Invert the trilinear hexahedral map. Coordinate d=0 or 1 lies on a
// face of the current owner, even for a nonuniform or skewed block.
Vec locate(const CoastGrid& grid, const Index& ijk, const Drop& d,
           std::array<Vec,3>& gradient) {
  const auto p=grid.offset(ijk[0],ijk[1],ijk[2]);
  Vec x{.5,.5,.5};
  for (int it=0;it<10;++it) {
    Vec residual{d.position[0],d.position[1],d.position[2]};
    std::array<Vec,3> jac{};
    for (int corner=0;corner<8;++corner) {
      const int v=p-!(corner&1)-grid.sy()*!(corner&2)-grid.sz()*!(corner&4);
      const Vec w{corner&1 ? x[0] : 1-x[0],corner&2 ? x[1] : 1-x[1],corner&4 ? x[2] : 1-x[2]};
      for (int k=0;k<3;++k) {
        const double a=grid.vertex[k][v];
        residual[k]-=w[0]*w[1]*w[2]*a;
        for (int j=0;j<3;++j)
          jac[j][k]+=(corner&(1<<j) ? a : -a)*w[(j+1)%3]*w[(j+2)%3];
      }
    }
    const double det=dot(jac[0],cross(jac[1],jac[2]));
    require(det!=0 && std::isfinite(det),"singular drop location");
    double err=0;
    for (int j=0;j<3;++j) {
      gradient[j]=cross(jac[(j+1)%3],jac[(j+2)%3]);
      for (auto& a:gradient[j]) a/=det;
      const double change=dot(gradient[j],residual);
      x[j]+=change;
      err=std::max(err,std::abs(change));
    }
    if (err<1.e-9) return x;
  }
  throw std::runtime_error("drop location failed to converge");
}

int cell(const Index& index,const Index& owned) {
  return index[0]+(owned[0]+2)*(index[1]-1+(owned[1]+2)*(index[2]-1));
}

int route(const CoastDecomp& layout,int rank,Index ghost,Drop& d) {
  // Reverse a depth-one face transfer: the source owns this halo cell.
  for (const auto& row:layout.transfers) {
    if (row.depth!=1 || row.kind!=1 || row.target!=rank) continue;
    Index owner{};
    bool match=true;
    for (int j=0;j<3;++j) {
      const int lo=row.receive[2*j],hi=row.receive[2*j+1];
      if (ghost[j]<std::min(lo,hi) || ghost[j]>std::max(lo,hi)) { match=false; break; }
      const int from=row.send[2*j],to=row.send[2*j+1];
      owner[j]=from+(to<from?-1:1)*std::abs(ghost[j]-lo);
    }
    if (match) {
      d.previous=0;
      d.cell=cell(owner,layout.owned[row.source]);
      return row.source;
    }
  }
  throw std::runtime_error("missing parcel face transfer");
}

// Signed offset from the cell center in index units. Native ownership
// rounds this linearized displacement once, then evaluates interpolation
// coordinates again in the selected cell.
std::array<float,3> cell_offset(const CoastGrid& grid,const Index& ijk,const Drop& d) {
  const int p=grid.offset(ijk[0],ijk[1],ijk[2]);
  std::array<float,3> dx{},delta{};
  for (int j=0;j<3;++j) dx[j]=d.position[j]-grid.center[j][p];
  const auto t=grid.tangents(p);
  for (int j=0;j<3;++j) {
    const auto& a=t[(j+1)%3];
    const auto& b=t[(j+2)%3];
    for (int k=0;k<3;++k) {
      const int u=(k+1)%3,v=(k+2)%3;
      delta[j]+=dx[k]*((a[u]*b[v]-a[v]*b[u])/grid.jacobian[p]);
    }
    require(std::isfinite(delta[j]),"invalid parcel index offset");
  }
  return delta;
}

int owner(const CoastGrid& grid, const CoastDecomp& layout, const int* fluid,
          Drop& d, CoastSprayReport& local) {
  const int u=d.cell-1, nx=grid.owned[0]+2, ny=grid.owned[1]+2;
  Index ijk{1+u%nx,1+(u/nx)%ny,1+u/(nx*ny)};
  auto inside=[&](const Index& p) {
    for (int k=0;k<3;++k) if (p[k]<2 || p[k]>grid.owned[k]+1) return false;
    return true;
  };
  auto live=[&](const Index& p) { return fluid[grid.offset(p[0],p[1],p[2])]==1; };
  if (!inside(ijk)) {
    // The native sorter parks an outgoing parcel on the sender's halo.
    // Route an unambiguous interface cell directly. Physical faces and
    // corners start their geometric search in the closest owned cell.
    auto start=ijk;
    int count=0, axis=-1;
    for (int j=0;j<3;++j) {
      start[j]=std::clamp(ijk[j],2,grid.owned[j]+1);
      if (start[j]!=ijk[j]) { ++count; axis=j; }
    }
    if (count==1) {
      const auto& face=grid.faces[2*axis+(ijk[axis]<start[axis])];
      if (face.marker.at(ijk[(axis+1)%3]-1+face.columns*(ijk[(axis+2)%3]-1))==-100) {
        ++local.crossed;
        return route(layout,grid.rank,ijk,d);
      }
    }
    ijk=start;
  }
  if (!live(ijk)) {
    // A parcel crossing a partition may enter an immersed solid. Recover
    // the issuing fluid-side cell for reflection, without discarding mass.
    Index candidate{};
    double best=std::numeric_limits<double>::infinity();
    for (int i=0;i<6;++i) {
      auto p=ijk;
      p[i/2]+=(i%2 ? 1 : -1);
      if (!inside(p) || !live(p)) continue;
      const int v=grid.offset(p[0],p[1],p[2]);
      Vec r{};
      for (int j=0;j<3;++j) r[j]=d.position[j]-grid.center[j][v];
      if (dot(r,r)<best) { best=dot(r,r); candidate=p; }
    }
    require(std::isfinite(best),"no adjacent fluid cell near a parcel in solid");
    ijk=candidate;
  }
  // New, restored and incoming parcels already carry a destination.
  // Residents are classified using the previous cell's center metric.
  // Retain the geometric search for wall, outlet and immersed crossings.
  auto dest=ijk;
  const auto shift=cell_offset(grid,ijk,d);
  if (d.previous) {
    for (int j=0;j<3;++j) {
      const float limit=float(grid.owned[j]+1);
      dest[j]+=int(std::round(std::clamp(shift[j],-limit,limit)));
    }
  }
  if (inside(dest) && live(dest)) {
    const auto delta=dest==ijk ? shift : cell_offset(grid,dest,d);
    d.cell=cell(dest,grid.owned);
    for (int j=0;j<3;++j) d.logical[j]=std::clamp(delta[j]+.5f,0.f,1.f);
    return grid.rank;
  }
  for (int iter=0;iter<24;++iter) {
    std::array<Vec,3> gradient{};
    const auto x=locate(grid,ijk,d,gradient);
    int axis=-1;
    double outside=1.e-6;
    for (int j=0;j<3;++j) {
      const double dist=std::max(-x[j],x[j]-1.);
      if (dist>outside) { axis=j; outside=dist; }
    }
    if (axis<0) {
      d.cell=cell(ijk,grid.owned);
      for (int j=0;j<3;++j) d.logical[j]=std::clamp(x[j],0.,1.);
      return grid.rank;
    }
    auto p=ijk;
    const int dir=x[axis]>1. ? 1 : -1;
    p[axis]+=dir;
    if (!inside(p)) {
      const auto& face=grid.faces[2*axis+(dir<0)];
      const int marker=face.marker.at(ijk[(axis+1)%3]-1+face.columns*(ijk[(axis+2)%3]-1));
      if (marker==-100) {
        // Exchange precedes relocation. A newly crossed parcel remains
        // in the sender's one-halo list until the next exchange.
        d.cell=cell(p,grid.owned);
        return grid.rank;
      }
      if (marker==-1 || marker==-2) {
        ++local.escaped;
        local.escaped_kg+=mass(d);
        return -1;
      }
      require(marker==-5 || marker==-6,"unknown physical spray face");
    } else if (live(p)) {
      ijk=p;
      continue;
    }
    const auto& n=gradient[axis];
    const double length2=dot(n,n);
    const double un=dot(n,{d.data[0],d.data[1],d.data[2]});
    for (int j=0;j<3;++j) {
      d.position[j]-=float(2.*dir*outside*n[j]/length2);
      if (dir*un>0) d.data[j]-=float(2.*un*n[j]/length2);
    }
    ++local.reflected;
  }
  throw std::runtime_error("parcel could not be located");
}

int displacements(const std::vector<int>& counts,std::vector<int>& offset,int width=sizeof(Drop)) {
  int total=0;
  for (std::size_t i=0;i<counts.size();++i) {
    require(counts[i]>=0 && counts[i]<=INT32_MAX-total,"parcel message overflow");
    offset[i]=total;
    total+=counts[i];
  }
  require(total%width==0,"incomplete parcel message");
  return total/width;
}

// Reverse the gas face routes, exchanging native records only for parcels
// that moved. Empty ranks participate in every collective, including errors.
bool migrate(CoastBlock& a, const CoastGrid& grid, const CoastDecomp& layout,
             std::vector<Drop>& pending, std::vector<Drop>& owned, CoastSprayReport& local) {
  const int ranks=int(layout.owned.size());
  std::vector<int> send(ranks),receive(ranks),to(ranks),from(ranks);
  std::vector<Drop> outgoing;
  for (int pass=0;pass<12;++pass) {
    if (!stage(a,"locate",[&] {
      const auto* flags=a.i("imbflag");
      std::vector<std::vector<Drop>> bins(ranks);
      for (auto& d:pending) {
        const int target=owner(grid,layout,flags,d,local);
        if (target==grid.rank) owned.push_back(d);
        else if (target>=0) bins.at(target).push_back(d);
      }
      outgoing.clear();
      for (int i=0;i<ranks;++i) {
        require(bins[i].size()<=INT32_MAX/sizeof(Drop),"parcel packet overflow");
        send[i]=int(bins[i].size()*sizeof(Drop));
        outgoing.insert(outgoing.end(),bins[i].begin(),bins[i].end());
      }
      displacements(send,to);
    })) return false;
    int more=!outgoing.empty();
    if (MPI_Allreduce(MPI_IN_PLACE,&more,1,MPI_INT,MPI_MAX,a.comm)!=MPI_SUCCESS) return false;
    if (!more) return true;
    if (MPI_Alltoall(send.data(),1,MPI_INT,receive.data(),1,MPI_INT,a.comm)!=MPI_SUCCESS)
      return false;
    if (!stage(a,"allocate",[&] { pending.resize(displacements(receive,from)); })) return false;
    Drop unused{};
    if (MPI_Alltoallv(outgoing.empty()?&unused:outgoing.data(),send.data(),to.data(),MPI_BYTE,
                      pending.empty()?&unused:pending.data(),receive.data(),from.data(),MPI_BYTE,
                      a.comm)!=MPI_SUCCESS) return false;
  }
  return false;
}

void prepare(CoastBlock& a, const CoastGrid& grid, const CoastDecomp& layout,
             const CoastSprayPlan& plan, const CoastKerosene& gas, double pressure,
             const CoastSprayState& state, CoastSprayState& next,
             std::vector<Drop>& drops, CoastSprayReport& local,coast_drops::ParcelStream& random) {
  int ranks=0;
  MPI_Comm_size(a.comm,&ranks);
  require(a.rank==grid.rank && state.history.rank==a.rank && ranks==plan.ranks &&
          int(layout.owned.size())==ranks && grid.owned==layout.owned.at(a.rank) &&
          grid.owned==Index{a.nx,a.ny,a.nz} && grid.sy()==a.sy && grid.sz()==a.sz,
          "inconsistent grid and parcel ownership");
  require(a.dt>0 && std::isfinite(a.dt) && pressure>0 && std::isfinite(pressure) &&
          state.history.step<INT32_MAX && state.history.spray_step<INT32_MAX &&
          state.excess_kg>=0 && std::isfinite(state.excess_kg),"invalid clock or carry");
  CoastSprayMap map;
  map_coast_spray({grid.owned,a.pdf.fields,a.pdf.names},gas,plan,state,map);
  require(a.pdf.components==8 && state.position_m.size()==state.part.size() &&
          state.history.dfdv.size()==std::size_t(a.n),"inconsistent spray fields");
  next.history=state.history;
  ++next.history.step;
  ++next.history.spray_step;
  std::fill(next.history.dfdv.begin(),next.history.dfdv.end(),0.f);
  next.injected=state.injected;
  next.added=state.added;
  next.excess_kg=state.excess_kg;
  next.mass_kg_s.resize(state.mass_kg_s.size());
  next.heat_w.resize(state.heat_w.size());
  for (auto& f:next.force_n) f.resize(next.mass_kg_s.size());
  next.offsets.resize(state.offsets.size());
  next.offsets[0]=1;
  // Unlike the gas source map, the input inventory includes occupied
  // face halos. They await migration before this step's evaporation.
  const int end=state.offsets.at(state.mass_kg_s.size());
  require(end>=1 && std::size_t(end-1)<=state.index.size(),"invalid parcel list length");
  drops.reserve(std::size_t(end-1)+state.daughters.size());
  for (int entry=0;entry<end-1;++entry) {
    const int id=state.index[entry];
    require(id>0 && std::size_t(id)<=state.part.size(),"invalid parcel index");
    const auto i=std::size_t(id-1);
    if (state.part[i][3]==0.f || state.part[i][4]==0.f) continue;
    require(state.cell[i]>0 && std::size_t(state.cell[i])<=state.mass_kg_s.size(),
            "invalid native parcel cell");
    Drop d{state.part[i],state.position_m[i],state.cell[i],state.cell[i]};
    local.initial_kg+=mass(d);
    drops.push_back(d);
  }
  // Daughters are not also counted as the previous step's active parents.
  bool stopped=false;
  for (std::size_t i=0;i<state.daughters.size();++i) {
    const auto& row=state.daughters[i];
    // Native breakup holds two output slots. A sub-threshold daughter
    // already contributed its mass to MDOT and remains with D=0.
    if (row[6]<=coast_drops::vanish_um) stopped=true;
    if (row[6]==0.f) continue;
    require(row[9]>=1 && row[9]<=double(state.mass_kg_s.size()) &&
            row[9]==std::floor(row[9]),"invalid fragment cell");
    Drop d;
    std::copy_n(row.begin(),3,d.position.begin());
    std::copy_n(row.begin()+3,6,d.data.begin());
    d.cell=int(row[9]);
    const double kg=mass(d);
    local.initial_kg+=kg;
    // Reproduce the archived cursor only on explicit request. Count
    // unread mass separately from both vapor and active liquid.
    if (plan.prefix && stopped) {
      ++local.deferred;
      local.deferred_kg+=kg;
      continue;
    }
    ++local.restored;
    d.data[11]=random.lifetime();
    drops.push_back(d);
  }
}

using Totals=std::array<double,6>;
Totals read(const CoastSprayState& state,int u,int v) {
  return {-double(state.mass_kg_s[u]),-state.heat_w[u],-state.force_n[0][u],
          -state.force_n[1][u],-state.force_n[2][u],state.history.dfdv[v]};
}

void check(const Totals& values) {
  require(values[0]>=0 && values[5]>=0,"negative vapor delivery or drag derivative");
  for (double x:values) require(std::isfinite(x),"nonfinite exchange");
}

void record(const CoastSprayReport& local,const Totals& raw,CoastSprayReport& global,
            const std::array<double,5>& liquid,const std::array<int,11>& events,
            const CoastSprayPlan& plan,double dt) {
  check(raw);
  global=local;
  global.injected=events[0];
  global.crossed=events[1];
  global.reflected=events[2];
  global.escaped=events[3];
  global.daughters=events[4];
  global.active=events[5];
  global.evaporated=events[6];
  global.breakups=events[7];
  global.restored=events[8];
  global.deferred=events[9];
  global.parked=events[10];
  global.deferred_kg=liquid[4];
  global.depleted_daughters=2*global.breakups-global.daughters;
  require(global.depleted_daughters>=0,"inconsistent daughter inventory");
  global.initial_kg=liquid[0];
  global.injected_kg=liquid[1];
  global.escaped_kg=liquid[2];
  global.final_kg=liquid[3];
  global.target_kg_s=plan.rate_kg_s;
  global.liquid_residual_kg=liquid[0]+liquid[1]-liquid[2]-liquid[3]-liquid[4]-dt*raw[0];
  require(std::abs(global.liquid_residual_kg)<=
              64.*std::numeric_limits<float>::epsilon()*(liquid[0]+liquid[1]),
          "parcel inventory imbalance");
}

template<class Fn>
void exchange_cells(const CoastBlock& a, Fn visit) {
  a.each([&](int v,int x,int y,int z) {
    const int u=1+x+(a.nx+2)*(1+y+(a.ny+2)*(1+z));
    visit(u,v);
  });
}

// Send only nonzero stencil contributions to their original fluid owners.
// The same halo exchange as the velocity gather resolves shared corners.
bool distribute(CoastBlock& a,coast_drops::Receivers& receivers,
                std::vector<coast_drops::Transfer>& transfer) {
  using Entry=coast_drops::Transfer;
  static_assert(std::is_trivially_copyable_v<Entry>);
  const int n=int(receivers.bins.size());
  std::vector<int> send(n),receive(n),to(n),from(n);
  std::vector<Entry> outgoing;
  if (!stage(a,"scatter parcels",[&] {
    for (int i=0;i<n;++i) {
      const auto& bin=receivers.bins[i];
      require(bin.size()<=INT32_MAX/sizeof(Entry),"spray source overflow");
      send[i]=int(bin.size()*sizeof(Entry));
      outgoing.insert(outgoing.end(),bin.begin(),bin.end());
    }
    displacements(send,to,sizeof(Entry));
  })) return false;
  if (MPI_Alltoall(send.data(),1,MPI_INT,receive.data(),1,MPI_INT,a.comm)!=MPI_SUCCESS)
    return false;
  if (!stage(a,"source sizes",[&] {
    transfer.resize(displacements(receive,from,sizeof(Entry)));
  })) return false;
  Entry unused{};
  if (MPI_Alltoallv(outgoing.empty()?&unused:outgoing.data(),send.data(),to.data(),MPI_BYTE,
                    transfer.empty()?&unused:transfer.data(),receive.data(),from.data(),MPI_BYTE,
                    a.comm)!=MPI_SUCCESS) return false;
  return stage(a,"sum parcel sources",[&] {
    std::stable_sort(transfer.begin(),transfer.end(),
                     [](const Entry& x,const Entry& y){return x.cell<y.cell;});
    std::size_t count=0;
    for (const auto& x:transfer) {
      if (!count || transfer[count-1].cell!=x.cell) transfer[count++]=x;
      else for (int j=0;j<5;++j) {
        transfer[count-1].gas[j]+=x.gas[j];
        transfer[count-1].loss[j]+=x.loss[j];
      }
    }
    transfer.resize(count);
  });
}

// Parcel velocities already include the full drag impulse. Deposit its
// reaction once. An additional gas-side DFDV would create a second impulse.
// Imported sources describe the old interval and never enter this step.
bool couple(CoastBlock& a, const CoastSprayPlan& plan, const CoastSprayState& state,
            CoastSprayState& next,const CoastSprayReport& local,CoastSprayReport& report,
            const std::vector<coast_drops::Transfer>& transfer) {
  auto totals=local;
  std::array<double,5> liquid{local.initial_kg,local.injected_kg,local.escaped_kg,local.final_kg,local.deferred_kg};
  std::array<int,11> events{local.injected,local.crossed,local.reflected,local.escaped,
                           local.daughters,local.active,local.evaporated,local.breakups,
                           local.restored,local.deferred,local.parked};
  if (!stage(a,"current exchange",[&] {
    for (const auto& x:transfer) {
      const int u=x.cell;
      require(u>=0 && std::size_t(u)<next.mass_kg_s.size(),"invalid receiver");
      next.mass_kg_s[u]=float(-x.gas[0]);
      next.heat_w[u]=float(-x.gas[1]);
      for (int j=0;j<3;++j) next.force_n[j][u]=float(-x.gas[2+j]);
    }
    std::size_t i=0;
    exchange_cells(a,[&](int u,int v) {
      const auto prior=read(state,u,v);
      check(prior);
      for (int j=0;j<6;++j) totals.imported[j]+=prior[j];
      if (i==transfer.size() || transfer[i].cell!=u) return;
      const auto& loss=transfer[i++].loss;
      const auto delivered=read(next,u,v);
      require(a.i("imbflag")[v]==1,"transfer outside carrier");
      check(delivered);
      for (int j=0;j<6;++j) {
        require(std::isfinite(loss[j]),"invalid liquid loss");
        const double error=std::abs(delivered[j]-loss[j]);
        totals.expected[j]+=loss[j];
        totals.delivered[j]+=delivered[j];
        totals.l1[j]+=error;
        totals.peak[j]=std::max(totals.peak[j],error);
      }
    });
    require(i==transfer.size(),"incomplete parcel deposition");
  })) return false;
  auto sum=[&](auto& values, MPI_Datatype type=MPI_DOUBLE) {
    return MPI_Allreduce(MPI_IN_PLACE,values.data(),int(values.size()),type,MPI_SUM,a.comm)
        ==MPI_SUCCESS;
  };
  std::array<double,3> energy{local.vapor_w,local.latent_w,local.sensible_w};
  if (!sum(totals.imported) || !sum(totals.delivered) || !sum(totals.expected) ||
      !sum(totals.l1) || !sum(energy) || !sum(totals.vapor_n) || !sum(totals.drag_n) ||
      !sum(totals.fluctuation_n) || !sum(liquid) || !sum(events,MPI_INT) ||
      MPI_Allreduce(MPI_IN_PLACE,totals.peak.data(),6,MPI_DOUBLE,MPI_MAX,a.comm)!=MPI_SUCCESS)
    return false;
  totals.vapor_w=energy[0];
  totals.latent_w=energy[1];
  totals.sensible_w=energy[2];
  return stage(a,"exchange balance",[&] {
    record(totals,totals.delivered,report,liquid,events,plan,a.dt);
  });
}
}  // namespace

bool advance_spray(CoastBlock& a, const CoastGrid& grid, const CoastDecomp& layout,
                   const CoastSprayPlan& plan, CoastSprayState& state,
                   const CoastKerosene& gas, double pressure_pa, CoastSprayReport& report) {
  CoastSprayState next;
  CoastSprayReport local{},global{};
  std::vector<Drop> pending,owned;
  std::vector<coast_drops::Transfer> transfer;
  coast_drops::ParcelStream random(a.rank);
  coast_drops::Injection batch;
  if (!stage(a,"prepare",[&] {
    prepare(a,grid,layout,plan,gas,pressure_pa,state,next,pending,local,random);
    batch.points.resize(plan.max_added);
    batch.diameter.resize(plan.ring.size());
    if (!a.rank) coast_drops::select_injection(plan,a.dt,state.excess_kg,random,batch);
  })) return false;
  if (MPI_Bcast(&batch.count,1,MPI_INT,0,a.comm)!=MPI_SUCCESS ||
      MPI_Bcast(batch.points.data(),batch.count,MPI_INT,0,a.comm)!=MPI_SUCCESS ||
      MPI_Bcast(batch.diameter.data(),int(batch.diameter.size()),MPI_FLOAT,0,a.comm)!=MPI_SUCCESS)
    return false;
  float delivered=0.f;
  if (!stage(a,"inject",[&] {
    delivered=coast_drops::inject(plan,batch,a.rank,random,next,pending,local);
  })) return false;
  const float total=a.sum(delivered);
  next.excess_kg=state.excess_kg+(total/a.dt-plan.rate_kg_s)*a.dt;
  if (!std::isfinite(next.excess_kg)) return false;
  if (!migrate(a,grid,layout,pending,owned,local)) return false;
  // Interpolation needs a complete one-cell shell including edges and
  // corners, even on ranks whose particle list is still empty. This is
  // a single packed exchange of carrier halos, not a second flow solve.
  coast_drops::Receivers receivers;
  std::array<float*,10> fields{};
  if (!stage(a,"carrier channels",[&] {
    auto* f=a.f("f");
    receivers.rank.assign(a.n,-1.f);
    receivers.cell.assign(a.n,-1.f);
    receivers.bins.resize(layout.owned.size());
    require(next.mass_kg_s.size()<=16777216 && layout.owned.size()<=16777216,
            "spray owner index exceeds exact halo precision");
    const auto* fluid=a.i("imbflag");
    exchange_cells(a,[&](int u,int v) {
      if (fluid[v]!=1) return;
      receivers.rank[v]=float(a.rank);
      receivers.cell[v]=float(u);
    });
    fields={f,f+a.n,f+2*a.n,a.f("rho"),a.f("temp"),a.f("visc"),a.f("q"),a.f("eps"),
            receivers.rank.data(),receivers.cell.data()};
  })) return false;
  a.linear().exchange(fields.data(),int(fields.size()),2,1,true);
  if (!stage(a,"motion",[&] {
    // The native dummy list (children, injection, then received parcels)
    // precedes resident drops, ordered by distance from their old cells.
    // Stable ordering also fixes which parcel receives each random draw.
    const int nx=a.nx+2, ny=a.ny+2;
    auto key=[&](const Drop& d) {
      const int p=d.cell-1,q=d.previous-1;
      const int shell=!d.previous ? -1 : std::max({std::abs(p%nx-q%nx),
          std::abs((p/nx)%ny-(q/nx)%ny),std::abs(p/(nx*ny)-q/(nx*ny))});
      return std::array<int,3>{d.cell,shell,d.previous};
    };
    std::stable_sort(owned.begin(),owned.end(),
                     [&](const Drop& x,const Drop& y) { return key(x)<key(y); });
    coast_drops::move(a,grid,plan,gas,pressure_pa,owned,random,next,local,receivers);
    std::partial_sum(next.offsets.begin(),next.offsets.end(),next.offsets.begin());
    require(next.offsets.back()==local.active+local.parked+1,"inconsistent parcel index");
    auto finite=[](const auto& rows) {
      for (const auto& row:rows)
        for (float x:row) require(std::isfinite(x),"nonfinite parcel state");
    };
    finite(next.part);
    finite(next.position_m);
    finite(next.daughters);
  })) return false;
  if (!distribute(a,receivers,transfer)) return false;
  if (!couple(a,plan,state,next,local,global,transfer)) return false;
  state=std::move(next);
  report=global;
  return true;
}
}  // namespace hundun::detail
#endif
