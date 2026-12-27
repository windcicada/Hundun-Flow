// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "discrete_flux_detail.hpp"
#include "discrete_trace_detail.hpp"
#include "bc_characteristic_detail.hpp"
#include "bc_wall_detail.hpp"

#include <algorithm>
#include <limits>

namespace hundun::detail {

void GasHierarchy::bind_device() {
  std::vector<GasCaloric::Polynomial> coefficients;
  caloric=GasCaloric::export_table(input.gas,coefficients);
  table.resize(coefficients.size());
  ax::Gpu::copy(ax::Gpu::hostToDevice,coefficients.begin(),coefficients.end(),table.begin());
  caloric.data=table.data();
  const auto t=input.gas.thermo().temperature_breaks();
  switches.resize(t.size);
  if(t.size) ax::Gpu::copy(ax::Gpu::hostToDevice,t.data,t.data+t.size,switches.begin());
  caloric.switches={switches.data(),t.size};
  if(caloric.count) {
    std::vector<double> y(6*caloric.count);
    for(unsigned i=0;i<6;++i) {
      const auto f=input.grid.ports[i].reference.fractions;
      if(f.size) std::copy_n(f.data,f.size,y.data()+i*caloric.count);
    }
    inflow.resize(y.size());
    ax::Gpu::copy(ax::Gpu::hostToDevice,y.begin(),y.end(),inflow.begin());
  }
  if(!input.areas.empty()) {
    duct_faces.resize(input.areas.size());
    ax::Gpu::copy(ax::Gpu::hostToDevice,input.areas.begin(),input.areas.end(),duct_faces.begin());
  }
  host_to_device+=(switches.size()+inflow.size()+duct_faces.size())*sizeof(double);
  host_to_device+=table.size()*sizeof(GasCaloric::Polynomial);
}

namespace {
using Cell=ax::IntVect;
using Box=ax::Box;
template<class T> using Field=ax::Array4<T>;

struct GasEnds {
  GasPort low,high;
  int count;  // zero for periodic directions
  HUNDUN_POINT const GasPort& port(int side) const { return side<0?low:high; }
};

// Primitive data are structure-of-arrays. Locally contiguous Y spans keep
// the same component ordering as the scalar catalog, with no species cap.
struct LocalGas {
  Field<const double> state;
  Field<double> q;
  Box cells;
  double *fractions,*scratch;
  GasCaloric gas;

  HUNDUN_POINT Span<double> composition(Cell i) const {
    return {fractions?fractions+gas.count*cells.index(i):nullptr,gas.count};
  }
  HUNDUN_POINT Span<double> buffer(Cell i,int slot) const {
    return {gas.count?scratch+gas.count*(3*cells.index(i)+slot):nullptr,gas.count};
  }
  HUNDUN_POINT bool recover(Cell i,GasRecovery& value) const {
    const auto parts=buffer(i,0);
    for(std::size_t k=0;k<gas.count;++k) parts.data[k]=state(i,5+int(k));
    const GasConserved u{state(i,0),{state(i,1),state(i,2),state(i,3)},state(i,4),parts};
    value.primitive.fractions=composition(i);
    return bool(point::recover(gas,gas.tolerance,gas.iterations,u,value,0.));
  }
  HUNDUN_POINT bool trace(Cell i,unsigned d,const GasEnds& ends,GasFace& face) const {
    const int side=!ends.count?0:i[d]<0?-1:i[d]>=ends.count?1:0;
    const bool wall=side && gas_wall(ends.port(side).kind);
    if(side) {
      if(wall) i[d]=side<0?-1-i[d]:2*ends.count-1-i[d];
      else i[d]=side<0?0:ends.count-1;
    }
    if(!(q(i,5)>0.)) return false;
    const auto y=composition(i);
    face={state(i,0),q(i,0),q(i,1),{q(i,2),q(i,3),q(i,4)},state(i,4),
          q(i,5),q(i,6),{y.data,y.size}};
    if(wall) face=reflect_normal(face,d);
    return true;
  }
};

LocalGas local(GasLevel& level,const ax::MultiFab& state,const ax::MFIter& m,GasCaloric gas) {
  return {state.const_array(m),level.primitive.array(m),m.fabbox(),
          gas.count?level.primitive[m].dataPtr(7):nullptr,level.workspace[m].dataPtr(),gas};
}
}  // namespace

void GasHierarchy::device_stats() const {
  const auto* arena=dynamic_cast<const ax::CArena*>(ax::The_Arena());
  if(arena) arena->PrintUsage("device",true);
  std::printf("GAS cuda arena_reserved_bytes=%llu arena_live_bytes=%llu "
              "explicit_upload_bytes=%llu explicit_download_bytes=%llu scalar_payload_bytes=%llu\n",
    static_cast<unsigned long long>(arena?arena->heap_space_used():0),
    static_cast<unsigned long long>(arena?arena->heap_space_actually_used():0),
    static_cast<unsigned long long>(host_to_device),static_cast<unsigned long long>(device_to_host),
    static_cast<unsigned long long>(control_bytes));
}

double GasHierarchy::rate(int lev,unsigned s) {
  auto& level=levels[lev];
  const auto& a=level.stage(s);
  const auto n=tuple(Geom(lev).Domain().size());
  const auto h=spacing(Geom(lev));
  const GasDuct duct{input.areas.empty()?nullptr:duct_faces.data(),h.x};
  ax::ReduceOps<ax::ReduceOpMax> op;
  ax::ReduceData<double> reduction(op);
  using Result=typename decltype(reduction)::Type;
  const double invalid=std::numeric_limits<double>::infinity();
  for(ax::MFIter m(a);m.isValid();++m) {
    const auto block=local(level,a,m,caloric);
    op.eval(m.validbox(),reduction,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Result {
      GasRecovery value{};
      if(!block.recover({x,y,z},value)) return {invalid};
      const double wave=gas_rate(n,h,value.primitive.velocity,value.sound_speed);
      return {duct.area?duct.rate(x,wave):wave};
    });
  }
  control_bytes+=sizeof(double);
  return ax::get<0>(reduction.value());
}

void GasHierarchy::prepare_faces(int lev,unsigned s,int ghosts) {
  auto& level=levels[lev];
  const auto& state=level.stage(s);
  for(ax::MFIter m(state);m.isValid();++m) {
    const auto block=local(level,state,m,caloric);
    auto region=ax::grow(m.validbox(),ghosts);
    for(int d=0;d<3;++d) if(!Geom(lev).isPeriodic(d)) {
      region.setSmall(d,std::max(0,region.smallEnd(d)));
      region.setBig(d,std::min(Geom(lev).Domain().bigEnd(d),region.bigEnd(d)));
    }
    ax::ParallelFor(region,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept {
      const Cell i(x,y,z);
      GasRecovery value{};
      const auto b=block.q;
      if(!block.recover(i,value)) {b(i,5)=-1.;return;}
      b(i,0)=value.primitive.pressure_pa;
      b(i,1)=value.primitive.temperature_k;
      b(i,2)=value.primitive.velocity.x;
      b(i,3)=value.primitive.velocity.y;
      b(i,4)=value.primitive.velocity.z;
      b(i,5)=value.sound_speed;
      b(i,6)=value.gamma;
    });
  }
}

bool GasHierarchy::faces(int lev,unsigned s,bool replay,GasStage clock) {
  const double started=MPI_Wtime();
  auto& level=levels[lev];
  const auto& state=level.stage(s);
  const auto& g=Geom(lev);
  const auto wave=input.control.all_speed?GasWave::all_speed:GasWave::hllc;
  const auto limiter=input.control.limiter_length;
  const auto wall_flux=input.control.wall_flux;
  GasEnds ports[3]{};
  for(unsigned d=0;d<3;++d) if(g.Domain().length(d)>1 && !g.isPeriodic(d)) {
    auto& ends=ports[d];
    ends.count=g.Domain().length(d);
    for(int h=0;h<2;++h) {
      auto& port=h?ends.high:ends.low;
      const unsigned index=2*d+h;
      port=input.grid.ports[index];
      if(port.drive.size && !drive_port(input.gas.thermo(),clock.time_s,port)) return false;
      port.drive={};
      auto& y=port.reference.fractions;
      y.data=y.size?inflow.data()+index*caloric.count:nullptr;
    }
  }
  prepare_faces(lev,s,halo);
  ax::ReduceOps<ax::ReduceOpMax,ax::ReduceOpSum,ax::ReduceOpSum> op;
  ax::ReduceData<int,ax::Long,ax::Long> result(op);
  using Flag=typename decltype(result)::Type;
  for(ax::MFIter m(state);m.isValid();++m) {
    const auto block=local(level,state,m,caloric);
    const auto bad=level.bad.const_array(m);
    for(unsigned d=0;d<3;++d) {
      if(g.Domain().length(d)==1) continue;
      const auto e=Cell::TheDimensionVector(d);
      const auto out=level.flux[d].array(m);
      const auto owned=level.owner[d]->const_array(m);
      const auto normal=MeshBlock::normal(d);
      const double dx=g.CellSize(d);
      const auto ends=ports[d];
      op.eval(ax::surroundingNodes(m.validbox(),d),result,
        [=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Flag {
          const Cell i(x,y,z);
          if(!owned(i)) return {0,0,0};
          const int side=!ends.count?0:i[d]==0?-1:i[d]==ends.count?1:0;
          const bool marked=replay && ((side>=0 && bad(i-e)) || (side<=0 && bad(i)));
          const bool wall=side && gas_wall(ends.port(side).kind);
          GasFace a{},b{};
          if(!block.trace(i-e,d,ends,a) || !block.trace(i,d,ends,b)) return {1,0,0};
          if(side) {
            const auto inside=side<0?b:a;
            a=b=inside;
            if(!point::boundary(block.gas,ends.port(side),d,side,inside,a,b)) return {1,0,0};
          }
          const auto left=a,right=b;
          const bool reconstruct=!marked && (!side || wall);
          if(reconstruct) {
            GasFace line[4]{{},left,right,{}};
            if(!block.trace(i-e-e,d,ends,line[0]) || !block.trace(i+e,d,ends,line[3]))
              return {1,0,0};
            const GasStencil stencil{{line,4},1,d,dx,nullptr,limiter};
            const auto l=point::trace(block.gas,stencil,true,block.buffer(i,0),a);
            const auto r=point::trace(block.gas,stencil,false,block.buffer(i,1),b);
            if(l==8 || r==8) {a=left;b=right;}
          }
          GasFlux f{};
          f.species=block.buffer(i,2);
          std::uint64_t tails{};
          Status ok;
          if(wall && wall_flux!=GasWallFlux::mirror) {
            ok=point::wall(wall_flux==GasWallFlux::thermal?&block.gas:nullptr,
                           side<0?b:a,d,side,f,tails);
          } else {
            const auto mode=marked?GasWave::hlle:side?GasWave::hllc:wave;
            ok=point::flux(block.gas,mode,normal,a,b,f);
          }
          const bool fallback=f.fallback!=GasFallback::none;
          if(reconstruct && fallback)
            ok=point::flux(block.gas,GasWave::hlle,normal,left,right,f);
          if(!ok) return {1,0,0};
          out(i,0)=f.mass;
          out(i,1)=f.momentum.x;
          out(i,2)=f.momentum.y;
          out(i,3)=f.momentum.z;
          out(i,4)=f.energy;
          for(std::size_t k=0;k<f.species.size;++k) out(i,5+int(k))=f.species.data[k];
          return {0,ax::Long(marked || fallback),ax::Long(tails)};
        });
    }
  }
  const auto flags=result.value();
  control_bytes+=sizeof(int)+2*sizeof(ax::Long);
  if(ax::get<0>(flags)) return false;
  run.step.downgraded_faces+=ax::get<1>(flags);
  run.step.wall_tails+=ax::get<2>(flags);
  flux_seconds+=MPI_Wtime()-started;
  const auto sync=MPI_Wtime();
  for(int d=0;d<3;++d) if(g.Domain().length(d)>1)
    level.flux[d].OverrideSync(*level.owner[d],g.periodicity());
  communication+=MPI_Wtime()-sync;
  return true;
}

bool GasHierarchy::update(int lev,unsigned s,GasStage clock,bool& blocked) {
  auto& level=levels[lev];
  const auto& geometry=Geom(lev);
  const auto view=block_view(geometry.Domain(),geometry.Domain(),geometry);
  const auto n=tuple(geometry.Domain().size());
  const double inverse=1./view.volume();
  const GasDuct duct{input.areas.empty()?nullptr:duct_faces.data(),view.spacing.x};
  const ax::GpuArray<double,3> areas{view.area(0),view.area(1),view.area(2)};
  const int fields=width;
  ax::ReduceOps<ax::ReduceOpMax,ax::ReduceOpSum> op;
  ax::ReduceData<int,ax::Long> result(op);
  using Flag=typename decltype(result)::Type;
  for(ax::MFIter m(level.state);m.isValid();++m) {
    const auto base=level.stage(0).const_array(m);
    const auto current=level.stage(s).const_array(m);
    const auto out=level.work[s%2].array(m);
    const auto bad=level.bad.array(m);
    const auto block=local(level,level.work[s%2],m,caloric);
    ax::GpuArray<Field<const double>,3> f;
    for(int d=0;d<3;++d) f[d]=level.flux[d].const_array(m);
    op.eval(m.validbox(),result,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Flag {
      const Cell i(x,y,z);
      const double inv=duct.area?1./duct.volume(x):inverse;
      for(int k=0;k<fields;++k) {
        double rate{};
        for(int d=0;d<3;++d) if((d==0?n.x:d==1?n.y:n.z)>1) {
          const auto e=Cell::TheDimensionVector(d);
          const double low=duct.area?duct.area[x]:areas[d];
          const double high=duct.area?duct.area[x+1]:low;
          rate+=inv*(low*f[d](i,k));
          rate-=inv*(high*f[d](i+e,k));
        }
        if(k==1 && duct.area) rate+=duct.load(x,block.q(i,0))/duct.volume(x);
        out(i,k)=clock.value(base(i,k),current(i,k),rate);
      }
      GasRecovery value{};
      if(block.recover(i,value)) return {0,0};
      const int failed=bad(i)?2:1;
      bad(i)=1;
      return {failed,1};
    });
  }
  const auto flags=result.value();
  control_bytes+=sizeof(int)+sizeof(ax::Long);
  run.step.failed_cells+=ax::get<1>(flags);
  blocked=ax::get<0>(flags)==2;
  return ax::get<0>(flags)==0;
}

void GasHierarchy::integrate(int lev,GasStage clock) {
  const auto& level=levels[lev];
  const auto& g=Geom(lev);
  const auto view=block_view(g.Domain(),g.Domain(),g);
  const bool masked=lev<finestLevel();
  if(!input.areas.empty()) {
    // Pressure is still the trace stage centre value prepared by faces().
    // Reduce only the accepted stage; the next faces() refreshes it.
    const GasDuct duct{duct_faces.data(),view.spacing.x};
    ax::ReduceOps<ax::ReduceOpSum> op;
    ax::ReduceData<double> data(op);
    using Result=typename decltype(data)::Type;
    for(ax::MFIter m(level.state);m.isValid();++m) {
      const auto q=level.primitive.const_array(m);
      op.eval(m.validbox(),data,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Result {
        return {duct.load(x,q(x,y,z,0))};
      });
    }
    run.step.wall_impulse_x+=clock.integral_s()*ax::get<0>(data.value());
    control_bytes+=sizeof(double);
  }
  for(int d=0;d<3;++d) {
    const int count=g.Domain().length(d);
    if(count==1 || g.isPeriodic(d)) continue;
    const auto& f=level.flux[d];
    for(int k=0;k<width;++k) {
      ax::ReduceOps<ax::ReduceOpSum> op;
      ax::ReduceData<double> data(op);
      using Result=typename decltype(data)::Type;
      for(ax::MFIter m(f);m.isValid();++m) {
        const auto a=f.const_array(m);
        const auto active=masked?leaf.const_array(m):Field<const int>{};
        for(int side=-1;side<=1;side+=2) {
          const int edge=side<0?0:count;
          auto b=m.validbox();
          if(edge<b.smallEnd(d) || edge>b.bigEnd(d)) continue;
          b.setSmall(d,edge);
          b.setBig(d,edge);
          const double area=input.areas.empty()?view.area(d):input.areas[edge];
          const double scale=-side*clock.integral_s()*area;
          op.eval(b,data,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Result {
            const Cell i(x,y,z);
            Cell j=i;
            if(side>0) --j[d];
            return {(masked && !active(j))?0.:scale*a(i,k)};
          });
        }
      }
      run.step.boundary_change[k]+=ax::get<0>(data.value());
      control_bytes+=sizeof(double);
    }
  }
}

std::vector<double> GasHierarchy::inventory(unsigned stage) {
  std::vector<double> sums(width);
  for(int l=0;l<=finestLevel();++l) {
    const auto& a=levels[l].stage(stage);
    const auto& g=Geom(l);
    const auto v=block_view(g.Domain(),g.Domain(),g).volume();
    const GasDuct duct{input.areas.empty()?nullptr:duct_faces.data(),g.CellSize(0)};
    const bool masked=l<finestLevel();
    for(int k=0;k<width;++k) {
      ax::ReduceOps<ax::ReduceOpSum> op;
      ax::ReduceData<double> data(op);
      using Result=typename decltype(data)::Type;
      for(ax::MFIter m(a);m.isValid();++m) {
        const auto u=a.const_array(m);
        const auto active=masked?leaf.const_array(m):Field<const int>{};
        op.eval(m.validbox(),data,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Result {
          const double volume=duct.area?duct.volume(x):v;
          return {(masked && !active(x,y,z))?0.:volume*u(x,y,z,k)};
        });
      }
      sums[k]+=ax::get<0>(data.value());
      control_bytes+=sizeof(double);
    }
  }
  return sums;
}

}  // namespace hundun::detail
