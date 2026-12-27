// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "discrete_flux_detail.hpp"
#include "discrete_trace_detail.hpp"

#include <algorithm>
#include <limits>

namespace hundun::detail {

void GasHierarchy::bind_device() {
  std::vector<GasCaloric::Polynomial> coefficients;
  caloric=GasCaloric::export_table(input.gas,coefficients);
  table.resize(coefficients.size());
  ax::Gpu::copy(ax::Gpu::hostToDevice,coefficients.begin(),coefficients.end(),table.begin());
  caloric.data=table.data();
  host_to_device+=table.size()*sizeof(GasCaloric::Polynomial);
}

namespace {
using Cell=ax::IntVect;
using Box=ax::Box;
template<class T> using Field=ax::Array4<T>;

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
  HUNDUN_POINT GasFace face(Cell i) const {
    const auto y=composition(i);
    return {state(i,0),q(i,0),q(i,1),{q(i,2),q(i,3),q(i,4)},state(i,4),
            q(i,5),q(i,6),{y.data,y.size}};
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
  ax::ReduceOps<ax::ReduceOpMax> op;
  ax::ReduceData<double> reduction(op);
  using Result=typename decltype(reduction)::Type;
  const double invalid=std::numeric_limits<double>::infinity();
  for(ax::MFIter m(a);m.isValid();++m) {
    const auto block=local(level,a,m,caloric);
    op.eval(m.validbox(),reduction,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Result {
      GasRecovery value{};
      if(!block.recover({x,y,z},value)) return {invalid};
      return {gas_rate(n,h,value.primitive.velocity,value.sound_speed)};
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

bool GasHierarchy::faces(int lev,unsigned s,bool replay,GasStage) {
  const double started=MPI_Wtime();
  auto& level=levels[lev];
  const auto& state=level.stage(s);
  const auto& g=Geom(lev);
  const auto wave=input.control.all_speed?GasWave::all_speed:GasWave::hllc;
  const auto limiter=input.control.limiter_length;
  prepare_faces(lev,s,halo);
  ax::ReduceOps<ax::ReduceOpMax,ax::ReduceOpSum> op;
  ax::ReduceData<int,ax::Long> result(op);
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
      op.eval(ax::surroundingNodes(m.validbox(),d),result,
        [=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Flag {
          const Cell i(x,y,z);
          if(!owned(i)) return {0,0};
          const bool marked=replay && (bad(i-e) || bad(i));
          if(block.q(i-e,5)<=0. || block.q(i,5)<=0.) return {1,0};
          const auto left=block.face(i-e),right=block.face(i);
          auto a=left,b=right;
          if(!marked) {
            if(block.q(i-e-e,5)<=0. || block.q(i+e,5)<=0.) return {1,0};
            const GasFace line[]{block.face(i-e-e),left,right,block.face(i+e)};
            const GasStencil stencil{{line,4},1,d,dx,nullptr,limiter};
            const auto l=point::trace(block.gas,stencil,true,block.buffer(i,0),a);
            const auto r=point::trace(block.gas,stencil,false,block.buffer(i,1),b);
            if(l==8 || r==8) {a=left;b=right;}
          }
          GasFlux f{};
          f.species=block.buffer(i,2);
          auto ok=point::flux(block.gas,marked?GasWave::hlle:wave,normal,a,b,f);
          const bool fallback=f.fallback!=GasFallback::none;
          if(!marked && fallback)
            ok=point::flux(block.gas,GasWave::hlle,normal,left,right,f);
          if(!ok) return {1,0};
          out(i,0)=f.mass;
          out(i,1)=f.momentum.x;
          out(i,2)=f.momentum.y;
          out(i,3)=f.momentum.z;
          out(i,4)=f.energy;
          for(std::size_t k=0;k<f.species.size;++k) out(i,5+int(k))=f.species.data[k];
          return {0,ax::Long(marked || fallback)};
        });
    }
  }
  const auto flags=result.value();
  control_bytes+=sizeof(int)+sizeof(ax::Long);
  if(ax::get<0>(flags)) return false;
  run.step.downgraded_faces+=ax::get<1>(flags);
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
      for(int k=0;k<fields;++k) {
        double rate{};
        for(int d=0;d<3;++d) if((d==0?n.x:d==1?n.y:n.z)>1) {
          const auto e=Cell::TheDimensionVector(d);
          rate+=inverse*(areas[d]*f[d](i,k));
          rate-=inverse*(areas[d]*f[d](i+e,k));
        }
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

void GasHierarchy::integrate(int,GasStage) {
  // Only periodic directions are admitted by this device path. Their
  // shared faces are internal to the global inventory.
}

std::vector<double> GasHierarchy::inventory(unsigned stage) {
  std::vector<double> sums(width);
  for(int l=0;l<=finestLevel();++l) {
    const auto& a=levels[l].stage(stage);
    const auto& g=Geom(l);
    const auto v=block_view(g.Domain(),g.Domain(),g).volume();
    const bool masked=l<finestLevel();
    for(int k=0;k<width;++k) {
      ax::ReduceOps<ax::ReduceOpSum> op;
      ax::ReduceData<double> data(op);
      using Result=typename decltype(data)::Type;
      for(ax::MFIter m(a);m.isValid();++m) {
        const auto u=a.const_array(m);
        const auto active=masked?leaf.const_array(m):Field<const int>{};
        op.eval(m.validbox(),data,[=] AMREX_GPU_DEVICE (int x,int y,int z) noexcept -> Result {
          return {(masked && !active(x,y,z))?0.:v*u(x,y,z,k)};
        });
      }
      sums[k]+=ax::get<0>(data.value());
      control_bytes+=sizeof(double);
    }
  }
  return sums;
}

}  // namespace hundun::detail
