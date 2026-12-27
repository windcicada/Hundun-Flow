// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_domain.cuh"
#include "device_pressure_blocks.cuh"
#include "device_setup_detail.hpp"

#include <climits>

namespace hundun::detail::device {

// The owner of these pointers is the root resident. The trial descriptors
// are rebound at the start of each attempted step, after begin_step().
struct PressureGroup {
  struct Sources {
    const material::Report* chemistry;
    const FlowControl* predictor;
  };
  struct Report {
    PressureTotals balance;
    int fault,thermal;
    unsigned turbulence;
  };
  PressureGrid grid{};
  PressureWork work{};
  double* solution{};
  Sources* sources{};
  Report* report{};
  std::vector<PressureTile> host;
};

namespace {
// Bundle the existing three health checks and all rank-local failures
// with the global projection decision. No field values leave the device.
__global__ void check_state(PressureGrid g,const PressureGroup::Sources* sources,
                            PressureGroup::Report* out,bool balance) {
  PressureGroup::Report r{};
  if(balance)r.balance=*g.totals;
  r.fault=*g.fault;
  const double speed=*g.tiles[0].step.accepted.outlet;
  for(int i=0;i<g.count;++i) {
    const auto& tile=g.tiles[i];
    r.fault|=*tile.projection.fault;
    if(*tile.step.accepted.outlet!=speed)r.fault|=4096;
    if(!r.thermal)r.thermal=sources[i].chemistry->error;
    r.turbulence|=sources[i].predictor->fault;
  }
  *out=r;
}

// Only the enthalpy moments change at the final pressure-work update.
// Do not transfer the other seven scalars or overwrite their ghost history.
__global__ void moments(int count,int left,int right,bool positive,
                        const float* mean,const float* var,float* dst,float* dstvar) {
  const int i=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(i>=count)return;
  const int row=i/2,k=i%2;
  const int p=row*(left+4)+(positive?left:2)+k;
  const int q=row*(right+4)+(positive?0:right+2)+k;
  dst[8*q+7]=mean[8*p+7];
  if(var)dstvar[8*q+7]=var[8*p+7];
}

bool exchange_energy(const Domain& d) {
  if(!halo(d,[](const Tile&,Step s){return s.trial.temp;},1,2,true))return false;
  for(int f=0;f<5;++f) {
    if(!halo(d,[f](const Tile& t,Step s) {
      return s.trial.f+(s.layout.flow+8*f+7)*t.grid.full;
    },1,2,true))return false;
  }
  const int count=2*(d.extent.y+4)*(d.extent.z+4);
  for(const auto& a:d.tiles)for(const auto& b:d.tiles) {
    const bool positive=a.origin[0]+a.grid.nx==b.origin[0];
    if(!positive && b.origin[0]+b.grid.nx!=a.origin[0])continue;
    const auto src=view(*a.run).trial,dst=view(*b.run).trial;
    auto* var=a.gas->reactors.variance;
    auto* dstvar=b.gas->reactors.variance;
    if(bool(var)!=bool(dstvar))return false;
    moments<<<(count+127)/128,128,0,d.stream>>>(count,a.grid.nx,b.grid.nx,positive,
                                                src.mean,var,dst.mean,dstvar);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return true;
}

struct Slabs {
  Domain& d;
  PressureGroup& p;
  const float dt;
  PressureGroup::Report state{};

  bool report(bool balance) {
    check_state<<<1,1,0,d.stream>>>(p.grid,p.sources,p.report,balance);
    return cudaGetLastError()==cudaSuccess &&
           read_scalars(d.root(),&state,p.report,sizeof(state));
  }
  bool valid(MotionLog* log) const {
    if(log) {
      log->fault=state.fault;
      log->thermal=state.thermal;
      log->turbulence=state.turbulence;
    }
    return !state.fault && !state.thermal && !state.turbulence;
  }
  bool density() {
    return halo(d,[](const Tile&,Step s){return s.trial.rho;},1,2,true);
  }
  bool refresh(bool commit) {
    for(const auto& tile:d.tiles) {
      auto& gas=*tile.gas;
      if(!material::refresh_storage(*tile.run,gas.gas,gas.reactors,gas.patch,
                                    gas.flow.storage,commit))return false;
    }
    return density() && (!commit || exchange_energy(d));
  }
  bool begin() {
    p.host.clear();
    for(const auto& tile:d.tiles) {
      auto& gas=*tile.gas;
      auto& f=gas.flow;
      const auto s=view(*tile.run);
      if(!s.trial.f || !s.trial.outlet || !s.accepted.outlet || !gas.absolute ||
         gas.gas.dt!=dt || gas.input.dt!=dt || gas.options.compressible)return false;
      f.storage.absolute=gas.absolute;
      p.host.push_back({s,f.geo,f.projection,f.solution,
                        {tile.origin[0],tile.origin[1],tile.origin[2]}});
    }
    if(!connect_pressure(p.grid,p.host.data()) || !report(false) || !valid(nullptr))return false;
    for(const auto& tile:d.tiles) {
      auto& gas=*tile.gas;
      const auto& f=gas.flow;
      if(!material::prepare_storage(*tile.run,gas.gas,gas.reactors,gas.patch,
                                    f.storage,gas.start.past,f.grad[0],f.grad[1],f.grad[2]))
        return false;
    }
    return density();
  }
  bool prepare(int sweep) {
    for(const auto& tile:d.tiles) {
      const auto& f=tile.gas->flow;
      if(!prepare_flow(*tile.run,f.geo,f.fluid))return false;
      if(sweep && !f.gradient(*tile.run))return false;
    }
    if(!sweep)return true;
    for(int j=0;j<3;++j)
      if(!halo(d,[j](const Tile& t,Step){return t.gas->flow.grad[j];}))return false;
    for(const auto& tile:d.tiles) {
      auto& gas=*tile.gas;
      if(!refresh_vreman(*tile.run,gas.input,gas.options,gas.start,gas.control))return false;
    }
    return halo(d,[](const Tile& t,Step){return t.gas->start.turbulent;}) &&
           halo(d,[](const Tile&,Step s){return s.trial.q;}) &&
           halo(d,[](const Tile&,Step s){return s.trial.eps;});
  }
  bool solve(int slot,const Batch& batch,Result& result) {
    return assemble_flow(d,p.grid,dt,slot) && solve_fields(d,batch,slot,result);
  }
  bool boundary(int slot) {return finish_flow_slot(d,slot);}
  bool predict() {return predict_flux(d,p.grid,dt);}
  bool balance(PressureTotals& sum) {
    for(const auto& tile:d.tiles) {
      const auto& f=tile.gas->flow;
      if(!assemble_pressure(*tile.run,f.geo,f.projection,dt))return false;
    }
    if(!collect_pressure(p.grid) || !report(true))return false;
    sum=state.balance;
    return true;
  }
  bool pressure(Control c,PressureResult& result) {
    const float small=d.tiles.front().gas->flow.fluid.small;
    return solve_pressure(p.grid,c,small,p.work,p.solution) &&
           read_scalars(d.root(),&result,p.work.result,sizeof(result));
  }
  bool correct() {
    return correct_pressure(p.grid,p.host.data(),dt,p.solution) && refresh(false);
  }
  bool velocity() {return finish_velocity(d);}
  bool finish() {
    return refresh(true) && finish_pressure(d,p.grid,dt) && report(false);
  }
};
}  // namespace

bool bind_projection(Domain& d) try {
  const auto n=d.extent;
  if(!d.stream || d.tiles.size()<2 || !d.links || d.directed<2 ||
     n.x<=0 || n.y<=0 || n.z<=0 || (n.x+4LL)>INT_MAX/(n.y+4LL)/(n.z+4LL) ||
     !d.tiles.front().gas)return false;
  auto setup=std::make_shared<PressureGroup>();
  auto& p=*setup;
  p.host.reserve(d.tiles.size());
  const auto& root=d.tiles.front().gas->flow;
  if(root.sweeps<=0)return false;
  std::vector<PressureGroup::Sources> sources;
  for(const auto& tile:d.tiles) {
    if(!tile.run || !tile.gas || tile.origin[1] || tile.origin[2] || tile.grid.nx<2 ||
       tile.grid.ny!=n.y || tile.grid.nz!=n.z || storage(*tile.run).stream!=d.stream)return false;
    const auto& gas=*tile.gas;
    const auto& f=gas.flow;
    if(!gas.reactors.report || !gas.control || !f.projection.fault || !f.solution ||
       !gas.start.past || gas.start.past!=f.geo.history || gas.start.midpoint!=f.fluid.midpoint ||
       gas.start.mid_density!=f.fluid.mid || f.sweeps!=root.sweeps ||
       f.fluid.small!=root.fluid.small || f.storage.back_pressure!=root.storage.back_pressure)
      return false;
    for(int j=0;j<5;++j)
      if(f.equation[j].tolerance!=root.equation[j].tolerance ||
         f.equation[j].limit!=root.equation[j].limit || f.limited[j]!=root.limited[j])return false;
    sources.push_back({gas.reactors.report,gas.control});
  }
  Arena mem{d.root()};
  auto& a=p.grid;
  a.stream=d.stream;
  a.extent=n;
  a.count=int(d.tiles.size());
  a.tiles=mem.make<PressureTile>(a.count);
  a.links=d.links;
  a.directed=d.directed;
  a.cell=mem.make<PressureCell>(n.inside());
  a.flag=mem.make<int>(n.full());
  a.volume=mem.make<float>(n.full());
  a.rows=mem.make<PressureRow>(n.inside());
  a.totals=mem.make<PressureTotals>(pressure_blocks(n.inside()));
  a.active=mem.make<int>(1);
  a.fault=mem.make<int>(1);
  p.work.size=pressure_workspace(n.inside());
  p.work.vectors=mem.make<double>(p.work.size);
  p.work.result=mem.make<PressureResult>(1);
  p.solution=mem.make<double>(n.inside());
  p.sources=mem.init(sources);
  p.report=mem.make<PressureGroup::Report>(1);
  d.pressure=std::move(setup);
  return true;
} catch(const std::bad_alloc&) {
  return false;
}

bool advance_motion(Domain& d,StepLog& log,bool (*stop)()) {
  log.phase=Phase::motion;
  if(!d.pressure || log.control.fault || !(log.control.dt>0.f) ||
     d.tiles.size()!=std::size_t(d.pressure->grid.count))return false;
  Slabs op{d,*d.pressure,log.control.dt};
  const auto& f=d.tiles.front().gas->flow;
  const bool ok=f.schedule(d.root(),log.control,op,stop,&log.motion);
  d.pressure->host.clear();
  return ok;
}
}  // namespace hundun::detail::device
