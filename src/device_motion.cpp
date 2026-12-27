// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)

#include "app_step_detail.hpp"
#include "device_group_detail.hpp"
#include "device_setup_detail.hpp"
#include "flow_impedance_detail.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace hundun::detail::device {
namespace {

// Boundary tables use padded, cyclic transverse coordinates. The projection
// uses six consecutive faces per unpadded interior cell, including solids.
bool bind_faces(Arena& arena,CoastBlock& a,Motion& flow) {
  const auto bc=predictor_boundary(a);
  if(bc.fields!=a.pdf.patch_width() || a.low("fsth")!=1 || bc.box.cells()!=a.n)return false;
  std::vector<FlowPatch> faces(6*a.nx*a.ny*a.nz);
  for(auto& face:faces)face.mark=-100;
  std::vector<int> index(a.radiation_outlet?a.n:0,-1);
  std::vector<ExitFace> active;
  CorrectionGrid grid{};
  grid.stride={1,a.sy,a.sz};
  const CorrectionGrid::Views vertex{a.f("xv"),a.f("yv"),a.f("zv")};
  bool valid=true,has_outlet=false;
  bc.faces([&](int side,int slot,int p,int q,int mark) {
    if(peer_rank(a.rank,a.blocks_x,a.blocks_z,side)>=0) {
      if(mark!=-100)valid=false;
      return;
    }
    if(mark!=-1 && mark!=-2 && mark!=-5) {
      valid=false;
      return;
    }
    const int i=p%a.sy-2,j=p%a.sz/a.sy-2,k=p/a.sz-2;
    auto& face=faces[6*(i+a.nx*(j+a.ny*k))+side];
    const auto* data=bc.data[side]+slot*bc.fields;
    face.mark=mark;
    face.density=data[bc.fields-1];
    std::copy_n(data,5,face.value);
    if(mark==-2 && bc.fluid[p]==1) {
      has_outlet=true;
      if(a.radiation_outlet) {
        const auto patch=impedance_face(grid,vertex,side,p,q);
        if(index[q]!=-1 || !(patch.size>0. && std::isfinite(patch.size)))valid=false;
        index[q]=int(active.size());
        ExitFace port{};
        port.owner=p;
        port.side=side;
        port.area=patch.size;
        std::copy_n(patch.area.begin(),3,port.normal);
        active.push_back(port);
      }
    }
  });
  if(!valid || (!has_outlet && a.blocks_x==1 && a.blocks_z==1))return false;
  flow.geo.patch=arena.init(faces);
  flow.geo.signed_exit=a.radiation_outlet;
  if(a.radiation_outlet) {
    auto& outlet=flow.projection.exit;
    outlet.feed=a.feed_rate;
    outlet.count=int(active.size());
    outlet.report=arena.zero<ExitReport>(1);
    if(has_outlet) {
      outlet.index=arena.init(index);
      outlet.faces=arena.init(active);
    }
  }
  return true;
}

bool bind_controls(CoastBlock& a,const CaseConfig& c,Motion& flow) {
  const auto* cap=a.i("icycl");
  const auto* tol=a.f("tol");
  const auto* tvd=a.i("tvd");
  if(c.sweeps<=0 || cap[5]!=0 || !kTvd.supports(tvd[3]) || !kTvd.supports(tvd[4]))return false;
  flow.sweeps=c.sweeps;
  for(int t=0;t<5;++t) {
    if(cap[t]<=0 || !(tol[t]>0.f) || !std::isfinite(tol[t]))return false;
    // advance_flow forces the velocity limiter for acoustic gas on every
    // sweep. The input array still holds its pre-predictor switches here.
    flow.limited[t]=t<3 ? a.force_tvd() : kTvd.selected(tvd[t]);
    flow.equation[t]={0.f,tol[t],unsigned(cap[t])};
  }
  return true;
}

}  // namespace

bool bind_motion(Arena& arena,CoastBlock& a,const CaseConfig& c,const ReactingModel& model,
                 GasStep& step) {
  if(a.blocks_x<1 || a.blocks_z<1 || a.rank<0 || a.rank/a.blocks_x>=a.blocks_z ||
     a.routes || a.liquid || a.shared || c.spray ||
     !a.acoustic || a.mean_outlet==a.radiation_outlet ||
     (a.radiation_outlet && (!(a.feed_rate>0.) || !std::isfinite(a.feed_rate) || a.vapor_rate!=0.)) ||
     !model.acoustic || a.scheme_d!=model.scheme_d || a.archive_absolute!=model.compressible ||
     a.scheme_d==a.archive_absolute || a.pdf.species!=JlSpecies::count ||
     a.pdf.fields!=JlSpecies::fields || a.pdf.patch_width()!=JlSpecies::patch || step.options.compressible ||
     *a.i("ibm_sharp_wall_gc2") || *a.i("ibm_sharp_wall_g1"))return false;
  const auto& pdf=step.input;
  const auto& start=step.start;
  if(!pdf.fluid || !start.past || !start.supply || !start.midpoint || !start.mid_density ||
     !start.old_pressure || !start.molecular || !start.turbulent || !step.absolute)return false;
  Motion& flow=step.flow;
  auto& geo=flow.geo;
  if(!bind_controls(a,c,flow) || !bind_faces(arena,a,flow))return false;

  const int full=a.n,cells=a.nx*a.ny*a.nz;
  auto& fluid=flow.fluid;
  auto& projection=flow.projection;
  const char* vertex[]={"xv","yv","zv"};
  const char* normal[]={"imbnormx","imbnormy","imbnormz"};
  for(int d=0;d<3;++d) {
    const auto& axis=pdf.axis[d];
    geo.weight[d]=axis.weight;
    geo.metric[d]=axis.metric[d];
    geo.cell[d]=axis.coordinate;
    geo.vertex[d]=arena.init(a.f(vertex[d]),full);
    fluid.normal[d]=arena.init(a.f(normal[d]),full);
    for(int t=0;t<3;++t)fluid.metric[d][t]=axis.metric[t];
    projection.gradient[d]=flow.grad[d]=arena.make<float>(full);
  }
  geo.inlet=arena.init(a.i("inlet"),full);
  geo.supply=start.supply;
  geo.prescribe_air=a.prescribe_air();
  geo.history=start.past;

  fluid.molecular=start.molecular;
  fluid.turbulent=start.turbulent;
  fluid.fluid=pdf.fluid;
  // The wall law samples three full velocity planes, distinct from the
  // prescribed face velocities used to build the predictor gradients.
  fluid.wall_velocity=arena.init(a.f("fstat"),3*full);
  fluid.distance=arena.init(a.f("imb_wall_dist"),full);
  fluid.midpoint=start.midpoint;
  fluid.mid=start.mid_density;
  fluid.small=a.small;
  fluid.epsilon=*a.f("uround");
  fluid.target_cfl=*a.i("ibm_wall_damping_enabled") ? *a.f("ibm_wall_damping_target_cfl") : 0.f;
  fluid.max_multiplier=*a.f("ibm_wall_damping_max_multiplier");
  fluid.logarithmic=*a.i("ibm_wall_function_enabled")!=0;

  auto& storage=flow.storage;
  storage.back_pressure=a.back_pressure;
  storage.absolute=step.absolute;
  storage.old=start.old_pressure;
  storage.adv_pressure=arena.make<double>(full);
  projection.pressure=storage.pressure=arena.make<double>(full);
  projection.sound=storage.sound=arena.make<float>(full);
  projection.mid=start.mid_density;
  if(a.radiation_outlet)projection.exit.old=start.old_pressure;
  projection.remainder=arena.make<float>(full);
  projection.rows=arena.make<PressureRow>(cells);
  projection.fault=arena.zero<int>(1);
  flow.solution=arena.make<double>(cells);
  if(a.blocks_x>1 || a.blocks_z>1)return true;  // One Krylov workspace per domain.
  flow.totals=arena.make<PressureTotals>(pressure_blocks(cells));
  flow.work.size=pressure_workspace(cells);
  flow.work.vectors=arena.make<double>(flow.work.size);
  flow.work.result=arena.make<PressureResult>(1);
  return true;
}

}  // namespace hundun::detail::device

#endif
