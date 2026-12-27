// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)
#include "app_step_detail.hpp"
#include "device_group_detail.hpp"
#include "device_setup_detail.hpp"

#include <algorithm>
#include <vector>

namespace hundun::detail::device {
namespace {

bool transport_layout(const CoastBlock& a,const CaseConfig& c,const ReactingModel& model) {
  if(a.rank<0 || a.blocks_x<1 || a.rank/a.blocks_x>=a.blocks_z || a.routes ||
     !a.acoustic || !a.mean_outlet || a.radiation_outlet ||
     !model.acoustic || a.scheme_d!=model.scheme_d || a.archive_absolute!=model.compressible ||
     a.scheme_d==a.archive_absolute || model.gas ||
     a.variable_gas || a.shared || c.spray || a.liquid || a.has("spray_schmidt") ||
     a.has("inlet_blend") || (a.scheme_d && !a.has("pdf_mix_model")))return false;
  const auto& plan=a.pdf;
  if(plan.fields!=JlSpecies::fields || plan.species!=JlSpecies::count ||
     plan.components!=width || plan.groups!=JlSpecies::groups ||
     plan.scalars!=JlSpecies::slots || plan.reordered || plan.order.size()!=width ||
     plan.names.size()!=JlSpecies::names.size() ||
     !std::equal(plan.names.begin(),plan.names.end(),JlSpecies::names.begin()))return false;
  for(int j=0;j<width;++j)if(plan.order[j]!=j)return false;
  return a.nx>=2 && a.ny>=2 && a.nz>=2 && a.sy==a.nx+4 &&
         a.sz==a.sy*(a.ny+4) && a.n==a.sz*(a.nz+4) && a.dt>0.f &&
         a.small>0.f && model.epsilon>0.f;
}

// Native face planes include edge slots and use cyclic transverse axes.
// Compact each in (side, v, u) order without changing the phase slots.
bool bind_faces(Arena& arena,CoastBlock& a,GasStep& step) {
  const auto bc=predictor_boundary(a);
  if(bc.fields!=JlSpecies::patch)return false;
  const int size[]={a.nx,a.ny,a.nz};
  const int faces=2*(a.ny*a.nz+a.nz*a.nx+a.nx*a.ny);
  std::vector<int> marker(faces);
  std::vector<float> velocity(3*faces),prescribed(JlSpecies::slots*faces);
  int at=0;
  for(int f=0;f<6;++f) {
    const bool internal=peer_rank(a.rank,a.blocks_x,a.blocks_z,f)>=0;
    const int extent_u=size[(f/2+1)%3],extent_v=size[(f/2+2)%3];
    for(int v=0;v<extent_v;++v)for(int u=0;u<extent_u;++u,++at) {
      const int i=u+1+(v+1)*(extent_u+4);
      const int mark=bc.marker[f][i];
      if(internal ? mark!=-100 : mark!=-1 && mark!=-2 && mark!=-5)return false;
      marker[at]=mark;
      const float* values=bc.data[f]+bc.fields*i;
      if(!internal)std::copy_n(values,3,velocity.data()+3*at);
      if(mark==-1)std::copy_n(values+PdfPlan::flow,JlSpecies::slots,
                              prescribed.data()+JlSpecies::slots*at);
    }
  }
  step.input.marker=arena.init(marker);
  step.input.prescribed=arena.init(prescribed);
  step.options.wall_velocity=arena.init(velocity);
  return true;
}

}  // namespace

bool bind_transport(Arena& arena,CoastBlock& a,const CaseConfig& c,
                    const ReactingModel& model,GasStep& step) {
  if(!transport_layout(a,c,model))return false;
  auto& input=step.input;
  auto& options=step.options;
  auto& start=step.start;
  const int n=a.n;
  input.dt=a.dt;
  input.small=a.small;
  input.epsilon=model.epsilon;
  if(a.scheme_d && *a.i("pdf_mix_model")!=1)return false;
  input.cd=a.scheme_d ? 0.f : model.mixing.cd;
  step.baseline=!a.scheme_d;  // IEM uses Sc_t = 0.5 for the stochastic increments.
  step.resolution=0.f;  // Linked JL4 uses one stochastic limiter per field.
  const auto* tolerance=a.f("tol");
  const auto* limit=a.i("icycl");
  const auto* scheme=a.i("tvd");
  for(int j=0;j<JlSpecies::slots;++j) {
    const int slot=PdfPlan::flow+j;
    if(!kTvd.selected(scheme[slot]) || limit[slot]<=0 || !(tolerance[slot]>0.f))return false;
    // The predictor supplies the current residual scale before each solve.
    step.lanes[j]={0.f,tolerance[slot],unsigned(limit[slot])};
  }
  options.rate=*a.f("inlet_rate");
  options.temperature=*a.f("inlet_temp");
  options.pressure=*a.f("inlet_pressure");
  options.reference_time=*a.f("rtime");
  options.cfl_min=*a.f("cflmin");
  options.cfl_max=*a.f("cflmax");
  options.cfl_target=*a.f("cfl_ok");
  options.cap=c.cap;
  options.growth=c.growth;
  options.istep=*a.i("istep");
  options.smagorinsky=a.smagorinsky;
  options.compressible=a.compress_row();
  options.blend=false;  // The linked inlet supplies pure methane.
  const auto& fuel=model.thermal.table[JlSpecies::ch4];
  const auto& coeff=options.temperature>fuel.split ? fuel.high : fuel.low;
  if(!setup_flow(options,a.d("wm"),model.thermal.gas_constant,coeff.data()) ||
     !bind_faces(arena,a,step))return false;

  const char* coord[]={"x","y","z"};
  const char* weight[]={"w1","w2","w3"};
  const char* metric[][3]={{"b11","b12","b13"},{"b21","b22","b23"},{"b31","b32","b33"}};
  for(int d=0;d<3;++d) {
    auto& axis=input.axis[d];
    axis.weight=arena.init(a.f(weight[d]),n);
    axis.coordinate=arena.init(a.f(coord[d]),n);
    for(int t=0;t<3;++t)axis.metric[t]=arena.init(a.f(metric[d][t]),n);
  }
  input.fluid=arena.init(a.f("imbflag_real"),n);
  const auto* owners=a.i("inlet");
  input.inlet=arena.init(std::vector<unsigned char>(owners,owners+n));
  options.cs=arena.init(a.f("cs"),n);

  // Preserve the initialized ghost values. History and the incoming pressure
  // are populated by the predictor and the PDF seed on each trial.
  const int slots=PdfPlan::flow+JlSpecies::slots;
  start.past=arena.make<float>(slots*n);
  start.midpoint=arena.init(a.f("fbar"),slots*n);
  start.old_density=arena.make<float>(n);
  start.mid_density=arena.init(a.f("rhobar"),n);
  start.old_pressure=arena.make<float>(n);
  start.supply=arena.make<float>(n);
  start.molecular=arena.init(a.f("visc"),n);
  start.turbulent=arena.init(a.f("gam_sgs"),n);
  start.gamma=arena.make<float>(n);
  step.control=arena.make<FlowControl>(1);
  input.history=start.past+PdfPlan::flow*n;
  input.molecular=start.molecular;
  input.turbulent=start.turbulent;
  input.source=arena.make<float>(JlSpecies::slots*n);
  if(!a.scheme_d)step.scratch.beta=arena.make<float>(n);
  step.scratch.gamma=arena.make<float>(n);
  step.scratch.face=arena.make<float>(3*n);
  return true;
}

}  // namespace hundun::detail::device
#endif
