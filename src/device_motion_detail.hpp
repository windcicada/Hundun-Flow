// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_chem_detail.hpp"
#include "device_flow_detail.hpp"
#include "device_gmres_detail.hpp"
#include "device_predict_detail.hpp"

#include <cmath>
#include <vector>

namespace hundun::detail::device {

// Optional scalar records. No host field, row or solution is used by motion.
struct MotionSweep {
  Answer transport[5]{};
  float recomputed[5]{};
  PressureResult solve[6]{};
  PressureTotals balance[7]{};
  int solves{},checks{};
};
struct MotionLog {
  std::vector<MotionSweep> sweep;
  unsigned momentum{},pressure{},checks{};
  int fault{},thermal{};
  unsigned turbulence{};
};

// Single-block gas with an acoustic mean outlet. The owner binds all
// device pointers before starting a step. The explicit small-block
// pressure solver is independent of the external IJ / AMG backend.
struct Motion {
  FlowGeometry geo{};
  FlowMaterial fluid{};
  Projection projection{};
  material::Storage storage{};
  float* grad[3]{};
  PressureWork work{};
  PressureTotals* totals{};
  double* solution{};
  int sweeps{};
  Control equation[5]{}; // scale comes from this step, not from setup
  bool limited[5]{};

  // Call before inlet updates at step entry, then again between sweeps.
  bool gradient(Resident& run) const {
    return pressure_gradient(run,geo,grad,projection.fault);
  }

  bool advance(Resident& run,const PdfTransport& pdf,const FlowSetup& setup,FlowStart start,
               FlowControl* status,const FlowControl& control,material::Input gas,
               material::Scratch scratch,material::Patch patch,float* absolute,
               bool (*stop)()=nullptr,MotionLog* log=nullptr) {
    if(sweeps<1 || !status || control.fault || !(control.dt>0.f) || !absolute ||
       !scratch.report || !projection.fault || !totals || !work.result || !solution ||
       !start.past || start.past!=geo.history || start.midpoint!=fluid.midpoint ||
       start.mid_density!=fluid.mid || setup.compressible)return false;
    if(log) {
      log->sweep.assign(sweeps,MotionSweep{});
      log->momentum=log->pressure=log->checks=0;
      log->fault=log->thermal=0;
      log->turbulence=0;
    }
    const float dt=control.dt;
    gas.dt=dt;
    storage.absolute=absolute;
    auto valid=[&]() {
      int fault{},thermal{};
      unsigned turbulence{};
      if(!read_scalars(run,&fault,projection.fault,sizeof(fault)) ||
         !read_scalars(run,&thermal,&scratch.report->error,sizeof(thermal)) ||
         !read_scalars(run,&turbulence,&status->fault,sizeof(turbulence)))return false;
      if(log) {
        log->fault=fault;
        log->thermal=thermal;
        log->turbulence=turbulence;
      }
      return fault==0 && thermal==0 && turbulence==0;
    };
    auto rule=[&](int t) {
      Control c=equation[t];
      c.scale=control.scale[t];
      return c;
    };
    if(!material::prepare_storage(run,gas,scratch,patch,storage,start.past,
                                  grad[0],grad[1],grad[2]))return false;
    for(int sweep=0;sweep<sweeps;++sweep) {
      MotionSweep* rec=log?&log->sweep[sweep]:nullptr;
      if(!prepare_flow(run,geo,fluid))return false;
      if(sweep && (!gradient(run) || !refresh_vreman(run,pdf,setup,start,status)))return false;
      for(int t=0;t<5;++t) {
        if(t==3 || (t==4 && !equation[t].limit))continue;
        if(stop && stop())return false;
        Batch batch{};
        batch.small=fluid.small;
        batch.count=1;
        batch.control[0]=rule(t);
        Result result{};
        if(!assemble_flow(run,geo,fluid,projection,dt,t,limited[t]) ||
           !transport(run,batch,t) || !collect(run,result))return false;
        if(rec) {
          ++log->momentum;
          rec->transport[t]=result.lane[0];
          rec->recomputed[t]=result.residual[0];
        }
        if(!result.lane[0].valid || !finish_flow_slot(run,geo,t))return false;
      }
      if(!mark(run,Stage::momentum) || !predict_flux(run,geo,projection,dt))return false;
      for(int it=0;;++it) {
        if(stop && stop())return false;
        PressureTotals sum{};
        if(!assemble_pressure(run,geo,projection,dt) ||
           !pressure_totals(run,geo,projection,totals) ||
           !read_scalars(run,&sum,totals,sizeof(sum)))return false;
        if(rec) {
          ++log->checks;
          rec->balance[rec->checks++]=sum;
        }
        if(!valid())return false;
        if(it && std::abs(sum.residual)<1.e-8 && sum.absolute<2.e-5)break;
        if(it==6)return false;
        PressureResult result{};
        if(!mark(run,Stage::pressure) ||
           !solve_pressure(run,projection.rows,rule(3),fluid.small,work,solution) ||
           !read_scalars(run,&result,work.result,sizeof(result)) ||
           !mark(run,Stage::linear))return false;
        if(rec) {
          ++log->pressure;
          rec->solve[rec->solves++]=result;
        }
        if(!result.valid || !correct_pressure(run,geo,projection,dt,solution) ||
           !material::refresh_storage(run,gas,scratch,patch,storage,false))return false;
      }
      if(!finish_velocity(run,geo,projection) || !mark(run,Stage::pressure))return false;
    }
    // Material work and outlet history enter the trial only once. The
    // time-step driver still owns the final collective commit or discard.
    return material::refresh_storage(run,gas,scratch,patch,storage,true) &&
           finish_pressure(run,totals,dt,projection.fault) && valid() && mark(run,Stage::pressure);
  }
};
}  // namespace hundun::detail::device
