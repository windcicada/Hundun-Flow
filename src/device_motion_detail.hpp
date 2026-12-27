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
  ExitReport outlet{};
  int solves{},checks{};
};
struct MotionLog {
  std::vector<MotionSweep> sweep;
  unsigned momentum{},pressure{},checks{};
  int fault{},thermal{};
  unsigned turbulence{};
};

// Gas with a mean-pressure or radiation outlet. The owner binds all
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

  // Both backends enter the same sequence. Operations sharing a card
  // must finish for every tile before the next equation or correction.
  template<class Operations>
  bool schedule(Resident& run,const FlowControl& control,Operations& op,
                bool (*stop)(),MotionLog* log) const {
    if(log) {
      log->sweep.assign(sweeps,MotionSweep{});
      log->momentum=log->pressure=log->checks=0;
      log->fault=log->thermal=0;
      log->turbulence=0;
    }
    auto rule=[&](int t) {
      Control c=equation[t];
      c.scale=control.scale[t];
      return c;
    };
    if(!op.begin())return false;
    for(int sweep=0;sweep<sweeps;++sweep) {
      MotionSweep* rec=log?&log->sweep[sweep]:nullptr;
      if(!op.prepare(sweep))return false;
      for(int t=0;t<5;++t) {
        if(t==3 || (t==4 && !equation[t].limit))continue;
        if(stop && stop())return false;
        Batch batch{};
        batch.small=fluid.small;
        batch.count=1;
        batch.control[0]=rule(t);
        Result result{};
        if(!op.solve(t,batch,result))return false;
        if(rec) {
          ++log->momentum;
          rec->transport[t]=result.lane[0];
          rec->recomputed[t]=result.residual[0];
        }
        if(result.lane[0].valid!=1 || !op.boundary(t))return false;
      }
      if(!mark(run,Stage::momentum) || !op.predict())return false;
      ExitReport scratch{};
      auto& outlet=rec?rec->outlet:scratch;
      // Freeze the outgoing wave only after material preparation. In
      // particular the sound speed is neither an archive nor a final value.
      if(geo.signed_exit && !sweep &&
         !prepare_exit(run,geo,projection,op.grid(),outlet))return false;
      for(int it=0;;++it) {
        if(stop && stop())return false;
        PressureTotals sum{};
        if(!op.balance(sum))return false;
        if(rec) {
          ++log->checks;
          rec->balance[rec->checks++]=sum;
        }
        if(!op.valid(log))return false;
        if(it && std::abs(sum.residual)<1.e-8 && sum.absolute<2.e-5)break;
        if(it==6)return false;
        PressureResult result{};
        if(!mark(run,Stage::pressure) || !op.pressure(rule(3),result) ||
           !mark(run,Stage::linear))return false;
        if(rec) {
          ++log->pressure;
          rec->solve[rec->solves++]=result;
        }
        if(!result.valid || !op.correct())return false;
      }
      if(!op.velocity() ||
         (geo.signed_exit && !measure_exit(run,geo,projection,op.grid(),outlet)) ||
         !mark(run,Stage::pressure))return false;
    }
    // Material work and outlet history enter the trial only once. The
    // time-step driver still owns the final collective commit or discard.
    return op.finish() && op.valid(log) && mark(run,Stage::pressure);
  }

  bool advance(Resident& run,const PdfTransport& pdf,const FlowSetup& setup,FlowStart start,
               FlowControl* status,const FlowControl& control,material::Input gas,
               material::Scratch scratch,material::Patch patch,float* absolute,
               bool (*stop)()=nullptr,MotionLog* log=nullptr) {
    if(sweeps<1 || !status || control.fault || !(control.dt>0.f) || !absolute ||
       !scratch.report || !projection.fault || !totals || !work.result || !solution ||
       !start.past || start.past!=geo.history || start.midpoint!=fluid.midpoint ||
       start.mid_density!=fluid.mid || setup.compressible)return false;
    gas.dt=control.dt;
    storage.absolute=absolute;
    struct Local {
      Motion& f;
      Resident& r;
      const PdfTransport& pdf;
      const FlowSetup& setup;
      FlowStart start;
      FlowControl* status;
      material::Input gas;
      material::Scratch scratch;
      material::Patch patch;

      const PressureGrid* grid() const {return nullptr;}
      bool begin() {
        return material::prepare_storage(r,gas,scratch,patch,f.storage,start.past,
                                         f.grad[0],f.grad[1],f.grad[2]);
      }
      bool prepare(int sweep) {
        return prepare_flow(r,f.geo,f.fluid) &&
               (!sweep || (f.gradient(r) && refresh_vreman(r,pdf,setup,start,status)));
      }
      bool solve(int t,const Batch& batch,Result& result) {
        return assemble_flow(r,f.geo,f.fluid,f.projection,gas.dt,t,f.limited[t]) &&
               transport(r,batch,t) && collect(r,result);
      }
      bool boundary(int t) {return finish_flow_slot(r,f.geo,t);}
      bool predict() {return predict_flux(r,f.geo,f.projection,gas.dt);}
      bool balance(PressureTotals& sum) {
        return assemble_pressure(r,f.geo,f.projection,gas.dt) &&
               pressure_totals(r,f.geo,f.projection,f.totals) &&
               read_scalars(r,&sum,f.totals,sizeof(sum));
      }
      bool valid(MotionLog* out) {
        int fault{},thermal{};
        unsigned turbulence{};
        if(!read_scalars(r,&fault,f.projection.fault,sizeof(fault)) ||
           !read_scalars(r,&thermal,&scratch.report->error,sizeof(thermal)) ||
           !read_scalars(r,&turbulence,&status->fault,sizeof(turbulence)))return false;
        if(out) {
          out->fault=fault;
          out->thermal=thermal;
          out->turbulence=turbulence;
        }
        return fault==0 && thermal==0 && turbulence==0;
      }
      bool pressure(Control c,PressureResult& result) {
        return solve_pressure(r,f.projection.rows,c,f.fluid.small,f.work,f.solution) &&
               read_scalars(r,&result,f.work.result,sizeof(result));
      }
      bool correct() {
        return correct_pressure(r,f.geo,f.projection,gas.dt,f.solution) &&
               material::refresh_storage(r,gas,scratch,patch,f.storage,false);
      }
      bool velocity() {return finish_velocity(r,f.geo,f.projection);}
      bool finish() {
        return material::refresh_storage(r,gas,scratch,patch,f.storage,true) &&
               finish_pressure(r,f.totals,gas.dt,f.projection.fault,f.geo.signed_exit);
      }
    } local{*this,run,pdf,setup,start,status,gas,scratch,patch};
    return schedule(run,control,local,stop,log);
  }
};
}  // namespace hundun::detail::device
