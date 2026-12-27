// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#include <cuda_runtime.h>

#include "app_equations_detail.hpp"
#include "device_domain.cuh"
#include "device_group_detail.hpp"
#include "device_pdf.cuh"

namespace hundun::detail::device {
namespace {

// Little-endian eight-INTEGER(4) RANDOM_SEED checkpoint representation.
// Use the rank-zero xoshiro256** sign bit in (pair,direction) order.
// References: GCC libgfortran/intrinsics/random.c (state layout) and
// https://prng.di.unimi.it/xoshiro256starstar.c (public-domain recurrence).
using Word=unsigned long long;
__device__ Word rotate(Word x,int n) {return (x<<n)|(x>>(64-n));}
__global__ void sample(History prev,Fields next) {
  static_assert(sizeof(int)==4 && sizeof(Word)==8);
  const Word mask[4]={0xbd0c5b6e50c2df49ULL,0xd46061cd46e1df38ULL,
                      0xbb4f4d4ed6103544ULL,0x114a583d0756ad39ULL};
  Word w[4];
  for(int i=0;i<4;++i) {
    const unsigned hi=prev.random[6-i*2],lo=prev.random[7-i*2];
    w[i]=((Word(hi)<<32)|lo)^mask[i];
  }
  for(int i=0;i<6;++i) {
    const int slot=(i%3)*4+2*(i/3);
    const Word a=w[0],b=w[1],c=w[2],d=w[3];
    const float sign=(rotate(b*5,7)*9)>>63 ? 1.f : -1.f;
    next.noise[slot]=sign;
    next.noise[slot+1]=-sign;
    w[0]=a^(b^d);
    w[1]=b^(a^c);
    w[2]=(a^c)^(b<<17);
    w[3]=rotate(b^d,45);
  }
  for(int i=0;i<4;++i) {
    const Word value=w[i]^mask[i];
    next.random[6-i*2]=int(value>>32);
    next.random[7-i*2]=int(unsigned(value));
  }
}

__global__ void set_pressure(int count,double back,const float* gauge,float* absolute) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<count)absolute[i]=float(back+double(gauge[i]));
}

struct GasTrial {
  Resident& run;
  GasStep& state;
  StepLog& log;
  bool (*stop)();
  PdfTransport input;
  FlowSetup setup;
  material::Input gas;
  bool status=false;
  bool running()const {return !stop || !stop();}

  bool begin_fields() {
    log.phase=Phase::predictor;
    auto s=view(run);
    if(!s.trial.f || s.layout.fields!=4 || s.layout.species!=7 || s.layout.flow!=6 ||
       !state.absolute || !state.flow.projection.fault || !state.reactors.report ||
       !state.control || setup.compressible || !running())return false;
    if(!trace_exit(run,state,log,nullptr,false))return false;
    auto stream=s.work.stream;
    if(cudaMemsetAsync(state.flow.projection.fault,0,sizeof(int),stream)!=cudaSuccess)return false;
    setup.istep=committed(run);
    if(!state.flow.gradient(run) ||
       !prepare_flow(run,input,setup,state.start,state.control) ||
       !read_scalars(run,&log.control,state.control,sizeof(log.control)) ||
       log.control.fault || !(log.control.dt>0.f))return false;
    gas.dt=input.dt=log.control.dt;
    gas.absolute=state.absolute;
    const int n=s.work.grid.full;
    set_pressure<<<(n+255)/256,256,0,stream>>>(n,state.flow.storage.back_pressure,
                                               s.accepted.p,state.absolute);
    return cudaGetLastError()==cudaSuccess;
  }

  bool prepare_sources() {
    log.phase=Phase::source;
    if(!running())return false;
    auto s=view(run);
    if(!s.accepted.random || !s.trial.noise)return false;
    sample<<<1,1,0,s.work.stream>>>(s.accepted,s.trial);
    return cudaGetLastError()==cudaSuccess &&
           seed_pdf(run,input,state.scratch,state.baseline,state.resolution);
  }

  bool solve_material() {
    if(!mark(run,Stage::boundary))return false;
    log.phase=Phase::pdf;
    Control lanes[40];
    for(int j=0;j<40;++j) {
      lanes[j]=state.lanes[j];
      lanes[j].scale=log.control.scale[6+j];
    }
    auto record=[&](int field,int pass,const Result& result) {
      log.pdf[2*field+pass]=result;
      ++log.batches;
      for(const auto& lane:result.lane)if(!lane.valid)return false;
      return running();
    };
    if(!transport_pdf(run,input,state.scratch,lanes,40,record) ||
       !mark(run,Stage::transport))return false;
    auto& s=state.reactors;
    log.phase=Phase::mix;
    if(!material::mix(run,gas,s) || !mark(run,Stage::mix) ||
       !material::prepare(run,gas,s))return false;
    log.phase=Phase::chemistry;
    if(!running() || !material::react(run,gas,s) || !mark(run,Stage::react))return false;
    log.phase=Phase::thermal;
    return material::boundary(run,gas,s,state.patch) && material::refresh(run,gas,s) &&
           read_scalars(run,&log.chemistry,s.report,sizeof(log.chemistry)) &&
           log.chemistry.error==0 && mark(run,Stage::thermal);
  }

  bool solve_flow() {
    log.phase=Phase::motion;
    return running() && state.flow.advance(run,input,setup,state.start,state.control,
      log.control,gas,state.reactors,state.patch,state.absolute,stop,&log.motion);
  }
};

struct DomainTrial {
  Domain& d;
  StepLog& log;
  bool (*stop)();
  bool status=false;
  bool running() const {return !stop || !stop();}

  bool begin_fields() {
    log.phase=Phase::predictor;
    if(!running() || !trace_exit(d.root(),*d.tiles.front().gas,log,&d,false) ||
       !predict_fields(d,log))return false;
    for(const auto& b:d.tiles) {
      auto& gas=*b.gas;
      const auto step=view(*b.run);
      const int n=b.grid.full;
      gas.gas.dt=gas.input.dt=log.control.dt;
      gas.gas.absolute=gas.absolute;
      set_pressure<<<1+(n-1)/256,256,0,d.stream>>>(n,gas.flow.storage.back_pressure,
                                                   step.accepted.p,gas.absolute);
      if(cudaGetLastError()!=cudaSuccess)return false;
    }
    return true;
  }

  bool prepare_sources() {
    log.phase=Phase::source;
    if(!running())return false;
    auto s=view(d.root());
    sample<<<1,1,0,d.stream>>>(s.accepted,s.trial);
    if(cudaGetLastError()!=cudaSuccess)return false;
    // Only rank zero owns the generator. Other tiles consume its signs.
    for(std::size_t r=1;r<d.tiles.size();++r) {
      auto& run=*d.tiles[r].run;
      if(!copy_fields(run,view(run).trial.noise,s.trial.noise,12*sizeof(float)))return false;
    }
    return seed_fields(d) && mark(d.root(),Stage::boundary);
  }

  bool solve_material() {
    log.phase=Phase::pdf;
    return running() && transport_fields(d,log,stop) &&
           mark(d.root(),Stage::transport) && react_fields(d,log,stop);
  }

  bool solve_flow() {
    log.phase=Phase::motion;
    return running() && advance_motion(d,log,stop);
  }
};
}  // namespace

bool advance_gas(Resident& run,GasStep& state,StepLog& log,bool (*stop)()) {
  log=StepLog{};
  if(state.generator!=Generator::gfortran_xoshiro || !begin_step(run))return false;
  GasTrial trial{run,state,log,stop,state.input,state.options,state.gas};
  if(advance_equations(trial)) {
    log.phase=Phase::review;
    if(observe(run,state,log) && mark(run,Stage::observe) && seal(run) && check(run) &&
       elapsed(run,log.times) && trial.running() && commit(run)) {
      state.input.dt=log.control.dt;
      log.phase=Phase::done;
      return true;
    }
  }
  discard(run);
  return false;
}

bool advance_gas(Domain& d,StepLog& log,Observation* reports,bool (*stop)()) {
  if(!reports || d.tiles.empty())return false;
  log=StepLog{};
  const float old=d.tiles.front().gas->input.dt;
  const int previous=committed(d.root());
  std::size_t started=0;
  for(const auto& b:d.tiles) {
    if(committed(*b.run)!=previous || b.gas->input.dt!=old || !begin_step(*b.run))break;
    ++started;
  }
  DomainTrial trial{d,log,stop};
  bool valid=started==d.tiles.size() && advance_equations(trial);
  if(valid) {
    log.phase=Phase::review;
    valid=observe(d,log,reports) && mark(d.root(),Stage::observe);
    // All events and the complete diagnostics must pass before the first
    // pointer swap. A failed subdomain never advances the common clock.
    for(const auto& b:d.tiles)valid=valid && seal(*b.run);
    for(const auto& b:d.tiles)valid=valid && check(*b.run);
    valid=valid && elapsed(d.root(),log.times) && trial.running();
  }
  if(!valid) {
    for(std::size_t r=0;r<started;++r) {
      auto& b=d.tiles[r];
      b.gas->input.dt=b.gas->gas.dt=old;
      discard(*b.run);
    }
    return false;
  }
  for(const auto& b:d.tiles)if(!commit(*b.run))return false;
  log.phase=Phase::done;
  return true;
}

}  // namespace hundun::detail::device
