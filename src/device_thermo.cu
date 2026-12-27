// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include <math_constants.h>
#include "device_thermo.cuh"
#include <cfloat>

namespace hundun::detail::device::material {
namespace {

constexpr int block_size=128;
int blocks(int n) { return (n+block_size-1)/block_size; }

bool valid(const Step& a,Input in,Scratch s,Patch patch,Storage storage) {
  const auto& g=a.work.grid;
  return a.work.stream && a.layout.species==7 && a.layout.fields==4 &&
         a.layout.flow==6 && a.layout.slots>=46 && in.dt>0.f && in.model &&
         s.full==g.full && s.inside==g.inside && s.report && patch.face &&
         patch.count==2*(g.nx*g.ny+g.ny*g.nz+g.nz*g.nx) && storage.back_pressure>0. &&
         storage.old && storage.pressure && storage.adv_pressure &&
         storage.sound && storage.absolute;
}

// The pressure iteration has a tighter caloric inversion than the reactor.
// A fixed-composition mixture can reuse the polynomial only while none of
// the active species cross a switch temperature or the cold extension.
struct Mixture {
  const Model& m;
  double y[7],gas,low,high,a[6];

  __device__ bool load(Cell x,int lane) {
    double norm=0.,sum=0.;
    for(int j=0;j<7;++j) {
      y[j]=x(lane,j);
      norm+=fabs(y[j]);
    }
    for(int j=0;j<7;++j) {
      // Tolerate only the roundoff in a signed remainder, in the EOS copy.
      if(y[j]<0. && -y[j]<=8.*FLT_EPSILON*norm)y[j]=0.;
      if(!(y[j]>=0.) || !isfinite(m.thermal[j].split))return false;
      sum+=y[j];
    }
    gas=m.gas_constant*sum;
    low=high=0.;
    return gas>0. && isfinite(gas);
  }

  __device__ void select(double t) {
    low=0.;
    high=m.maximum;
    for(auto& c:a)c=0.;
    for(int j=0;j<7;++j) {
      if(y[j]==0.)continue;
      const auto& entry=m.thermal[j];
      const bool upper=t>entry.split;
      if(upper)low=fmax(low,entry.split);
      else high=fmin(high,entry.split);
      const auto* c=upper ? entry.high : entry.low;
      for(int k=0;k<6;++k)a[k]+=y[j]*c[k];
    }
    if(t<=m.edge) {
      high=fmin(high,m.edge);
      for(int k=0;k<6;++k)a[k]+=y[m.cold_component]*m.shift[k];
    } else low=fmax(low,m.edge);
  }

  __device__ bool solve(double target,double& t,double& cp,double& error) {
    if(!isfinite(target))return false;
    double lo=m.minimum,hi=m.maximum;
    for(int j=0;j<64;++j) {
      if(!(t>low && t<=high))select(t);
      double h=t*a[4]/5.;
      cp=a[4];
      for(int k=4;k>0;--k) {
        h=(a[k-1]/k+h)*t;
        cp=a[k-1]+cp*t;
      }
      cp*=m.gas_constant;
      error=(h+a[5])*m.gas_constant-target;
      if(!(cp>gas && isfinite(cp) && isfinite(error)))return false;
      if(fabs(error)<=32.*DBL_EPSILON*fmax(fabs(target),cp*t))return true;
      if(error>0.)hi=t;
      else lo=t;
      const double step=t-error/cp;
      const double next=step>=lo && step<=hi ? step : .5*(lo+hi);
      if(next==t)return false;
      t=next;
    }
    return false;
  }
};

__global__ void advection(Step a,Storage storage,float dt,const float* velocity,
                          const float* gx,const float* gy,const float* gz) {
  const int p=blockIdx.x*blockDim.x+threadIdx.x;
  const auto& g=a.work.grid;
  if(p>=g.full)return;
  storage.pressure[p]=storage.old[p];
  storage.adv_pressure[p]=0.;
  const int x=p%(g.nx+4)-2,y=p/(g.nx+4)%(g.ny+4)-2,z=p/((g.nx+4)*(g.ny+4))-2;
  if(x<0 || x>=g.nx || y<0 || y>=g.ny || z<0 || z>=g.nz || g.flag[p]!=1)return;
  const double conv=double(velocity[p])*gx[p]+double(velocity[g.full+p])*gy[p]+
                    double(velocity[2*g.full+p])*gz[p];
  storage.adv_pressure[p]=dt*conv;
}

// Non-spray pressure trials always start from the post-chemistry fields.
// In particular, density from a previous Newton iterate is not the old
// specific volume in the pressure work, nor the accepted mass inventory.
template<bool commit>
__global__ void evaluate(Step a,Input in,Scratch s,Storage storage) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  const auto& g=a.work.grid;
  if(i>=g.inside)return;
  const int p=g.owner(i);
  if(g.flag[p]!=1)return;
  const auto& m=*in.model;
  const double old=storage.old[p],now=storage.pressure[p];
  const double initial=storage.back_pressure+old,pressure=storage.back_pressure+now;
  const double impulse=(now-old)+storage.adv_pressure[p];
  if(!(initial>0. && pressure>0. && isfinite(initial) && isfinite(pressure) &&
       isfinite(impulse) && m.gas_constant>0. && m.minimum>0. && m.maximum>m.minimum)) {
    fail(s.report,p,invalid_carrier);
    return;
  }
  const Cell x(a,p);
  double prior=0.,volume=0.,weighted=0.,derivative=0.,defect=0.;
  [[maybe_unused]] double mean=0.,square=0.; // commit specialization only
  for(int f=1;f<=4;++f) {
    Mixture gas{m};
    auto& tail=a.trial.tail[4*p+f-1];
    const double h0=double(x(f,7))+tail;
    double t=fmax(300.,m.minimum),cp,error;
    if(!gas.load(x,f) || !gas.solve(h0,t,cp,error)) {
      fail(s.report,p,inversion);
      return;
    }
    const double v0=gas.gas*t/initial;
    const double dh=impulse*v0,h=h0+dh;
    if(dh!=0. && !gas.solve(h,t,cp,error)) {
      fail(s.report,p,inversion);
      return;
    }
    const double v=gas.gas*t/pressure;
    if(!(v0>0. && v>0. && isfinite(1./v) && isfinite(1./v0))) {
      fail(s.report,p,invalid_carrier);
      return;
    }
    prior+=v0;
    volume+=v;
    weighted+=v*t;
    derivative+=gas.gas*v0/cp;
    defect+=((h-h0)-dh)+error;
    if constexpr(commit) {
      const float rounded=float(h);
      x(f,7)=rounded;
      tail=h-double(rounded);
      a.trial.temperature[5*p+f]=float(t);
      a.trial.density[5*p+f]=float(1./v);
      mean+=.25*rounded;
      square+=.25*double(rounded)*rounded;
    }
  }
  const double density=4./volume,temperature=weighted/volume;
  const double slope=(density/pressure)*(1.-derivative/volume);
  const double work=impulse*prior/4.;
  if(!(slope>0. && isfinite(slope) && isfinite(temperature) && isfinite(4./prior) &&
       isfinite(work) && isfinite(defect))) {
    fail(s.report,p,invalid_carrier);
    return;
  }
  a.trial.mass[p]=density;
  a.work.slope[p]=slope;
  storage.sound[p]=float(1./sqrt(slope));
  a.trial.rho[p]=float(density);
  a.trial.temp[p]=float(temperature);
  a.trial.drhodp[p]=float(slope);
  a.trial.drhodt[p]=float((density-a.accepted.mass[p])/in.dt);
  if constexpr(commit) {
    a.trial.mean[8*p+7]=float(mean);
    if(s.variance)s.variance[8*p+7]=float(fmax(0.,square-mean*mean));
    x(0,7)=float(x(0,7)+work);
    double y[7],t,rho;
    for(int j=0;j<7;++j)y[j]=fmax(0.,double(x(0,j)));
    if(!invert(m,y,x(0,7),pressure,t,rho)) {
      fail(s.report,p,inversion);
      return;
    }
    a.trial.temperature[5*p]=float(t);
    a.trial.density[5*p]=float(rho);
    if(storage.budget)storage.budget[i]={work,defect/4.,density*volume/4.-1.};
  }
}

// Outlet owners and their first ghosts stay on the same EOS time level.
// The pressure module owns the impedance law and outlet speed reduction.
__global__ void outlet(Step a,Scratch s,Patch patch,bool commit) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=patch.count)return;
  const int* face=patch.face+4*i;
  if(face[3]!=-2)return;
  const int p=face[1],q=face[2];
  if(unsigned(p)>=unsigned(s.full) || unsigned(q)>=unsigned(s.full)) {
    fail(s.report,q,invalid_model);
    return;
  }
  const int flag=a.work.grid.flag[p];
  if(flag) {
    a.trial.rho[q]=a.trial.rho[p];
    a.trial.temp[q]=a.trial.temp[p];
    a.trial.drhodp[q]=a.trial.drhodp[p];
  }
  if(!commit)return;
  const Cell source(a,p),ghost(a,q);
  for(int f=0;f<=4;++f)ghost(f,7)=source(f,7);
  if(flag==1) {
    a.trial.mean[8*q+7]=a.trial.mean[8*p+7];
    if(s.variance)s.variance[8*q+7]=s.variance[8*p+7];
  }
}

__global__ void absolute_pressure(Step a,Storage storage) {
  const int p=blockIdx.x*blockDim.x+threadIdx.x;
  // Use the persisted float gauge so the next material step and a native
  // restart construct the same absolute pressure, including both halos.
  if(p<a.work.grid.full)
    storage.absolute[p]=float(storage.back_pressure+a.trial.p[p]);
}

}  // namespace

bool prepare_storage(Resident& run,Input in,Scratch s,Patch patch,Storage storage,
                     const float* velocity,const float* gx,const float* gy,const float* gz) {
  const auto a=view(run);
  if(!valid(a,in,s,patch,storage) || !velocity || !gx || !gy || !gz)return false;
  advection<<<blocks(s.full),block_size,0,a.work.stream>>>(a,storage,in.dt,velocity,gx,gy,gz);
  return cudaGetLastError()==cudaSuccess && refresh_storage(run,in,s,patch,storage,false);
}

bool refresh_storage(Resident& run,Input in,Scratch s,Patch patch,Storage storage,bool commit) {
  const auto a=view(run);
  if(!valid(a,in,s,patch,storage))return false;
  const auto stream=a.work.stream;
  if(commit) {
    evaluate<true><<<blocks(s.inside),block_size,0,stream>>>(a,in,s,storage);
    absolute_pressure<<<blocks(s.full),block_size,0,stream>>>(a,storage);
  } else {
    evaluate<false><<<blocks(s.inside),block_size,0,stream>>>(a,in,s,storage);
  }
  outlet<<<blocks(patch.count),block_size,0,stream>>>(a,s,patch,commit);
  return cudaGetLastError()==cudaSuccess;
}

}  // namespace hundun::detail::device::material
