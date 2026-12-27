// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_state.cuh"
#include "device_chem_detail.hpp"

namespace hundun::detail::device::material {

__device__ inline void fail(Report* r,int p,Failure error) {
  if(atomicCAS(&r->error,0,int(error))==0) r->cell=p;
}

// Adjacent in memory along p, eight components per group in the JL4 path.
struct Cell {
  float* first;
  int n;
  __device__ Cell(const Step& a,int p)
      : first(a.trial.f+a.layout.flow*a.work.grid.full+p),n(a.work.grid.full) {}
  __device__ float& operator()(int i,int j) const { return first[(8*i+j)*n]; }

  __device__ float close(const Model& m) const {
    float peak=0.f;
    for(int i=1;i<=4;++i) {
      double mass=0.;
      for(int j=0;j<7;++j) {
        float& x=(*this)(i,j);
        if(x<0.f)x=0.f;
        mass+=double(x)*m.weight[j];
      }
      peak=fmaxf(peak,fabsf(1.f-float(mass)));
      // Signed nitrogen remainder, after forming the complete sum.
      const double rest=mass-double((*this)(i,6))*m.weight[6];
      (*this)(i,6)=float((1.-rest)/m.weight[6]);
    }
    return peak;
  }
};

__device__ inline void polynomial(const Model& m,const double* y,double t,
                                  double& h,double& cp,bool tangent=true) {
  double a[6]{};
  for(int j=0;j<7;++j) {
    const auto& r=m.thermal[j];
    const double* c=t>r.split ? r.high : r.low;
    for(int k=0;k<6;++k)a[k]+=c[k]*y[j];
  }
  if(tangent && t<=m.edge)
    for(int k=0;k<6;++k)a[k]+=y[m.cold_component]*m.shift[k];
  h=t*a[4]/5.;
  cp=a[4];
  for(int k=4;k>0;--k) {
    h=(a[k-1]/k+h)*t;
    cp=a[k-1]+cp*t;
  }
  h+=a[5];
}

// Invert NASA enthalpy [J/kg], with the same branch and convergence test
// as the pressure-based material stage. No chemical-temperature filter.
__device__ inline bool invert(const Model& m,const double* y,double enthalpy,
                              double p,double& t,double& rho) {
  double total=0.;
  for(int j=0;j<7;++j)total+=y[j];
  if(!(total>1.e-30))return false;
  double lo=m.minimum,hi=m.maximum;
  t=m.table_only ? fmax(300.,lo) : 300.;
  for(int it=0;it<200;++it) {
    if(!(t>=m.minimum && t<=m.maximum))return false;
    double h,cp;
    polynomial(m,y,t,h,cp);
    if(!(fabs(cp)>1.e-60))return false;
    const double delta=(enthalpy/m.gas_constant-h)/cp;
    if(m.table_only) {
      if(!isfinite(delta) || cp<=total)return false;
      if(delta<0.)hi=t;
      else lo=t;
      const double trial=t+delta;
      if(trial<lo || trial>hi) {
        const double next=.5*(lo+hi);
        if(next==t)return false;
        t=next;
        continue;
      }
    }
    t+=delta;
    if(fabs(delta)<=.01) {
      rho=p/(m.gas_constant*t*total);
      return rho>0. && isfinite(rho) && t>0. && isfinite(t);
    }
  }
  return false;
}

// A below-table sample can borrow enthalpy from the other samples only.
// Equal-share donors saturate at their individual composition bounds.
// Preserve the original high/low split used by the acoustic pressure work.
__device__ inline bool project_h(const Model& m,Cell x,double* tail,Report* report) {
  const double t=m.minimum;
  double slack[4]{};
  for(int j=0;j<7;++j) {
    const auto& r=m.thermal[j];
    const auto* c=t>r.split ? r.high : r.low;
    double a[6];
    for(int k=0;k<6;++k)
      a[k]=t<=m.edge && j==m.cold_component ? c[k]+m.shift[k] : c[k];
    double h=t*a[4]/5.;
    for(int k=4;k>0;--k)h=(a[k-1]/k+h)*t;
    h=m.gas_constant*(h+a[5]);
    for(int i=0;i<4;++i)slack[i]+=fmax(0.,double(x(i+1,j)))*h;
  }
  bool needed=false;
  for(int i=0;i<4;++i) {
    if(!isfinite(tail[i]) || !isfinite(x(i+1,7)))return false;
    slack[i]-=fmin(0.,tail[i]);
    needed|=x(i+1,7)<slack[i];
  }
  if(!needed)return true;
  double total=0.,share=0.;
  for(int i=0;i<4;++i) {
    slack[i]=double(x(i+1,7))-nextafterf(float(slack[i]),CUDART_INF_F);
    if(!isfinite(slack[i]))return false;
    total+=slack[i];
  }
  if(!(total>=0.))return false;
  for(int pass=0;pass<4;++pass) {
    double need=0.;
    int donors=0;
    for(double s:slack) {
      if(s<=share)need-=s;
      else ++donors;
    }
    if(!donors || need/donors<=share)break;
    share=need/donors;
  }
  for(int i=0;i<4;++i) {
    auto& h=x(i+1,7);
    const double target=double(h)-fmin(share,slack[i]);
    h=float(target);
    tail[i]+=target-double(h);
  }
  atomicAdd(&report->repaired,1);
  return true;
}

__device__ inline bool eligible(const Mesh& g,int p) {
  const int y=g.nx+4,z=y*(g.ny+4);
  const auto* f=g.flag;
  return f[p]==1 && f[p-1]==1 && f[p+1]==1 && f[p-y]==1 &&
         f[p+y]==1 && f[p-z]==1 && f[p+z]==1;
}

__device__ inline bool thermal(const Model& m,Cell x,bool fluid,double pressure,
                               float* temp,float* density,Report* report,float2* change=nullptr,
                               bool owner=true) {
  if(pressure<=0.)pressure=m.reference;
  if(!(pressure>0. && isfinite(pressure)))return false;
  for(int i=0;i<=4;++i) {
    double t,rho;
    if(!fluid) {
      constexpr double air=.233/31.9988+.767/28.0134;
      t=300.;
      rho=m.reference/(m.gas_constant*300.*air);
    } else {
      double y[7];
      for(int j=0;j<7;++j) {
        if(!isfinite(x(i,j)))return false;
        y[j]=fmax(0.,double(x(i,j)));
      }
      if(!invert(m,y,x(i,7),pressure,t,rho)) {
        if(m.table_only || !isfinite(x(i,7)))return false;
        double total=0.,h,cp;
        for(double q:y)total+=q;
        if(!(total>1.e-30))return false;
        t=m.minimum;
        polynomial(m,y,t,h,cp,false);
        x(i,7)=float(m.gas_constant*h);
        if(!isfinite(x(i,7)))return false;
        rho=pressure/(m.gas_constant*t*total);
        if(owner)atomicAdd(&report->limited,1);
      }
    }
    const float next_t=float(t),next_rho=float(rho);
    if(!(next_rho>0.f && isfinite(next_rho) &&
         next_t>0.f && isfinite(next_t)))return false;
    // The reactor compares rounded physical fields to their incoming
    // values after the inlet update. Slot zero is refreshed but excluded.
    if(change && i) {
      change->x=fmaxf(change->x,fabsf(next_t-temp[i]));
      change->y=fmaxf(change->y,fabsf(next_rho-density[i])/next_rho);
    }
    temp[i]=next_t;
    density[i]=next_rho;
  }
  return true;
}

__device__ inline float bilger(const Model& m,const float* q) {
  const float c=q[0]+q[2]+q[3];
  const float h=4.f*q[0]+2.f*q[4]+2.f*q[5];
  const float o=2.f*q[1]+2.f*q[2]+q[3]+q[4];
  const float den=2.f*float(m.carbon)+.5f*float(m.hydrogen)+float(m.oxygen);
  return ((2.f*c+.5f*h)+(float(m.oxygen)-o))/den;
}

}  // namespace hundun::detail::device::material
