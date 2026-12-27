// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_thermo.cuh"
#include "device_chem_rates.cuh"
#include <cfloat>

namespace hundun::detail::device::material::tcr {

enum Kind { dual=10, single=11, denominator=12, invalid=13, safe=20, weak=21 };

__device__ inline double square(double x) { return x*x; }

__device__ inline bool fluid(const Mesh& g,int p) {
  const int x=p%(g.nx+4)-2,y=p/(g.nx+4)%(g.ny+4)-2,z=p/((g.nx+4)*(g.ny+4))-2;
  return x>=0 && x<g.nx && y>=0 && y<g.ny && z>=0 && z<g.nz && g.flag[p]==1;
}

__device__ inline int neighbor(const Mesh& g,int p,int i) {
  const int step=i<2 ? 1 : i<4 ? g.nx+4 : (g.nx+4)*(g.ny+4);
  return i%2 ? p+step : p-step;
}

// The signed root comes from the accepted step, the velocity from the
// trial just before mixing. These pointers are borrowed for one gather.
struct Source {
  int nx,nz,full;
  const int *flag,*branch;
  const double* root;
  const float* velocity;
};
struct Stencil {
  Source local,side[6];
};
inline Source source(const Step& a) {
  const auto& g=a.work.grid;
  return {g.nx,g.nz,g.full,g.flag,a.accepted.branch,a.accepted.root,a.trial.f};
}

// The transverse indices agree on a conforming face. The normal width
// used for a low-face lookup is the neighbor's, including on uneven cuts.
__device__ inline int across(const Mesh& g,int q,int side,int nx,int nz) {
  if(side<2)return (q/(g.nx+4))*(nx+4)+(side ? 2 : nx+1);
  const int plane=(g.nx+4)*(g.ny+4);
  return q%plane+plane*(side==5 ? 2 : nz+1);
}
__device__ inline bool sample(const Mesh& g,const Stencil& stencil,const Input& in,int p,const double* v,
                               double dt,double* out,double* squares=nullptr) {
  const int strides[]={1,g.nx+4,(g.nx+4)*(g.ny+4)};
  int base=p;
  double t[3];
  for(int d=0;d<3;++d) {
    const float* x=in.position[d];
    const double center=x[p],pos=center-dt*v[d];
    const int off=pos<center ? -strides[d] : 0;
    const double l=x[p+off],r=x[p+off+strides[d]];
    if(!(r>l))return false;
    const double f=(pos-l)/(r-l);
    if(!(f>=-1.e-7 && f<=1.+1.e-7))return false;
    t[d]=fmin(fmax(f,0.),1.);
    base+=off;
  }
  for(int j=0;j<7;++j)out[j]=0.;
  for(int k=0;k<2;++k)
    for(int j=0;j<2;++j)
      for(int i=0;i<2;++i) {
        int q=base+i+j*strides[1]+k*strides[2];
        const int x=q%strides[1]-2,row=q/strides[1];
        const int y=row%(g.ny+4)-2,z=row/(g.ny+4)-2;
        // trace_roots exchanges one face layer without edges. Even if a
        // diagonal tile exists, its history has zero weight on this wire.
        const bool cross_x=x<0 || x>=g.nx,cross_z=z<0 || z>=g.nz;
        if(y<0 || y>=g.ny || (cross_x && cross_z))continue;
        const Source* src=&stencil.local;
        if(cross_x || cross_z) {
          const int side=cross_x ? int(x>=g.nx) : 4+int(z>=g.nz);
          src=stencil.side+side;
          if(!src->flag)continue;
          q=across(g,q,side,src->nx,src->nz);
        }
        if(src->flag[q]!=1)continue;
        const double w=(i?t[0]:1.-t[0])*(j?t[1]:1.-t[1])*(k?t[2]:1.-t[2]);
        out[6]+=w;
        for(int d=0;d<3;++d)out[3+d]+=w*src->velocity[d*src->full+q];
        if(!src->branch[q])continue;
        out[0]+=w*float(src->root[3*q]);
        out[1]+=w*float(src->branch[q]);
        out[2]+=w;
        // The host wire rounds the square, not the root before squaring.
        if(squares)*squares+=w*float(square(src->root[3*q]));
      }
  return out[6]>.999;
}

__device__ inline int donor(const Mesh& g,const Stencil& stencil,const Input& in,int p,double* old) {
  const int n=stencil.local.full;
  const float* v=stencil.local.velocity+p;
  double first[3]={v[0],v[n],v[2*n]},mid[7],end[7];
  double squares=0.;
  if(!sample(g,stencil,in,p,first,.5*in.dt,mid) ||
     !sample(g,stencil,in,p,mid+3,in.dt,end,old ? &squares : nullptr) || end[2]<=.99)return 0;
  // A valid history stencil contributes to risk even if its sign is ambiguous.
  if(old)*old=squares/end[2];
  const double s=end[0]/end[2];
  if(!(fabs(end[1])/end[2]>=.8 && fabs(s)>1.e-7))return 0;
  return s>=0. ? 1 : -1;
}

// Instantaneous progress is evaluated on all four fields AND their mean.
// Both the inversion and rate evaluation here use double precision. The
// active reactor list and its rounded temperatures belong to a later stage.
__device__ inline bool progress(const Model& m,double p,const double* x,double& source) {
  for(int j=0;j<7;++j)if(x[j]<0.)return false;
  double t,rho,f[7];
  if(!invert(m,x,x[7],p,t,rho))return false;
  Rates rates;
  rates.prepare(m,t,rho);
  rates.evaluate(m,x,f);
  source=0.;
  for(int j=0;j<7;++j)source+=m.progress[j]*(f[j]*m.weight[j]);
  return isfinite(source);
}

__device__ inline void candidates(const Model& m,double eta,double pdf,double mean,Choice& r) {
  if(fmax(fabs(pdf),fabs(mean))<=m.tolerance) {
    r.code=weak;
    return;
  }
  if(!(eta>=0. && eta<=1.))return;
  if(fabs(mean)<=m.tolerance) {
    r.code=denominator;
    return;
  }
  r.code=invalid;
  const double ratio=pdf/mean;
  if(!(ratio>=0. && isfinite(ratio) && eta>0.))return;
  const double d=1.-4.*eta*(1.-eta)*ratio;
  if(d<0. || (eta==1. && ratio>1.))return;
  const double b=1.+sqrt(d);
  constexpr double eps=8.*FLT_EPSILON;
  double value[2];
  int count=0;
  for(int i=0;i<2;++i) {
    double v=!i ? 2.*eta*ratio/b : eta==1. ? -1. : b/(2.*(1.-eta));
    if(v<0. || v>1.+eps)continue;
    v=fmin(v,1.);
    const double scale=fmax(fmax(v,eta*ratio),DBL_MIN);
    if(fabs((1.-eta)*v*v-v+eta*ratio)>eps*scale)continue;
    if(count && fabs(v-value[0])<=8.*DBL_EPSILON)continue;
    value[count++]=v;
  }
  if(!count)return;
  r.code=count==1 ? single : dual;
  r.ratio=float(ratio);
  r.small=float(value[0]);
  r.large=float(value[count-1]);
  r.seed=fabs(mean)/r.frequency<=m.threshold ? r.large : r.small;
}

__global__ void gather(Step a,Input in,Scratch s,Stencil stencil) {
  const auto& g=a.work.grid;
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=g.inside)return;
  const int p=g.owner(i);
  const auto& m=*in.model;
  const Cell x(a,p);
  const float defect=x.close(m);
  if(s.sample) {
    s.sample[i]={};
    s.sample[i].defect=defect;
  }
  if(!a.layout.tcr)return;
  Choice r{};
  r.code=safe;
  r.seed=r.pick=1.f;
  s.choice[p]=r;
  if(g.flag[p]!=1)return;
  if(!project_h(m,x,a.trial.tail+4*p,s.report)) {
    fail(s.report,p,infeasible);
    return;
  }
  const double w=m.cd*(double(in.sgs[p])+in.viscosity[p])/.70/
                 (a.trial.rho[p]*pow(fabs(double(g.volume[p])),2./3.));
  if(!(w>0. && isfinite(w))) {
    fail(s.report,p,bad_frequency);
    return;
  }
  r.frequency=w;
  double mean[8]{};
  for(int f=1;f<=4;++f)
    for(int j=0;j<8;++j)mean[j]+=.25*x(f,j);
  double total=0.,reference=0.,pdf=0.;
  for(int j=0;j<7;++j)total+=mean[j];
  const double eta=total>0. ? (mean[0]+mean[1])/total : -1.;
  const double pressure=in.absolute[p];
  bool valid=progress(m,pressure,mean,reference);
  for(int f=1;f<=4;++f) {
    double q[8],rate=0.;
    for(int j=0;j<8;++j)q[j]=x(f,j);
    valid=progress(m,pressure,q,rate) && valid;
    pdf+=.25*rate;
  }
  if(valid)candidates(m,eta,pdf,reference,r);
  r.eta=float(eta);
  r.pick=r.seed;
  if(r.code==dual) {
    // Hold the donor moment in the as yet unused prediction slot until
    // the selected branch is final. No extra buffer or second trace.
    double old=-1.;
    const int sign=donor(g,stencil,in,p,s.sample ? &old : nullptr);
    if(s.sample)s.sample[i].predicted=old;
    if(sign) {
      r.pick=sign>0 ? r.large : r.small;
      atomicAdd(&s.report->known,1);
    } else {
      if(unsigned(in.color[p])>1u)fail(s.report,p,invalid_model);
      r.free=true;
      atomicAdd(&s.report->free,1);
    }
  }
  s.choice[p]=r;
}

constexpr int threads=256;

// Only immutable geometry and persistent scratch are shared across steps.
// Face numbers match the physical boundary and tile peer table.
struct Strip {
  Mesh grid;
  Choice* choice;
  const double* weight;
  const int* color;
  Report* report;
  int peer[6];
};
inline Strip strip(const Mesh& g,const Input& in,const Scratch& s) {
  return {g,s.choice,in.weight,in.color,s.report,{-1,-1,-1,-1,-1,-1}};
}

__device__ inline const Choice* adjacent(const Strip* all,const Strip& s,int p,int j) {
  const auto& g=s.grid;
  const int q=neighbor(g,p,j);
  if((j<2 && q%(g.nx+4)==(j ? g.nx+2 : 1)) ||
     (j>=4 && q/((g.nx+4)*(g.ny+4))==(j==5 ? g.nz+2 : 1))) {
    if(s.peer[j]<0)return nullptr;
    const auto& other=all[s.peer[j]];
    const int target=across(g,q,j,other.grid.nx,other.grid.nz);
    return other.grid.flag[target]==1 ? other.choice+target : nullptr;
  }
  return fluid(g,q) ? s.choice+q : nullptr;
}

__device__ inline double energy(const Strip* all,int count,double* sums) {
  double value=0.;
  for(int rank=0;rank<count;++rank) {
    const auto& s=all[rank];
    const auto& g=s.grid;
    for(int i=threadIdx.x;i<g.inside;i+=threads) {
      const int p=g.owner(i);
      if(g.flag[p]!=1)continue;
      const auto& r=s.choice[p];
      if(r.free)value+=square(double(r.pick)-r.seed);
      for(int j=1;j<6;j+=2) {
        const auto* q=adjacent(all,s,p,j);
        if(q)value+=s.weight[6*p+j]*square(double(r.pick)-q->pick);
      }
    }
  }
  const int i=threadIdx.x;
  sums[i]=value;
  __syncthreads();
  for(int stride=threads/2;stride>0;stride/=2) {
    if(i<stride)sums[i]+=sums[i+stride];
    __syncthreads();
  }
  return sums[0];
}

__device__ inline int change(const Strip* all,const Strip& s,int color) {
  if(!s.report->free)return 0;
  const auto& g=s.grid;
  int count=0;
  for(int i=threadIdx.x;i<g.inside;i+=threads) {
    const int p=g.owner(i);
    auto& r=s.choice[p];
    if(!r.free || s.color[p]!=color)continue;
    const double lo=r.small,hi=r.large,seed=r.seed;
    double w=0.,sum=0.;
    for(int j=0;j<6;++j) {
      const auto* q=adjacent(all,s,p,j);
      if(!q)continue;
      const double weight=s.weight[6*p+j];
      w+=weight;
      sum+=weight*q->pick;
    }
    const double delta=square(hi-seed)-square(lo-seed)+(hi*hi-lo*lo)*w-2.*(hi-lo)*sum;
    if(fabs(delta)<=1.e-6)continue;
    const float next=float(delta<0. ? hi : lo);
    count+=next!=r.pick;
    r.pick=next;
  }
  return count;
}

// One workgroup, one global checkerboard. Reading the adjacent owner
// after the color barrier is the one-plane exchange of the current pick.
// No read of padded choices and no device-to-host stop check per sweep.
__global__ void relax(Strip local,const Strip* team,int size) {
  const auto* all=team ? team : &local;
  for(int rank=0;rank<size;++rank)if(all[rank].report->error)return;
  __shared__ double sums[threads];
  __shared__ int updates;
  const double start=energy(all,size,sums);
  int flips=0,sweeps=0;
  for(;;) {
    if(!threadIdx.x)updates=0;
    __syncthreads();
    for(int c=0;c<2;++c) {
      int count=0;
      for(int rank=0;rank<size;++rank)count+=change(all,all[rank],c);
      if(count)atomicAdd(&updates,count);
      __syncthreads();
    }
    ++sweeps;
    const int count=updates;
    flips+=count;
    __syncthreads();
    if(!count || sweeps==256)break;
  }
  const double end=energy(all,size,sums);
  if(!threadIdx.x) {
    const auto& s=all[0];
    s.report->initial=start;
    s.report->final=end;
    s.report->flips=flips;
    s.report->sweeps=sweeps;
    if(updates || !(end<=start+1.e-6*fmax(1.,start)))fail(s.report,-1,no_selection);
  }
}

__device__ inline double methane_variance(const Cell& x,double weight) {
  double mean=0.,sum=0.;
  for(int f=1;f<=4;++f)mean+=.25*x(f,0);
  for(int f=1;f<=4;++f)sum+=square(x(f,0)-mean);
  return .25*square(weight)*sum;
}

__global__ void apply(Step a,Input in,Scratch s) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  const auto& g=a.work.grid;
  if(i>=g.inside)return;
  const int p=g.owner(i);
  if(g.flag[p]!=1)return;
  const auto& r=s.choice[p];
  const double k=r.pick,e=r.eta;
  if(!(k>=0. && k<=1.)) {
    fail(s.report,p,bad_root);
    return;
  }
  if(r.pick!=r.seed)atomicAdd(&s.report->changed,1);
  if(r.code==single || r.code==dual) {
    if(!(fabs((1.-e)*k*k-k+e*r.ratio)<=2.e-5)) {
      fail(s.report,p,bad_root);
      return;
    }
    const double h=2.*(1.-e)*k-1.;
    if(s.sample && r.code==dual) {
      auto& obs=s.sample[i];
      const double old=obs.predicted,d=square(h);
      obs.gradient=r.free && r.pick!=r.seed;
      obs.risk=old>=0. && (fabs(d-old)>.5*fmax(old,1.e-12) || fmin(d,old)<1.e-4);
    }
    a.trial.root[3*p]=h;
    a.trial.root[3*p+1]=e;
    a.trial.root[3*p+2]=r.ratio;
    a.trial.branch[p]=signbit(h) ? -1 : 1;
    atomicAdd(&s.report->history,1);
  }
  const double frequency=r.frequency*pow(k,1./3.);
  const double alpha=1./(1.+.5*frequency*in.dt);
  const Cell x(a,p);
  if(s.sample) {
    auto& obs=s.sample[i];
    obs.before=methane_variance(x,in.model->weight[0]);
    obs.predicted=obs.before*square(alpha);
    obs.after=obs.before;
  }
  if(alpha==1.)return;
  for(int j=0;j<8;++j) {
    double mean=0.;
    for(int f=1;f<=4;++f)mean+=.25*x(f,j);
    for(int f=1;f<=4;++f)x(f,j)=float(mean+alpha*(x(f,j)-mean));
  }
  if(s.sample)s.sample[i].after=methane_variance(x,in.model->weight[0]);
}

}  // namespace hundun::detail::device::material::tcr
