// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include <math_constants.h>
#include "device_state.cuh"
#include "device_pressure_blocks.cuh"

#include <cmath>

namespace hundun::detail::device {
namespace {
constexpr int dimension=50, threads=256;
constexpr double relative_goal=1.e-10;

// One cooperative block per small local system. No off-rank or periodic
// columns are implied at a face. Larger/distributed solves still need IJ.
struct Hessenberg {
  double r[dimension][dimension],c[dimension],s[dimension],g[dimension+1];
  double scale;
  int stop;
  __device__ void column(int k,double below) {
    double* h=r[k];
    for(int j=0;j<k;++j) {
      const double a=h[j],b=h[j+1];
      h[j]=c[j]*a+s[j]*b;
      h[j+1]=-s[j]*a+c[j]*b;
    }
    const double pivot=hypot(h[k],below);
    if(!isfinite(pivot) || !(pivot>0.)) {stop=-1;return;}
    c[k]=h[k]/pivot; s[k]=below/pivot;
    h[k]=pivot;
    g[k+1]=-s[k]*g[k]; g[k]*=c[k];
    stop=below==0. || fabs(g[k+1])<=relative_goal*scale;
  }
  __device__ void solve(int count) {
    for(int j=count-1;j>=0;--j) {
      for(int i=j+1;i<count;++i)g[j]-=r[i][j]*g[i];
      g[j]/=r[j][j];
    }
  }
};

template<bool peak=false>
__device__ double reduce(double x) {
  __shared__ double partial[threads/32];
  const int t=threadIdx.x, lane=t%32;
  for(int d=16;d;d/=2) {
    const double b=__shfl_down_sync(0xffffffffu,x,d);
    x=peak?fmax(x,b):x+b;
  }
  if(!lane)partial[t/32]=x;
  __syncthreads();
  if(t<32) {
    x=lane<threads/32?partial[lane]:0.;
    for(int d=16;d;d/=2) {
      const double b=__shfl_down_sync(0xffffffffu,x,d);
      x=peak?fmax(x,b):x+b;
    }
    if(!t)partial[0]=x;
  }
  __syncthreads();
  const double result=partial[0];
  __syncthreads();
  return result;
}

__device__ double dot(int n,const double* x,const double* y) {
  double sum=0.;
  for(int i=threadIdx.x;i<n;i+=threads)sum+=x[i]*y[i];
  return reduce(sum);
}

__device__ int shift(const Mesh& g,int j) {
  const int d=j<2 ? 1 : j<4 ? g.nx : g.nx*g.ny;
  return j%2?d:-d;
}

__device__ bool supported(const Mesh& g,int i,const PressureRow& a) {
  const int pos[]={i%g.nx,i/g.nx%g.ny,i/(g.nx*g.ny)};
  const int extent[]={g.nx,g.ny,g.nz};
  if(!(a.center>0. && isfinite(a.center) && isfinite(a.rhs)))return false;
  for(int j=0;j<6;++j) {
    if(!(a.link[j]>=0.f && isfinite(a.link[j])))return false;
    const int d=j/2;
    if(a.link[j] && (j%2?pos[d]+1==extent[d]:pos[d]==0))return false;
  }
  // This path is restricted to pressure storage, with no Neumann pin.
  return g.flag[g.owner(i)]!=1 || (a.fixed>0.f && isfinite(a.fixed));
}

__device__ double action(const Mesh& g,const PressureRow& a,int i,const double* x) {
  double sum=a.center*x[i];
  for(int j=0;j<6;++j)if(a.link[j])sum-=double(a.link[j])*x[i+shift(g,j)];
  return sum;
}

// Verify the same high and low FP32 increments used in the face update.
// A small Krylov norm alone does not certify the projected fields.
template<bool low>
__device__ double physical_action(const Mesh& g,const PressureRow& a,int i,const double* x) {
  auto part=[](double y){return low?float(y-float(y)):float(y);};
  const double center=part(x[i]);
  double result=double(a.fixed)*center;
  for(int j=0;j<6;++j)if(a.link[j])
    result+=double(a.link[j])*(center-part(x[i+shift(g,j)]));
  return result;
}

__global__ void cycle(Mesh g,const PressureRow* rows,Control control,float small,
                      PressureWork work,double* x,bool first) {
  __shared__ Hessenberg h;
  const int n=g.inside,t=threadIdx.x;
  PressureResult* report=work.result;
  double* v=work.vectors;
  double* z=v+(dimension+1)*n;
  if(!first && (report->valid || report->iterations>=control.limit ||
               !isfinite(report->relative)))return;
  if(!t && first)*report={CUDART_INF,0.f,0.f,0.f,0,false};
  double norm=0.,start=0.;
  bool bad=false;
  for(int i=t;i<n;i+=threads) {
    if(first) {
      bad|=!supported(g,i,rows[i]);
      v[i]=rows[i].rhs;x[i]=0.;
    }
    const float volume=fabsf(g.volume[g.owner(i)]);
    bad|=!(volume>small && isfinite(volume));
    norm+=rows[i].rhs*rows[i].rhs;
    start=fmax(start,double(fabsf(float(rows[i].rhs))/(volume+small)));
  }
  if(__syncthreads_or(bad))return;
  norm=sqrt(reduce(norm));
  start=reduce<true>(start);
  if(!isfinite(norm) || !isfinite(start))return;
  if(!t) {
    h.scale=norm;
    report->initial=float(start);
    if(norm==0.) {report->relative=0.;report->valid=true;}
  }
  if(norm==0.)return;
  const double beta=first?norm:sqrt(dot(n,v,v));
  if(!(beta>0.) || !isfinite(beta))return;
  if(!t)h.g[0]=beta;
  for(int i=t;i<n;i+=threads)v[i]/=beta;
  __syncthreads();

  int count=0;
  for(int k=0;k<dimension && report->iterations+unsigned(k)<control.limit;++k) {
    double* w=v+std::size_t(k+1)*n;
    for(int i=t;i<n;i+=threads)z[i]=w[i-n]/rows[i].center;
    __syncthreads();
    for(int i=t;i<n;i+=threads)w[i]=action(g,rows[i],i,z);
    __syncthreads();
    for(int j=0;j<=k;++j) {
      const double* u=v+std::size_t(j)*n;
      const double a=dot(n,w,u);
      if(!t)h.r[k][j]=a;
      for(int i=t;i<n;i+=threads)w[i]-=a*u[i];
      __syncthreads();
    }
    const double below=sqrt(dot(n,w,w));
    if(!t)h.column(k,below);
    __syncthreads();
    ++count;
    if(h.stop<0) {
      if(!t)report->relative=CUDART_INF;
      return;
    }
    if(h.stop)break;
    for(int i=t;i<n;i+=threads)w[i]/=below;
    __syncthreads();
  }
  if(!t)h.solve(count);
  __syncthreads();
  for(int i=t;i<n;i+=threads) {
    double sum=0.;
    for(int j=0;j<count;++j)sum+=h.g[j]*v[std::size_t(j)*n+i];
    x[i]+=sum/rows[i].center;
  }
  __syncthreads();
  double peak=0.,rounded=0.;
  for(int i=t;i<n;i+=threads) {
    const auto& a=rows[i];
    v[i]=a.rhs-action(g,a,i,x);
    const int p=g.owner(i);
    if(g.flag[p]!=1)continue;
    const float denom=fabsf(g.volume[p])+small;
    const double r=a.rhs-physical_action<false>(g,a,i,x);
    const double true_error=r-physical_action<true>(g,a,i,x);
    bad|=!isfinite(true_error);
    rounded=fmax(rounded,double(float(fabs(r)/denom)));
    peak=fmax(peak,double(fabsf(float(true_error))/denom));
  }
  if(__syncthreads_or(bad)) {
    if(!t)report->relative=CUDART_INF;
    return;
  }
  const double relative=sqrt(dot(n,v,v))/norm;
  peak=reduce<true>(peak);
  rounded=reduce<true>(rounded);
  if(!t) {
    report->iterations+=count;
    report->relative=relative;
    report->rounded=float(rounded)/fmaxf(control.scale,small);
    report->error=float(peak)/fmaxf(control.scale,small);
    report->valid=relative<=relative_goal && report->error<=control.tolerance;
  }
}

Mesh joined(const PressureGrid& a) {
  const Shape n=a.extent;
  return {n.x,n.y,n.z,n.compact(),n.inside(),n.full(),n.x+2,(n.x+2)*(n.y+2),
          n.levels(),nullptr,nullptr,a.flag,a.volume};
}

__global__ void multiply(Mesh g,const PressureRow* rows,const double* x,double* y) {
  const int i=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(i<g.inside)y[i]=action(g,rows[i],i,x);
}

bool launch(Mesh grid,cudaStream_t stream,const PressureRow* rows,Control c,float small,
                    PressureWork work,double* solution) {
  if(!rows || !work.result || !work.vectors || !solution || !c.limit ||
     !(c.scale>0.f && c.tolerance>=0.f && small>0.f) ||
     !std::isfinite(c.scale) || !std::isfinite(c.tolerance) || !std::isfinite(small))return false;
  if(!stream || work.size<pressure_workspace(grid.inside))return false;
  for(unsigned i=0;i<1+(c.limit-1)/dimension;++i) {
    cycle<<<1,threads,0,stream>>>(grid,rows,c,small,work,solution,i==0);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return true;
}
}  // namespace

std::size_t pressure_workspace(int n) noexcept {
  return n>0 ? std::size_t(n)*(dimension+2) : 0;
}

bool solve_pressure(Resident& run,const PressureRow* rows,Control c,float small,
                    PressureWork work,double* solution) {
  const auto w=view(run).work;
  return launch(w.grid,w.stream,rows,c,small,work,solution);
}

bool pressure_action(PressureGrid a,const double* x,double* y) {
  if(!a.stream || !x || !y || x==y || !a.rows || !a.cell)return false;
  const auto g=joined(a);
  multiply<<<1+(g.inside-1)/threads,threads,0,a.stream>>>(g,a.rows,x,y);
  return cudaGetLastError()==cudaSuccess;
}

bool solve_pressure(PressureGrid a,Control c,float small,PressureWork work,double* x) {
  return launch(joined(a),a.stream,a.rows,c,small,work,x);
}
}  // namespace hundun::detail::device
