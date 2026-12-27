// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

// Shared by the single-partition and coupled transport kernels.
#include "device_state.cuh"
#include "linsys_bicgstab_detail.hpp"

namespace hundun::detail::device {
namespace {

constexpr int threads=256;
constexpr unsigned active=2;

struct Vectors {
  float *r,*shadow,*p,*v,*s,*t,*best;
  __device__ Vectors(float* base,int n) : Vectors(base,n,int(blockIdx.x)) {}
  __device__ Vectors(float* base,int n,int lane) {
    r=base+std::size_t(lane)*7*n;
    shadow=r+n; p=shadow+n; v=p+n; s=v+n; t=s+n; best=t+n;
  }
};

__device__ float maximum(float peak,float* scratch) {
  const int t=threadIdx.x;
  scratch[t]=peak;
  __syncthreads();
  for(int dx=threads/2;dx>0;dx/=2) {
    if(t<dx)scratch[t]=fmaxf(scratch[t],scratch[t+dx]);
    __syncthreads();
  }
  const float result=scratch[0];
  __syncthreads();
  return result;
}

// Load and multiply cooperatively. Accumulate in the host's single precision
// k,j,i order. The second dot, when requested, shares the same row reads.
template<bool pair=false>
__device__ float dot(const Mesh& grid,const float* x,const float* y,
                     float* scratch,float* square=nullptr) {
  float sum=0.f;
  [[maybe_unused]] float sq=0.f;
  const int t=threadIdx.x;
  for(int begin=0;begin<grid.inside;begin+=threads) {
    const int n=min(threads,grid.inside-begin);
    if(t<n) {
      const int q=grid.row(begin+t);
      scratch[t]=x[q]*y[q];
      if constexpr(pair)scratch[threads+t]=x[q]*x[q];
    }
    __syncthreads();
    if(!t) {
      for(int j=0;j<n;++j) {
        sum+=scratch[j];
        if constexpr(pair)sq+=scratch[threads+j];
      }
    }
    __syncthreads();
  }
  if(!t) {
    scratch[0]=sum;
    if constexpr(pair)scratch[1]=sq;
  }
  __syncthreads();
  sum=scratch[0];
  if constexpr(pair)*square=scratch[1];
  __syncthreads();
  return sum;
}

__device__ float defect(const PdfRow& m,const float* x,int q,int sy,int sz,float rhs) {
  return m.zp*x[q+sz]+m.zm*x[q-sz]+m.xp*x[q+1]+m.xm*x[q-1]
        +m.yp*x[q+sy]+m.ym*x[q-sy]-m.center*x[q]+rhs;
}

__device__ bool factor_local(const Mesh& g,const PdfRow* rows,float* d,float small) {
  const int sy=g.sy,sz=g.sz;
  for(int q=threadIdx.x;q<g.n;q+=threads)d[q]=0.f;
  __syncthreads();
  for(int l=0;l<g.levels;++l) {
    bool bad=false;
    for(int i=g.offset[l]+threadIdx.x;i<g.offset[l+1];i+=threads) {
      const int q=g.order[i];
      const auto& m=rows[q];
      float pivot=m.center;
      if(d[q-sy])pivot-=d[q-sy]*m.ym*rows[q-sy].yp;
      if(d[q-1])pivot-=d[q-1]*m.xm*rows[q-1].xp;
      if(d[q-sz])pivot-=d[q-sz]*m.zm*rows[q-sz].zp;
      if(pivot>0.f)d[q]=1.f/pivot;
      bad|=!(d[q]>0.f && isfinite(d[q]+small));
    }
    if(__syncthreads_or(bad))return false;
  }
  return true;
}

// Leave every off-partition coupling out of the triangular solve.
// Caller must zero correction halos before reuse, then exchange before SpMV.
__device__ void substitute(const Mesh& g,const PdfRow* rows,const float* d,
                           const float* input,float* s,float small) {
  const int sy=g.sy,sz=g.sz;
  // The correction is zero on all physical ghosts. The forward sweep
  // overwrites each interior point before it can be used by its successors.
  for(int l=0;l<g.levels;++l) {
    for(int i=g.offset[l]+threadIdx.x;i<g.offset[l+1];i+=threads) {
      const int q=g.order[i];
      const auto& m=rows[q];
      s[q]=(input[q]+m.ym*s[q-sy]+m.xm*s[q-1]+m.zm*s[q-sz])*d[q];
    }
    __syncthreads();
  }
  for(int l=g.levels-1;l>=0;--l) {
    for(int i=g.offset[l]+threadIdx.x;i<g.offset[l+1];i+=threads) {
      const int q=g.order[i];
      const auto& m=rows[q];
      const float v=s[q]/(d[q]+small);
      s[q]=(v+m.yp*s[q+sy]+m.xp*s[q+1]+m.zp*s[q+sz])*d[q];
    }
    __syncthreads();
  }
}

__device__ float action(const PdfRow& m,const float* s,int q,int sy,int sz) {
  return m.center*s[q]-m.yp*s[q+sy]-m.ym*s[q-sy]
             -m.xp*s[q+1]-m.xm*s[q-1]-m.zp*s[q+sz]-m.zm*s[q-sz];
}

}  // namespace
}  // namespace hundun::detail::device
