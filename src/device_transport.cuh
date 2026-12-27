// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_krylov.cuh"

// Private to device_cuda.cu. One block advances each right hand side.
// Within a block all scalar decisions are uniform across the threads.
namespace hundun::detail::device {
namespace {

// Independent of the Krylov recurrence, including an accepted best iterate.
__global__ void residual(Mesh g,const PdfRow* rows,const float* other,
                         const float* value,float* result) {
  __shared__ float scratch[threads];
  const int lane=blockIdx.x;
  const float* x=value+lane*g.n;
  float peak=0.f;
  for(int i=threadIdx.x;i<g.inside;i+=threads) {
    const int q=g.row(i);
    const float rhs=lane ? other[(lane-1)*g.n+q] : rows[q].rhs;
    const float r=defect(rows[q],x,q,g.sy,g.sz,rhs);
    peak=isfinite(r) ? fmaxf(peak,fabsf(r)) : CUDART_INF_F;
  }
  const float norm=maximum(peak,scratch);
  if(!threadIdx.x)result[lane]=norm;
}

__global__ void initialize(Mesh g,Batch batch,const PdfRow* rows,const float* other,
                           const float* value,float* work,Answer* result) {
  __shared__ float scratch[threads];
  const int lane=blockIdx.x, sy=g.sy,sz=g.sz;
  const float* x=value+lane*g.n;
  Vectors a(work,g.n);
  const auto control=batch.control[lane];
  float peak=0.f;
  for(int q=threadIdx.x;q<g.n;q+=threads)a.s[q]=0.f;
  for(int i=threadIdx.x;i<g.inside;i+=threads) {
    const int q=g.row(i);
    const auto& m=rows[q];
    const float rhs=lane ? other[(lane-1)*g.n+q] : m.rhs;
    const float r=defect(m,x,q,sy,sz,rhs);
    a.r[q]=a.shadow[q]=r;
    a.p[q]=a.v[q]=0.f;
    a.best[q]=x[q];
    peak=isfinite(r) ? fmaxf(peak,fabsf(r)) : CUDART_INF_F;
  }
  const float initial=maximum(peak,scratch);
  if(!threadIdx.x) {
    const float error=initial/control.scale;
    const unsigned state=!isfinite(error) ? 0u : error<control.tolerance ? 1u : active;
    result[lane]={initial,error,0,state};
  }
}

__global__ void factor(Mesh g,Batch batch,const PdfRow* rows,float* d,Answer* result) {
  bool needed=false;
  for(int j=0;j<batch.count;++j)needed|=result[j].valid==active;
  if(!needed)return;
  if(!factor_local(g,rows,d,batch.small) && !threadIdx.x)
    for(int j=0;j<batch.count;++j)result[j].valid=0;
}

__device__ void apply(const Mesh& g,const PdfRow* rows,const float* d,
                      const float* input,float* s,float* output,float small) {
  substitute(g,rows,d,input,s,small);
  for(int i=threadIdx.x;i<g.inside;i+=threads) {
    const int q=g.row(i);
    output[q]=action(rows[q],s,q,g.sy,g.sz);
  }
}

__device__ void reject(Answer* answer,Answer result) {
  result.valid=0;
  if(!threadIdx.x)answer[blockIdx.x]=result;
}

__global__ void iterate(Mesh g,Batch batch,const PdfRow* rows,const float* d,
                        float* value,float* work,Answer* answer) {
  const int lane=blockIdx.x;
  Answer result=answer[lane];
  // The equality case can finish without entering the iteration loop.
  // Every warp must finish reading the status before thread zero commits.
  __syncthreads();
  if(result.valid!=active)return;
  const auto ctl=batch.control[lane];
  __shared__ float scratch[2*threads];
  Vectors a(work,g.n);
  float* x=value+lane*g.n;
  float minimum=result.initial, rho=1.f,alpha=1.f,omega=1.f;
  // Never publish an incomplete or failed iterate as valid.
  while(result.error>ctl.tolerance && result.iterations<ctl.limit) {
    ++result.iterations;
    const float denom=omega*rho;
    if(denom==0.f || !isfinite(denom))return reject(answer,result);
    const float ratio=alpha/denom;
    rho=dot(g,a.shadow,a.r,scratch);
    const float beta=rho*ratio;
    if(rho==0.f || !isfinite(beta))return reject(answer,result);
    for(int i=threadIdx.x;i<g.inside;i+=threads) {
      const int q=g.row(i);
      a.p[q]=a.r[q]+beta*(a.p[q]-omega*a.v[q]);
    }
    __syncthreads();
    apply(g,rows,d,a.p,a.s,a.v,batch.small);
    const float projection=dot(g,a.shadow,a.v,scratch);
    if(projection==0.f || !isfinite(projection))return reject(answer,result);
    alpha=rho/projection;
    if(!isfinite(alpha))return reject(answer,result);
    for(int i=threadIdx.x;i<g.inside;i+=threads) {
      const int q=g.row(i);
      x[q]+=alpha*a.s[q];
      a.r[q]-=alpha*a.v[q];
    }
    __syncthreads();
    apply(g,rows,d,a.r,a.s,a.t,batch.small);
    float tt=0.f;
    const float tr=dot<true>(g,a.t,a.r,scratch,&tt);
    if(!isfinite(tt) || !isfinite(tr))return reject(answer,result);
    omega=tt<=batch.small || fabsf(tr)>2.f*fabsf(tt) ? 1.f : tr/tt;
    float peak=0.f;
    for(int i=threadIdx.x;i<g.inside;i+=threads) {
      const int q=g.row(i);
      x[q]+=omega*a.s[q];
      a.r[q]-=omega*a.t[q];
      peak=isfinite(x[q]) && isfinite(a.r[q]) ? fmaxf(peak,fabsf(a.r[q])) : CUDART_INF_F;
    }
    const float norm=maximum(peak,scratch);
    result.error=norm/ctl.scale;
    if(!isfinite(result.error))return reject(answer,result);
    if(batch.allow_best && norm<minimum) {
      minimum=norm;
      for(int i=threadIdx.x;i<g.inside;i+=threads) {
        const int q=g.row(i);
        a.best[q]=x[q];
      }
    }
  }
  if(result.error>ctl.tolerance) {
    if(!batch.allow_best)return reject(answer,result);
    for(int i=threadIdx.x;i<g.inside;i+=threads) {
      const int q=g.row(i);
      x[q]=a.best[q];
    }
    result.error=minimum/ctl.scale;
  }
  result.valid=1;
  if(!threadIdx.x)answer[lane]=result;
}
}  // namespace
}  // namespace hundun::detail::device
