// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include <math_constants.h>

#include "device_pdf_detail.hpp"
#include "device_state.cuh"
#include "device_domain.cuh"
#include "linsys_bicgstab_detail.hpp"

#include <cmath>

namespace hundun::detail::device {
namespace {

constexpr int kThreads=128;

struct Cell {
  int i,j,k;
  __device__ int patch(const Mesh& g,int d,int side) const {
    if(d==0)return i==side*(g.nx-1) ? side*g.ny*g.nz+j+g.ny*k : -1;
    if(d==1)return j==side*(g.ny-1) ? 2*g.ny*g.nz+side*g.nz*g.nx+k+g.nz*i : -1;
    return k==side*(g.nz-1) ? 2*(g.ny*g.nz+g.nz*g.nx)+side*g.nx*g.ny+i+g.nx*j : -1;
  }
};

__device__ Cell position(const Mesh& g,int cell) {
  return {cell%g.nx,cell/g.nx%g.ny,cell/(g.nx*g.ny)};
}

__device__ int stride(const Mesh& g,int d) {
  return d==0 ? 1 : d==1 ? g.nx+4 : (g.nx+4)*(g.ny+4);
}

__device__ float diffusivity(const PdfTransport& a,int p) {
  return a.turbulent[p]/.70f+a.molecular[p]/.70f;
}

__global__ void prepare_diffusion(Mesh g,PdfTransport a,PdfScratch scratch) {
  const int p=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(p<g.full)scratch.gamma[p]=diffusivity(a,p);
  if(scratch.beta && p<g.inside) {
    const int cell=g.owner(p);
    const float area=powf(fabsf(g.volume[cell]),2.f/3.f);
    scratch.beta[cell]=.5f*((a.turbulent[cell]+a.molecular[cell])/area)*a.cd;
  }
}

__global__ void mask_ghosts(Mesh g,const int* marker,float* gamma) {
  const int cell=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(cell>=g.inside)return;
  const int p=g.owner(cell);
  const auto pos=position(g,cell);
  for(int d=0;d<3;++d) {
    const int lo=pos.patch(g,d,0),hi=pos.patch(g,d,1),s=stride(g,d);
    if(lo>=0 && marker[lo]!=-100)gamma[p-s]=0.f;
    if(hi>=0 && marker[hi]!=-100)gamma[p+s]=0.f;
  }
}

__device__ float distance(const PdfTransport& a,int p,int s) {
  const auto *x=a.axis[0].coordinate,*y=a.axis[1].coordinate,*z=a.axis[2].coordinate;
  const float dx=x[p+s]-x[p],dy=y[p+s]-y[p],dz=z[p+s]-z[p];
  return sqrtf(dx*dx+dy*dy+dz*dz);
}

// Metric/volume belong to the low cell. Flux belongs to the high one.
// TVD uses unmasked coefficients, even beside a physical boundary.
__device__ float tvd_face(const Mesh& g,const PdfTransport& a,const float* values,const float* shared,
                          int d,int s,int p,float flux,bool low,bool high) {
  const auto& axis=a.axis[d];
  const float w=axis.weight[p];
  // The cross-diffusion copy is masked only on physical ghosts. Use
  // unmasked values there, and the exchanged coefficient at a rank cut.
  const float ga=shared && !low ? shared[p] : diffusivity(a,p);
  const float gb=shared && !high ? shared[p+s] : diffusivity(a,p+s);
  const bool open=a.fluid[p]>=.5f,next=a.fluid[p+s]>=.5f;
  float gamma=w*ga+(1.f-w)*gb;
  if(open!=next)gamma=open ? ga : gb;
  gamma=fmaxf(0.f,gamma);
  const bool left=flux*g.volume[p]>0.f && open && next && a.fluid[p+2*s]>=.5f;
  const float scale=(left ? 1.f-w : w)*fabsf(flux)/axis.metric[d][p];
  if(scale<=gamma)return gamma;
  if(left ? low : high)return scale;
  const float ds=distance(a,left ? p-s : p+s,s);
  if(ds==0.f)return scale;
  const float dx=distance(a,p,s);
  #pragma unroll
  for(int lane=0;lane<width;++lane) {
    const auto* q=values+lane*g.full+p;
    const float center=(q[s]-q[0])/dx;
    const float outer=(left ? q[0]-q[-s] : q[2*s]-q[s])/ds;
    const float eps=fmaxf(a.small,a.epsilon*fmaxf(fabsf(center),fabsf(outer)));
    const float ratio=outer/(center+copysignf(eps,center));
    const float limit=1.f-fminf(1.f,fmaxf(0.f,2.f*ratio));
    gamma=fmaxf(gamma,scale*limit);
  }
  return gamma;
}

__global__ void update_faces(Mesh g,PdfTransport a,const float* values,
                             const float* flux,const float* shared,float* face) {
  const int cell=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(cell>=g.inside)return;
  const int d=int(blockIdx.y),s=stride(g,d),p=g.owner(cell);
  const auto pos=position(g,cell);
  const int lo=pos.patch(g,d,0),hi=pos.patch(g,d,1);
  flux+=d*g.full;
  face+=d*g.full;
  if(lo>=0)
    face[p-s]=tvd_face(g,a,values,shared,d,s,p-s,flux[p],a.marker[lo]!=-100,false);
  face[p]=tvd_face(g,a,values,shared,d,s,p,flux[p+s],false,hi>=0 && a.marker[hi]!=-100);
}

__device__ float transverse(const Mesh& g,const PdfDirection& axis,const float* gamma,
                            const float* q,int d,int s,int p) {
  const float w=axis.weight[p];
  const float diffus=w*gamma[p]+(1.f-w)*gamma[p+s];
  float sum=0.f;
  for(int t=0;t<3;++t) {
    if(t==d)continue;
    const int r=stride(g,t);
    const float slope=.25f*(q[p+r]+q[p+s+r]-q[p-r]-q[p+s-r]);
    sum+=(axis.metric[t][p]*diffus)*slope;
  }
  return sum;
}

__global__ void build_rows(Workspace work,PdfTransport a,PdfScratch scratch,
                           const float* values,const float* density,const float* flux,
                           int field,int slots) {
  const auto& g=work.grid;
  const int cell=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(cell>=g.inside)return;
  const int p=g.owner(cell),q=g.row(cell),offset=field*width;
  const auto pos=position(g,cell);
  float rhs[width]{},link[6];
  #pragma unroll
  for(int d=0;d<3;++d) {
    const int s=stride(g,d);
    const auto& axis=a.axis[d];
    const float *face=scratch.face+d*g.full,*mass=flux+d*g.full;
    const float lo=axis.metric[d][p-s]*face[p-s],hi=axis.metric[d][p]*face[p];
    link[2*d]=(lo+axis.weight[p-s]*mass[p])/g.volume[p];
    link[2*d+1]=(hi-(1.f-axis.weight[p])*mass[p+s])/g.volume[p];
    #pragma unroll
    for(int lane=0;lane<width;++lane) {
      const auto* x=values+lane*g.full;
      const float plus=transverse(g,axis,scratch.gamma,x,d,s,p);
      const float minus=transverse(g,axis,scratch.gamma,x,d,s,p-s);
      rhs[lane]+=(plus-minus)/g.volume[p];
    }
  }
  float center=link[1]+link[0]+link[3]+link[2]+link[5]+link[4];
  bool valid=true;
  if(field) {
    #pragma unroll
    for(int lane=0;lane<width;++lane) {
      const float source=a.source[(offset+lane)*g.full+p];
      if(!isfinite(source))valid=false;
      rhs[lane]+=source;
    }
  }

  // Apply physical boundaries in CPU corner order, then immersed faces.
  // The pressure outlets retain their ghost link. Do not replace a ghost
  // by its owner when the upstream boundary computation chose a backflow.
  #pragma unroll
  for(int side=0;side<2;++side) {
    #pragma unroll
    for(int d=0;d<3;++d) {
      const int at=pos.patch(g,d,side);
      if(at<0)continue;
      const int marker=a.marker[at],k=2*d+side;
      if(marker==-100 || marker==-6 || marker==-60)continue;
      if(marker==-1) {
        #pragma unroll
        for(int lane=0;lane<width;++lane) {
          const float value=a.prescribed[at*slots+offset+lane];
          if(!isfinite(value))valid=false;
          rhs[lane]+=link[k]*value;
        }
      } else if(marker==-2 || marker==-3 || marker==-5)center-=link[k];
      else valid=false;
      link[k]=0.f;
    }
  }
  const bool open=a.fluid[p]>=.5f;
  if(!open || (a.inlet && a.inlet[p])) {
    center=open ? 0.f : 1.f;
    for(auto& v:link)v=0.f;
    for(auto& b:rhs)b=0.f;
  } else {
    #pragma unroll
    for(int k=0;k<6;++k) {
      const int d=k/2,side=k%2,at=pos.patch(g,d,side);
      const int other=p+(side ? 1 : -1)*stride(g,d);
      if((at<0 || a.marker[at]==-100) && !(a.fluid[other]>=.5f)) {
        center-=link[k];
        link[k]=0.f;
      }
    }
  }
  const float rate=density[p]/a.dt;
  center=valid ? center+rate : CUDART_NAN_F;
  // Both auxiliary passes are complete before any physical field.
  // All eight equations share the IEM sink, with distinct mean values.
  const bool iem=field!=0 && scratch.beta;
  const float beta=iem ? scratch.beta[p] : 0.f;
  if(iem)center+=beta;
  const float* mean=values-offset*g.full;
  #pragma unroll
  for(int lane=0;lane<width;++lane) {
    rhs[lane]+=rate*a.history[(offset+lane)*g.full+p];
    if(iem)rhs[lane]+=beta*mean[lane*g.full+p];
    if(lane)work.rhs[(lane-1)*g.n+q]=rhs[lane];
  }
  work.rows[q]={center,link[0],link[1],link[2],link[3],link[4],link[5],rhs[0]};
}

// Copy the state after the inlet update, not the previous accepted image.
// Only one halo of field zero comes from the saved mean. The limiter
// still reads the untouched second halo on its first pass.
__global__ void save_past(Mesh g,float* values,const float* mean,float* history,float* source) {
  const int p=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(p>=g.full)return;
  const int slot=int(blockIdx.y),q=p+slot*g.full;
  if(slot<width) {
    const int i=p%(g.nx+4),j=p/(g.nx+4)%(g.ny+4),k=p/((g.nx+4)*(g.ny+4));
    if(i>0 && i<g.nx+3 && j>0 && j<g.ny+3 && k>0 && k<g.nz+3)
      values[q]=mean[p*width+slot];
  }
  history[q]=values[q];
  source[q]=0.f;
}

// One block reduces each physical scalar. Extrema include owners at
// external patches, before masking their stochastic increments.
__global__ void source_bounds(Mesh g,const float* values,float* bounds) {
  __shared__ float lo[kThreads],hi[kThreads];
  const int c=int(blockIdx.x),t=int(threadIdx.x);
  const float* x=values+(c+width)*g.full;
  float low=CUDART_INF_F,high=-CUDART_INF_F;
  for(int cell=t;cell<g.inside;cell+=kThreads) {
    const int p=g.owner(cell);
    if(g.flag[p]!=1)continue;
    low=fminf(low,x[p]);
    high=fmaxf(high,x[p]);
  }
  lo[t]=low;
  hi[t]=high;
  __syncthreads();
  for(int s=kThreads/2;s>0;s/=2) {
    if(t<s) {
      lo[t]=fminf(lo[t],lo[t+s]);
      hi[t]=fmaxf(hi[t],hi[t+s]);
    }
    __syncthreads();
  }
  if(t==0) {
    bounds[2*c]=c%width==width-1 ? lo[0] : fmaxf(0.f,lo[0]);
    bounds[2*c+1]=hi[0];
  }
}

// Species lower bounds commute with the minimum over ranks. Enthalpy
// remains signed. Every subsequent stochastic stencil reads the same pair.
__global__ void combine_bounds(float* limits,const float* local,int physical) {
  const int c=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(c>=physical)return;
  limits[2*c]=fminf(limits[2*c],local[2*c]);
  limits[2*c+1]=fmaxf(limits[2*c+1],local[2*c+1]);
}

__device__ float3 tangent(const PdfTransport& a,int p,int s) {
  const float *x=a.axis[0].coordinate,*y=a.axis[1].coordinate,*z=a.axis[2].coordinate;
  return {.5f*(x[p+s]-x[p-s]),.5f*(y[p+s]-y[p-s]),.5f*(z[p+s]-z[p-s])};
}

__device__ float delta(const Mesh& g,const float* value,int p,int s) {
  if(g.flag[p-s]!=1 || g.flag[p+s]!=1)return 0.f;
  return .5f*(value[p+s]-value[p-s]);
}

// Shared limiter on the eight increments of one realization. Neither
// a physical patch nor an immersed solid consumes a random increment.
__global__ void stochastic_rhs(Mesh g,PdfTransport a,const float* density,const float* signs,
                                const float* bounds,int fields,bool baseline,float resolution) {
  const int cell=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(cell>=g.inside)return;
  const int p=g.owner(cell),f=int(blockIdx.y);
  if(g.flag[p]!=1)return;
  bool masked=a.fluid[p]!=1.f;
  const auto pos=position(g,cell);
  for(int d=0;d<3;++d) {
    const int lo=pos.patch(g,d,0),hi=pos.patch(g,d,1);
    if((lo>=0 && a.marker[lo]!=-100) || (hi>=0 && a.marker[hi]!=-100))masked=true;
  }
  const int sy=stride(g,1),sz=stride(g,2);
  const auto i=tangent(a,p,1),j=tangent(a,p,sy),k=tangent(a,p,sz);
  const float xx=j.y*k.z-k.y*j.z,yx=i.y*k.z-k.y*i.z,zx=i.y*j.z-j.y*i.z;
  const float xy=j.x*k.z-k.x*j.z,yy=i.x*k.z-k.x*i.z,zy=i.x*j.z-j.x*i.z;
  const float xz=j.x*k.y-k.x*j.y,yz=i.x*k.y-k.x*i.y,zz=i.x*j.y-j.x*i.y;
  const float det=i.x*xx-j.x*yx+k.x*zx;
  const float rho=density[p],scale=a.dt/rho;
  const float gamma=baseline ? a.turbulent[p]/.5f+a.molecular[p]/.7f
                             : (a.turbulent[p]+a.molecular[p])/.7f;
  const float speed=sqrtf(2.f*gamma/(rho*a.dt));
  const float u=rho*signs[f]*speed,v=rho*signs[fields+f]*speed,w=rho*signs[2*fields+f]*speed;
  float rhs[width],factor=1.f;
  bool local=false,valid=true;
  #pragma unroll
  for(int lane=0;lane<width;++lane) {
    const int c=f*width+lane;
    const float* q=a.history+(c+width)*g.full;
    const float di=delta(g,q,p,1),dj=delta(g,q,p,sy),dk=delta(g,q,p,sz);
    const float gx=di*(xx/det)-dj*(yx/det)+dk*(zx/det);
    const float gy=dj*(yy/det)-di*(xy/det)-dk*(zy/det);
    const float gz=di*(xz/det)-dj*(yz/det)+dk*(zz/det);
    rhs[lane]=u*gx+v*gy+w*gz;
    const float x=q[p],inc=scale*rhs[lane],lo=bounds[2*c],hi=bounds[2*c+1];
    if(!isfinite(inc))valid=false;
    if(inc>0.f && x+inc>hi)
      factor=fminf(factor,fmaxf(0.f,(hi-x)/inc));
    else if(inc<0.f && x+inc<lo) {
      if(resolution>0.f && lane+1<width && x<resolution) {
        local=true;
        factor=fminf(factor,(resolution-lo)/(-inc));
      } else factor=fminf(factor,fmaxf(0.f,(lo-x)/inc));
    }
  }
  #pragma unroll
  for(int lane=0;lane<width;++lane) {
    const int c=f*width+lane,q=p+(c+width)*g.full;
    const float lo=bounds[2*c],x=a.history[q];
    float y=masked ? 0.f : factor*rhs[lane];
    if(local && lane+1<width && y<0.f && x<resolution && x+scale*y<lo) {
      y=fminf(0.f,(lo-x)/scale);
      if(x+scale*y<lo)y=nextafterf(y,0.f);
    }
    // A masked patch must not hide a nonfinite increment. Propagate the
    // failure through the diagonal check in the resident linear solve.
    a.source[q]=valid ? y : CUDART_NAN_F;
  }
}

bool supported(const Step& step,const PdfTransport& a,PdfScratch scratch) {
  if(!step.trial.f || step.layout.species+1!=width ||
     (step.layout.tcr ? (a.cd!=0.f || scratch.beta)
                      : !(a.cd>0.f && std::isfinite(a.cd) && scratch.beta)) ||
     !a.molecular || !a.turbulent || !a.fluid || !a.marker || !a.prescribed ||
     !a.history || !a.source || !scratch.gamma || !scratch.face ||
     !(a.dt>0.f && std::isfinite(a.dt)) || !(a.small>=0.f && std::isfinite(a.small)) ||
     !(a.epsilon>=0.f && std::isfinite(a.epsilon)))return false;
  for(const auto& axis:a.axis) {
    if(!axis.coordinate || !axis.weight)return false;
    for(auto v:axis.metric)if(!v)return false;
  }
  return true;
}

bool save_sources(const Step& step,const PdfTransport& input,PdfScratch scratch,float resolution) {
  if(!supported(step,input,scratch) || !(resolution>=0.f && std::isfinite(resolution)))return false;
  const auto& w=step.work;
  const auto g=w.grid;
  const int fields=step.layout.fields,physical=width*fields;
  if(physical+width>65535 || 2*physical>3*g.full)return false;
  float* values=step.trial.f+step.layout.flow*g.full;
  const dim3 planes((g.full+kThreads-1)/kThreads,physical+width);
  save_past<<<planes,kThreads,0,w.stream>>>(g,values,step.trial.mean,input.history,input.source);
  if(cudaGetLastError()!=cudaSuccess)return false;
  // TVD will overwrite this temporary reduction space on the first sweep.
  source_bounds<<<physical,kThreads,0,w.stream>>>(g,values,scratch.face);
  return cudaGetLastError()==cudaSuccess;
}

bool apply_sources(const Step& step,const PdfTransport& input,const float* limits,
                   bool baseline,float resolution) {
  const auto& w=step.work;
  const auto g=w.grid;
  const int fields=step.layout.fields;
  const dim3 cells((g.inside+kThreads-1)/kThreads,fields);
  stochastic_rhs<<<cells,kThreads,0,w.stream>>>(g,input,step.trial.rho,step.trial.noise,
                                              limits,fields,baseline,resolution);
  return cudaGetLastError()==cudaSuccess;
}

}  // namespace

bool seed_pdf(Resident& run,const PdfTransport& input,PdfScratch scratch,bool baseline,float resolution) {
  const auto step=view(run);
  return save_sources(step,input,scratch,resolution) &&
         apply_sources(step,input,scratch.face,baseline,resolution);
}

bool seed_fields(Domain& d) {
  if(!d.linear || d.tiles.empty() || !d.tiles.front().gas)return false;
  float* limits=nullptr;
  constexpr int physical=4*width;
  const auto& common=*d.tiles.front().gas;
  for(const auto& tile:d.tiles) {
    const auto s=view(*tile.run);
    if(!tile.gas || !s.trial.noise || !s.trial.mean || s.layout.fields!=4 ||
       s.layout.flow!=6 || s.layout.slots<6+width+physical)return false;
    const auto& gas=*tile.gas;
    if(gas.baseline!=common.baseline || gas.resolution!=common.resolution ||
       gas.input.dt!=common.input.dt || gas.input.cd!=common.input.cd ||
       gas.input.small!=common.input.small || gas.input.epsilon!=common.input.epsilon)return false;
    for(int j=0;j<physical+width;++j) {
      if(gas.lanes[j].tolerance!=common.lanes[j].tolerance ||
         gas.lanes[j].limit!=common.lanes[j].limit)return false;
    }
    if(!save_sources(s,gas.input,gas.scratch,gas.resolution))return false;
    if(!limits)limits=gas.scratch.face;
    else {
      combine_bounds<<<1,physical,0,d.stream>>>(limits,gas.scratch.face,physical);
      if(cudaGetLastError()!=cudaSuccess)return false;
    }
  }
  // Owner gradients depend only on the incoming one-layer state.
  // The CPU exchange of gradient ghosts does not affect these increments.
  for(const auto& tile:d.tiles) {
    const auto& gas=*tile.gas;
    if(!apply_sources(view(*tile.run),gas.input,limits,gas.baseline,gas.resolution))return false;
  }
  return true;
}

bool prepare_pdf(Resident& run,const PdfTransport& input,PdfScratch scratch) {
  const auto step=view(run);
  if(!supported(step,input,scratch))return false;
  const auto& w=step.work;
  const auto g=w.grid;
  prepare_diffusion<<<(g.full+kThreads-1)/kThreads,kThreads,0,w.stream>>>(g,input,scratch);
  if(cudaGetLastError()!=cudaSuccess)return false;
  mask_ghosts<<<(g.inside+kThreads-1)/kThreads,kThreads,0,w.stream>>>(g,input.marker,scratch.gamma);
  return cudaGetLastError()==cudaSuccess;
}

namespace {

bool faces_for(const Step& step,const PdfTransport& input,PdfScratch scratch,int field,
               const float* shared) {
  if(!supported(step,input,scratch) || field<0 || field>step.layout.fields)return false;
  const auto& w=step.work;
  const int blocks=(w.grid.inside+kThreads-1)/kThreads;
  const float* values=step.trial.f+(step.layout.flow+field*width)*w.grid.full;
  update_faces<<<dim3(blocks,3),kThreads,0,w.stream>>>(w.grid,input,values,step.trial.face,
                                                       shared,scratch.face);
  return cudaGetLastError()==cudaSuccess;
}

bool rows_for(const Step& step,const PdfTransport& input,PdfScratch scratch,int field) {
  const auto& w=step.work;
  const int blocks=(w.grid.inside+kThreads-1)/kThreads;
  const float* values=step.trial.f+(step.layout.flow+field*width)*w.grid.full;
  build_rows<<<blocks,kThreads,0,w.stream>>>(w,input,scratch,values,step.trial.rho,
                                           step.trial.face,field,(step.layout.fields+1)*width);
  return cudaGetLastError()==cudaSuccess;
}

}  // namespace

bool assemble_pdf(Resident& run,const PdfTransport& input,PdfScratch scratch,int field) {
  const auto step=view(run);
  return faces_for(step,input,scratch,field,nullptr) && rows_for(step,input,scratch,field);
}

bool transport_fields(Domain& d,StepLog& log,bool (*stop)()) {
  if(!d.linear || d.tiles.empty() || log.batches || (stop && stop()))return false;
  log.phase=Phase::pdf;
  for(const auto& tile:d.tiles) {
    if(!tile.gas)return false;
    const auto& gas=*tile.gas;
    if(!prepare_pdf(*tile.run,gas.input,gas.scratch))return false;
  }
  if(!halo(d,[](const Tile& t,Step){return t.gas->scratch.gamma;}))return false;
  const auto& gas=*d.tiles.front().gas;
  for(int field=0;field<=4;++field) {
    Batch batch{};
    batch.count=width;
    batch.allow_best=field==0;
    batch.small=gas.input.small;
    const int first=6+field*width;
    for(int lane=0;lane<width;++lane) {
      batch.control[lane]=gas.lanes[field*width+lane];
      batch.control[lane].scale=log.control.scale[first+lane];
    }
    for(int pass=0;pass<2;++pass) {
      // Field zero was reset from the mean over one halo. A physical
      // first sweep still sees the prior thermal stage's two layers.
      if((!field || pass) && !halo(d,[first](const Tile&,Step s) {
          return s.trial.f+first*s.work.grid.full;
        },width,2))return false;
      for(const auto& tile:d.tiles) {
        const auto& t=*tile.gas;
        if(!faces_for(view(*tile.run),t.input,t.scratch,field,t.scratch.gamma))return false;
      }
      if(!halo(d,[](const Tile& t,Step){return t.gas->scratch.face;},3))return false;
      for(const auto& tile:d.tiles) {
        const auto& t=*tile.gas;
        if(!rows_for(view(*tile.run),t.input,t.scratch,field))return false;
      }
      if(!solve_fields(d,batch,first,log.pdf[log.batches]))return false;
      ++log.batches;
      if(stop && stop())return false;
    }
  }
  return true;
}

}  // namespace hundun::detail::device
