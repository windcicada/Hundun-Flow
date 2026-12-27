// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>

#include "device_predict_detail.hpp"
#include "device_domain.cuh"
#include "device_setup_detail.hpp"

#include <cmath>

namespace hundun::detail::device {
namespace {

constexpr int kThreads=128;

__device__ int stride(const Mesh& g,int axis) {
  return axis==0 ? 1 : axis==1 ? g.nx+4 : (g.nx+4)*(g.ny+4);
}

__device__ float spacing(const PdfTransport& a,int p,int s) {
  const auto *x=a.axis[0].coordinate,*y=a.axis[1].coordinate,*z=a.axis[2].coordinate;
  const float dx=x[p+s]-x[p],dy=y[p+s]-y[p],dz=z[p+s]-z[p];
  return sqrtf(dx*dx+dy*dy+dz*dz);
}

// Keep the serial addition order of the supplied mass flow and pressure
// reference. Products are prepared in parallel in native cell order.
enum class Sum { capacity, immersed, pressure };

template<Sum quantity>
__device__ float ordered_sum(Mesh g,const PdfTransport& a,const float* density,
                             float imposed,const float* velocity=nullptr) {
  __shared__ float terms[kThreads];
  const int thread=int(threadIdx.x);
  float sum=quantity==Sum::pressure ? a.small : 0.f;
  for(int first=0;first<g.inside;first+=kThreads) {
    const int cell=first+thread;
    if(cell<g.inside) {
      const int p=g.owner(cell);
      if constexpr(quantity!=Sum::pressure) {
        float term=0.f;
        if(a.inlet[p]) {
          const int sz=stride(g,2);
          const float dx=.5f*spacing(a,p-1,2),dz=.5f*spacing(a,p-sz,2*sz);
          if constexpr(quantity==Sum::capacity)term=imposed*(dx*dz);
          else {
            const float u=velocity[p],v=velocity[p+g.full],w=velocity[p+2*g.full];
            const float rho=density[p]<0.f ? 0.f : density[p];
            term=rho*sqrtf(u*u+v*v+w*w)*(dx*dz);
          }
        }
        terms[thread]=term;
      } else terms[thread]=density[p]*density[p];
    }
    __syncthreads();
    if(thread==0)for(int t=0;t<min(kThreads,g.inside-first);++t)sum+=terms[t];
    __syncthreads();
  }
  return sum;
}

__global__ void supply_speed(Mesh g,PdfTransport a,FlowSetup setup,FlowControl* control,bool group=false) {
  const float capacity=ordered_sum<Sum::capacity>(g,a,nullptr,setup.mixture[8]);
  if(threadIdx.x)return;
  *control={};
  if(group)control->speed=capacity;
  else if(capacity>0.f && isfinite(capacity))control->speed=setup.rate/capacity;
  else control->fault=1;
}

__global__ void impose_inlet(Mesh g,Fields trial,PdfTransport a,FlowSetup setup,
                             FlowStart out,const FlowControl* control) {
  const int p=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(p>=g.full)return;
  out.old_density[p]=trial.rho[p];
  out.old_pressure[p]=trial.p[p];
  out.supply[p]=trial.face[g.full+p];
  for(int j=0;j<6;++j) {
    const int q=j*g.full+p;
    out.past[q]=trial.f[q];
    out.midpoint[q]=.5f*(out.past[q]+trial.f[q]);
  }
  if(!a.inlet[p])return;
  const int i=p%(g.nx+4)-2,j=p/(g.nx+4)%(g.ny+4)-2,k=p/stride(g,2)-2;
  if(i<0 || i>=g.nx || j<0 || j>=g.ny || k<0 || k>=g.nz)return;
  const float speed=control->speed,rho=setup.mixture[8];
  if(!g.flag[p-stride(g,1)]) {
    const int sz=stride(g,2);
    const float dx=.5f*spacing(a,p-1,2),dz=.5f*spacing(a,p-sz,2*sz);
    out.supply[p]=rho*speed*dx*dz;
  }
  // The incoming face flux and the accepted density remain unchanged.
  trial.rho[p]=out.mid_density[p]=rho;
  trial.temp[p]=setup.temperature;
  if(setup.compressible)trial.p[p]=out.old_pressure[p]=setup.pressure;
  const float upstream[]={0.f,speed,0.f,0.f,setup.blend ? 1.f : 0.f,setup.mixture[7]};
  for(int r=0;r<46;++r) {
    if(r==3)continue;
    const int q=r*g.full+p;
    float x=r<6 ? upstream[r] : setup.mixture[(r-6)%width];
    trial.f[q]=out.past[q]=out.midpoint[q]=x;
  }
  for(int field=0;field<5;++field) {
    trial.temperature[p*5+field]=setup.temperature;
    trial.density[p*5+field]=rho;
  }
}

__global__ void wilke(Mesh g,Fields trial,FlowSetup setup,float* molecular,FlowControl* control) {
  const int cell=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(cell>=g.inside)return;
  const int p=g.owner(cell);
  const auto* species=trial.mean+width*p;
  float total=0.f,fraction[7],mu[7];
  for(int i=0;i<7;++i)total+=species[i];
  if(!(total>0.f)) {
    atomicOr(&control->fault,2);
    return;
  }
  #pragma unroll
  for(int i=0;i<7;++i) {
    fraction[i]=species[i]/total;
    const float t=trial.temp[p]/critical_temperature(i);
    const float v=4.610f*powf(t,.618f)-2.04f*expf(-.449f*t)+1.94f*expf(-4.058f*t)+.1f;
    mu[i]=(v/setup.scale[i])*1.e-7f;
  }
  float sum=0.f;
  #pragma unroll
  for(int i=0;i<7;++i) {
    float den=0.f;
    #pragma unroll
    for(int j=0;j<7;++j) {
      const float z=1.f+sqrtf(mu[i]/mu[j])*setup.ratio[i][j];
      const float phi=setup.factor[i][j]*(z*z);
      den+=fraction[j]*phi;
    }
    sum+=(fraction[i]*mu[i])/den;
  }
  molecular[p]=sum;
  if(!(sum>0.f && isfinite(sum)))atomicOr(&control->fault,2);
}

template<bool restore>
__global__ void wall_slopes(Mesh g,PdfTransport a,const float* wall,const float* u,float* mid) {
  const int cell=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(cell>=g.inside)return;
  const int pos[]={cell%g.nx,cell/g.nx%g.ny,cell/(g.nx*g.ny)};
  const int n[]={g.nx,g.ny,g.nz};
  const int p=g.owner(cell);
  int base=0;
  for(int d=0;d<3;++d) {
    const int t=(d+1)%3,r=(d+2)%3;
    for(int side=0;side<2;++side) {
      if(pos[d]!=side*(n[d]-1))continue;
      const int at=base+pos[t]+n[t]*(pos[r]+side*n[r]);
      const int m=a.marker[at];
      if(m!=-4 && m!=-40 && m!=-5 && m!=-50)continue;
      const int s=(side ? -1 : 1)*stride(g,d),b=p-s;
      if constexpr(restore) {
        for(int k=0;k<3;++k)mid[b+k*g.full]=wall[3*at+k];
      } else {
        const float ds=spacing(a,p,s),dh=spacing(a,b,s);
        for(int k=0;k<3;++k) {
          const int q=p+k*g.full;
          mid[q-s]=u[q]-(u[q+s]-u[q])/ds*dh;
        }
      }
    }
    base+=2*n[t]*n[r];
  }
}

__device__ float3 tangent(const PdfTransport& a,int p,int s) {
  const float *x=a.axis[0].coordinate,*y=a.axis[1].coordinate,*z=a.axis[2].coordinate;
  return {.5f*(x[p+s]-x[p-s]),.5f*(y[p+s]-y[p-s]),.5f*(z[p+s]-z[p-s])};
}

__device__ float3 cross(float3 x,float3 y) {
  return {x.y*y.z-x.z*y.y,x.z*y.x-x.x*y.z,x.x*y.y-x.y*y.x};
}

__device__ float square(float x) {return x*x;}

__device__ float dot(const float* a,const float* b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

// Keep the CPU tensor contraction: beta_ij is row i times column j.
__device__ float beta(const float grad[3][3],int i,int j) {
  return grad[i][0]*grad[0][j]+grad[i][1]*grad[1][j]+grad[i][2]*grad[2][j];
}

__global__ void stress(Mesh g,Fields trial,PdfTransport a,const float* cs,bool smagorinsky,
                       FlowStart out,FlowControl* control) {
  const int cell=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(cell>=g.inside)return;
  const int p=g.owner(cell),sy=stride(g,1),sz=stride(g,2);
  const auto i=tangent(a,p,1),j=tangent(a,p,sy),k=tangent(a,p,sz);
  const auto x=cross(j,k),y=cross(k,i),z=cross(i,j);
  const float det=i.x*x.x+j.x*y.x+k.x*z.x;
  float grad[3][3];
  #pragma unroll
  for(int c=0;c<3;++c) {
    const float* u=out.midpoint+c*g.full+p;
    const float di=.5f*(u[1]-u[-1]),dj=.5f*(u[sy]-u[-sy]),dk=.5f*(u[sz]-u[-sz]);
    grad[c][0]=di*(x.x/det)+dj*(y.x/det)+dk*(z.x/det);
    grad[c][1]=di*(x.y/det)+dj*(y.y/det)+dk*(z.y/det);
    grad[c][2]=di*(x.z/det)+dj*(y.z/det)+dk*(z.z/det);
  }
  const float strain=square(grad[0][0])+square(grad[1][1])+square(grad[2][2])+
       2.f*(square(.5f*(grad[0][1]+grad[1][0]))+square(.5f*(grad[0][2]+grad[2][0]))+
            square(.5f*(grad[1][2]+grad[2][1])));
  const float h=powf(fabsf(g.volume[p]),1.f/3.f),rho=trial.rho[p];
  float eddy=0.f;
  if(smagorinsky) {
    const float mix=cs[p]*h;
    eddy=rho*(mix*mix)*sqrtf(2.f*strain);
  } else {
    const float alpha=dot(grad[0],grad[0])+dot(grad[1],grad[1])+dot(grad[2],grad[2]);
    if(alpha!=0.f) {
      const float xx=beta(grad,0,0),yy=beta(grad,1,1),zz=beta(grad,2,2);
      const float xy=beta(grad,0,1),xz=beta(grad,0,2),yz=beta(grad,1,2);
      const float b=xx*yy-xy*xy+xx*zz-xz*xz+yy*zz-yz*yz;
      eddy=cs[p]*rho*(h*h)*sqrtf(fmaxf(b/alpha,0.f));
    }
  }
  out.turbulent[p]=eddy;
  trial.q[p]=powf(2.f*eddy/rho*h*strain,2.f/3.f);
  trial.eps[p]=2.f*(eddy+out.molecular[p])*strain;
  if(!(eddy>=0.f && isfinite(eddy) && isfinite(trial.q[p]) && isfinite(trial.eps[p])))
    atomicOr(&control->fault,4);
}

// CFL and diffusivity are maxima. The reported Peclet diagnostic is the
// maximum of the *running* ratios, in native i,j,k order.
__global__ void stability(Mesh g,Fields trial,PdfTransport a,FlowStart out,FlowControl* control) {
  __shared__ float c[kThreads],v[kThreads];
  const int t=int(threadIdx.x),d=int(blockIdx.x),s=stride(g,d);
  float cour=0.f,diff=0.f,pec=0.f;
  const float* mass_flux=trial.face+d*g.full;
  for(int base=0;base<g.inside;base+=kThreads) {
    const int n=base+t;
    float adv=0.f,vis=0.f;
    if(n<g.inside) {
      const int i=n/(g.nz*g.ny),j=n/g.nz%g.ny,k=n%g.nz;
      const int p=g.owner(i+g.nx*(j+k*g.ny));
      const float mass=trial.rho[p]*g.volume[p];
      const float y=fmaxf(fabsf(mass_flux[p]),fabsf(mass_flux[p+s]));
      const float gamma=out.turbulent[p]+out.molecular[p];
      adv=a.dt*fabsf(y/mass);
      vis=fabsf(a.axis[d].metric[d][p]*gamma/mass)*a.dt;
    }
    c[t]=fmaxf(cour,adv);
    v[t]=fmaxf(diff,vis);
    __syncthreads();
    for(int lag=1;lag<kThreads;lag*=2) {
      adv=t>=lag ? fmaxf(c[t],c[t-lag]) : c[t];
      vis=t>=lag ? fmaxf(v[t],v[t-lag]) : v[t];
      __syncthreads();
      c[t]=adv;
      v[t]=vis;
      __syncthreads();
    }
    if(v[t]>0.f)pec=fmaxf(pec,c[t]/v[t]);
    cour=c[kThreads-1];
    diff=v[kThreads-1];
    __syncthreads();
  }
  c[t]=pec;
  __syncthreads();
  for(int gap=kThreads/2;gap>0;gap/=2) {
    if(t<gap)c[t]=fmaxf(c[t],c[t+gap]);
    __syncthreads();
  }
  if(!t) {
    control->cour[d]=cour;
    control->diff[d]=diff;
    control->pec[d]=c[0];
  }
}

__global__ void residual_scale(Mesh g,Fields trial,PdfTransport a,FlowControl* control,bool group=false) {
  __shared__ float peak[kThreads];
  const int slot=int(blockIdx.x),t=int(threadIdx.x);
  // The extra block samples all inlet owners at the same time level as
  // CoastScreen::capture_inlet, before the auxiliary field is reset.
  if(slot==46) {
    const float flow=ordered_sum<Sum::immersed>(g,a,trial.rho,0.f,trial.f);
    if(!t)control->immersed=flow;
    return;
  }
  if(slot==3) {
    const float sum=ordered_sum<Sum::pressure>(g,a,trial.rho,0.f);
    if(!t)control->scale[slot]=group ? sum : sum/float(g.inside);
    return;
  }
  float norm=a.small;
  for(int cell=t;cell<g.inside;cell+=kThreads) {
    const int p=g.owner(cell);
    norm=fmaxf(norm,square(trial.rho[p]*trial.f[slot*g.full+p]));
  }
  peak[t]=norm;
  __syncthreads();
  for(int gap=kThreads/2;gap>0;gap/=2) {
    if(t<gap)peak[t]=fmaxf(peak[t],peak[t+gap]);
    __syncthreads();
  }
  if(!t)control->scale[slot]=peak[0];
}

__global__ void finish_controls(float old,FlowSetup setup,FlowControl* control) {
  const float cfl=fmaxf(fmaxf(control->cour[0],control->cour[1]),control->cour[2]);
  float dt=old;
  if(cfl>setup.cfl_max || (cfl<setup.cfl_min && setup.istep>1)) {
    if(!(cfl>0.f))control->fault|=8;
    else dt=setup.cfl_target*old/cfl;
  }
  if(setup.growth>1.f && dt>old)dt=fminf(dt,old*setup.growth);
  if(setup.cap>0.f)dt=fminf(dt,setup.cap);
  if(!(dt>0.f && isfinite(dt)))control->fault|=8;
  control->dt=dt;
  const float norm=control->scale[0]+control->scale[1]+control->scale[2];
  for(int j=0;j<46;++j)
    control->scale[j]=sqrtf(j<3 ? norm : control->scale[j])/setup.reference_time;
}

__global__ void scalar_diffusion(int full,FlowStart out) {
  const int p=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(p<full)out.gamma[p]=out.turbulent[p]/.7f+out.molecular[p]/.7f;
}

bool ready(const Step& step,const PdfTransport& a,const FlowSetup& setup,
           const FlowStart& out,const FlowControl* control) {
  if(!step.trial.f || step.layout.flow!=6 || step.layout.species!=7 ||
     step.layout.fields!=4 || !control || !a.marker || !setup.wall_velocity ||
     !setup.cs || !out.midpoint || !out.turbulent || !out.molecular)return false;
  for(int d=0;d<3;++d)if(!a.axis[d].coordinate || !a.axis[d].metric[d])return false;
  return true;
}

}  // namespace

bool refresh_vreman(Resident& run,const PdfTransport& a,const FlowSetup& setup,
                    FlowStart out,FlowControl* control) {
  const auto step=view(run);
  if(!ready(step,a,setup,out,control))return false;
  const auto g=step.work.grid;
  auto stream=step.work.stream;
  const int blocks=(g.inside+kThreads-1)/kThreads;
  wall_slopes<false><<<blocks,kThreads,0,stream>>>(g,a,setup.wall_velocity,step.trial.f,out.midpoint);
  if(cudaGetLastError()!=cudaSuccess)return false;
  stress<<<blocks,kThreads,0,stream>>>(g,step.trial,a,setup.cs,setup.smagorinsky,out,control);
  if(cudaGetLastError()!=cudaSuccess)return false;
  wall_slopes<true><<<blocks,kThreads,0,stream>>>(g,a,setup.wall_velocity,step.trial.f,out.midpoint);
  return cudaGetLastError()==cudaSuccess;
}

bool prepare_flow(Resident& run,const PdfTransport& a,const FlowSetup& setup,
                  FlowStart out,FlowControl* control) {
  const auto step=view(run);
  if(!ready(step,a,setup,out,control) || !a.inlet || !out.past || !out.old_density ||
     !out.old_pressure || !out.mid_density || !out.supply || !out.gamma ||
     !(a.dt>0.f && a.small>0.f && setup.reference_time>0.f))return false;
  const auto g=step.work.grid;
  auto stream=step.work.stream;
  const int full=(g.full+kThreads-1)/kThreads;
  supply_speed<<<1,kThreads,0,stream>>>(g,a,setup,control);
  if(cudaGetLastError()!=cudaSuccess)return false;
  impose_inlet<<<full,kThreads,0,stream>>>(g,step.trial,a,setup,out,control);
  if(cudaGetLastError()!=cudaSuccess)return false;
  wilke<<<(g.inside+kThreads-1)/kThreads,kThreads,0,stream>>>(g,step.trial,setup,out.molecular,control);
  if(cudaGetLastError()!=cudaSuccess || !refresh_vreman(run,a,setup,out,control))return false;
  stability<<<3,kThreads,0,stream>>>(g,step.trial,a,out,control);
  if(cudaGetLastError()!=cudaSuccess)return false;
  residual_scale<<<47,kThreads,0,stream>>>(g,step.trial,a,control);
  if(cudaGetLastError()!=cudaSuccess)return false;
  finish_controls<<<1,1,0,stream>>>(a.dt,setup,control);
  if(cudaGetLastError()!=cudaSuccess)return false;
  scalar_diffusion<<<full,kThreads,0,stream>>>(g.full,out);
  return cudaGetLastError()==cudaSuccess;
}


// Per-rank capacity and pressure sums use the same serial order as one
// native partition. Only the small controls are combined, in rank order.
struct PredictorGroup {
  FlowControl** part;
  FlowControl* global;
};

bool bind_predictor(Domain& d) {
  std::vector<FlowControl*> parts;
  for(const auto& b:d.tiles) {
    if(!b.gas->control || !b.gas->input.inlet || !b.gas->flow.projection.fault)return false;
    parts.push_back(b.gas->control);
  }
  Arena arena{d.root()};
  d.predictor=std::make_shared<PredictorGroup>();
  d.predictor->part=arena.init(parts);
  d.predictor->global=arena.make<FlowControl>(1);
  return true;
}

namespace {
__global__ void supply_domain(FlowControl* const* part,int count,float rate) {
  float sum=0.f;
  for(int r=0;r<count;++r)sum+=part[r]->speed;
  const bool valid=sum>0.f && isfinite(sum);
  for(int r=0;r<count;++r) {
    part[r]->speed=valid ? rate/sum : 0.f;
    if(!valid)part[r]->fault=1;
  }
}

__global__ void merge_controls(FlowControl* const* part,int count,int inside,FlowControl* all) {
  FlowControl c{};
  c.speed=part[0]->speed;
  for(int r=0;r<count;++r) {
    auto& v=*part[r];
    c.immersed+=v.immersed;
    c.fault|=v.fault;
    for(int i=0;i<3;++i) {
      c.cour[i]=fmaxf(v.cour[i],c.cour[i]);
      c.diff[i]=fmaxf(v.diff[i],c.diff[i]);
      c.pec[i]=fmaxf(v.pec[i],c.pec[i]);
    }
    for(int j=0;j<46;++j)
      c.scale[j]=j==3 ? c.scale[j]+v.scale[j] : fmaxf(c.scale[j],v.scale[j]);
  }
  c.scale[3]/=float(inside);
  *all=c;
}
}  // namespace

bool predict_fields(Domain& d,StepLog& log) {
  auto& scratch=*d.predictor;
  auto& first=*d.tiles.front().gas;
  const int count=int(d.tiles.size());
  const auto stream=d.stream;
  for(const auto& b:d.tiles) {
    auto& s=*b.gas;
    s.options.istep=committed(*b.run);
    if(!ready(view(*b.run),s.input,s.options,s.start,s.control) ||
       cudaMemsetAsync(s.flow.projection.fault,0,sizeof(int),stream)!=cudaSuccess ||
       !s.flow.gradient(*b.run))return false;
    supply_speed<<<1,kThreads,0,stream>>>(b.grid,s.input,s.options,s.control,true);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  for(int j=0;j<3;++j)
    if(!halo(d,[j](const Tile& b,Step){return b.gas->flow.grad[j];}))return false;
  supply_domain<<<1,1,0,stream>>>(scratch.part,count,first.options.rate);
  if(cudaGetLastError()!=cudaSuccess)return false;
  for(const auto& b:d.tiles) {
    const auto& s=*b.gas;
    const auto trial=view(*b.run).trial;
    const int full=(b.grid.full+kThreads-1)/kThreads;
    const int inside=(b.grid.inside+kThreads-1)/kThreads;
    impose_inlet<<<full,kThreads,0,stream>>>(b.grid,trial,s.input,s.options,s.start,s.control);
    if(cudaGetLastError()!=cudaSuccess)return false;
    wilke<<<inside,kThreads,0,stream>>>(b.grid,trial,s.options,s.start.molecular,s.control);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  if(!halo(d,[](const Tile& b,Step){return b.gas->start.molecular;}))return false;
  for(const auto& b:d.tiles) {
    const auto& s=*b.gas;
    if(!refresh_vreman(*b.run,s.input,s.options,s.start,s.control))return false;
  }
  if(!halo(d,[](const Tile& b,Step){return b.gas->start.turbulent;}) ||
     !halo(d,[](const Tile&,Step s){return s.trial.q;}) ||
     !halo(d,[](const Tile&,Step s){return s.trial.eps;}))return false;
  for(const auto& b:d.tiles) {
    const auto& s=*b.gas;
    const auto trial=view(*b.run).trial;
    stability<<<3,kThreads,0,stream>>>(b.grid,trial,s.input,s.start,s.control);
    if(cudaGetLastError()!=cudaSuccess)return false;
    residual_scale<<<47,kThreads,0,stream>>>(b.grid,trial,s.input,s.control,true);
    if(cudaGetLastError()!=cudaSuccess)return false;
    const int full=(b.grid.full+kThreads-1)/kThreads;
    scalar_diffusion<<<full,kThreads,0,stream>>>(b.grid.full,s.start);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  merge_controls<<<1,1,0,stream>>>(scratch.part,count,d.extent.inside(),scratch.global);
  if(cudaGetLastError()!=cudaSuccess)return false;
  finish_controls<<<1,1,0,stream>>>(first.input.dt,first.options,scratch.global);
  return cudaGetLastError()==cudaSuccess &&
         read_scalars(d.root(),&log.control,scratch.global,sizeof(log.control)) &&
         log.control.fault==0 && log.control.dt>0.f;
}

}  // namespace hundun::detail::device
