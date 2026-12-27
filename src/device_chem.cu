// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include <math_constants.h>
#include "device_domain.cuh"
#include "device_setup_detail.hpp"
#include "device_mix.cuh"
#include "device_chem_bdf.cuh"

namespace hundun::detail::device::material {
namespace {

constexpr int block_size=256;
int blocks(int n) { return (n+block_size-1)/block_size; }

bool ready(const Step& a,const Input& in,const Scratch& s) {
  const auto& g=a.work.grid;
  return a.work.stream && a.layout.species==7 && a.layout.fields==4 &&
         a.layout.flow==6 && a.layout.slots>=46 && in.dt>0.f &&
         in.model && in.absolute && in.previous && s.report && s.centered &&
         s.full==g.full && s.inside==g.inside && s.list && s.index && s.offsets &&
         s.workers>0 && s.workers<=4*g.inside && s.memory && s.product &&
         in.position[0] && in.position[1] && in.position[2] &&
         (!a.layout.tcr || (s.choice && in.viscosity && in.sgs && in.weight && in.color));
}

__device__ inline void screen_cell(const Step& a,const Input& in,Scratch s,float2& change) {
  const auto& g=a.work.grid;
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=g.inside)return;
  const int p=g.owner(i);
  for(int f=0;f<4;++f)s.index[f*g.inside+i]=-1;
  const Model& m=*in.model;
  if(unsigned(m.fuel[0])>=7u || unsigned(m.fuel[1])>=7u ||
     !(m.gas_constant>0. && m.minimum>0. && m.reference>0.)) {
    fail(s.report,p,invalid_model);
    return;
  }
  const Cell x(a,p);
  float* t=a.trial.temperature+5*p;
  float* rho=a.trial.density+5*p;
  const bool allowed=eligible(g,p);
  if(a.layout.tcr && !thermal(m,x,g.flag[p]==1,in.absolute[p],t,rho,s.report,
                              allowed ? &change : nullptr)) {
    fail(s.report,p,inversion);
    return;
  }
  if(!allowed)return;
  for(int f=1;f<=4;++f) {
    a.trial.hdot[5*p+f]=0.f;
    if(t[f]>=600.f && t[f]<3200.f &&
       fmaxf(x(f,m.fuel[0]),x(f,m.fuel[1]))>1.e-16f) {
      if(!(rho[f]>0.f && isfinite(rho[f])))fail(s.report,p,inversion);
      else s.index[(f-1)*g.inside+i]=0;
    }
  }
}

__device__ inline float2 warp_peak(float2 v) {
  for(int d=16;d;d/=2) {
    v.x=fmaxf(v.x,__shfl_down_sync(0xffffffffu,v.x,d));
    v.y=fmaxf(v.y,__shfl_down_sync(0xffffffffu,v.y,d));
  }
  return v;
}

__global__ void screen(Step a,Input in,Scratch s) {
  float2 change{};
  screen_cell(a,in,s,change);
  if(!a.layout.tcr)return;
  // All lanes participate, even in the last partial block. The maxima
  // include cold eligible cells, independently of reactor compaction.
  static_assert(block_size%32==0 && block_size<=1024);
  constexpr int warps=block_size/32;
  __shared__ float2 peak[warps];
  const int lane=threadIdx.x%32,warp=threadIdx.x/32;
  change=warp_peak(change);
  if(!lane)peak[warp]=change;
  __syncthreads();
  if(warp)return;
  change=warp_peak(lane<warps ? peak[lane] : float2{});
  if(!lane) {
    // Nonnegative floats have unsigned bit order. Two atomics per block.
    atomicMax(reinterpret_cast<unsigned*>(&s.report->delta_t),__float_as_uint(change.x));
    atomicMax(reinterpret_cast<unsigned*>(&s.report->relative_rho),__float_as_uint(change.y));
  }
}

// Stable compaction in lane, z, y, x order. Blocks prefix their own
// ballots. The second pass scans just one total per 256 potential items.
__global__ void rank_items(Scratch s) {
  const int id=blockIdx.x*blockDim.x+threadIdx.x;
  const int lane=threadIdx.x%32,warp=threadIdx.x/32;
  __shared__ int offsets[8];
  const bool active=id<4*s.inside && s.index[id]>=0;
  const unsigned mask=__ballot_sync(0xffffffffu,active);
  if(!lane)offsets[warp]=__popc(mask);
  __syncthreads();
  int rank=__popc(mask&((1u<<lane)-1u));
  for(int i=0;i<warp;++i)rank+=offsets[i];
  if(active)s.index[id]=rank;
  if(threadIdx.x==255)s.offsets[blockIdx.x]=rank+int(active);
}
__global__ void prefix(Scratch s,int count) {
  int n=0;
  for(int i=0;i<count;++i) {
    const int k=s.offsets[i];
    s.offsets[i]=n;
    n+=k;
  }
  s.report->active=n;
}
__global__ void compact(Scratch s) {
  const int id=blockIdx.x*blockDim.x+threadIdx.x;
  if(id>=4*s.inside || s.index[id]<0)return;
  const int k=s.index[id]+s.offsets[blockIdx.x];
  s.index[id]=k;
  s.list[k]=id;
}

__device__ inline void integrate_queue(const Step& a,const Input& in,const Scratch& s) {
  const int worker=blockIdx.x*blockDim.x+threadIdx.x;
  if(worker>=s.workers)return;
  const auto& m=*in.model;
  for(int k=worker;k<s.report->active;k+=s.workers) {
    const int id=s.list[k],f=id/s.inside+1;
    const int p=a.work.grid.owner(id%s.inside);
    const Cell x(a,p);
    const double t=a.trial.temperature[5*p+f],rho=a.trial.density[5*p+f];
    Rates rates;
    rates.prepare(m,t,rho);
    double y[7];
    for(int j=0;j<7;++j)y[j]=fmax(0.,double(x(f,j)));
    auto& result=s.product[k];
    auto& w=result.work;
    Bdf driver{m,rates,s.memory[worker],w};
    w.status=driver.integrate(y,in.dt,result.y);
    if(w.status!=2) {
      fail(s.report,p,integration);
      continue;
    }
    double heat=0.;
    for(int j=0;j<7;++j)heat+=(result.y[j]-y[j])*m.formation[j];
    const float release=float(-heat*rho/in.dt);
    if(!isfinite(release))fail(s.report,p,arithmetic);
    a.trial.hdot[5*p+f]=release;
    atomicAdd(&s.report->steps,static_cast<unsigned long long>(w.steps));
    atomicAdd(&s.report->evaluations,static_cast<unsigned long long>(w.evaluations));
    atomicAdd(&s.report->jacobians,static_cast<unsigned long long>(w.jacobians));
  }
}

__global__ void integrate(Step a,Input in,Scratch s) {
  integrate_queue(a,in,s);
}

// Independent, already compacted queues. Keep both sets of blocks runnable
// together, without reading back either length or merging their indices.
struct Queue {
  Step step;
  Input input;
  Scratch scratch;
};
static_assert(2*sizeof(Queue)<=4096);
__global__ void integrate_pair(Queue left,Queue right) {
  if(blockIdx.y)integrate_queue(right.step,right.input,right.scratch);
  else integrate_queue(left.step,left.input,left.scratch);
}

// Order matters. Use rounded, integrated, unclosed fields in the auxiliary
// change. Enthalpy includes formation and has no chemical source.
__global__ void scatter(Step a,Input in,Scratch s) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=s.inside)return;
  const int p=a.work.grid.owner(i);
  const Cell x(a,p);
  for(int j=0;j<7;++j) {
    double delta=0.;
    for(int f=1;f<=4;++f)delta-=double(x(f,j));
    for(int f=1;f<=4;++f) {
      const int k=s.index[(f-1)*s.inside+i];
      if(k>=0) {
        const auto& result=s.product[k];
        if(result.work.status!=2)return;
        x(f,j)=float(result.y[j]);
      }
      delta+=double(x(f,j));
    }
    delta*=.25;
    if(!isfinite(delta)) {
      fail(s.report,p,arithmetic);
      return;
    }
    x(0,j)+=float(delta);
    a.trial.rate[8*p+j]=delta/in.dt;
  }
  x.close(*in.model);
}

__global__ void faces(Step a,Patch patch,Report* r) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=patch.count)return;
  const auto* record=patch.face+4*i;
  const int p=record[1],q=record[2],mark=record[3];
  if(unsigned(p)>=unsigned(a.work.grid.full) || unsigned(q)>=unsigned(a.work.grid.full) ||
     mark==-100) {
    fail(r,q,invalid_model);
    return;
  }
  const int n=a.work.grid.full;
  for(int j=6;j<46;++j) {
    auto* x=a.trial.f+j*n;
    if(mark==-1)x[q]=patch.values[i*patch.fields+j];
    else if(mark==-2 || mark==-3 || mark==-5 || mark==-6 || mark==-60)x[q]=x[p];
  }
}

__device__ float distance(const Input& in,int p,int q) {
  const float x=in.position[0][p]-in.position[0][q];
  const float y=in.position[1][p]-in.position[1][q];
  const float z=in.position[2][p]-in.position[2][q];
  return sqrtf(x*x+y*y+z*z);
}

// Edge averages use the original distance weighting. At a corner keep
// the last pair of physical faces visited in the CPU order x, z, y.
template<bool corners,bool carrier>
__global__ void edges(Step a,Input in,Report* report,unsigned cuts) {
  const auto& g=a.work.grid;
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=g.n)return;
  const int pos[3]={i%g.sy,i/g.sy%(g.ny+2),i/g.sz};
  const int size[3]={g.nx,g.ny,g.nz};
  const int step[3]={1,g.nx+4,(g.nx+4)*(g.ny+4)};
  int offsets[3],count=0;
  for(int l=0;l<3;++l) {
    const int d=(l+1)%3;
    if(pos[d]==0 || pos[d]==size[d]+1) {
      ++count;
      offsets[d]=pos[d] ? -step[d] : step[d];
    } else offsets[d]=0;
  }
  if(count!=(corners ? 3 : 2))return;
  const bool cut_x=offsets[0] && (cuts & (pos[0] ? 2u : 1u));
  const bool cut_z=offsets[2] && (cuts & (pos[2] ? 32u : 16u));
  if(corners ? (cut_x && cut_z) : (cut_x || cut_z))return;
  const int p=g.expand(i);
  const int d=corners ? (cut_z ? 0 : 1) : !offsets[0] ? 1 : !offsets[1] ? 2 : 0;
  const int q=p+offsets[d],r=p+offsets[(d+1)%3],end=p+offsets[(d+2)%3];
  const float l=distance(in,q,p),m=distance(in,r,p),t=corners ? distance(in,end,p) : 0.f;
  if(!(l+m+t>0.f)) {
    fail(report,p,invalid_model);
    return;
  }
  for(int j=0;j<(carrier ? 2 : 40);++j) {
    auto* x=carrier ? (j ? a.trial.rho : a.trial.temp) : a.trial.f+(6+j)*g.full;
    if(corners)x[p]=.5f*((l+m)*x[end]+(l+t)*x[r]+(m+t)*x[q])/(l+m+t);
    else x[p]=(l*x[r]+m*x[q])/(l+m);
  }
}

// Moments precede any enthalpy repair during the final thermal refresh.
__global__ void recover(Step a,Input in,Scratch s) {
  const auto& g=a.work.grid;
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=g.n)return;
  const int p=g.expand(i);
  const Cell x(a,p);
  for(int j=0;j<8;++j) {
    float sum=0.f,square=0.f;
    for(int f=1;f<=4;++f) {
      const float q=x(f,j);
      sum+=q;
      square+=q*q;
    }
    const float mean=j==7 ? .25f*sum : fmaxf(.25f*sum,0.f);
    a.trial.mean[8*p+j]=mean;
    if(s.variance)s.variance[8*p+j]=fmaxf(0.f,.25f*square-mean*mean);
  }
  const bool fluid=g.flag[p]==1;
  const auto& model=*in.model;
  float *t=a.trial.temperature+5*p,*rho=a.trial.density+5*p;
  const double pressure=in.absolute[p]>0.f ? double(in.absolute[p]) : model.reference;
  const bool owner=i%g.sy>0 && i%g.sy<=g.nx &&
                   i/g.sy%(g.ny+2)>0 && i/g.sy%(g.ny+2)<=g.ny &&
                   i/g.sz>0 && i/g.sz<=g.nz;
  if(!thermal(model,x,fluid,pressure,t,rho,s.report,nullptr,owner)) {
    fail(s.report,p,inversion);
    return;
  }
  if(!fluid)for(int f=0;f<=4;++f)a.trial.hdot[5*p+f]=0.f;
  float volume=0.f,weight=0.f,heat=0.f;
  for(int f=1;f<=4;++f) {
    volume+=1.f/rho[f];
    weight+=t[f]/rho[f];
    heat+=a.trial.hdot[5*p+f];
  }
  const float density=4.f/volume,temp=density*weight/4.f;
  if(!(density>1.e-6f && temp>0.f && isfinite(density) && isfinite(temp))) {
    fail(s.report,p,invalid_carrier);
    return;
  }
  a.trial.rho[p]=density;
  a.trial.temp[p]=temp;
  a.trial.drhodp[p]=fluid ? float(double(density)/pressure) : 0.f;
  if(s.heat)s.heat[p]=.25f*heat;
}

__global__ void history(Step a,Input in,Scratch s) {
  const int p=blockIdx.x*blockDim.x+threadIdx.x;
  if(p>=s.full)return;
  s.centered[p]=.5f*(a.trial.rho[p]+in.previous[p]);
  a.trial.drhodt[p]=(a.trial.density[5*p]-in.previous[p])/in.dt;
  a.trial.f[4*s.full+p]=bilger(*in.model,a.trial.mean+8*p);
}

bool collect_roots(const Step& a,Input in,Scratch s,tcr::Stencil stencil) {
  if(!ready(a,in,s))return false;
  const auto stream=a.work.stream;
  if(cudaMemsetAsync(s.report,0,sizeof(Report),stream)!=cudaSuccess)return false;
  tcr::gather<<<blocks(s.inside),block_size,0,stream>>>(a,in,s,stencil);
  return cudaGetLastError()==cudaSuccess;
}

bool apply_roots(const Step& a,Input in,Scratch s) {
  const auto stream=a.work.stream;
  if(cudaGetLastError()!=cudaSuccess ||
     cudaMemsetAsync(a.trial.branch,0,s.full*sizeof(int),stream)!=cudaSuccess ||
     cudaMemsetAsync(a.trial.root,0,3*s.full*sizeof(double),stream)!=cudaSuccess)return false;
  tcr::apply<<<blocks(s.inside),block_size,0,stream>>>(a,in,s);
  return cudaGetLastError()==cudaSuccess;
}

bool react_pair(const Tile& left,const Tile& right,cudaStream_t stream) {
  const Queue jobs[]={{view(*left.run),left.gas->gas,left.gas->reactors},
                      {view(*right.run),right.gas->gas,right.gas->reactors}};
  int workers=0;
  for(const auto& job:jobs) {
    const auto& s=job.scratch;
    if(job.step.work.stream!=stream || !ready(job.step,job.input,s) ||
       cudaMemsetAsync(job.step.trial.rate,0,8*s.full*sizeof(double),stream)!=cudaSuccess)
      return false;
    if(s.workers>workers)workers=s.workers;
  }
  const dim3 grid((workers+63)/64,2);
  integrate_pair<<<grid,64,0,stream>>>(jobs[0],jobs[1]);
  if(cudaGetLastError()!=cudaSuccess)return false;
  for(const auto& job:jobs) {
    scatter<<<blocks(job.scratch.inside),block_size,0,stream>>>(job.step,job.input,job.scratch);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  return true;
}

}  // namespace

bool mix(Resident& run,Input in,Scratch s) {
  const Step a=view(run);
  if(!collect_roots(a,in,s,{tcr::source(a),{}}))return false;
  if(!a.layout.tcr)return true;
  tcr::relax<<<1,tcr::threads,0,a.work.stream>>>(tcr::strip(a.work.grid,in,s),nullptr,1);
  return apply_roots(a,in,s);
}

bool prepare(Resident& run,Input in,Scratch s) {
  const Step a=view(run);
  if(!ready(a,in,s))return false;
  const auto stream=a.work.stream;
  const int count=groups(s.inside);
  screen<<<blocks(s.inside),block_size,0,stream>>>(a,in,s);
  rank_items<<<count,block_size,0,stream>>>(s);
  prefix<<<1,1,0,stream>>>(s,count);
  compact<<<count,block_size,0,stream>>>(s);
  return cudaGetLastError()==cudaSuccess;
}

bool react(Resident& run,Input in,Scratch s) {
  const Step a=view(run);
  if(!ready(a,in,s))return false;
  const auto stream=a.work.stream;
  if(cudaMemsetAsync(a.trial.rate,0,8*s.full*sizeof(double),stream)!=cudaSuccess)return false;
  integrate<<<(s.workers+63)/64,64,0,stream>>>(a,in,s);
  if(cudaGetLastError()!=cudaSuccess)return false;
  scatter<<<blocks(s.inside),block_size,0,stream>>>(a,in,s);
  return cudaGetLastError()==cudaSuccess;
}

bool boundary(Resident& run,Input in,Scratch s,Patch patch) {
  const Step a=view(run);
  const auto& g=a.work.grid;
  if(!ready(a,in,s) || !patch.valid(g.nx,g.ny,g.nz))return false;
  const auto stream=a.work.stream;
  faces<<<blocks(patch.count),block_size,0,stream>>>(a,patch,s.report);
  edges<false,false><<<blocks(g.n),block_size,0,stream>>>(a,in,s.report,patch.cuts);
  edges<true,false><<<blocks(g.n),block_size,0,stream>>>(a,in,s.report,patch.cuts);
  return cudaGetLastError()==cudaSuccess;
}

bool refresh(Resident& run,Input in,Scratch s) {
  const Step a=view(run);
  if(!ready(a,in,s))return false;
  const auto stream=a.work.stream;
  const int n=blocks(a.work.grid.n);
  recover<<<n,block_size,0,stream>>>(a,in,s);
  edges<false,true><<<n,block_size,0,stream>>>(a,in,s.report,0);
  edges<true,true><<<n,block_size,0,stream>>>(a,in,s.report,0);
  history<<<blocks(s.full),block_size,0,stream>>>(a,in,s);
  return cudaGetLastError()==cudaSuccess;
}

}  // namespace hundun::detail::device::material

namespace hundun::detail::device {
namespace {
namespace tcr=material::tcr;

// The relaxation writes one global record (energy, flips and sweeps)
// on the first slab. Reactor compaction and solver work remain tile-local.
__global__ void reaction_totals(const tcr::Strip* slabs,int count,material::Report* result) {
  auto total=*slabs[0].report;
  for(int i=1;i<count;++i) {
    const auto& r=*slabs[i].report;
    if(!total.error && r.error) {
      total.error=r.error;
      total.cell=r.cell;
    }
    total.known+=r.known;
    total.free+=r.free;
    total.history+=r.history;
    total.changed+=r.changed;
    total.repaired+=r.repaired;
    total.limited+=r.limited;
    total.active+=r.active;
    total.steps+=r.steps;
    total.evaluations+=r.evaluations;
    total.jacobians+=r.jacobians;
    total.delta_t=fmaxf(total.delta_t,r.delta_t);
    total.relative_rho=fmaxf(total.relative_rho,r.relative_rho);
  }
  *result=total;
}
}  // namespace

struct MaterialGroup {
  std::vector<tcr::Strip> plan;
  const tcr::Strip* slabs;
  material::Report* totals;
};

bool bind_mixture(Domain& d) {
  if(d.tiles.empty() || !d.stream || d.material)return false;
  auto group=std::make_shared<MaterialGroup>();
  const int count=int(d.tiles.size());
  for(int rank=0;rank<count;++rank) {
    const auto& t=d.tiles[rank];
    if(!t.run || !t.gas || storage(*t.run).stream!=d.stream)return false;
    const auto& g=t.grid;
    const auto& gas=*t.gas;
    const auto& s=gas.reactors;
    if(g.nx<2 || g.ny!=d.extent.y || g.nz<2 || t.origin[1] ||
       !gas.patch.valid(g.nx,g.ny,g.nz) ||
       !s.report || !s.heat || !s.variance || !s.centered || !gas.gas.model)return false;
    auto part=tcr::strip(g,gas.gas,s);
    // The physical marker, plane exchange and direct root lookup must
    // agree. Each adjoining tile spans the entire transverse owner range.
    for(int side=0;side<6;++side) {
      const int peer=t.peer[side];
      const int axis=side/2;
      const int width=axis==0 ? g.nx : axis==1 ? g.ny : g.nz;
      const int limit=axis==0 ? d.extent.x : axis==1 ? d.extent.y : d.extent.z;
      const int at=t.origin[axis]+(side%2 ? width : 0);
      const bool internal=at!=(side%2 ? limit : 0);
      if(bool(gas.patch.cuts&(1u<<side))!=internal || (peer>=0)!=internal)return false;
      if(peer<0)continue;
      if(peer>=count || peer==rank)return false;
      const auto& other=d.tiles[peer];
      if(other.peer[side^1]!=rank)return false;
      const int transverse=side<2 ? 2 : 0;
      const int span=side<2 ? other.grid.nx : other.grid.nz;
      if(at!=other.origin[axis]+(side%2 ? 0 : span) ||
         other.origin[transverse]!=t.origin[transverse] ||
         (side<2 ? other.grid.nz!=g.nz : other.grid.nx!=g.nx))return false;
      part.peer[side]=peer;
    }
    group->plan.push_back(part);
  }
  Arena arena{d.root()};
  group->slabs=arena.init(group->plan);
  group->totals=arena.make<material::Report>(1);
  d.material=group;
  return true;
}

namespace {
bool mix_fields(Domain& d) {
  const auto& group=*d.material;
  const bool scheme=view(d.root()).layout.tcr;
  const int count=int(d.tiles.size());
  for(int r=0;r<count;++r) {
    const auto& t=d.tiles[r];
    const auto a=view(*t.run);
    if(!a.trial.f || a.work.stream!=d.stream || a.layout.tcr!=scheme)return false;
    tcr::Stencil samples{tcr::source(a),{}};
    if(scheme)for(int side=0;side<6;++side) {
      const int peer=group.plan[r].peer[side];
      if(peer<0)continue;
      const Step other=view(*d.tiles[peer].run);
      if(!other.layout.tcr || !other.accepted.root || !other.accepted.branch)return false;
      samples.side[side]=tcr::source(other);
    }
    if(!material::collect_roots(a,t.gas->gas,t.gas->reactors,samples))return false;
  }
  if(!scheme)return true; // IEM has already contributed to the transport rows.
  tcr::relax<<<1,tcr::threads,0,d.stream>>>(group.plan.front(),group.slabs,count);
  for(const auto& t:d.tiles)
    if(!material::apply_roots(view(*t.run),t.gas->gas,t.gas->reactors))return false;
  return true;
}

bool restore_fields(Domain& d) {
  using namespace material;
  for(const auto& t:d.tiles) {
    const auto& gas=*t.gas;
    if(!boundary(*t.run,gas.gas,gas.reactors,gas.patch))return false;
  }
  // The aligned-gas deck completes physical edges before exchanging both
  // overlap layers. Each crossing edge then comes from exactly one owner.
  if(!halo(d,[](const Tile&,Step a){return a.trial.f+6*a.work.grid.full;},40,2,true))return false;
  for(const auto& t:d.tiles) {
    const auto& gas=*t.gas;
    recover<<<blocks(t.grid.n),block_size,0,d.stream>>>(view(*t.run),gas.gas,gas.reactors);
  }
  if(cudaGetLastError()!=cudaSuccess ||
     !halo(d,[](const Tile&,Step a){return a.trial.mean;},8,2,true,true) ||
     !halo(d,[](const Tile& t,Step){return t.gas->reactors.variance;},8,2,true,true) ||
     !halo(d,[](const Tile&,Step a){return a.trial.drhodp;}) ||
     !halo(d,[](const Tile&,Step a){return a.trial.rho;}) ||
     !halo(d,[](const Tile&,Step a){return a.trial.temp;}) ||
     !halo(d,[](const Tile& t,Step){return t.gas->reactors.heat;}))return false;
  for(const auto& t:d.tiles) {
    const auto& gas=*t.gas;
    const auto a=view(*t.run);
    const int n=blocks(t.grid.n);
    edges<false,true><<<n,block_size,0,d.stream>>>(a,gas.gas,gas.reactors.report,gas.patch.cuts);
    edges<true,true><<<n,block_size,0,d.stream>>>(a,gas.gas,gas.reactors.report,gas.patch.cuts);
  }
  if(cudaGetLastError()!=cudaSuccess ||
     !halo(d,[](const Tile&,Step a){return a.trial.rho;},1,2) ||
     !halo(d,[](const Tile&,Step a){return a.trial.temp;}))return false;
  for(const auto& t:d.tiles) {
    const auto& gas=*t.gas;
    history<<<blocks(t.grid.full),block_size,0,d.stream>>>(view(*t.run),gas.gas,gas.reactors);
  }
  return cudaGetLastError()==cudaSuccess &&
         halo(d,[](const Tile&,Step a){return a.trial.drhodp;});
}
}  // namespace

bool react_fields(Domain& d,StepLog& log,bool (*stop)()) {
  if(!d.material || d.tiles.empty() || d.tiles.size()!=d.material->plan.size())return false;
  log.phase=Phase::mix;
  if(!mix_fields(d) || !mark(d.root(),Stage::mix))return false;
  for(const auto& t:d.tiles)
    if(!material::prepare(*t.run,t.gas->gas,t.gas->reactors))return false;
  log.phase=Phase::chemistry;
  if(stop && stop())return false;
  // Consecutive pairs share a launch only. Compaction, BDF state, source
  // scatter and the stopping criteria remain independent in each tile.
  const int count=int(d.tiles.size());
  for(int r=0;r+1<count;r+=2)
    if(!material::react_pair(d.tiles[r],d.tiles[r+1],d.stream))return false;
  if(count%2) {
    const auto& t=d.tiles.back();
    if(!material::react(*t.run,t.gas->gas,t.gas->reactors))return false;
  }
  if(!mark(d.root(),Stage::react))return false;
  log.phase=Phase::thermal;
  if(!restore_fields(d))return false;
  const auto& group=*d.material;
  reaction_totals<<<1,1,0,d.stream>>>(group.slabs,int(d.tiles.size()),group.totals);
  return cudaGetLastError()==cudaSuccess &&
         read_scalars(d.root(),&log.chemistry,group.totals,sizeof(log.chemistry)) &&
         !log.chemistry.error && mark(d.root(),Stage::thermal);
}

}  // namespace hundun::detail::device
