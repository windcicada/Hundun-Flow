// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#include <cuda_runtime.h>
#include "device_step_detail.hpp"
#include "device_domain.cuh"
#include <cfloat>
#include <cmath>
#include <climits>

namespace hundun::detail::device {
namespace {
using O=Observation;
constexpr int tile=32;
constexpr int locations=8*O::fields;

__device__ void clear(O& b) {
  b=O{};
  for(int k=0;k<2*O::fields;++k) {
    b.location[k]=INT_MAX;
    b.sample[4*k]=k%2 ? FLT_MAX : -FLT_MAX;
  }
}

__device__ void join(O& b,const O& c) {
  for(int j=0;j<O::nq;++j)b.sums[j]+=c.sums[j];
  for(int j=0;j<O::nf;++j)b.flows[j]+=c.flows[j];
  for(int j=0;j<O::nm;++j)b.mix[j]+=c.mix[j];
  b.work+=c.work;
  b.change+=c.change;
  b.owner_change+=c.owner_change;
  b.energy_error=fmax(b.energy_error,c.energy_error);
  b.mass_error=fmax(b.mass_error,c.mass_error);
  b.bad|=c.bad;
  b.defect=fmaxf(b.defect,c.defect);
  b.owners+=c.owners;
  b.gradient+=c.gradient;
  b.risk+=c.risk;
  b.sample[locations+1]+=c.sample[locations+1];
  for(int j=0;j<2*O::fields;++j) {
    const float x=b.sample[4*j],y=c.sample[4*j];
    if((j%2 ? y<x : y>x) || (x==y && c.location[j]<b.location[j])) {
      b.location[j]=c.location[j];
      b.sample[4*j]=y;
    }
  }
}

__device__ void cell(O& b,const Step& a,FlowGeometry geo,material::Input in,
                     material::Scratch s,material::Storage storage,int i) {
  const auto& g=a.work.grid;
  const int p=g.owner(i);
  if(s.sample)b.defect=s.sample[i].defect;
  if(g.flag[p]!=1)return;
  const auto& q=a.trial;
  const auto& m=*in.model;
  const int stride[]={1,g.nx+4,(g.nx+4)*(g.ny+4)};
  const float* flux[]={q.face,q.face+g.full,q.face+2*g.full};
  const double volume=fabs(double(g.volume[p])),mass=volume*q.mass[p];
  const double rate=(q.mass[p]-a.accepted.mass[p])/in.dt;
  double div=0.;
  for(int d=0;d<3;++d)div+=double(flux[d][p+stride[d]])-flux[d][p];
  const double residual=volume*(rate+div/double(g.volume[p]));
  if(!(volume>0. && mass>0. && q.rho[p]>0.f && q.temp[p]>0.f &&
       storage.absolute[p]>0.f && q.drhodp[p]>0.f))b.bad=1;
  b.sample[locations+1]=1.f;
  b.sums[O::mass]=mass;
  // Reduce changes, without subtracting two separately rounded global
  // inventories (or using the host sum of the restarted image).
  b.change=volume*(q.mass[p]-a.accepted.mass[p]);
  b.sums[O::signed_rate]=residual;
  b.sums[O::absolute_rate]=fabs(residual);
  if(geo.inlet[p]) {
    ++b.owners;
    b.sums[O::owner_mass]=mass;
    b.owner_change=b.change;
    b.sums[O::net]=div;
    if(g.flag[p-stride[1]]!=1)b.sums[O::face_fuel]=flux[1][p];
    for(int d=0;d<3;++d) {
      const int l=p-stride[d],r=p+stride[d];
      if(g.flag[r]==1)b.sums[O::fluid]+=flux[d][r];
      if(g.flag[l]==1)b.sums[O::fluid]-=flux[d][p];
    }
  }
  if(storage.budget) {
    const auto& v=storage.budget[i];
    // The pressure work is per unit mass at the start of the step.
    b.work=v.work*(volume*a.accepted.mass[p]);
    b.energy_error=fabs(v.energy_error);
    b.mass_error=fabs(v.mass_error);
    if(!isfinite(b.work+b.energy_error+b.mass_error))b.bad=1;
  }
  if(a.layout.tcr) {
    b.mix[O::volume]=volume;
    b.mix[O::kappa]=volume*s.choice[p].pick;
    const auto& v=s.sample[i];
    b.mix[O::before]=volume*v.before;
    b.mix[O::after]=volume*v.after;
    b.mix[O::predicted]=volume*v.predicted;
    b.gradient=v.gradient;
    b.risk=v.risk;
  }
  float heat=0.f;
  for(int f=1;f<=4;++f)heat+=q.hdot[5*p+f];
  heat*=.25f;
  b.flows[O::power]=heat*fabsf(g.volume[p]);
  const float u=q.f[p],v=q.f[p+g.full],w=q.f[p+2*g.full];
  const float mach=sqrtf(u*u+v*v+w*w)*sqrtf(q.drhodp[p]);
  const auto* source=q.rate+8*p;
  const float product=float(source[2])+float(source[3])+.5f*float(source[4]);
  const float cdot=.5f*(.5f*product-float(source[0]));
  const float values[]={u,v,w,mach,storage.absolute[p],q.temp[p],
      q.mean[8*p]*float(m.weight[0]),q.mean[8*p+1]*float(m.weight[1]),cdot,heat};
  for(int j=0;j<O::fields;++j) {
    if(!isfinite(values[j]))b.bad=1;
    b.sample[8*j]=b.sample[8*j+4]=values[j];
    b.location[2*j]=b.location[2*j+1]=p;
  }
}

__device__ void face(O& b,const Step& a,material::Patch patch,int i) {
  const auto* record=patch.face+4*i;
  const int side=record[0],p=record[1],q=record[2],mark=record[3];
  if(mark!=-1 && mark!=-2)return; // other patch types rejected on setup
  const auto* flux=a.trial.face+(side/2)*a.work.grid.full;
  const float inward=side%2 ? -flux[q] : flux[p];
  const float local=a.trial.mean[8*q];
  if(mark==-1) {
    if(a.work.grid.flag[p]==1) {
      b.flows[O::inlet]+=inward;
      b.sums[O::face_inlet]+=inward;
    }
    const float imposed=patch.values[patch.fields*i+6];
    b.flows[O::fuel_in]+=inward*(fabsf(imposed)<=1.e-30f?local:imposed);
  } else {
    if(a.work.grid.flag[p]==1)b.sums[O::outlet]-=double(inward);
    b.flows[O::fuel_out]-=inward*local;
  }
}

__device__ void reduce(O* rows) {
  __syncthreads();
  for(int width=1;width<tile;width*=2) {
    if(threadIdx.x%(2*width)==0)join(rows[threadIdx.x],rows[threadIdx.x+width]);
    __syncthreads();
  }
}

__global__ void tile_report(Step a,FlowGeometry geo,material::Input in,material::Scratch s,
                            material::Storage storage,material::Patch patch,O* partial) {
  __shared__ O rows[tile];
  auto& b=rows[threadIdx.x];
  clear(b);
  const int i=tile*blockIdx.x+threadIdx.x;
  if(i<a.work.grid.inside)cell(b,a,geo,in,s,storage,i);
  if(i<patch.count)face(b,a,patch,i);
  reduce(rows);
  if(!threadIdx.x)partial[blockIdx.x]=rows[0];
}

__global__ void block_report(int cells,int count,FlowGeometry geo,float inlet,O* partial) {
  __shared__ O rows[tile];
  auto& b=rows[threadIdx.x];
  clear(b);
  for(int i=int(threadIdx.x);i<count;i+=tile)join(b,partial[i]);
  reduce(rows);
  if(threadIdx.x)return;
  b.sample[locations]=float(cells);
  b.flows[O::immersed]=inlet;
  for(int j=0;j<2*O::fields;++j) {
    const int p=b.location[j];
    if(p==INT_MAX)b.bad=1;
    else for(int d=0;d<3;++d)b.sample[4*j+1+d]=geo.cell[d][p];
  }
  if(!isfinite(b.change) || !isfinite(b.owner_change))b.bad=1;
  for(double x:b.sums)if(!isfinite(x))b.bad=1;
  for(float x:b.flows)if(!isfinite(x))b.bad=1;
  for(double x:b.mix)if(!isfinite(x))b.bad=1;
  partial[0]=b;
}

// Match report_exit at two distinct states. The chemistry workspace keeps
// its previous variance only until it is reused for the new physical step.
template<class State>
__global__ void exit_state(Mesh g,State a,ExitBoundary boundary,const material::Model* m,
                           const float* variance,ExitSample* total) {
  using E=ExitSample;
  __shared__ E rows[tile];
  auto& v=rows[threadIdx.x];
  v=E{};
  auto* q=v.value;
  for(int i=int(threadIdx.x);i<boundary.count;i+=tile) {
    const auto& f=boundary.faces[i];
    const int d=f.side/2,p=f.owner,sign=(f.side&1)?1:-1;
    const int h=d==0?1:d==1?g.nx+4:(g.nx+4)*(g.ny+4);
    const int ghost=p+sign*h,r=sign<0?p:ghost;
    const double mass=sign*a.face[d*g.full+r];
    ++q[E::faces];
    q[E::net]+=mass;
    const int j=p*8+7,k=ghost*8+7;
    if(a.mean[j]!=a.mean[k])++q[E::mean_gap];
    if(variance && variance[j]!=variance[k])++q[E::variance_gap];
    if(mass>=0.)continue;
    ++q[E::inward];
    q[E::mass]-=mass;
    q[E::area]+=f.area;
    q[E::temperature]-=mass*a.temp[p];
    double normal=0.;
    for(int n=0;n<3;++n)normal+=sign*double(a.f[n*g.full+p])*f.normal[n];
    if(normal>=0.) {++q[E::outward];q[E::opposing]-=mass;}
    for(int n=1;n<=4;++n) {
      const auto* x=a.f+(6+8*n)*g.full+p;
      const double rate=-mass*.25;
      q[E::enthalpy]+=rate*x[7*g.full];
      q[E::oxygen]+=rate*x[g.full]*m->weight[1];
      q[E::fuel]+=rate*x[0]*m->weight[0];
    }
  }
  __syncthreads();
  if(threadIdx.x)return;
  // The common stream visits rank IDs in order. Only one CTA per tile
  // reaches this point, so neither global atomics nor host planes are needed.
  for(int n=0;n<tile;++n)for(int i=0;i<E::count;++i)total->value[i]+=rows[n].value[i];
}

__global__ void summarize(const O* local,const FlowControl* control,O* out,int r) {
  out[r]=*local;
  out[r].flows[O::immersed]=control->immersed;
}

__global__ void finish_domain(O* reports,int count) {
  O& total=reports[count];
  total=reports[0];
  for(int r=1;r<count;++r) {
    const auto& other=reports[r];
    for(int j=0;j<2*O::fields;++j) {
      const float x=total.sample[4*j],y=other.sample[4*j];
      if(j%2 ? y<x : y>x)
        for(int k=1;k<=3;++k)total.sample[4*j+k]=other.sample[4*j+k];
    }
    total.sample[locations]+=other.sample[locations];
    join(total,other);
  }
}
}  // namespace

bool trace_exit(Resident& run,const GasStep& state,StepLog& log,const Domain* group,bool final) {
  auto* samples=state.exit_samples;
  if(!samples)return true;
  const auto stream=view(run).work.stream;
  if(!final && cudaMemsetAsync(samples,0,sizeof(log.exits),stream)!=cudaSuccess)return false;
  auto add=[&](Resident& r,const GasStep& s) {
    const auto& b=s.flow.projection.exit;
    if(!b.count)return true;
    const auto t=view(r);
    if(!b.faces || !t.trial.f || !s.gas.model)return false;
    if(final)exit_state<<<1,tile,0,stream>>>(t.work.grid,t.trial,b,s.gas.model,
                                              s.reactors.variance,samples+1);
    else exit_state<<<1,tile,0,stream>>>(t.work.grid,t.accepted,b,s.gas.model,
                                         s.reactors.variance,samples);
    return cudaGetLastError()==cudaSuccess;
  };
  if(group) {
    for(const auto& t:group->tiles)if(!add(*t.run,*t.gas))return false;
  } else if(!add(run,state))return false;
  if(!final)return true;
  if(!read_scalars(run,log.exits,samples,sizeof(log.exits)))return false;
  for(const auto& phase:log.exits)for(double v:phase.value)if(!std::isfinite(v))return false;
  return true;
}

int monitor_blocks(int cells,int faces) noexcept {
  return ((cells>faces?cells:faces)+tile-1)/tile;
}

static bool measure(Resident& run,const GasStep& state,StepLog& log) {
  const auto a=view(run);
  if(!a.trial.f || !state.monitor || !state.absolute ||
     (a.layout.tcr && (!state.reactors.sample || !state.reactors.choice)))return false;
  auto s=state.gas;
  s.dt=log.control.dt;
  const int cells=a.work.grid.inside;
  const int blocks=monitor_blocks(cells,state.patch.count);
  tile_report<<<blocks,tile,0,a.work.stream>>>(a,state.flow.geo,s,state.reactors,
    state.flow.storage,state.patch,state.monitor);
  if(cudaGetLastError()!=cudaSuccess)return false;
  block_report<<<1,tile,0,a.work.stream>>>(cells,blocks,state.flow.geo,log.control.immersed,state.monitor);
  return cudaGetLastError()==cudaSuccess;
}

bool observe(Resident& run,const GasStep& state,StepLog& log) {
  return measure(run,state,log) && trace_exit(run,state,log,nullptr,true) &&
         read_scalars(run,&log.totals,state.monitor,sizeof(Observation)) && !log.totals.bad;
}

bool observe(Domain& d,StepLog& log,Observation* partial) {
  const int n=int(d.tiles.size());
  for(int r=0;r<n;++r) {
    const auto& b=d.tiles[r];
    if(!measure(*b.run,*b.gas,log))return false;
    summarize<<<1,1,0,d.stream>>>(b.gas->monitor,b.gas->control,d.observations,r);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  finish_domain<<<1,1,0,d.stream>>>(d.observations,n);
  if(cudaGetLastError()!=cudaSuccess ||
     !read_scalars(d.root(),d.reports.data(),d.observations,(n+1)*sizeof(O)))return false;
  for(int r=0;r<n;++r)partial[r]=d.reports[r];
  log.totals=d.reports[n];
  return !log.totals.bad && trace_exit(d.root(),*d.tiles.front().gas,log,&d,true);
}

}  // namespace hundun::detail::device
