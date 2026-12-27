// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_spray.cuh"
#include <cmath>

namespace hundun::detail::device::liquid {
namespace {

__global__ void reset(int compact,int full,Source target,unsigned* fault) {
  const int p=int(blockIdx.x*blockDim.x+threadIdx.x);
  if (!p) *fault=0;
  if (p>=full) return;
  target.derivative[p]=0.f;
  target.kinetic[p]=0.;
  if (p>=compact) return;
  target.mass[p]=target.heat[p]=0.f;
  for (int d=0;d<3;++d) target.force[d][p]=0.f;
}

// The thermal update uses hv(T0)-L(T0) and constant liquid cp over dt.
// A disappearing remnant carries its final liquid enthalpy. Heating the
// remnant to vapor again would count latent heat twice.
__device__ void accumulate(Transfer& t,const Change& p,double dt) {
  const double m0=p.mass_before*p.weight;
  const double m1=p.mass_after*p.weight-p.removed;
  const double h0=p.vapor_enthalpy-p.latent_heat;
  const double h1=h0+p.heat_capacity*(p.temperature_after-p.temperature_before);
  const double dm=p.delta_mass-p.removed;
  const double dh=p.delta_enthalpy-p.removed*h1;
  t.gas[0]-=dm/dt;
  t.gas[1]-=dh/dt;
  t.loss[0]+=(m0-m1)/dt;
  t.loss[1]+=(m0*h0-m1*h1)/dt;
  for (int d=0;d<3;++d) {
    const double u=p.before[d],v=p.after[d];
    const double impulse=m0*(v-u)/dt;
    const double carried=-v*dm/dt;
    t.gas[2+d]+=carried-impulse;
    t.loss[2+d]+=(m0*u-m1*v)/dt;
    t.kinetic+=.5*(m0*u*u-m1*v*v)/dt;
  }
}

// One owner per occupied cell, preserving the CPU sum and casting once.
__global__ void apply(Mesh grid,double dt,const Change* changes,int parcels,
                      const Range* ranges,int cells,Source target,Transfer* ledger,
                      unsigned* fault) {
  const int i=int(blockIdx.x*blockDim.x+threadIdx.x);
  if (i>=cells) return;
  const auto span=ranges[i];
  const int q=span.cell;
  if (q<0 || q>=grid.n || span.begin<0 || span.begin>=span.end || span.end>parcels ||
      (i==0 ? span.begin!=0 : ranges[i-1].cell>=q || ranges[i-1].end!=span.begin) ||
      (i+1==cells ? span.end!=parcels : ranges[i+1].cell<=q)) {
    atomicOr(fault,1u);
    return;
  }
  const int p=grid.expand(q);
  const int x=q%grid.sy,y=q/grid.sy%(grid.ny+2),z=q/grid.sz;
  if (!x || x>grid.nx || !y || y>grid.ny || !z || z>grid.nz || grid.flag[p]!=1) {
    atomicOr(fault,2u);
    return;
  }
  Transfer sum{};
  for (int j=span.begin;j<span.end;++j) accumulate(sum,changes[j],dt);
  bool valid=sum.gas[0]>=0. && isfinite(sum.kinetic);
  for (int k=0;k<5;++k)
    valid=valid && isfinite(float(sum.gas[k])) && isfinite(sum.loss[k]);
  if (!valid) {
    atomicOr(fault,4u);
    return;
  }
  ledger[i]=sum;
  target.mass[q]=float(-sum.gas[0]);
  target.heat[q]=float(-sum.gas[1]);
  for (int d=0;d<3;++d) target.force[d][q]=float(-sum.gas[2+d]);
  target.kinetic[p]=sum.kinetic;
}
} // namespace

bool deposit(cudaStream_t stream,Mesh grid,double dt,const Change* changes,int parcels,
             const Range* ranges,int cells,Source source,Transfer* ledger,unsigned* fault) {
  if (!stream || !fault || !source.mass || !source.heat || !source.derivative ||
      !source.kinetic || !source.force[0] || !source.force[1] || !source.force[2] ||
      grid.n<=0 || grid.full<grid.n || !grid.flag || !(dt>0. && std::isfinite(dt)) ||
      cells<0 || cells>grid.inside || parcels<cells || (!cells && parcels) ||
      (cells && (!changes || !ranges || !ledger))) return false;
  reset<<<1+(grid.full-1)/256,256,0,stream>>>(grid.n,grid.full,source,fault);
  if (cudaGetLastError()!=cudaSuccess) return false;
  if (!cells) return true;
  apply<<<1+(cells-1)/64,64,0,stream>>>(grid,dt,changes,parcels,ranges,cells,source,ledger,fault);
  return cudaGetLastError()==cudaSuccess;
}

} // namespace hundun::detail::device::liquid
