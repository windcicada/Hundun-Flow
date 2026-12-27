// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#include <cuda_runtime.h>

#include "device_domain.cuh"
#include "device_sample_detail.hpp"

namespace hundun::detail::device {
namespace {

// Raw thermal sources of physical fields are averaged in FP64. The
// auxiliary source and rounded mean heat used for other output are excluded.
__device__ bool read_cell(const Mesh& g,History state,Sampling s,int p,ProbeReading& v) {
  if(p<0 || p>=g.full || g.flag[p]!=1)return false;
  v.density=state.mass[p];
  if(!(v.density>0. && isfinite(v.density)))return false;
  for(int d=0;d<3;++d)v.value[d]=state.f[d*g.full+p];
  v.value[SampleRow::temperature]=state.temp[p];
  v.value[SampleRow::pressure]=s.absolute[p];
  v.value[SampleRow::fuel]=state.mean[8*p]*s.fuel_weight;
  double source=0.;
  for(int i=1;i<=4;++i)source+=state.hdot[5*p+i];
  v.value[SampleRow::power]=source/4.;
  for(double q:v.value)if(!isfinite(q))return false;
  return true;
}

__global__ void update_cells(Mesh g,History state,Sampling s,double dt,double elapsed) {
  const int i=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(i>=g.inside)return;
  const int p=g.owner(i);
  if(g.flag[p]!=1)return;
  ProbeReading v{};
  if(!read_cell(g,state,s,p,v)) {atomicOr(s.error,1);return;}
  using Row=SampleRow;
  auto* row=s.moments+std::size_t(i)*Row::stride;
  const double weight=dt*v.density;
  row[Row::density_time]+=weight;
  for(int j=0;j<Row::width;++j) {
    Row::update(v.value[j],dt,elapsed,row[Row::mean+j],row[Row::moment+j]);
    Row::update(v.value[j],weight,row[Row::density_time],row[Row::favre+j],row[Row::mass_moment+j]);
  }
}

__global__ void read_probes(Mesh g,History state,Sampling s) {
  const int i=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(i<s.count && !read_cell(g,state,s,s.cells[i],s.points[i]))atomicOr(s.error,2);
}

}  // namespace

bool sample(Resident& run,const Sampling& s,double dt,double elapsed,bool statistics,ProbeReading* probes) {
  if(!statistics && (!probes || !s.count))return true;
  const auto state=current(run);
  const auto work=storage(run);
  const auto g=work.grid;
  if(!state.f || !s.error || !s.absolute || !s.fuel_weight ||
     cudaMemsetAsync(s.error,0,sizeof(int),work.stream)!=cudaSuccess)return false;
  if(statistics) {
    if(!s.moments || !(dt>0. && elapsed>=dt))return false;
    update_cells<<<1+(g.inside-1)/256,256,0,work.stream>>>(g,state,s,dt,elapsed);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  if(probes && s.count) {
    if(!s.cells || !s.points || s.count<0)return false;
    read_probes<<<1+(s.count-1)/64,64,0,work.stream>>>(g,state,s);
    if(cudaGetLastError()!=cudaSuccess)return false;
  }
  int error=0;
  if(!sample_status(run,&error,s.error) || error)return false;
  return !probes || !s.count || inspect(run,probes,s.points,sizeof(*probes)*s.count);
}

}  // namespace hundun::detail::device
