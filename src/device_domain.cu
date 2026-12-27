// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#include <cuda_runtime.h>
#include "device_domain.cuh"
#include "device_group_detail.hpp"
#include "device_setup_detail.hpp"

#include <climits>
#include <cstdio>

namespace hundun::detail::device {
namespace {

// Source and target keep their own pitches. The two outside layers are
// copied in increasing global x on either side, as in BlockExchange.
template<class T>
__global__ void transfer(Mesh a,Mesh b,const T* src,T* dst,int count,int depth,int pad,
                         bool positive,bool tuples) {
  const int height=a.ny+2*pad;
  const int index=int(blockIdx.x*blockDim.x+threadIdx.x);
  const int points=height*(a.nz+2*pad)*depth;
  if(index>=points*count)return;
  const int plane=index/points,cell=index%points;
  const int j=cell/depth%height+2-pad,k=cell/(depth*height)+2-pad;
  const int i=cell%depth+2;
  const int p=i+(positive ? a.nx-depth : 0)+(a.nx+4)*(j+(a.ny+4)*k);
  const int q=i+(positive ? -depth : b.nx)+(b.nx+4)*(j+(b.ny+4)*k);
  const int from=tuples ? count*p+plane : plane*a.full+p;
  const int to=tuples ? count*q+plane : plane*b.full+q;
  dst[to]=src[from];
}

void add_links(const Tile& a,const Tile& b,int r,std::vector<CompactLink>& links) {
  const auto& lo=a.grid;
  const auto& hi=b.grid;
  for(int z=1;z<=lo.nz;++z)for(int y=1;y<=lo.ny;++y) {
    const int left=lo.nx+lo.sy*y+lo.sz*z,right=1+hi.sy*y+hi.sz*z;
    links.push_back({r,r+1,left,right-1});
    links.push_back({r+1,r,right,left+1});
  }
}

}  // namespace

bool pass_planes(const Domain& d,const Tile& from,const Tile& to,
                 const void* src,void* dst,int bytes,int count,
                 int depth,bool edges,bool tuples) {
  const auto a=from.grid,b=to.grid;
  if(depth<1 || depth>2 || a.nx<depth || b.nx<depth || !src || !dst ||
     a.ny!=b.ny || a.nz!=b.nz || count<1 ||
     count>INT_MAX/a.full || count>INT_MAX/b.full)return false;
  const bool positive=from.origin[0]+a.nx==to.origin[0];
  if(!positive && to.origin[0]+b.nx!=from.origin[0])return false;
  const int pad=edges ? depth : 0;
  const int total=(a.ny+2*pad)*(a.nz+2*pad)*depth*count;
  const int grid=1+(total-1)/256;
  if(bytes==4)
    transfer<<<grid,256,0,d.stream>>>(a,b,static_cast<const unsigned*>(src),
      static_cast<unsigned*>(dst),count,depth,pad,positive,tuples);
  else if(bytes==8)
    transfer<<<grid,256,0,d.stream>>>(a,b,static_cast<const unsigned long long*>(src),
      static_cast<unsigned long long*>(dst),count,depth,pad,positive,tuples);
  else return false;
  return cudaGetLastError()==cudaSuccess;
}

Domain* connect(const Slab* slabs,int count) try {
  if(count<2 || !slabs || !slabs->gas || !slabs->run)return nullptr;
  auto d=std::make_unique<Domain>();
  auto root=storage(*slabs->run);
  d->stream=root.stream;
  d->extent={0,root.grid.ny,root.grid.nz};
  d->tiles.reserve(count);
  const auto& cfg=*slabs->gas;
  std::vector<CompactLink> links;
  for(int r=0;r<count;++r) {
    const auto& v=slabs[r];
    if(!v.run || !v.gas || (r && !attach(*v.run,d->root())))return nullptr;
    for(const auto& b:d->tiles)if(b.run==v.run || b.gas==v.gas)return nullptr;
    const auto g=storage(*v.run).grid;
    const auto& gas=*v.gas;
    if(g.nx<2 || g.ny!=d->extent.y || g.nz!=d->extent.z ||
       gas.flow.sweeps!=cfg.flow.sweeps || gas.input.dt!=cfg.input.dt ||
       gas.input.cd!=cfg.input.cd || gas.baseline!=cfg.baseline ||
       gas.options.rate!=cfg.options.rate || gas.generator!=Generator::gfortran_xoshiro ||
       gas.flow.storage.back_pressure!=cfg.flow.storage.back_pressure ||
       gas.input.small!=cfg.input.small || gas.options.reference_time!=cfg.options.reference_time ||
       d->extent.x+g.nx+4LL>INT_MAX/width/(g.ny+4LL)/(g.nz+4LL))return nullptr;
    d->tiles.push_back({v.run,v.gas,{d->extent.x,0,0},g});
    d->extent.x+=g.nx;
    if(r)add_links(d->tiles[r-1],d->tiles[r],r-1,links);
  }
  d->observations=Arena{d->root()}.make<Observation>(count+1);
  d->reports.resize(count+1);
  d->directed=int(links.size());
  d->links=Arena{d->root()}.init(links);
  if(!bind_predictor(*d) || !bind_linear(*d) || !bind_mixture(*d) ||
     !bind_projection(*d))return nullptr;
  return d.release();
} catch(const std::exception& e) {
  std::fprintf(stderr,"CUDA domain setup: %s\n",e.what());
  return nullptr;
}

void disconnect(Domain* group) noexcept { delete group; }

}  // namespace hundun::detail::device
