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

// Source and target keep their own pitches. Both normal layers copy
// in increasing global index, including on the negative side.
template<class T>
__global__ void transfer(Mesh a,Mesh b,const T* src,T* dst,int count,int stride,
                         int start,int dest,int nx,int ny,int points) {
  const int index=int(blockIdx.x*blockDim.x+threadIdx.x);
  if(index>=points*count)return;
  const int plane=index/points,cell=index%points;
  const int i=cell%nx,j=cell/nx%ny,k=cell/(nx*ny);
  const int p=start+i+(a.nx+4)*(j+(a.ny+4)*k);
  const int q=dest+i+(b.nx+4)*(j+(b.ny+4)*k);
  const int from=stride ? stride*p+plane : plane*a.full+p;
  const int to=stride ? stride*q+plane : plane*b.full+q;
  dst[to]=src[from];
}

// Compact one-layer stencils have no edge slots to exchange. For each
// positive face create both directions with the receiving rank's pitch.
void add_links(const Domain& d,int rank,bool z,std::vector<CompactLink>& links) {
  const auto& tile=d.tiles[rank];
  const int next=tile.peer[z ? 5 : 1];
  if(next<0)return;
  const auto& a=tile.grid;
  const auto& b=d.tiles[next].grid;
  for(int t=1;t<=(z ? a.nx : a.nz);++t)for(int y=1;y<=a.ny;++y) {
    const int owner=y*a.sy+(z ? t+a.sz*a.nz : a.nx+a.sz*t);
    const int ghost=y*b.sy+(z ? t : b.sz*t);
    links.push_back({rank,next,owner,ghost});
    links.push_back({next,rank,ghost+(z ? b.sz : 1),owner+(z ? a.sz : 1)});
  }
}

int first_cell(const Mesh& m,bool z,int start,int pad) {
  const int i=z ? 2-pad : start;
  const int k=z ? start : 2-pad;
  return i+(m.nx+4)*(2-pad+(m.ny+4)*k);
}

bool pass_fields(const Domain& d,const Tile& from,const Tile& to,
                 const void* src,void* dst,int bytes,int count,int stride,int depth,bool edges) {
  const auto a=from.grid,b=to.grid;
  const int pitch=stride ? stride : count;
  if(depth<1 || depth>2 || !src || !dst || count<1 || pitch<count ||
     pitch>INT_MAX/a.full || pitch>INT_MAX/b.full || a.ny!=b.ny)return false;
  const bool z=from.origin[2]!=to.origin[2];
  if(z ? a.nx!=b.nx || from.origin[0]!=to.origin[0] : a.nz!=b.nz)return false;
  const int axis=z ? 2 : 0,na=z ? a.nz : a.nx,nb=z ? b.nz : b.nx;
  if(na<depth || nb<depth)return false;
  const bool positive=from.origin[axis]+na==to.origin[axis];
  if(!positive && to.origin[axis]+nb!=from.origin[axis])return false;
  const int pad=edges ? depth : 0;
  const int start=first_cell(a,z,positive ? na+2-depth : 2,pad);
  const int dest=first_cell(b,z,positive ? 2-depth : nb+2,pad);
  const int nx=z ? a.nx+2*pad : depth,ny=a.ny+2*pad;
  const int points=nx*ny*(z ? depth : a.nz+2*pad);
  const int grid=1+(points*count-1)/256;
  if(bytes==4)
    transfer<<<grid,256,0,d.stream>>>(a,b,static_cast<const unsigned*>(src),
      static_cast<unsigned*>(dst),count,stride,start,dest,nx,ny,points);
  else if(bytes==8)
    transfer<<<grid,256,0,d.stream>>>(a,b,static_cast<const unsigned long long*>(src),
      static_cast<unsigned long long*>(dst),count,stride,start,dest,nx,ny,points);
  else return false;
  return cudaGetLastError()==cudaSuccess;
}

}  // namespace

bool pass_planes(const Domain& d,const Tile& from,const Tile& to,
                 const void* src,void* dst,int bytes,int count,
                 int depth,bool edges,bool tuples) {
  return pass_fields(d,from,to,src,dst,bytes,count,tuples ? count : 0,depth,edges);
}

bool pass_component(const Domain& d,const Tile& from,const Tile& to,
                    const void* src,void* dst,int bytes,int stride,int depth,bool edges) {
  return stride>0 && pass_fields(d,from,to,src,dst,bytes,1,stride,depth,edges);
}

Domain* connect(const Slab* slabs,int count,int blocks_x) try {
  if(count<2 || count>65535 || blocks_x<1 || count%blocks_x ||
     !slabs || !slabs->gas || !slabs->run)return nullptr;
  auto d=std::make_unique<Domain>();
  auto root=storage(*slabs->run);
  d->stream=root.stream;
  d->extent={0,root.grid.ny,0};
  d->tiles.reserve(count);
  const auto& cfg=*slabs->gas;
  for(int r=0;r<count;++r) {
    const auto& v=slabs[r];
    if(!v.run || !v.gas)return nullptr;
    for(const auto& b:d->tiles)if(b.run==v.run || b.gas==v.gas)return nullptr;
    if(r && !attach(*v.run,d->root()))return nullptr;
    const auto g=storage(*v.run).grid;
    const auto& gas=*v.gas;
    const int ix=r%blocks_x,iz=r/blocks_x;
    if(g.nx<2 || g.nz<2 || g.ny!=d->extent.y ||
       (iz && g.nx!=d->tiles[ix].grid.nx) || (ix && g.nz!=d->tiles[r-ix].grid.nz) ||
       gas.flow.sweeps!=cfg.flow.sweeps || gas.input.dt!=cfg.input.dt ||
       gas.input.cd!=cfg.input.cd || gas.baseline!=cfg.baseline ||
       gas.options.rate!=cfg.options.rate || gas.generator!=Generator::gfortran_xoshiro ||
       gas.flow.storage.back_pressure!=cfg.flow.storage.back_pressure ||
       gas.input.small!=cfg.input.small || gas.options.reference_time!=cfg.options.reference_time)
      return nullptr;
    const int x=ix ? d->tiles[r-1].origin[0]+d->tiles[r-1].grid.nx : 0;
    const int z=iz ? d->tiles[r-blocks_x].origin[2]+d->tiles[r-blocks_x].grid.nz : 0;
    if(x+4LL+g.nx>INT_MAX/width/(g.ny+4LL)/(z+4LL+g.nz))return nullptr;
    d->tiles.push_back({v.run,v.gas,{x,0,z},g});
    for(int f=0;f<6;++f)d->tiles.back().peer[f]=peer_rank(r,blocks_x,count/blocks_x,f);
    if(!iz)d->extent.x=x+g.nx;
    if(!ix)d->extent.z=z+g.nz;
  }
  std::vector<CompactLink> links;
  for(int r=0;r<count;++r) {
    add_links(*d,r,false,links);
    add_links(*d,r,true,links);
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
