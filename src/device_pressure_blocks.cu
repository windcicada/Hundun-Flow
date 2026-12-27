// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_pressure_blocks.cuh"

#include <climits>
#include <cmath>

namespace hundun::detail::device {
namespace {
constexpr int threads=128;
int blocks(int n) {return 1+(n-1)/threads;}
__device__ int index() {return int(blockIdx.x*blockDim.x+threadIdx.x);}
__device__ int address(Shape n,int x,int y,int z) {return x+n.x*(y+n.y*z);}

__global__ void register_tile(PressureGrid a,PressureTile t,int rank,int first) {
  const int i=index();
  if(!i)a.tiles[rank]=t;
  const auto& g=t.step.work.grid;
  if(i>=g.inside)return;
  const int x=t.origin[0]+i%g.nx,y=t.origin[1]+i/g.nx%g.ny,z=t.origin[2]+i/(g.nx*g.ny);
  const int id=address(a.extent,x,y,z);
  const int p=x+2+(a.extent.x+4)*(y+2+(a.extent.y+4)*(z+2));
  a.cell[id]={rank,i,first+i,0u};
  a.flag[p]=g.flag[g.owner(i)];
  a.volume[p]=g.volume[g.owner(i)];
}

struct Interface {
  int from,to;                     // source compact owner and target ghost, expanded
  int axis,side;                   // relative to target (low = 0, high = 1)
  int left,right;                  // local interior ids of source and target
  int global;                      // target spatial index
};

// Decode transport's compact route. A halo entry must represent a single
// Cartesian face, and the source must really own its physical neighbor.
__device__ bool decode(const PressureGrid& a,CompactLink e,Interface& q) {
  if(e.source<0 || e.source>=a.count || e.target<0 || e.target>=a.count ||
     e.source==e.target)return false;
  const auto& u=a.tiles[e.source];
  const auto& v=a.tiles[e.target];
  const auto& b=u.step.work.grid;
  const auto& c=v.step.work.grid;
  if(e.from<0 || e.from>=b.n || e.to<0 || e.to>=c.n)return false;
  const int source[]={e.from%b.sy-1,e.from/b.sy%(b.ny+2)-1,e.from/b.sz-1};
  int target[]={e.to%c.sy-1,e.to/c.sy%(c.ny+2)-1,e.to/c.sz-1};
  const int n[]={b.nx,b.ny,b.nz},m[]={c.nx,c.ny,c.nz};
  q.axis=-1;
  for(int d=0;d<3;++d) {
    if(source[d]<0 || source[d]>=n[d] || u.origin[d]+source[d]!=v.origin[d]+target[d])
      return false;
    if(target[d]<0 || target[d]>=m[d]) {
      if(q.axis>=0)return false;
      q.axis=d;
      q.side=target[d]==m[d];
      target[d]+=q.side?-1:1;
    }
  }
  if(q.axis<0)return false;
  q.from=b.expand(e.from);
  q.to=c.expand(e.to);
  q.left=source[0]+b.nx*(source[1]+b.ny*source[2]);
  q.right=target[0]+c.nx*(target[1]+c.ny*target[2]);
  q.global=address(a.extent,v.origin[0]+target[0],v.origin[1]+target[1],v.origin[2]+target[2]);
  const int j=2*q.axis+q.side;
  return b.flag[q.from]==c.flag[q.to] &&
         v.geometry.patch[6*q.right+j].mark==-100 &&
         u.geometry.patch[6*q.left+(j^1)].mark==-100;
}

enum class Pass { route, face, increment };
template<Pass pass>
__global__ void transfer(PressureGrid a) {
  const int i=index();
  if(i>=a.directed)return;
  const auto e=a.links[i];
  Interface q{};
  if(!decode(a,e,q)) {atomicOr(a.fault,1);return;}
  if constexpr(pass==Pass::route) {
    const unsigned bit=1u<<(2*q.axis+q.side);
    if(atomicOr(&a.cell[q.global].received,bit)&bit)atomicOr(a.fault,2);
  } else {
    const auto& u=a.tiles[e.source];
    const auto& v=a.tiles[e.target];
    const auto& b=u.step.work.grid;
    const auto& c=v.step.work.grid;
    const auto& src=u.step.trial;
    const auto& dst=v.step.trial;
    if constexpr(pass==Pass::increment) {
      // The stencil uses the nearest layer, but pressure_field also
      // exchanges the second one. The high part is checkpointed as f[3].
      const int sign=q.side ? 1 : -1;
      const int first=q.axis==0?1:q.axis==1?b.nx+4:(b.nx+4)*(b.ny+4);
      const int second=q.axis==0?1:q.axis==1?c.nx+4:(c.nx+4)*(c.ny+4);
      const int length=q.axis==0?b.nx:q.axis==1?b.ny:b.nz;
      for(int k=0;k<2 && k<length;++k) {
        const int from=q.from+k*sign*first,to=q.to+k*sign*second;
        dst.f[3*c.full+to]=src.f[3*b.full+from];
        v.projection.remainder[to]=u.projection.remainder[from];
      }
    } else {
      // Oriented flux is indexed by the positive-side cell on BOTH blocks.
      // The negative-side owner writes its own high face during correction.
      if(!q.side) {
        const int h=q.axis==0?1:q.axis==1?b.nx+4:(b.nx+4)*(b.ny+4);
        dst.face[q.axis*c.full+c.owner(q.right)]=src.face[q.axis*b.full+q.from+h];
      }
      dst.p[q.to]=src.p[q.from];
    }
  }
}

__global__ void check_routes(PressureGrid a,int n) {
  const int i=index();
  if(i>=n)return;
  const auto q=a.cell[i];
  const auto& t=a.tiles[q.rank];
  const auto& g=t.step.work.grid;
  const int x[]={q.local%g.nx,q.local/g.nx%g.ny,q.local/(g.nx*g.ny)};
  const int m[]={g.nx,g.ny,g.nz},e[]={a.extent.x,a.extent.y,a.extent.z};
  unsigned mask=0;
  for(int j=0;j<6;++j) {
    const int d=j/2;
    const bool edge=j%2?x[d]==m[d]-1:x[d]==0;
    const bool physical=edge && (j%2?t.origin[d]+m[d]==e[d]:t.origin[d]==0);
    if(edge && !physical)mask|=1u<<j;
    if((t.geometry.patch[6*q.local+j].mark==-100)==physical)atomicOr(a.fault,4);
  }
  if(mask!=q.received)atomicOr(a.fault,8);
}
}  // namespace

bool connect_pressure(PressureGrid a,const PressureTile* host) {
  const auto n=a.extent;
  if(!a.stream || !host || !a.tiles || a.count<2 || !a.links || a.directed<2 ||
     !a.cell || !a.flag || !a.volume || !a.rows || !a.totals || !a.active || !a.fault ||
     n.x<=0 || n.y<=0 || n.z<=0 || (n.x+4LL)>INT_MAX/(n.y+4LL)/(n.z+4LL) ||
     (n.x+2LL)>INT_MAX/(n.y+2LL)/(n.z+2LL))return false;
  const int extent[]={n.x,n.y,n.z};
  int total=0;
  for(int b=0;b<a.count;++b) {
    const auto& t=host[b];
    const auto& g=t.step.work.grid;
    if(!t.step.work.stream || !t.geometry.patch || !t.projection.rows ||
       !t.projection.remainder || !t.increment || !g.flag || !g.volume ||
       g.nx<=0 || g.ny<=0 || g.nz<=0)return false;
    const int m[]={g.nx,g.ny,g.nz};
    for(int d=0;d<3;++d)
      if(t.origin[d]<0 || t.origin[d]>extent[d]-m[d])return false;
    for(int k=0;k<b;++k) {
      const auto& u=host[k];
      const auto& h=u.step.work.grid;
      const int w[]={h.nx,h.ny,h.nz};
      bool overlap=true;
      for(int d=0;d<3;++d)
        overlap&=t.origin[d]+m[d]>u.origin[d] && u.origin[d]+w[d]>t.origin[d];
      if(overlap)return false;
    }
    total+=g.inside;
  }
  if(total!=n.inside() || cudaMemsetAsync(a.fault,0,sizeof(int),a.stream)!=cudaSuccess)return false;
  int first=0;
  for(int b=0;b<a.count;++b) {
    const int count=host[b].step.work.grid.inside;
    register_tile<<<blocks(count),threads,0,a.stream>>>(a,host[b],b,first);
    if(cudaGetLastError()!=cudaSuccess)return false;
    first+=count;
  }
  transfer<Pass::route><<<blocks(a.directed),threads,0,a.stream>>>(a);
  if(cudaGetLastError()!=cudaSuccess)return false;
  check_routes<<<blocks(total),threads,0,a.stream>>>(a,total);
  return cudaGetLastError()==cudaSuccess;
}

bool exchange_pressure(PressureGrid a,bool increments) {
  if(!a.stream || a.directed<=0)return false;
  const int count=blocks(a.directed);
  if(increments)transfer<Pass::increment><<<count,threads,0,a.stream>>>(a);
  else transfer<Pass::face><<<count,threads,0,a.stream>>>(a);
  return cudaGetLastError()==cudaSuccess;
}
}  // namespace hundun::detail::device
