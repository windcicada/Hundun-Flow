// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include <math_constants.h>
#include "device_state.cuh"
#include "linsys_bicgstab_detail.hpp"

#include <climits>
#include <cstdio>
#include <memory>
#include <vector>

namespace hundun::detail::device {
namespace {

bool ok(cudaError_t status, const char* operation) {
  if (status==cudaSuccess) return true;
  std::fprintf(stderr,"CUDA %s: %s\n",operation,cudaGetErrorString(status));
  return false;
}

template<class T>
struct Buffer {
  T* ptr{};
  Buffer()=default;
  Buffer(const Buffer&)=delete;
  Buffer& operator=(const Buffer&)=delete;
  ~Buffer() { if(ptr)cudaFree(ptr); }
  bool create(std::size_t n,Info& info) {
    info.bytes+=n*sizeof(T);
    return ok(cudaMalloc(&ptr,n*sizeof(T)),"allocate block");
  }
  bool put(const T* from,std::size_t n,cudaStream_t stream,Cost& cost) {
    cost.upload+=n*sizeof(T);
    return ok(cudaMemcpyAsync(ptr,from,n*sizeof(T),cudaMemcpyHostToDevice,stream),"upload");
  }
  bool get(T* to,std::size_t n,cudaStream_t stream,Cost& cost) const {
    cost.download+=n*sizeof(T);
    return ok(cudaMemcpyAsync(to,ptr,n*sizeof(T),cudaMemcpyDeviceToHost,stream),"download");
  }
};

} // namespace

// No global CUDA state or default-stream traffic. Each application holds
// its own operator workspace. Stop using a block on any asynchronous error.
struct Stream {
  cudaStream_t handle{};
  ~Stream(){if(handle)cudaStreamDestroy(handle);}
};
struct Block {
  Mesh mesh{};
  int ordinal{};
  unsigned allocations{};
  std::shared_ptr<Stream> owner;
  cudaStream_t stream{};
  cudaEvent_t events[4]{};
  Buffer<int> order, offset, flag;
  Buffer<float> volume, face, rhs, x, vectors, diagonal;
  Buffer<double> mass, trial, slope;
  Buffer<Balance> balance;
  Buffer<PdfRow> rows;
  Buffer<Answer> answer;
  bool has_mass{}, pending{};

  ~Block() {
    if(stream)cudaStreamSynchronize(stream);
    for(auto ev:events)if(ev)cudaEventDestroy(ev);
  }
  bool begin(Cost& cost) {
    cost={};
    int current=-1;
    if(!ok(cudaGetDevice(&current),"current device") || current!=ordinal || !stamp(0))return false;
    pending=true;
    return true;
  }
  bool stamp(int j) {
    return ok(cudaEventRecord(events[j],stream),"stamp");
  }
  bool finish(Cost& cost) {
    if(!stamp(3) || !ok(cudaStreamSynchronize(stream),"complete"))return false;
    pending=false;
    return ok(cudaEventElapsedTime(&cost.upload_ms,events[0],events[1]),"upload time") &&
      ok(cudaEventElapsedTime(&cost.kernel_ms,events[1],events[2]),"kernel time") &&
      ok(cudaEventElapsedTime(&cost.download_ms,events[2],events[3]),"download time");
  }
};

namespace {
// Host arrays can be stack-local. An error after a successful enqueue
// must not allow the stream to outlive the borrowed memory.
struct Borrow {
  Block& block;
  ~Borrow() {
    if(block.pending) {
      ok(cudaStreamSynchronize(block.stream),"drain");
      block.pending=false;
      block.has_mass=false;
    }
  }
};
} // namespace

Block* open(Shape g,const int* flag,const float* volume,Info& info,Cost& cost) {
  info={}; cost={};
  const int x=g.x,y=g.y,z=g.z;
  // All row, lane and plane offsets in the kernels must fit in an int.
  if (!flag || !volume || x<=0 || y<=0 || z<=0 ||
      (x+4LL) > INT_MAX/width/(y+4LL)/(z+4LL)) return nullptr;
  cudaDeviceProp props{};
  if(!ok(cudaGetDevice(&info.index),"get device") ||
     !ok(cudaGetDeviceProperties(&props,info.index),"device properties") ||
     !ok(cudaDriverGetVersion(&info.driver),"driver version") ||
     !ok(cudaRuntimeGetVersion(&info.runtime),"runtime version"))return nullptr;
  info.major=props.major; info.minor=props.minor;
  std::snprintf(info.name,sizeof(info.name),"%s",props.name);
  auto b=std::make_unique<Block>();
  b->ordinal=info.index;
  b->owner=std::make_shared<Stream>();
  if(!ok(cudaStreamCreateWithFlags(&b->owner->handle,cudaStreamNonBlocking),"stream"))return nullptr;
  b->stream=b->owner->handle;
  for(auto& e:b->events)if(!ok(cudaEventCreate(&e),"event"))return nullptr;
  const int m=g.inside(), n=g.compact(), full=g.full(), levels=g.levels();
  const int sy=x+2,sz=sy*(y+2);
  // Stable i+j+k wavefronts only reorder mutually independent pivots.
  std::vector<int> offsets(levels+1),order(m);
  for(int k=0;k<z;++k)for(int j=0;j<y;++j)for(int i=0;i<x;++i) {
    ++offsets[1+i+j+k];
    const int p=i+2+(x+4)*(j+2+(y+4)*(k+2));
    if(flag[p]==1) {
      if(!(volume[p]>0.f && std::isfinite(volume[p])))return nullptr;
      ++info.fluid;
    }
  }
  if(!info.fluid)return nullptr;
  for(int i=1;i<=levels;++i)offsets[i]+=offsets[i-1];
  auto next=offsets;
  for(int k=0;k<z;++k)for(int j=0;j<y;++j)for(int i=0;i<x;++i)
    order[next[i+j+k]++]=i+1+sy*(j+1)+sz*(k+1);
  auto reserve=[&](auto& buffer,std::size_t count) {
    ++b->allocations;
    return buffer.create(count,info);
  };
  if(!reserve(b->order,m)||!reserve(b->offset,levels+1)||
     !reserve(b->flag,full)||!reserve(b->volume,full)||
     !reserve(b->mass,full)||!reserve(b->trial,full)||
     !reserve(b->slope,full)||!reserve(b->face,3*full)||
     !reserve(b->balance,m)||!reserve(b->rows,n)||
     !reserve(b->x,width*n)||!reserve(b->rhs,(width-1)*n)||
     !reserve(b->vectors,std::size_t(7)*width*n)||!reserve(b->diagonal,n)||
     !reserve(b->answer,width))return nullptr;
  b->mesh={x,y,z,n,m,full,sy,sz,levels,b->order.ptr,b->offset.ptr,b->flag.ptr,b->volume.ptr};
  Borrow borrow{*b};
  if(!b->begin(cost) ||
     !b->order.put(order.data(),m,b->stream,cost) ||
     !b->offset.put(offsets.data(),levels+1,b->stream,cost) ||
     !b->flag.put(flag,full,b->stream,cost) ||
     !b->volume.put(volume,full,b->stream,cost) ||
     !b->stamp(1) || !b->stamp(2) || !b->finish(cost)) return nullptr;
  return b.release();
}

void close(Block* block) noexcept { delete block; }

namespace {
__global__ void continuity(Mesh grid, float dt, const double* mass,
                           const double* trial, const double* slope,
                           const float* face, Balance* out) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=grid.inside)return;
  const int j=grid.owner(i);
  if(grid.flag[j]!=1) {out[i]={};return;}
  const int sx=grid.nx+4, sz=sx*(grid.ny+4);
  const int n=grid.full;
  double flow=double(face[j+1])-face[j];
  flow+=double(face[n+j+sx])-face[n+j];
  flow+=double(face[2*n+j+sz])-face[2*n+j];
  const double v=grid.volume[j];
  const double rate=v*(trial[j]-mass[j])/dt;
  const double error=-flow-rate;
  out[i]={error,rate,float(error/v),float(v*slope[j]/dt)};
}
} // namespace

bool join_stream(Block& child,const Block& parent) noexcept {
  if(child.pending || parent.pending || parent.ordinal!=child.ordinal ||
     !ok(cudaStreamSynchronize(child.stream),"attach block"))return false;
  child.owner=parent.owner;
  child.stream=parent.stream;
  return true;
}

Workspace workspace(Block& b) noexcept {
  return {b.mesh,b.stream,b.rows.ptr,b.rhs.ptr,b.x.ptr,b.answer.ptr,b.balance.ptr,b.slope.ptr,b.allocations,
          b.diagonal.ptr,b.vectors.ptr};
}

bool enqueue_storage(Block& b,float dt,const double* mass,const double* trial,
                     const double* slope,const float* face) {
  if(!(dt>0.f) || !std::isfinite(dt) || !mass || !trial || !slope || !face)return false;
  const auto m=b.mesh;
  continuity<<<(m.inside+255)/256,256,0,b.stream>>>(m,dt,mass,trial,slope,face,b.balance.ptr);
  return ok(cudaGetLastError(),"continuity");
}

bool storage(Block& b,float dt,const double* accepted,const double* trial,
             const double* slope,float* const* flux,Balance* out,Cost& cost) {
  const auto m=b.mesh;
  Borrow borrow{b};
  if(!(dt>0.f) || !std::isfinite(dt) || (!accepted && !b.has_mass) ||
     !trial || !slope || !flux || !flux[0] || !flux[1] || !flux[2] || !out || !b.begin(cost))return false;
  b.has_mass=false;
  if(accepted && !b.mass.put(accepted,m.full,b.stream,cost))return false;
  if(!b.trial.put(trial,m.full,b.stream,cost) ||
     !b.slope.put(slope,m.full,b.stream,cost))return false;
  const auto bytes=sizeof(float)*m.full;
  for(int d=0;d<3;++d) {
    if(!ok(cudaMemcpyAsync(b.face.ptr+d*m.full,flux[d],bytes,
               cudaMemcpyHostToDevice,b.stream),"face mass flux"))return false;
    cost.upload+=bytes;
  }
  if(!b.stamp(1) || !enqueue_storage(b,dt,b.mass.ptr,b.trial.ptr,b.slope.ptr,b.face.ptr) ||
     !b.stamp(2) ||
     !b.balance.get(out,m.inside,b.stream,cost) || !b.finish(cost))return false;
  b.has_mass=true;
  return true;
}

}  // namespace hundun::detail::device

#include "device_transport.cuh"

namespace hundun::detail::device {
namespace {
bool valid_batch(const Batch& batch) {
  if(batch.count<1 || batch.count>width || !(batch.small>=0.f) || !std::isfinite(batch.small))return false;
  for(int j=0;j<batch.count;++j) {
    const auto& c=batch.control[j];
    if(!(c.scale>0 && c.tolerance>=0 && std::isfinite(c.scale) && std::isfinite(c.tolerance)))return false;
  }
  return true;
}
}  // namespace

bool enqueue_solve(Block& b,const Batch& batch,float* recomputed) {
  if(!valid_batch(batch))return false;
  const auto& g=b.mesh;
  const int count=batch.count;
  initialize<<<count,threads,0,b.stream>>>(g,batch,b.rows.ptr,b.rhs.ptr,b.x.ptr,b.vectors.ptr,b.answer.ptr);
  if(!ok(cudaGetLastError(),"transport residual"))return false;
  factor<<<1,threads,0,b.stream>>>(g,batch,b.rows.ptr,b.diagonal.ptr,b.answer.ptr);
  if(!ok(cudaGetLastError(),"DILU diagonal"))return false;
  iterate<<<count,threads,0,b.stream>>>(g,batch,b.rows.ptr,b.diagonal.ptr,b.x.ptr,b.vectors.ptr,b.answer.ptr);
  if(!ok(cudaGetLastError(),"BiCGStab"))return false;
  if(!recomputed)return true;
  residual<<<count,threads,0,b.stream>>>(g,b.rows.ptr,b.rhs.ptr,b.x.ptr,recomputed);
  return ok(cudaGetLastError(),"true residual");
}

bool solve(Block& b,const Batch& batch,const PdfRow* rows,const float* const* other,
           float* values,Answer* answer,Cost& cost) {
  const int count=batch.count;
  if(!valid_batch(batch) || !rows || !values || !answer || (count>1 && !other))return false;
  for(int j=1;j<count;++j)if(!other[j-1])return false;
  const auto& g=b.mesh;
  Borrow borrow{b};
  if(!b.begin(cost) || !b.rows.put(rows,g.n,b.stream,cost) ||
     !b.x.put(values,count*g.n,b.stream,cost))return false;
  for(int j=1;j<count;++j) {
    const auto bytes=sizeof(float)*g.n;
    if(!ok(cudaMemcpyAsync(b.rhs.ptr+(j-1)*g.n,other[j-1],bytes,cudaMemcpyHostToDevice,
                           b.stream),"additional right hand side"))return false;
    cost.upload+=bytes;
  }
  if(!b.stamp(1) || !enqueue_solve(b,batch) || !b.stamp(2) ||
     !b.answer.get(answer,count,b.stream,cost) || !b.x.get(values,count*g.n,b.stream,cost) ||
     !b.finish(cost))return false;
  for(int j=0;j<count;++j) {
    if(answer[j].valid!=1) {
      std::fprintf(stderr,"CUDA BiCGStab failed lane=%d initial=%g error=%g iterations=%u limit=%u\n",
                   j,answer[j].initial,answer[j].error,answer[j].iterations,batch.control[j].limit);
      return false;
    }
  }
  return true;
}
}  // namespace hundun::detail::device
