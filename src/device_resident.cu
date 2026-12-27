// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_state.cuh"
#include "linsys_bicgstab_detail.hpp"
#include <climits>
#include <cmath>
#include <cstdio>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

namespace hundun::detail::device {
namespace {
bool good(cudaError_t e,const char* where) {
  if(e==cudaSuccess)return true;
  std::fprintf(stderr,"CUDA resident %s: %s\n",where,cudaGetErrorString(e));
  return false;
}

bool valid(Layout l,int n) {
  if(n<=0 || l.fields<1 || l.flow<0 || l.species<1 || l.slots<=0 ||
     l.slots>INT_MAX/n)return false;
  return (l.fields+1LL)*(l.species+1LL)+l.flow<=l.slots;
}

// A single layout walk serves both CPU staging and device views. Place
// doubles first so no field depends on the parity of n or the slot count.
template<class T,class Byte>
T* take(Byte* base,std::size_t& offset,std::size_t count) {
  T* p=base && count ? reinterpret_cast<T*>(base+offset) : nullptr;
  offset+=sizeof(T)*count;
  return p;
}
template<class View,class Byte>
std::size_t bind(Layout l,std::size_t n,Byte* base,View& v) {
  std::size_t b=0;
  auto assign=[&](auto*& p,std::size_t count) {
    using T=std::remove_reference_t<decltype(*p)>;
    p=take<T>(base,b,count);
  };
  const std::size_t nf=l.fields,ns=l.species;
  assign(v.mass,n); assign(v.tail,n*nf); assign(v.rate,n*(ns+1));
  assign(v.root,l.tcr?3*n:0); assign(v.outlet,1);
  assign(v.f,n*l.slots); assign(v.face,3*n); assign(v.rho,n);
  assign(v.p,n); assign(v.temp,n); assign(v.dpdt,n);
  assign(v.drhodt,n); assign(v.drhodp,n); assign(v.q,n); assign(v.eps,n);
  assign(v.density,n*(nf+1)); assign(v.temperature,n*(nf+1));
  assign(v.hdot,n*(nf+1)); assign(v.mean,n*(ns+1)); assign(v.noise,3*nf);
  assign(v.branch,l.tcr?n:0); assign(v.random,8);
  return (b+7)/8*8;
}

__global__ void gather_slots(Mesh g,const float* src,float* x) {
  const int q=blockIdx.x*blockDim.x+threadIdx.x;
  if(q<g.n)x[blockIdx.y*g.n+q]=src[blockIdx.y*g.full+g.expand(q)];
}
__global__ void update_slots(Mesh g,const float* x,float* dst) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<g.inside)dst[blockIdx.y*g.full+g.owner(i)]=x[blockIdx.y*g.n+g.row(i)];
}
}  // namespace

std::size_t image_bytes(Layout l,int n) noexcept {
  Fields v{};
  return valid(l,n)?bind(l,n,static_cast<unsigned char*>(nullptr),v):0;
}
Fields fields(Layout l,int n,void* image) noexcept {
  Fields v{};
  if(image && !(reinterpret_cast<std::uintptr_t>(image)%alignof(double)) && valid(l,n))
    bind(l,n,static_cast<unsigned char*>(image),v);
  return v;
}

struct Resident {
  Block* block{};
  Workspace w{};
  Layout layout{};
  Ledger stats{};
  unsigned char *images{},*accepted{},*trial{};
  float* residual{};
  std::size_t bytes{};
  struct Region {void* ptr;std::size_t bytes;};
  std::vector<Region> regions;
  bool started{};
  int step{},pending{};
  cudaEvent_t done{};
  struct Point {cudaEvent_t event{}; Stage section{};};
  std::vector<Point> points;
  std::size_t marks{};
  bool active{},sealed{},checked{},failed{};

  ~Resident() {
    if(w.stream)cudaStreamSynchronize(w.stream);
    if(done)cudaEventDestroy(done);
    for(auto point:points)if(point.event)cudaEventDestroy(point.event);
    for(auto a:regions)cudaFree(a.ptr);
    if(images)cudaFree(images);
    close(block);
  }
  Traffic& traffic(Use u){return stats.use[static_cast<int>(u)];}
  bool copy(Use u,void* dst,const void* src,std::size_t n,cudaMemcpyKind kind) {
    if(!good(cudaMemcpyAsync(dst,src,n,kind,w.stream),"copy"))return false;
    auto& t=traffic(u);
    ++t.copies;
    if(kind==cudaMemcpyDeviceToHost)t.download+=n;
    else if(kind==cudaMemcpyHostToDevice)t.upload+=n;
    else t.local+=n;
    return true;
  }
  bool drain(Use u) {
    ++traffic(u).waits;
    return good(cudaStreamSynchronize(w.stream),"complete transfer");
  }
  bool fail(){failed=true;return false;}
  void dirty(){sealed=checked=false;}
};

Resident* create(Shape g,const int* flag,const float* volume,Layout l,
                 int step,const void* image,std::size_t bytes,Info& info) {
  info={};
  if(step<0 || !image || !bytes)return nullptr;
  auto r=std::make_unique<Resident>();
  Cost setup{};
  r->block=open(g,flag,volume,info,setup);
  if(!r->block)return nullptr;
  r->w=workspace(*r->block);
  if(bytes!=image_bytes(l,r->w.grid.full))return nullptr;
  r->layout=l; r->step=step; r->bytes=bytes;
  r->traffic(Use::setup)={setup.upload,setup.download,0,4,1};
  const auto total=2*bytes+width*sizeof(float);
  if(!good(cudaEventCreateWithFlags(&r->done,cudaEventDisableTiming),"event") ||
     !good(cudaMalloc(&r->images,total),"state"))return nullptr;
  r->accepted=r->images;
  r->trial=r->images+bytes;
  r->residual=reinterpret_cast<float*>(r->trial+bytes);
  info.bytes+=total;
  r->stats.peak=info.bytes;
  r->stats.allocations=r->w.allocations+1;
  if(!r->copy(Use::setup,r->accepted,image,bytes,cudaMemcpyHostToDevice) ||
     !r->drain(Use::setup))return nullptr;
  return r.release();
}
void release(Resident* r) noexcept { delete r; }
const Ledger& ledger(const Resident& r) noexcept {return r.stats;}
int committed(const Resident& r) noexcept {return r.step;}
void count_linear(Resident& r,int lanes) noexcept {
  ++r.stats.solves;
  r.stats.equations+=lanes;
}
Workspace storage(Resident& r) noexcept {return r.w;}
History current(Resident& r) noexcept {
  History committed{};
  if(!r.active && !r.failed && r.stats.commits)
    bind(r.layout,r.w.grid.full,static_cast<const unsigned char*>(r.accepted),committed);
  return committed;
}
bool sample_status(Resident& r,int* dst,const int* src) {
  return !r.active && !r.failed && r.copy(Use::report,dst,src,sizeof(int),cudaMemcpyDeviceToHost) &&
         r.drain(Use::report);
}
bool attach(Resident& r,Resident& parent) noexcept {
  if(r.started || parent.started || r.step!=parent.step ||
     !join_stream(*r.block,*parent.block))return false;
  r.w=workspace(*r.block);
  return true;
}

void* reserve(Resident& r,std::size_t bytes) {
  if(r.started || !bytes)return nullptr;
  r.regions.push_back({nullptr,bytes});
  auto& a=r.regions.back();
  if(!good(cudaMalloc(&a.ptr,bytes),"arena")) {
    r.regions.pop_back();
    return nullptr;
  }
  ++r.stats.allocations;
  r.stats.peak+=bytes;
  return a.ptr;
}

bool initialize(Resident& r,void* arena,const void* src,std::size_t bytes) {
  if(r.started || !arena || !src || !bytes)return false;
  const auto p=reinterpret_cast<std::uintptr_t>(arena);
  for(auto a:r.regions) {
    const auto base=reinterpret_cast<std::uintptr_t>(a.ptr);
    if(p>=base && bytes<=a.bytes && p-base<=a.bytes-bytes)
      return r.copy(Use::setup,arena,src,bytes,cudaMemcpyHostToDevice) && r.drain(Use::setup);
  }
  return false;
}

bool read_scalars(Resident& r,void* dst,const void* src,std::size_t bytes) {
  if(!r.active || !dst || !src || !bytes || r.failed)return false;
  if(!r.copy(Use::report,dst,src,bytes,cudaMemcpyDeviceToHost) || !r.drain(Use::report))
    return r.fail();
  return true;
}

bool copy_fields(Resident& r,void* dst,const void* src,std::size_t bytes) {
  if(!r.active || !dst || !src || !bytes || r.failed)return false;
  r.dirty();
  if(!r.copy(Use::advance,dst,src,bytes,cudaMemcpyDeviceToDevice))return r.fail();
  return true;
}

bool inspect(Resident& r,void* dst,const void* src,std::size_t bytes) {
  if(!dst || !src || !bytes)return false;
  if(!r.copy(Use::output,dst,src,bytes,cudaMemcpyDeviceToHost) || !r.drain(Use::output))
    return r.fail();
  return true;
}

Step view(Resident& r) noexcept {
  if(!r.active || r.failed)return {};
  r.dirty();
  History old{};
  bind(r.layout,r.w.grid.full,static_cast<const unsigned char*>(r.accepted),old);
  return {r.w,r.layout,old,fields(r.layout,r.w.grid.full,r.trial),r.step+1};
}

bool enable_timing(Resident& r,int sweeps) {
  if(r.started || !r.points.empty() || sweeps<1)return false;
  // Each outer sweep permits six pressure solves. No extra synchronization.
  r.points.resize(8+std::size_t(sweeps)*(2+2*6));
  for(auto& pt:r.points)
    if(!good(cudaEventCreate(&pt.event),"timing event"))return false;
  return true;
}

bool mark(Resident& r,Stage s) {
  if(r.points.empty())return true;
  if(r.failed || r.marks>=r.points.size())return false;
  auto& pt=r.points[r.marks++];
  pt.section=s;
  return good(cudaEventRecord(pt.event,r.w.stream),"stage event");
}

bool elapsed(Resident& r,Times& times) {
  if(!r.active || !r.checked || r.failed)return false;
  times={};
  for(std::size_t i=1;i<r.marks;++i) {
    float ms{};
    auto& end=r.points[i];
    if(!good(cudaEventElapsedTime(&ms,r.points[i-1].event,end.event),"elapsed"))return false;
    times.seconds[int(end.section)]+=double(ms)*1.e-3;
    if(end.section==Stage::linear)++times.solves;
  }
  return true;
}

bool begin_step(Resident& r) {
  if(r.active || r.step==INT_MAX)return false;
  r.marks=0;
  if(!mark(r,Stage::boundary))return false;
  if(!r.copy(Use::advance,r.trial,r.accepted,r.bytes,cudaMemcpyDeviceToDevice))return false;
  r.active=true; r.failed=false; r.pending=0; r.started=true;
  r.dirty();
  return true;
}
bool seal(Resident& r) {
  if(!r.active || r.failed || r.pending)return false;
  r.checked=false;
  r.sealed=good(cudaEventRecord(r.done,r.w.stream),"last write");
  return r.sealed;
}
bool check(Resident& r) {
  if(!r.active || !r.sealed || r.failed)return false;
  if(r.checked)return true;
  ++r.traffic(Use::report).waits;
  r.checked=good(cudaEventSynchronize(r.done),"step ready");
  return r.checked;
}
bool commit(Resident& r) {
  if(!r.active || !r.checked || r.failed)return false;
  std::swap(r.accepted,r.trial);
  r.active=false;
  ++r.step;
  ++r.stats.commits;
  return true;
}
bool discard(Resident& r) {
  if(!r.active || !r.drain(Use::advance))return false;
  r.active=false; r.pending=0;
  ++r.stats.discards;
  return true;
}
bool snapshot(Resident& r,void* image,std::size_t bytes) {
  if(r.active || !image || bytes!=r.bytes)return false;
  return r.copy(Use::output,image,r.accepted,bytes,cudaMemcpyDeviceToHost) &&
         r.drain(Use::output);
}

bool load_system(Resident& r,int count,const PdfRow* rows,const float* extra) {
  if(r.active || count<1 || count>width || !rows || (count>1 && !extra))return false;
  const auto n=r.w.grid.n;
  const bool loaded=r.copy(Use::setup,r.w.rows,rows,n*sizeof(PdfRow),cudaMemcpyHostToDevice) &&
    (count==1 || r.copy(Use::setup,r.w.rhs,extra,(count-1)*n*sizeof(float),cudaMemcpyHostToDevice));
  return r.drain(Use::setup) && loaded;
}
bool transport(Resident& r,const Batch& batch,int first,bool gather) {
  if(!r.active || r.pending || r.failed || first<0 || batch.count<1 ||
     batch.count>width || first>r.layout.slots-batch.count)return false;
  auto s=view(r);
  const auto& w=s.work;
  const auto g=w.grid;
  float* src=s.trial.f+first*g.full;
  if(gather) {
    gather_slots<<<dim3((g.n+255)/256,batch.count),256,0,w.stream>>>(g,src,w.x);
    if(!good(cudaGetLastError(),"gather"))return r.fail();
  }
  if(!enqueue_solve(*r.block,batch,r.residual))return r.fail();
  update_slots<<<dim3((g.inside+255)/256,batch.count),256,0,w.stream>>>(g,w.x,src);
  if(!good(cudaGetLastError(),"update"))return r.fail();
  r.pending=batch.count;
  ++r.stats.solves; r.stats.equations+=batch.count;
  return true;
}
bool collect(Resident& r,Result& out) {
  if(!r.active || !r.pending || r.failed)return false;
  const int lanes=r.pending;
  out={};
  const bool copied=r.copy(Use::report,out.lane,r.w.answer,lanes*sizeof(Answer),cudaMemcpyDeviceToHost) &&
    r.copy(Use::report,out.residual,r.residual,lanes*sizeof(float),cudaMemcpyDeviceToHost);
  r.failed=!r.drain(Use::report) || !copied;
  for(int i=0;i<lanes;++i)
    if(out.lane[i].valid!=1 || !std::isfinite(out.residual[i]))r.failed=true;
  r.pending=0;
  return !r.failed;
}
bool project(Resident& r,float dt) {
  if(!r.active || r.failed || r.pending)return false;
  auto s=view(r);
  if(!enqueue_storage(*r.block,dt,s.accepted.mass,s.trial.mass,s.work.slope,s.trial.face))
    return r.fail();
  ++r.stats.projections;
  return true;
}
}  // namespace hundun::detail::device
