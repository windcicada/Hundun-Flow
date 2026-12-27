// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include <math_constants.h>
#include "device_partition.cuh"
#include "device_krylov.cuh"
#include "device_domain.cuh"

#include <cmath>
#include <cstdio>
#include <type_traits>
#include <utility>

namespace hundun::detail::device {
namespace {

enum class Reduction { initial, rho, projection, omega, peak, check };
enum class Update { gather, search, first, second, best, publish };

// Only the selected plane can move when a trial swaps with its history.
// Bind on the same stream, without staging a descriptor array on the host.
__global__ void select_field(TransportPart* part,int rank,float* plane) {
  part[rank].field=plane;
}

template<Update stage>
__device__ void update_cell(const TransportGroup& group,int count,int rank,int lane,int i) {
  const auto& b=group.part[rank];
  const auto& g=b.grid;
  [[maybe_unused]] auto* x=b.x+lane*g.n;
  if constexpr(stage==Update::gather) {
    if(i<g.n)x[i]=b.field[lane*g.full+g.expand(i)];
    return;
  }
  if(i>=g.inside)return;
  const int q=g.row(i);
  if constexpr(stage==Update::publish) {
    for(int j=0;j<count;++j) {
      if(group.result->lane[j].valid!=1 || !isfinite(group.result->residual[j]))return;
    }
    b.field[lane*g.full+g.owner(i)]=x[q];
    return;
  }
  [[maybe_unused]] const auto& state=group.state[lane];
  Vectors a(b.work,g.n,lane);
  if constexpr(stage==Update::best) {
    if(state.save)a.best[q]=x[q];
    else if(state.restore)x[q]=a.best[q];
    return;
  }
  if(group.result->lane[lane].valid!=active)return;
  if constexpr(stage==Update::search) {
    a.p[q]=a.r[q]+state.beta*(a.p[q]-state.omega*a.v[q]);
  } else if constexpr(stage==Update::first) {
    x[q]+=state.alpha*a.s[q];
    a.r[q]-=state.alpha*a.v[q];
  } else if constexpr(stage==Update::second) {
    x[q]+=state.omega*a.s[q];
    a.r[q]-=state.omega*a.t[q];
  }
}

template<Update stage>
__global__ void update(TransportGroup group,int count) {
  update_cell<stage>(group,count,blockIdx.y,blockIdx.z,blockIdx.x*blockDim.x+threadIdx.x);
}

// The local dot follows the source k,j,i order. Each rank and each live
// lane operate independently until the cross-rank reduction.
template<Reduction op>
__device__ void reduce_rank(const TransportGroup& group,int rank,int lane,float* scratch) {
  if constexpr(op!=Reduction::initial && op!=Reduction::check)
    if(group.result->lane[lane].valid!=active)return;
  const auto& b=group.part[rank];
  const auto& g=b.grid;
  Vectors a(b.work,g.n,lane);
  float x=0.f,y=0.f;
  if constexpr(op==Reduction::rho)x=dot(g,a.shadow,a.r,scratch);
  else if constexpr(op==Reduction::projection)x=dot(g,a.shadow,a.v,scratch);
  else if constexpr(op==Reduction::omega)x=dot<true>(g,a.t,a.r,scratch,&y);
  else {
    const auto* value=b.x+lane*g.n;
    for(int i=threadIdx.x;i<g.inside;i+=threads) {
      const int q=g.row(i);
      float r;
      if constexpr(op==Reduction::peak)r=a.r[q];
      else {
        const float rhs=lane ? b.rhs[(lane-1)*g.n+q] : b.rows[q].rhs;
        r=defect(b.rows[q],value,q,g.sy,g.sz,rhs);
        if constexpr(op==Reduction::initial) {
          a.r[q]=a.shadow[q]=r;
          a.p[q]=a.v[q]=0.f;
          a.best[q]=value[q];
        }
      }
      x=isfinite(r) && isfinite(value[q]) ? fmaxf(x,fabsf(r)) : CUDART_INF_F;
    }
    x=maximum(x,scratch);
  }
  if(!threadIdx.x)group.partial[rank*width+lane]=make_float2(x,y);
}

template<Reduction op>
__global__ void local(TransportGroup group) {
  __shared__ float scratch[2*threads];
  reduce_rank<op>(group,blockIdx.x,blockIdx.y,scratch);
}

// Each lane has one shared scalar history. No rank makes a local convergence
// decision, including when its own initial residual is zero.
template<Reduction op>
__device__ void combine_lane(const TransportGroup& group,const Batch& batch,int lane) {
  if(lane>=batch.count) {
    if constexpr(op==Reduction::initial) {
      group.result->lane[lane]={};
      group.result->residual[lane]=0.f;
    }
    return;
  }
  auto& out=group.result->lane[lane];
  [[maybe_unused]] auto& s=group.state[lane];
  if constexpr(op==Reduction::peak)s.save=s.restore=false;
  if constexpr(op!=Reduction::initial && op!=Reduction::check)
    if(out.valid!=active)return;
  float x=0.f;
  [[maybe_unused]] float y=0.f;
  for(int r=0;r<group.ranks;++r) {
    const auto b=group.partial[r*width+lane];
    if constexpr(op==Reduction::initial || op==Reduction::peak || op==Reduction::check)
      x=fmaxf(x,b.x);
    else {
      x+=b.x;
      if constexpr(op==Reduction::omega)y+=b.y;
    }
  }
  [[maybe_unused]] const auto ctl=batch.control[lane];
  if constexpr(op==Reduction::initial) {
    s={x,1.f,1.f,1.f,0.f,false,false};
    const float error=x/ctl.scale;
    out={x,error,0,!isfinite(error) ? 0u : error<ctl.tolerance ? 1u : active};
  } else if constexpr(op==Reduction::rho) {
    ++out.iterations;
    const float denom=s.omega*s.rho;
    if(denom==0.f || !isfinite(denom)) { out.valid=0; return; }
    s.rho=x;
    s.beta=x*(s.alpha/denom);
    if(x==0.f || !isfinite(s.beta))out.valid=0;
  } else if constexpr(op==Reduction::projection) {
    if(x==0.f || !isfinite(x)) { out.valid=0; return; }
    s.alpha=s.rho/x;
    if(!isfinite(s.alpha))out.valid=0;
  } else if constexpr(op==Reduction::omega) {
    if(!isfinite(x) || !isfinite(y)) { out.valid=0; return; }
    s.omega=y<=batch.small || fabsf(x)>2.f*fabsf(y) ? 1.f : x/y;
  } else if constexpr(op==Reduction::peak) {
    out.error=x/ctl.scale;
    if(!isfinite(out.error)) { out.valid=0; return; }
    if(batch.allow_best && x<s.minimum) {
      s.minimum=x;
      s.save=true;
    }
    if(out.error<=ctl.tolerance)out.valid=1;
    else if(out.iterations==ctl.limit) {
      out.valid=batch.allow_best ? 1u : 0u;
      if(batch.allow_best) {
        s.restore=!s.save;
        out.error=s.minimum/ctl.scale;
      }
    }
  } else {
    group.result->residual[lane]=x;
    if(!isfinite(x))out.valid=0;
  }
}

template<Reduction op>
__global__ void combine(TransportGroup group,Batch batch) {
  combine_lane<op>(group,batch,threadIdx.x);
}

__global__ void diagonal(TransportGroup group,Batch batch) {
  bool needed=false;
  for(int j=0;j<batch.count;++j)needed|=group.result->lane[j].valid==active;
  const int rank=blockIdx.x;
  const auto& b=group.part[rank];
  const bool bad=needed && !factor_local(b.grid,b.rows,b.diag,batch.small);
  if(!threadIdx.x)group.partial[rank*width].x=float(bad);
}

__global__ void check_diagonal(TransportGroup group,Batch batch) {
  const int lane=threadIdx.x;
  if(lane>=batch.count)return;
  auto& out=group.result->lane[lane];
  for(int r=0;r<group.ranks;++r)if(group.partial[r*width].x!=0.f)out.valid=0;
  if(out.valid!=active)return;
  const auto c=batch.control[lane];
  if(out.error<=c.tolerance)out.valid=1;
  else if(!c.limit)out.valid=batch.allow_best ? 1u : 0u;
}

template<bool first>
__device__ void substitute_rank(const TransportPart& b,int lane,float small) {
  Vectors a(b.work,b.grid.n,lane);
  // The last SpMV filled interface ghosts. They must not re-enter DILU.
  for(int q=threadIdx.x;q<b.grid.n;q+=threads)a.s[q]=0.f;
  __syncthreads();
  substitute(b.grid,b.rows,b.diag,first ? a.p : a.r,a.s,small);
}

template<bool first>
__global__ void triangular(TransportGroup group,float small) {
  const int lane=blockIdx.y;
  if(group.result->lane[lane].valid==active)
    substitute_rank<first>(group.part[blockIdx.x],lane,small);
}

template<bool solution>
__device__ void exchange_link(const TransportGroup& group,int lane,int i) {
  const auto h=group.link[i];
  const auto& src=group.part[h.source];
  const auto& dst=group.part[h.target];
  if constexpr(solution)
    dst.x[lane*dst.grid.n+h.to]=src.x[lane*src.grid.n+h.from];
  else {
    Vectors a(src.work,src.grid.n,lane),b(dst.work,dst.grid.n,lane);
    b.s[h.to]=a.s[h.from];
  }
}

template<bool solution>
__global__ void exchange(TransportGroup group) {
  const int lane=blockIdx.y,i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=group.links || (!solution && group.result->lane[lane].valid!=active))return;
  exchange_link<solution>(group,lane,i);
}

template<bool first>
__device__ void multiply_cell(const TransportPart& b,int lane,int i) {
  const auto& g=b.grid;
  const int q=g.row(i);
  Vectors a(b.work,g.n,lane);
  (first ? a.v : a.t)[q]=action(b.rows[q],a.s,q,g.sy,g.sz);
}

template<bool first>
__global__ void multiply(TransportGroup group) {
  const int lane=blockIdx.z;
  const auto& b=group.part[blockIdx.y];
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<b.grid.inside && group.result->lane[lane].valid==active)
    multiply_cell<first>(b,lane,i);
}

// Kernel boundaries provide device-wide dependencies without spin waits
// or assuming that all partition workgroups can be resident at once.
struct Solve {
  cudaStream_t stream;
  TransportGroup group;
  Batch batch;
  dim3 tiles,lanes,links;

  [[maybe_unused]] bool running() const {return true;} // lane masks remain on device

  template<Reduction op>
  void reduce() const {
    local<op><<<lanes,threads,0,stream>>>(group);
    combine<op><<<1,width,0,stream>>>(group,batch);
  }

  template<Update stage>
  void write() const {
    update<stage><<<tiles,threads,0,stream>>>(group,batch.count);
  }

  template<bool first>
  void apply() const {
    triangular<first><<<lanes,threads,0,stream>>>(group,batch.small);
    exchange<false><<<links,threads,0,stream>>>(group);
    multiply<first><<<tiles,threads,0,stream>>>(group);
  }
};

// The call chain below is shared with an in-kernel schedule. Instantiate
// the host launch methods in both compilation passes. Otherwise the CUDA
// front end can omit the kernels only referenced inside iterate<Solve>.
template void Solve::reduce<Reduction::rho>() const;
template void Solve::reduce<Reduction::projection>() const;
template void Solve::reduce<Reduction::omega>() const;
template void Solve::reduce<Reduction::peak>() const;
template void Solve::write<Update::search>() const;
template void Solve::write<Update::first>() const;
template void Solve::write<Update::second>() const;
template void Solve::write<Update::best>() const;
template void Solve::apply<true>() const;
template void Solve::apply<false>() const;

// For a small pair, one CTA owns a lane across both ranks. No inter-CTA
// barrier is needed: factorization is complete and publication waits for
// the whole kernel. A finished lane exits without waiting for another RHS.
struct Lane {
  const TransportGroup& group;
  const Batch& batch;
  int lane;
  float* scratch;

  __device__ bool running() const {return group.result->lane[lane].valid==active;}

  template<Reduction op>
  __device__ void reduce() const {
    for(int r=0;r<group.ranks;++r)reduce_rank<op>(group,r,lane,scratch);
    // Thread zero produced this lane's partials in increasing rank order.
    if(!threadIdx.x)combine_lane<op>(group,batch,lane);
    __syncthreads();
  }

  template<Update stage>
  __device__ void write() const {
    for(int r=0;r<group.ranks;++r)
      for(int i=threadIdx.x;i<group.part[r].grid.inside;i+=threads)
        update_cell<stage>(group,batch.count,r,lane,i);
    __syncthreads();
  }

  template<bool first>
  __device__ void apply() const {
    for(int r=0;r<group.ranks;++r)
      substitute_rank<first>(group.part[r],lane,batch.small);
    // Each substitute ends with a block barrier. Exchange only after both
    // rank-local triangular solves, then expose both halos before SpMV.
    for(int i=threadIdx.x;i<group.links;i+=threads)exchange_link<false>(group,lane,i);
    __syncthreads();
    for(int r=0;r<group.ranks;++r)
      for(int i=threadIdx.x;i<group.part[r].grid.inside;i+=threads)
        multiply_cell<first>(group.part[r],lane,i);
    __syncthreads();
  }
};

// One iteration order for the launch-based and in-CTA schedules. Instantiate
// each in its own CUDA execution space, with the original per-lane controls.
template<class Schedule>
__host__ __device__ void iterate(const Schedule& op,unsigned cap) {
#ifdef __CUDA_ARCH__
  constexpr bool here=std::is_same_v<Schedule,Lane>;
#else
  constexpr bool here=std::is_same_v<Schedule,Solve>;
#endif
  if constexpr(here) {
    for(unsigned i=0;i<cap && op.running();++i) {
      op.template reduce<Reduction::rho>();
      if(!op.running())break;
      op.template write<Update::search>();
      op.template apply<true>();
      op.template reduce<Reduction::projection>();
      if(!op.running())break;
      op.template write<Update::first>();
      op.template apply<false>();
      op.template reduce<Reduction::omega>();
      if(!op.running())break;
      op.template write<Update::second>();
      op.template reduce<Reduction::peak>();
      if(op.batch.allow_best)op.template write<Update::best>();
    }
  }
}

__global__ void solve_lane(TransportGroup group,Batch batch) {
  __shared__ float scratch[2*threads];
  const int lane=blockIdx.x;
  iterate(Lane{group,batch,lane,scratch},batch.control[lane].limit);
}

}  // namespace

bool solve_partitions(cudaStream_t stream,TransportGroup g,const Batch& batch) {
  if(!stream || g.ranks<2 || g.ranks>65535 || g.links<1 || g.largest<1 ||
     !g.part || !g.link || !g.partial || !g.state || !g.result ||
     batch.count<1 || batch.count>width || !(batch.small>=0.f) || !std::isfinite(batch.small))
    return false;
  unsigned cap=0;
  for(int j=0;j<batch.count;++j) {
    const auto c=batch.control[j];
    if(!(c.scale>0.f && std::isfinite(c.scale) && c.tolerance>=0.f && std::isfinite(c.tolerance)))
      return false;
    if(c.limit>cap)cap=c.limit;
  }
  const Solve solve{stream,g,batch,
      dim3(1+(g.largest-1)/threads,g.ranks,batch.count),dim3(g.ranks,batch.count),
      dim3(1+(g.links-1)/threads,batch.count)};
  solve.write<Update::gather>();
  solve.reduce<Reduction::initial>();
  diagonal<<<g.ranks,threads,0,stream>>>(g,batch);
  check_diagonal<<<1,width,0,stream>>>(g,batch);
  // Keep rank-level parallelism for larger partitions. The small-pair
  // limit is on compact cells per thread, not on Krylov iterations.
  if(g.ranks==2 && g.largest<=32*threads)
    solve_lane<<<batch.count,threads,0,stream>>>(g,batch);
  else iterate(solve,cap);
  exchange<true><<<solve.links,threads,0,stream>>>(g);
  solve.reduce<Reduction::check>();
  solve.write<Update::publish>();
  auto error=cudaGetLastError();
  if(error!=cudaSuccess)std::fprintf(stderr,"group launch: %s\n",cudaGetErrorString(error));
  return error==cudaSuccess;
}

struct LinearGroup {
  TransportPart* part{};
  TransportGroup solve{};
};

bool bind_linear(Domain& d) {
  if(d.linear || !d.stream || !d.links || d.directed<1 || d.tiles.size()<2 ||
     d.tiles.size()>65535)return false;
  auto bound=std::make_shared<LinearGroup>();
  auto& g=bound->solve;
  g.ranks=int(d.tiles.size());
  g.links=d.directed;
  g.link=d.links;
  std::vector<TransportPart> parts;
  parts.reserve(g.ranks);
  for(const auto& tile:d.tiles) {
    if(!tile.run)return false;
    const auto w=storage(*tile.run);
    const auto& m=w.grid;
    if(w.stream!=d.stream || !w.rows || !w.rhs || !w.x || !w.diagonal || !w.vectors ||
       !m.order || !m.offset || m.n!=tile.grid.n || m.full!=tile.grid.full ||
       m.nx!=tile.grid.nx || m.ny!=tile.grid.ny || m.nz!=tile.grid.nz)return false;
    if(m.n>g.largest)g.largest=m.n;
    parts.push_back({m,w.rows,w.rhs,w.x,w.diagonal,w.vectors,nullptr});
  }
  // Rows, x, DILU and all seven temporary vectors remain rank-local.
  // Only reduction storage, recurrence state and one report are shared.
  auto& root=d.root();
  const auto bytes=parts.size()*sizeof(TransportPart);
  bound->part=static_cast<TransportPart*>(reserve(root,bytes));
  if(!bound->part || !initialize(root,bound->part,parts.data(),bytes))return false;
  g.part=bound->part;
  g.partial=static_cast<float2*>(reserve(root,g.ranks*width*sizeof(float2)));
  g.state=static_cast<Recurrence*>(reserve(root,width*sizeof(Recurrence)));
  g.result=static_cast<Result*>(reserve(root,sizeof(Result)));
  if(!g.partial || !g.state || !g.result)return false;
  d.linear=std::move(bound);
  return true;
}

bool solve_fields(Domain& d,const Batch& batch,int first,Result& out) {
  if(!d.linear || first<0 || batch.count<1 || batch.count>width ||
     d.tiles.size()!=std::size_t(d.linear->solve.ranks))return false;
  const auto& g=d.linear->solve;
  for(int r=0;r<g.ranks;++r) {
    const auto step=view(*d.tiles[r].run);
    if(!step.trial.f || first>step.layout.slots-batch.count)return false;
    select_field<<<1,1,0,d.stream>>>(d.linear->part,r,step.trial.f+first*step.work.grid.full);
  }
  const auto start_error=cudaGetLastError();
  const bool completed=start_error==cudaSuccess && solve_partitions(d.stream,g,batch);
  if(!completed || !read_scalars(d.root(),&out,g.result,sizeof(out))) {
    std::fprintf(stderr,"CUDA transport: unable to complete rank group for slot %d (%d ranks, %d links)\n",
                 first,g.ranks,g.links);
    return false;
  }
  count_linear(d.root(),batch.count);
  for(int j=0;j<batch.count;++j)
    if(out.lane[j].valid!=1 || !std::isfinite(out.residual[j])) {
      const auto& s=out.lane[j];
      std::fprintf(stderr,"CUDA transport: slot=%d ranks=%d valid=%u iterations=%u scale=%.9g "
                   "initial=%.9g last=%.9g true_abs=%.9g\n",first+j,g.ranks,s.valid,
                   s.iterations,batch.control[j].scale,s.initial,s.error,out.residual[j]);
      return false;
    }
  return true;
}

}  // namespace hundun::detail::device
