// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

#include "device_link_detail.hpp"
#include "device_state.cuh"
#include "device_step_detail.hpp"

#include <memory>
#include <vector>

namespace hundun::detail::device {

// The tile order is the native rank order. All runs share one CUDA stream
// and own distinct committed, trial and linear-solver allocations.
struct Tile {
  Resident* run;
  GasStep* gas;
  int origin[3];
  Mesh grid;
};

struct LinearGroup;
struct PressureGroup;
struct PredictorGroup;
struct MaterialGroup;

struct Domain {
  std::vector<Tile> tiles;
  Shape extent{};
  cudaStream_t stream{};
  const CompactLink* links{}; // on device, both directions
  int directed{};
  Observation* observations{};     // one device record per tile, global last
  std::vector<Observation> reports;
  std::shared_ptr<LinearGroup> linear;
  std::shared_ptr<PressureGroup> pressure;
  std::shared_ptr<PredictorGroup> predictor;
  std::shared_ptr<MaterialGroup> material;
  Resident& root() const { return *tiles.front().run; }
};

// Query static storage only, including before begin_step. The borrowed
// vectors and diagonal are reusable at most until the next linear solve.
Workspace storage(Resident& run) noexcept;
History current(Resident& run) noexcept;
bool sample_status(Resident& run,int* dst,const int* src);
bool attach(Resident& run,Resident& parent) noexcept;

// Launch a full-plane exchange along the original unrotated x cuts.
// get(const Tile&, Step) must return writable device data. With tuples
// a component group is contiguous at a cell, otherwise it is planar.
// Depth is the number of x layers. Transverse edges follow the CPU call.
bool pass_planes(const Domain&,const Tile& from,const Tile& to,
                 const void* src,void* dst,int bytes,int count,
                 int depth,bool edges,bool tuples);
template<class Get>
bool halo(const Domain& d,Get get,int count=1,int depth=1,bool edges=false,bool tuples=false) {
  for(const auto& a:d.tiles)for(const auto& b:d.tiles) {
    if(a.origin[0]+a.grid.nx!=b.origin[0] && b.origin[0]+b.grid.nx!=a.origin[0])continue;
    auto* src=get(a,view(*a.run));
    auto* dst=get(b,view(*b.run));
    if(!src || !dst || !pass_planes(d,a,b,src,dst,int(sizeof(*src)),count,depth,edges,tuples))
      return false;
  }
  return true;
}

// Each binder runs once, before the first trial. Step arguments have the
// current dt and the global pressure/transport scales. No trial pointer
// may be retained from an earlier step. Only the caller may commit.
bool bind_linear(Domain&);
bool bind_projection(Domain&);
bool bind_mixture(Domain&);
bool bind_predictor(Domain&);
bool solve_fields(Domain&,const Batch&,int first,Result&);
bool seed_fields(Domain&);
bool transport_fields(Domain&,StepLog&,bool (*stop)());
bool react_fields(Domain&,StepLog&,bool (*stop)());
bool advance_motion(Domain&,StepLog&,bool (*stop)());
bool predict_fields(Domain&,StepLog&);
bool observe(Domain&,StepLog&,Observation*);
void count_linear(Resident&,int lanes) noexcept;

}  // namespace hundun::detail::device
