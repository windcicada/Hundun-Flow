// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#pragma once

#include "device_step_detail.hpp"

namespace hundun::detail::device {

// Setup order is the native x-fast rank order. The domain
// borrows runs and gas bindings for its entire lifetime.
struct Slab {
  Resident* run;
  GasStep* gas;
};
struct Domain;
// A matching Cartesian partition has full y columns and no periodic cuts.
inline int peer_rank(int rank,int blocks_x,int blocks_z,int face) {
  const int ix=rank%blocks_x,iz=rank/blocks_x;
  if(face==0 && ix>0)return rank-1;
  if(face==1 && ix+1<blocks_x)return rank+1;
  if(face==4 && iz>0)return rank-blocks_x;
  if(face==5 && iz+1<blocks_z)return rank+blocks_x;
  return -1;
}

Domain* connect(const Slab* slabs,int count,int blocks_x);
void disconnect(Domain* group) noexcept;
bool advance_gas(Domain& group,StepLog& log,Observation* per_rank,bool (*stop)()=nullptr);

}  // namespace hundun::detail::device
