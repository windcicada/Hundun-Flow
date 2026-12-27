// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "device_link_detail.hpp"
#include "device_state.cuh"

namespace hundun::detail::device {

// Per original rank. All pointers are on one device. x is compact with a
// single halo, field starts at the first requested plane of the full trial.
// The first RHS is embedded in rows. Other RHS pointers use lane-1.
struct TransportPart {
  Mesh grid;
  const PdfRow* rows;
  const float* rhs;
  float *x,*diag,*work,*field;  // count*n, n, 7*count*n, count*full
};

struct Recurrence {
  float minimum,rho,alpha,omega,beta;
  bool save,restore;
};

// One stream orders all partitions. The caller supplies current solution
// halos, unique directed links and a separate workspace for each rank.
// largest is the maximum compact cell count. No per-iteration host traffic.
struct TransportGroup {
  int ranks,links,largest;
  const TransportPart* part;  // [rank]
  const CompactLink* link;    // [links]
  float2* partial;            // [rank,width]
  Recurrence* state;          // [width]
  Result* result;             // single global report
};

// Enqueue only. Accept the trial after all reported lanes are valid.
// Only compact x gets the final residual halo. Preserve the full field's
// ghosts until the designated overlap exchange in the outer algorithm.
bool solve_partitions(cudaStream_t stream,TransportGroup group,const Batch& batch);

}  // namespace hundun::detail::device