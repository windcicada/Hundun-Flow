// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_resident_detail.hpp"
// Include from CUDA translation units after the CUDA runtime headers.

namespace hundun::detail::device {

struct Mesh {
  int nx,ny,nz,n,inside,full,sy,sz,levels;
  const int *order,*offset;
  const int *flag;
  const float *volume;
  __host__ __device__ int row(int cell) const {
    return cell%nx+1+sy*(cell/nx%ny+1)+sz*(cell/(nx*ny)+1);
  }
  __host__ __device__ int owner(int cell) const {
    return cell%nx+2+(nx+4)*(cell/nx%ny+2+(ny+4)*(cell/(nx*ny)+2));
  }
  // Compact index including its one ghost layer -> full index.
  __host__ __device__ int expand(int q) const {
    return q%sy+1+(nx+4)*(q/sy%(ny+2)+1+(ny+4)*(q/sz+1));
  }
};

// Borrowed by kernels on this stream only. A block has a single linear
// workspace. Its solution, rows and scratch die at the next linear assembly.
struct Workspace {
  Mesh grid;
  cudaStream_t stream;
  PdfRow* rows;              // compact. First RHS in rows[q].rhs
  float *rhs,*x;             // extra RHS 1..count-1, solution 0..count-1
  Answer* answer;
  Balance* balance;          // unpadded interior
  double* slope;             // full, dH/dp in kg/(m^3 Pa)
  unsigned allocations;
  float *diagonal,*vectors;  // local DILU and 7*width compact work planes
};
bool join_stream(Block& child,const Block& parent) noexcept;
Workspace workspace(Block& block) noexcept;

// The step owns the trial. Never cache a view across commit or discard.
// Operators must leave active, accepted and step metadata untouched.
struct Step {
  Workspace work;
  Layout layout;
  History accepted;
  Fields trial;
  int number;
};
Step view(Resident& run) noexcept;

// No transfer, allocation or host synchronization. Record the completion
// of a sequence with seal(). Check it before publishing the trial.
bool enqueue_solve(Block& block,const Batch& batch,float* recomputed=nullptr);
bool enqueue_storage(Block& block,float dt,const double* mass,const double* trial,
                     const double* slope,const float* face);
}  // namespace hundun::detail::device
