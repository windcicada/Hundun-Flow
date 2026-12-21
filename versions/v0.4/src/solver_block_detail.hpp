// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <mpi.h>
#include <algorithm>
#include <array>
#include <vector>
#include <stdexcept>

namespace hundun::v04::detail {

// Cartesian slabs in x and z. Both stencil layouts share the communicator.
// A single plane per side is sufficient for correction vectors.
struct BlockExchange {
  MPI_Comm comm;
  int rank, blocks_x, blocks_z, nx, ny, nz;

  float reduce(float v, MPI_Op op) const {
    float global{};
    if (MPI_Allreduce(&v,&global,1,MPI_FLOAT,op,comm)!=MPI_SUCCESS)
      throw std::runtime_error("scalar reduction");
    return global;
  }
  float maximum(float value) const { return reduce(value,MPI_MAX); }
  float minimum(float value) const { return reduce(value,MPI_MIN); }
  float sum(float value) const { return reduce(value,MPI_SUM); }

  void exchange(float* x) const { transfer(x,1,1,false); }

  void transfer(float* x, int halo, int depth, bool edges) const {
    const int sy=nx+2*halo, sz=sy*(ny+2*halo);
    const int pad=edges ? depth : 0;
    const int anchor=(halo-pad)*(1+sy+sz);
    for (int axis : {0,2}) {
      const int coord=axis ? rank/blocks_x : rank%blocks_x;
      const int extent=axis ? blocks_z : blocks_x;
      const int stride=axis ? blocks_x : 1;
      const int step=axis ? sz : 1;
      const int plane=axis ? 1 : sz;
      const int height=ny+2*pad, width=(axis ? nx : nz)+2*pad;
      const int count=width*height*depth;
      std::vector<float> outgoing(count),incoming(count);
      for (int side=0; side<2; ++side) {
        const int sign=(coord+side)%2 ? -1 : 1;
        if (coord+sign<0 || coord+sign>=extent) continue;
        const int peer=rank+sign*stride, tag=80+axis+side;
        const int base=anchor+(pad+(sign>0 ? (axis ? nz : nx)-depth : 0))*step;
        int q=0;
        for (int i=0; i<width; ++i)
          for (int j=0; j<height; ++j)
            for (int k=0; k<depth; ++k)
              outgoing[q++]=x[base+i*plane+j*sy+k*step];
        if (MPI_Sendrecv(outgoing.data(),count,MPI_FLOAT,peer,tag,
                         incoming.data(),count,MPI_FLOAT,peer,tag,comm,
                         MPI_STATUS_IGNORE)!=MPI_SUCCESS)
          throw std::runtime_error("block exchange");
        q=0;
        for (int i=0; i<width; ++i)
          for (int j=0; j<height; ++j)
            for (int k=0; k<depth; ++k)
              x[base+i*plane+j*sy+(k+sign*depth)*step]=incoming[q++];
      }
    }
  }
};

}  // namespace hundun::v04::detail
