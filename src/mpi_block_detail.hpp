// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <mpi.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <memory>
#include <vector>
#include <stdexcept>

namespace hundun::detail {

struct CoastDecomp;
struct BlockRoutes;

// Cartesian slabs in x and z, or the explicit directed ranges in Decomp.
// Both stencil layouts share the communicator.
// A single plane per side is sufficient for correction vectors.
struct BlockExchange {
  MPI_Comm comm;
  int rank, blocks_x, blocks_z, nx, ny, nz;
  // Calls on one block are serialized. Grow only for a larger message.
  mutable std::vector<float> outgoing{}, incoming{};
  // A single block owns its pack buffers. A route can be reused for
  // different channel counts and interleaved or planar storage.
  std::shared_ptr<const BlockRoutes> routes{};
  mutable std::vector<MPI_Request> requests{};
  void bind(const CoastDecomp& layout);
  bool local_transport() const noexcept;
  void transfer_ranges(float* const* fields, int channels, int halo, int depth,
                       bool edges, int stride) const;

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
    exchange(&x,1,halo,depth,edges);
  }

  // All neighbors use the same field order. Each pointer addresses the
  // first stored cell of a channel, including the allocated halo. Interleaved
  // channels can share an array with a common stride in floats.
  void exchange(float* const* fields, int channels, int halo, int depth,
                bool edges=false, int stride=1) const {
    if (routes) return transfer_ranges(fields,channels,halo,depth,edges,stride);
    const int sy=nx+2*halo, sz=sy*(ny+2*halo);
    const int pad=edges ? depth : 0;
    const int anchor=(halo-pad)*(1+sy+sz);
    // Finish x before packing z so an edge exchange forwards the x halos.
    for (int axis : {0,2}) {
      const int coord=axis ? rank/blocks_x : rank%blocks_x;
      const int extent=axis ? blocks_z : blocks_x;
      if (extent==1) continue;
      const int neighbor=axis ? blocks_x : 1;
      const int step=axis ? sz : 1;
      const int planes=axis ? depth : nz+2*pad;
      const int height=ny+2*pad, width=axis ? nx+2*pad : depth;
      const auto size=std::size_t(planes)*height*width*channels;
      if (size>std::numeric_limits<int>::max())
        throw std::length_error("block exchange exceeds MPI count");
      const int count=int(size);
      if (outgoing.size()<size) outgoing.resize(size);
      if (incoming.size()<size) incoming.resize(size);
      auto copy = [&](int start, bool pack) {
        auto* buffer=pack ? outgoing.data() : incoming.data();
        for (int f=0; f<channels; ++f)
          for (int k=0; k<planes; ++k)
            for (int j=0; j<height; ++j) {
              auto* line=fields[f]+std::ptrdiff_t(start+k*sz+j*sy)*stride;
              if (stride==1 && axis) {
                if (pack) std::copy_n(line,width,buffer);
                else std::copy_n(buffer,width,line);
              } else {
                for (int i=0; i<width; ++i) {
                  if (pack) buffer[i]=line[i*stride];
                  else line[i*stride]=buffer[i];
                }
              }
              buffer+=width;
            }
      };
      for (int side=0; side<2; ++side) {
        const int sign=(coord+side)%2 ? -1 : 1;
        if (coord+sign<0 || coord+sign>=extent) continue;
        const int peer=rank+sign*neighbor, tag=80+axis+side;
        const int base=anchor+(pad+(sign>0 ? (axis ? nz : nx)-depth : 0))*step;
        copy(base,true);
        if (MPI_Sendrecv(outgoing.data(),count,MPI_FLOAT,peer,tag,
                         incoming.data(),count,MPI_FLOAT,peer,tag,comm,
                         MPI_STATUS_IGNORE)!=MPI_SUCCESS)
          throw std::runtime_error("block exchange");
        copy(base+sign*depth*step,false);
      }
    }
  }
};

}  // namespace hundun::detail
