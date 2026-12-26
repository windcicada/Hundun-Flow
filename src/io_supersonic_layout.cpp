// SPDX-License-Identifier: Apache-2.0
#include "supersonic_case_detail.hpp"
#include "io_output_detail.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace hundun::detail {
namespace {
constexpr Status kLayout{StatusCode::invalid_case,865U};
constexpr Status kComm{StatusCode::mpi_failure,867U};
using Boxes=std::array<int,12>; // old origin and size, new origin and size

// Describe a rectangular intersection in the local x-fast byte array.
// Matching subarrays may have different strides but identical signatures.
struct Regions {
  std::vector<int> count,offset;
  std::vector<MPI_Datatype> type;

  ~Regions() {
    for(auto& t:type) if(t!=MPI_BYTE && t!=MPI_DATATYPE_NULL) MPI_Type_free(&t);
  }
  void init(int size) {
    count.resize(size);
    offset.resize(size);
    type.assign(size,MPI_BYTE);
  }
  Status select(int rank,const int* local,const int* other,int width,
                std::uint8_t* covered=nullptr) {
    int size[4]{0,0,0,width},n[4]{0,0,0,width},at[4]{};
    for(int k=0;k<3;++k) {
      const int lo=std::max(local[k],other[k]);
      const int hi=std::min(local[k]+local[k+3],other[k]+other[k+3]);
      if(hi<=lo) return {};
      size[2-k]=local[k+3];
      n[2-k]=hi-lo;
      at[2-k]=lo-local[k];
    }
    if(covered) {
      for(int z=at[0];z<at[0]+n[0];++z) for(int y=at[1];y<at[1]+n[1];++y) {
        auto* row=covered+(std::size_t(z)*size[1]+y)*size[2]+at[2];
        for(int x=0;x<n[2];++x) {
          if(row[x]) return kLayout;
          row[x]=1;
        }
      }
    }
    MPI_Datatype block=MPI_DATATYPE_NULL;
    if(MPI_Type_create_subarray(4,size,n,at,MPI_ORDER_C,MPI_BYTE,&block)!=MPI_SUCCESS) return kComm;
    type[rank]=block;
    if(MPI_Type_commit(&type[rank])!=MPI_SUCCESS) return kComm;
    count[rank]=1;
    return {};
  }
};
}  // namespace

Status GasRemap::exchange(const GasRun& a,const MeshPatch& old,const std::uint8_t* payload) {
  const auto& dest=a.patch;
  const Boxes mine{old.begin.x,old.begin.y,old.begin.z,old.cells.x,old.cells.y,old.cells.z,
                   dest.begin.x,dest.begin.y,dest.begin.z,dest.cells.x,dest.cells.y,dest.cells.z};
  std::vector<Boxes> peers;
  Regions send,recv;
  const auto stride=a.ledger.boundary.size()*sizeof(double);
  auto status=output_collective_stage(a.comm,[&]() -> Status {
    if(!stride || stride>std::numeric_limits<int>::max() ||
       a.states.size()>cells.max_size()/stride) return kLayout;
    peers.resize(a.size);
    send.init(a.size);
    recv.init(a.size);
    if(cells.empty()) {
      cells.resize(a.states.size()*stride);
      covered.resize(a.states.size());
    }
    return {};
  });
  if(!status) return status;
  if(MPI_Allgather(mine.data(),12,MPI_INT,peers.data(),12,MPI_INT,a.comm)!=MPI_SUCCESS) return kComm;
  status=output_collective_stage(a.comm,[&]() -> Status {
    for(int rank=0;rank<a.size;++rank) {
      const auto* box=peers[rank].data();
      auto result=send.select(rank,mine.data(),box+6,int(stride));
      if(!result) return result;
      result=recv.select(rank,mine.data()+6,box,int(stride),covered.data());
      if(!result) return result;
    }
    return {};
  });
  if(!status) return status;
  // An idle reader may still receive data. No halo or header bytes travel.
  const std::uint8_t empty{};
  if(MPI_Alltoallw(payload?payload:&empty,send.count.data(),send.offset.data(),send.type.data(),
                   cells.data(),recv.count.data(),recv.offset.data(),recv.type.data(),a.comm)!=MPI_SUCCESS)
    return kComm;
  return {};
}
}  // namespace hundun::detail
