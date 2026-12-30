// SPDX-License-Identifier: Apache-2.0
#include "mpi_face_detail.hpp"

#include <algorithm>
#include <tuple>

namespace hundun::detail::metric {
namespace {

void require_all(MPI_Comm comm,bool valid,const char* reason) {
  int ok=valid;
  MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,comm);
  if (!ok) throw std::runtime_error(reason);
}

bool same(Real3 a,const double* v) {
  return a.x==v[0] && a.y==v[1] && a.z==v[2];
}

// The two rings start at arbitrary corners but must wind oppositely.
bool matches(const Quad& v,const double* other) {
  for (int start=0;start<4;++start) {
    bool ok=true;
    for (int k=0;k<4;++k)
      if (!same(v[k],other+3*((start+4-k)%4))) { ok=false; break; }
    if (ok) return true;
  }
  return false;
}

}  // namespace

void Interface::exchange(MPI_Comm comm,int width,const std::vector<double>& send,
                         std::vector<double>& receive) const {
  const auto n=counts.size();
  require_all(comm,width>0 && links.size()<=std::size_t(std::numeric_limits<int>::max()/width)
                     && send.size()==links.size()*width && &send!=&receive,
              "invalid partition packet extent");
  std::vector<int> size(n),base(n);
  for (std::size_t r=0;r<n;++r) {
    size[r]=width*counts[r];
    base[r]=width*offsets[r];
  }
  receive.resize(send.size());
  // Ranks without neighbours must still take part. Two empty vectors
  // can both return nullptr, which MPICH diagnoses as aliased buffers.
  double empty_send{},empty_receive{};
  MPI_Alltoallv(send.empty()?&empty_send:send.data(),size.data(),base.data(),MPI_DOUBLE,
                receive.empty()?&empty_receive:receive.data(),size.data(),base.data(),MPI_DOUBLE,comm);
}

void Interface::connect(MPI_Comm comm,Block& grid) {
  int ranks{};
  MPI_Comm_size(comm,&ranks);
  MPI_Comm_rank(comm,&rank);
  // Pair by both actual cells, not by the order of Updates lines,
  // their strides, the first neighbour or a Cartesian rank lattice.
  auto key=[&](Link a) {
    return rank<a.peer ? std::make_tuple(a.peer,a.cell,a.other)
                       : std::make_tuple(a.peer,a.other,a.cell);
  };
  std::sort(links.begin(),links.end(),[&](Link a,Link b){return key(a)<key(b);});
  counts.assign(ranks,0);
  offsets.assign(ranks,0);
  bool valid=true;
  for (std::size_t i=0;i<links.size();++i) {
    const auto& e=links[i];
    if (e.peer<0 || e.peer>=ranks || e.peer==rank || e.side<0 || e.side>=6 ||
        e.cell<0 || std::size_t(e.cell)>=grid.wet.size() ||
        (i && key(e)==key(links[i-1]))) { valid=false; continue; }
    const int q=e.cell+grid.step(e.side);
    if (q<0 || std::size_t(q)>=grid.site.size() || grid.site[q]!=Site::exterior)
      valid=false;
    else grid.site[q]=Site::partition;
    ++counts[e.peer];
  }
  require_all(comm,valid,"invalid or repeated partition face");
  std::vector<int> back(ranks);
  MPI_Alltoall(counts.data(),1,MPI_INT,back.data(),1,MPI_INT,comm);
  require_all(comm,back==counts,"partition face counts disagree");
  for (int r=1;r<ranks;++r) offsets[r]=offsets[r-1]+counts[r-1];

  // IDs (two int32 values), fluid flag, centre and four corners. An
  // equal area vector alone cannot detect a displaced or twisted patch.
  constexpr int width=18;
  std::vector<double> send(width*links.size()),receive;
  for (std::size_t i=0;i<links.size();++i) {
    const auto& e=links[i];
    double* v=send.data()+i*width;
    *v++=e.cell;
    *v++=e.other;
    *v++=grid.wet[e.cell];
    auto pack=[&](Real3 x){ *v++=x.x; *v++=x.y; *v++=x.z; };
    pack(grid.centre[e.cell]);
    for (const auto& x:grid.quad(e.cell,e.side)) pack(x);
  }
  exchange(comm,width,send,receive);
  for (std::size_t i=0;i<links.size();++i) {
    const auto& e=links[i];
    const double* v=receive.data()+width*i;
    if (v[0]!=e.other || v[1]!=e.cell || !matches(grid.quad(e.cell,e.side),v+6))
      valid=false;
    const int q=e.cell+grid.step(e.side);
    grid.wet[q]=v[2]!=0;
    grid.centre[q]={v[3],v[4],v[5]};
  }
  require_all(comm,valid,"partition faces do not share cells, corners and opposite winding");
}

}  // namespace hundun::detail::metric
