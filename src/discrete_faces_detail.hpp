// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "mpi_face_detail.hpp"

#include <algorithm>

namespace hundun::detail::metric {

struct Workspace {
  std::vector<double> send,receive,rate;
  void prepare(const Interface& join,int width) {
    rate.resize(width);
    send.assign(join.links.size()*width,0.);
  }
};

template<class Pack,class Unpack>
void halos(MPI_Comm comm,const Block& b,const Interface& join,int width,
           Workspace& memory,Pack pack,Unpack unpack) {
  memory.prepare(join,width);
  for (std::size_t i=0;i<join.links.size();++i) {
    const auto& e=join.links[i];
    if (b.wet[e.cell] && b.wet[e.cell+b.step(e.side)])
      pack(e.cell,memory.send.data()+i*width);
  }
  join.exchange(comm,width,memory.send,memory.receive);
  for (std::size_t i=0;i<join.links.size();++i) {
    const auto& e=join.links[i];
    const int q=e.cell+b.step(e.side);
    if (b.wet[e.cell] && b.wet[q]) unpack(q,memory.receive.data()+i*width);
  }
}

// A single oriented face, outward from the local wet owner. q is the
// adjacent (possibly ghost) index. Fluxes are integrated rates, not
// densities. The time integration and division by volume remain local.
struct Panel {
  int p, q, side;
  Face face;
};

// Local wet pairs use the positive logical direction. Wet/dry pairs
// always belong to the fluid. For two wet ranks only the lower rank
// computes the flux. Both cells consume the SAME signed packet. On
// failure all ranks finish communication and discard the entire trial.
template<class Flux,class Add>
[[nodiscard]] bool sweep(MPI_Comm comm,const Block& b,const Interface& join,int width,
                         Workspace& memory,Flux flux,Add add) {
  memory.prepare(join,width);
  int ok=1;
  auto visit=[&](int p,int side,double* rate) {
    Panel v{p,p+b.step(side),side,{}};
    if (!b.face(p,side,v.face) || !flux(v,rate)) { ok=0; return; }
    add(p,side,1.,rate);
    if (b.wet[v.q] && b.site[v.q]==Site::local) add(v.q,side^1,-1.,rate);
  };
  b.each([&](int p,int,int,int) {
    if (!b.wet[p]) return;
    for (int side=0;side<6;++side) {
      const int q=p+b.step(side);
      if (b.wet[q] && (!(side%2) || b.site[q]==Site::partition)) continue;
      visit(p,side,memory.rate.data());
    }
  });
  for (std::size_t i=0;i<join.links.size();++i) {
    const auto& e=join.links[i];
    if (join.rank<e.peer && b.wet[e.cell] && b.wet[e.cell+b.step(e.side)])
      visit(e.cell,e.side,memory.send.data()+i*width);
  }
  join.exchange(comm,width,memory.send,memory.receive);
  for (std::size_t i=0;i<join.links.size();++i) {
    const auto& e=join.links[i];
    if (join.rank>e.peer && b.wet[e.cell] && b.wet[e.cell+b.step(e.side)])
      add(e.cell,e.side,-1.,memory.receive.data()+i*width);
  }
  MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,comm);
  return ok!=0;
}

}  // namespace hundun::detail::metric
