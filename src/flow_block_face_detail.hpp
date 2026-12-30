// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "discrete_gradient_detail.hpp"
#include "flow_pressure_face_detail.hpp"
#include "linsys_block_detail.hpp"

namespace hundun::detail::metric {

// Only a one-cell halo is available. Each peer forms the one-sided
// difference pointing OUT to its panel in its own logical coordinates.
// This also works when the other block labels this axis differently.
class PressureSlopes {
  std::vector<double> remote_;

  static double slope(const Block& b,int p,int q,const double* pressure) noexcept {
    const auto d=difference(b.centre[q],b.centre[p]);
    return (pressure[q]-pressure[p])/std::sqrt(dot(d,d));
  }
  static double behind(const Block& b,int p,int side,const double* pressure) noexcept {
    const int back=p-b.step(side);
    return b.wet[back]?slope(b,back,p,pressure):std::numeric_limits<double>::quiet_NaN();
  }

 public:
  // Call after exchanging pressure. A missing fluid donor is distinct
  // from a usable donor with a zero gradient.
  void exchange(MPI_Comm comm,const Block& b,const Interface& join,Workspace& memory,
                const double* pressure) {
    if (remote_.size()!=b.wet.size()) remote_.resize(b.wet.size());
    memory.prepare(join,1);
    for (std::size_t k=0;k<join.links.size();++k) {
      const auto& e=join.links[k];
      if (b.wet[e.cell] && b.wet[e.cell+b.step(e.side)])
        memory.send[k]=behind(b,e.cell,e.side,pressure);
    }
    join.exchange(comm,1,memory.send,memory.receive);
    for (std::size_t k=0;k<join.links.size();++k) {
      const auto& e=join.links[k];
      remote_[e.cell+b.step(e.side)]=memory.receive[k];
    }
  }

  double diffusion(const Block& b,const Panel& f,const double* pressure,
                   double w,double advective) const noexcept {
    if (!advective) return 0.;
    const double g=advective>0. ? behind(b,f.p,f.side,pressure)
                   : -(b.site[f.q]==Site::partition ? remote_[f.q]
                                                    : behind(b,f.q,f.side^1,pressure));
    if (std::isnan(g)) return (advective>0.?1.-w:w)*std::abs(advective);
    const double jump=slope(b,f.p,f.q,pressure);
    return cold_pressure_limiter_diffusion(g,jump,g,w,advective,true,1.e-30,
                                           std::numeric_limits<double>::epsilon());
  }

  // Interior panel. The two-point normal part is implicit. The actual
  // mass flux includes the transverse gradient, reevaluated every sweep.
  PressureResponse response(const Block& b,const Panel& f,const double* pressure,
                            double tau,double advective) const noexcept {
    const double w=1.-weight(b,f);
    return pressure_response(tau*f.face.coefficient,w,advective,
                             diffusion(b,f,pressure,w,advective));
  }
};

// Dirichlet pressure is a face datum, with a centre-to-face coefficient.
// Walls and mass inlets have zero mass response to pressure correction.
inline PressureResponse pressure_end(const Face& f,double tau,bool fixed_pressure) noexcept {
  return {fixed_pressure?tau*f.coefficient:0.,0.};
}

inline void add_pressure(BlockRow& row,int side,double sign,PressureResponse a) noexcept {
  row.diagonal+=sign>0.?a.owner:a.neighbor;
  row.neighbor[side]=sign>0.?a.neighbor:a.owner;
}

}  // namespace hundun::detail::metric
