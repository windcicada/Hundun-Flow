// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_wall_detail.hpp"
#include "flow_block_flux_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace hundun::detail::metric {

// A stationary wall exchanges pressure impulse, not mass or pressure work.
// Store only the resolved part of the incident normal velocity (m/s).
// It is rebuilt at stage zero of each attempt, after both halo and source
// updates. Neither a nonlinear iteration nor an endpoint check may change it.
struct WallTraces {
  std::vector<int> row;
  std::vector<std::array<double,6>> slope;

  void bind(const BlockRun& s) {
    const auto& b=s.mesh.grid;
    row.assign(s.face.size(),-1);
    for(int p:s.wet) for(int side=0;side<6;++side) {
      if(b.wet[p+b.step(side)] || s.ports.zone(p,side)>=0) continue;
      row[p]=static_cast<int>(slope.size());
      slope.emplace_back();
      break;
    }
  }

  static Real3 tangent(Real3 x,Real3 n,double h) noexcept {
    return {x.x-h*n.x,x.y-h*n.y,x.z-h*n.z};
  }

  static double resolved(const BlockRun& s,const Panel& f,Real3 n,Real3 skew,double h) noexcept {
    const auto& b=s.mesh.grid;
    const int back=f.p-b.step(f.side);
    if(!b.wet[back] || !(h>0.)) return 0.;
    const auto d=difference(b.centre[f.p],b.centre[back]);
    const double distance=dot(d,n);
    const auto t=tangent(d,n,distance);
    // A single oblique cell difference cannot distinguish tangential shear.
    // Only use a collinear, wall-normal pair. Otherwise take the full wave.
    if(!(distance>h) || dot(t,t)>1.e-12*distance*distance ||
       dot(skew,skew)>1.e-12*h*h) return 0.;
    return (h/distance)*dot(difference(s.face[back].velocity,s.face[f.p].velocity),n);
  }

  bool exterior(const ProjectionFaces& model,const Panel& f,Real3 n,double area,
                ProjectionFlux& out,std::uint64_t& tails,bool capture) noexcept {
    const auto& s=model.s;
    if(row.empty() || s.ports.zone(f.p,f.side)>=0) return model.exterior(f,n,area,out);
    const int i=row[f.p];
    if(i<0) return false;
    const auto x=difference(f.face.centre,s.mesh.grid.centre[f.p]);
    const double h=dot(x,n);
    const auto skew=tangent(x,n,h);
    auto& offset=slope[i][f.side];
    if(capture) offset=resolved(s,f,n,skew,h);
    const double u=dot(model.velocity[f.p].mid,n);
    if(!std::isfinite(offset) || !std::isfinite(u)) return false;
    // minmod(u,u-offset) is monotone in u for a fixed spatial offset.
    // It drives only the wall wave. Never replace the velocity in U or CFL.
    const double incident=u-std::clamp(u,std::min(0.,offset),std::max(0.,offset));
    auto cell=s.face[f.p];
    const double p=model.p[f.p]+dot(model.gradient[f.p],skew);
    if(!(p>0. && cell.pressure_pa>0.)) return false;
    cell.density*=p/cell.pressure_pa;
    cell.pressure_pa=p;
    double speed{};
    if(!point::wall_pressure(&model.gas,cell,incident,out.pressure,speed,tails)) return false;
    out.speed=std::max(speed,cell.sound_speed+std::max(std::abs(u),std::abs(dot(cell.velocity,n))));
    out.carry(n,0.,{},0.,cell.fractions);
    return out.pressure>0.;
  }
};

}  // namespace hundun::detail::metric
