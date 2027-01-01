// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "bc_wall_detail.hpp"
#include "flow_block_flux_detail.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace hundun::detail::metric {

// Only the stage exchange carries the current projected velocities.
// Initial and endpoint probes exchange the recovered gas traces instead.
enum class WallSample { stage, endpoint };

struct WallTraces {
  bool enabled{};

  static Real3 velocity(const ProjectionFaces& model,int p,WallSample sample) noexcept {
    return sample==WallSample::stage ? model.velocity[p].mid : model.s.face[p].velocity;
  }

  static Real3 tangent(Real3 x,Real3 n,double h) noexcept {
    return {x.x-h*n.x,x.y-h*n.y,x.z-h*n.z};
  }

  static double resolved(const ProjectionFaces& model,const Panel& f,Real3 n,Real3 skew,
                         double h,WallSample sample) noexcept {
    const auto& b=model.s.mesh.grid;
    const int back=f.p-b.step(f.side);
    if(!b.wet[back] || !(h>0.)) return 0.;
    const auto d=difference(b.centre[f.p],b.centre[back]);
    const double distance=dot(d,n);
    const auto t=tangent(d,n,distance);
    // A single oblique cell difference cannot distinguish tangential shear.
    // Only use a collinear, wall-normal pair. Otherwise take the full wave.
    if(!(distance>h) || dot(t,t)>1.e-12*distance*distance ||
       dot(skew,skew)>1.e-12*h*h) return 0.;
    const auto dv=difference(velocity(model,back,sample),velocity(model,f.p,sample));
    return (h/distance)*dot(dv,n);
  }

  bool exterior(const ProjectionFaces& model,const Panel& f,Real3 n,double area,
                ProjectionFlux& out,std::uint64_t& tails,WallSample sample) const noexcept {
    const auto& s=model.s;
    if(!enabled || s.ports.zone(f.p,f.side)>=0) return model.exterior(f,n,area,out);
    const auto x=difference(f.face.centre,s.mesh.grid.centre[f.p]);
    const double h=dot(x,n);
    const auto skew=tangent(x,n,h);
    const double offset=resolved(model,f,n,skew,h,sample);
    const double u=dot(velocity(model,f.p,sample),n);
    if(!std::isfinite(offset) || !std::isfinite(u)) return false;
    // Use the same normal profile on both cells for this evaluation.
    // Only the wall wave sees the limited speed. Keep the physical CFL.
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
