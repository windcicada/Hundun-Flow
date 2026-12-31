// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "flow_block_impedance_detail.hpp"

namespace hundun::detail::block_tangent {

// Sparse, rank-local part of the Schur preconditioner for normal mass
// inlets. Neither the prescribed mass nor the physical face is modified.
class InletSchur {
  struct Pair {
    int j,k,side;
    std::size_t i,l;
    Real3 area,sample;
    metric::Panel opposite;
    GasPort port;
    Impedance z{};
    Real3 compensate{};
    Real3 used{},transfer{};
    double origin{},cell{},next{},old{};
    bool valid{};
  };
  std::vector<Pair> pairs;
  std::vector<GasCaloric::Polynomial> coefficients;
  GasCaloric table{};

  static Real3 scale(double d,Real3 v) noexcept { return {d*v.x,d*v.y,d*v.z}; }

 public:
  void bind(const GasRun& a) {
    const auto& s=*a.blocks;
    const auto& b=s.mesh.grid;
    const auto& zones=a.input.blocks->zones;
    for(std::size_t i=0;i<s.wet.size();++i) {
      const int j=s.wet[i];
      int at=-1;
      for(int side=0;side<6;++side) {
        if(b.wet[j+b.step(side)] || s.ports.zone(j,side)<0) continue;
        if(at>=0) { at=-1; break; }
        at=side;
      }
      if(at<0) continue;
      const auto port=s.ports.condition(zones,j,at);
      if(port.kind!=GasPortKind::mass_flux_inlet) continue;
      const int side=at^1,k=j+b.step(side);
      // The pair is a local preconditioner block. The physical pressure
      // row, including any off-rank coupling, is always assembled first.
      if(!b.wet[k] || b.site[k]!=metric::Site::local) continue;
      metric::Panel interior{j,k,side,{}};
      metric::Face end;
      if(!b.face(j,at,end) || !b.face(j,side,interior.face)) continue;
      const auto area=end.area;
      const double aa=metric::dot(area,area);
      if(!(aa>0.)) continue;
      const auto normal=scale(1./std::sqrt(aa),area);
      const auto tilt=metric::cross(port.direction,normal);
      if(metric::dot(tilt,tilt)>1.e-20) continue;
      const auto sum=metric::difference(area,scale(-1.,interior.face.area));
      if(metric::dot(sum,sum)>1.e-20*aa) continue;
      const auto r=interior.face.remainder;
      if(metric::dot(r,r)>1.e-20*aa) continue;
      metric::Stencil stencil;
      if(!stencil.build(b,j)) continue;
      bool normal_pair=true;
      for(int f=0;f<6;++f) if(f!=side && f!=at) {
        const auto v=stencil.row[f];
        if(std::abs(metric::dot(v,normal))>1.e-10*std::sqrt(metric::dot(v,v)))
          normal_pair=false;
      }
      const double t=metric::weight(b,interior);
      // Match the sweep orientation, even for a tie at zero velocity.
      if(!(side&1)) {
        interior={k,j,side^1,{}};
        if(!b.face(k,side^1,interior.face)) continue;
      }
      if(normal_pair && t>0. && t<1.)
        pairs.push_back({j,k,side,i,static_cast<std::size_t>(s.slot[k]),area,
                         stencil.row[side],interior,port});
    }
    if(!pairs.empty()) table=GasCaloric::export_table(a.input.gas,coefficients);
  }

  // Capture the velocity and thermodynamic partials used by this pass
  // before trial() replaces the predictors with the conservative result.
  void begin(const GasRun& a,const metric::ProjectionFaces& model,double h) {
    const auto& s=*a.blocks;
    const auto& b=s.mesh.grid;
    for(auto& v:pairs) {
      v.valid=false;
      const auto& q=s.face[v.j];
      auto inside=q;
      inside.pressure_pa=model.p[v.j];
      const auto n=scale(1./std::sqrt(metric::dot(v.area,v.area)),v.area);
      v.used=model.velocity[v.j].mid;
      GasFace root;
      Inlet row;
      const auto lambda=h/a.volumes[v.i];
      if(!point::normal_mass_inlet(v.port,inside,-metric::dot(v.port.direction,n),
                                   metric::dot(v.used,n),root) ||
         !inlet(v.port,inside,v.used,v.area,root,row) ||
         !impedance(model.gas,table,q,row,1,lambda,v.z)) continue;

      // Existing lift is -h/rho times the cell gradient. Subtract its
      // implicit own-pressure traction at this Neumann sample first.
      v.compensate=scale(lambda,v.area);
      const auto lift=scale(h/q.density,v.sample);
      Real3 free;
      double dc{};
      if(!state(model.gas,q,0.,v.compensate,0.,[](std::size_t){return 0.;},
                v.old,free,&table,&dc)) continue;
      v.cell=v.z.pressure(0.,1.,metric::difference(free,scale(-1.,lift)))+v.z.acoustic*dc;
      v.next=-metric::dot(v.z.mid,lift);
      const auto& face=v.opposite;
      const auto area=face.face.area;
      const double size=std::sqrt(metric::dot(area,area));
      const Real3 dir{area.x/size,area.y/size,area.z/size};
      const double t=metric::weight(b,face);
      projection::Metric axial;
      double sound{};
      const double un=model.projected(face,dir,t,axial,sound);
      const auto& donor=s.face[un>=0.?face.p:face.q];
      v.transfer=scale((v.j==face.p?1.-t:-t)*donor.density,area);
      v.valid=std::isfinite(un) && std::isfinite(v.cell) && std::isfinite(v.next);
    }
  }

  // The pressure row and RHS both use the same rank-one elimination.
  // The through-face pair below is a change of the approximate Jacobian,
  // in kg/s. A prescribed boundary mass has ZERO pressure derivative.
  std::size_t prepare(const GasRun& a,double h,std::vector<metric::BlockRow>& rows,
                      std::vector<double>& rhs) {
    const auto& s=*a.blocks;
    std::size_t active{};
    for(auto& v:pairs) if(v.valid) {
      v.valid=false;
      const auto& q=s.face[v.j];
      const auto& trial=s.stage.cells[v.i];
      const auto& z=v.z;
      const auto dm=metric::difference(trial.momentum_density,scale(q.density,q.velocity));
      const double dr=trial.density-q.density;
      double dp{},dc{};
      Real3 du;
      if(!state(a.input.gas.thermo(),q,dr,dm,trial.energy_density-q.energy_density,
        [&](std::size_t k){return trial.species_density.data[k]-q.density*q.fractions.data[k];},
        dp,du,&table,&dc)) continue;
      const auto r=metric::difference(scale(1./trial.density,trial.momentum_density),v.used);
      v.origin=z.known(dr,dc,r);
      const auto storage=projection::storage(a.volumes[v.i],q.density,q.sound_speed,h).mass;
      const auto free=scale(1./q.density,v.compensate);
      const double normal=metric::dot(v.transfer,z.velocity);
      const double b=metric::dot(v.transfer,r)-normal*v.origin;
      const double local=metric::dot(v.transfer,free)-normal*v.cell;
      const double next=-normal*v.next;
      // A*x = diagonal*x_P - neighbor*x_N. Add the paired response to
      // the two rows with opposite signs, including the velocity defect.
      auto l=rows[v.i],rgt=rows[v.l];
      l.diagonal+=storage*(z.eos*v.cell-v.old)+local;
      l.neighbor[v.side]-=storage*z.eos*v.next+next;
      rgt.diagonal-=next;
      rgt.neighbor[v.side^1]+=local;
      const double lp=rhs[v.i]-storage*z.eos*v.origin-b;
      const double rp=rhs[v.l]+b;
      if(!(l.diagonal>0. && rgt.diagonal>0.) || !std::isfinite(lp) || !std::isfinite(rp) ||
         !std::isfinite(l.diagonal+rgt.diagonal+l.neighbor[v.side]+rgt.neighbor[v.side^1])) continue;
      rows[v.i]=l;
      rows[v.l]=rgt;
      rhs[v.i]=lp;
      rhs[v.l]=rp;
      v.valid=true;
      ++active;
    }
    return active;
  }

  // This changes only the next nonlinear guess. A converged pass never
  // calls back_substitute. No endpoint, source or port ledger is edited.
  void back_substitute(GasRun& a,const std::vector<double>& increment,
                       std::vector<metric::Predictor>& velocity,Span<double> y,
                       double* trial_pressure) const {
    auto& s=*a.blocks;
    for(const auto& v:pairs) if(v.valid) {
      // Exclude both rows from the bulk thermal prediction, including
      // when the local inlet proposal falls back to the original trial.
      trial_pressure[v.i]=trial_pressure[v.l]=0.;
      auto& q=s.stage.cells[v.i];
      const double dp=increment[v.i];
      const double db=v.origin+v.cell*dp+v.next*increment[v.l];
      auto m=metric::difference(q.momentum_density,scale(-dp,v.compensate));
      double e=q.energy_density;
      if(!v.z.recover(db,m,e)) continue;
      auto proposal=q;
      proposal.momentum_density=m;
      proposal.energy_density=e;
      GasRecovery check;
      check.primitive.fractions=y;
      if(!a.input.gas.recover(proposal,check)) continue;
      q=proposal;
      const auto u=scale(1./q.density,m);
      velocity[v.j]={u,u};
    }
  }
};

}  // namespace hundun::detail::block_tangent
