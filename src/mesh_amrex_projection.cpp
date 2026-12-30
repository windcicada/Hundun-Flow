// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "supersonic_sweep_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "discrete_composite_detail.hpp"
#include "flow_pressure_stage_detail.hpp"
#include <AMReX_MultiFabUtil.H>

#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {
namespace {
using P=LevelProjection;
using Index=ax::IntVect;
using PressureArray=ax::Array4<const double>;

// The frozen uniform row samples h + (tau-h)*x, x=sin^2(k dx/2).
// With a compact stencil its symbol error scales with x*(x-alpha).
// Balance the extrema at alpha/2 and 1, leaving the physical trace intact.
double mobility(double h,double tau,bool coupled,bool nested) {
  if(!coupled) return h+tau;
  if(!nested || h>=tau) return compact_mobility(h,tau);
  constexpr double alpha=0.8284271247461901;  // 2*(sqrt(2)-1)
  return h+alpha*(tau-h);
}

// At a hanging face the entire family lies in one fine box. AMReX
// constructs every box by refining a disjoint set of parent cells.
// A physical face has a trace but no exterior pressure unknown.
bool subfaces(int d,Index node,bool fine_left,const ax::Geometry& g,
              Index ratio,PressureArray a,ax::Array4<double> out,bool physical,double h,bool coupled,bool nested) {
  const auto e=Index::TheDimensionVector(d);
  const auto root=ax::coarsen(node,ratio)*ratio;
  if(node!=root) return true;
  const int sign=fine_left?-1:1;
  const auto coarse=fine_left?node:node-e;
  const double dx=g.CellSize(d);
  const double rc=.5*dx*ratio[d]*a(coarse,P::rho);
  // Put active transverse directions first (also handles 2-D sections).
  int y=(d+1)%3,z=(d+2)%3;
  if(ratio[y]<ratio[z]) std::swap(y,z);
  const auto dy=Index::TheDimensionVector(y),dz=Index::TheDimensionVector(z);
  const auto area=g.CellSize(y)*g.CellSize(z);
  const int n=ratio[y]*ratio[z];
  // Mixed parents and their immediate neighbors always stay on the
  // fine mesh. A coarse-fine interface therefore has one complete
  // tangential stencil, up to four children along each direction.
  constexpr int capacity=4*4;
  if(n>capacity) return false;
  composite::Piece piece[capacity];
  double jump[capacity];
  const int col=physical?P::pressure:P::direction;
  double c=a(coarse,P::sound);
  for(int j=0;j<n;++j) {
    const int s=j%ratio[y],t=j/ratio[y];
    const auto face=root+dy*s+dz*t;
    const auto fine=fine_left?face-e:face;
    c=std::max(c,a(fine,P::sound));
    piece[j]={area,rc,.5*dx*a(fine,P::rho),g.CellSize(y)*(s-.5*(ratio[y]-1)),
              g.CellSize(z)*(t-.5*(ratio[z]-1))};
    jump[j]=a(coarse,col)-a(fine,col);
  }
  composite::Patch plane{};
  if(!composite::prepare(piece,n,(ratio[y]>1)+(ratio[z]>1),plane)) return false;
  const auto slope=composite::fit(plane,piece,n,jump);
  // A common multiplier for the whole family preserves symmetry.
  const double tau=.25*dx*(ratio[d]+1)/c;
  for(int j=0;j<n;++j) {
    const auto face=root+dy*(j%ratio[y])+dz*(j/ratio[y]);
    const auto fine=fine_left?face-e:face;
    const auto r=composite::respond(piece[j],slope,jump[j]);
    const double rate=sign*r.rate/area;
    if(physical) {
      out(face,P::traction)=a(fine,P::pressure)+r.neighbor_drop;
      out(face,P::speed)=tau*rate;
      out(face,P::tau)=tau;
    } else out(face,P::traction)=h*mobility(h,tau,coupled,nested)*rate;
  }
  return true;
}
} // namespace

void LevelProjection::define(const ax::BoxArray& boxes,const ax::DistributionMapping& dm,int n) {
  field.define(boxes,dm,count,1);
  field.setVal(0.);
  rows.define(boxes,dm,entries,0);
  first.define(boxes,dm,n,0);
  base.define(boxes,dm,n,0);
  for(int d=0;d<3;++d)
    face[d].define(ax::convert(boxes,Index::TheDimensionVector(d)),dm,slots,0);
}

// Operator halos are constant images of the adjoining coarse unknown.
// Never prolong an increment with the nonlinear gas-state slope limiter.
void GasHierarchy::pressure_halo(int start,int n) {
  const auto tick=MPI_Wtime();
  for(int l=0;l<=finestLevel();++l)
    levels[l].projection.field.FillBoundary(start,n,Geom(l).periodicity());
  if(finestLevel()) {
    auto& fine=levels[1];
    auto& p=fine.projection;
    const auto ratio=refRatio(0);
    p.parents.ParallelCopy(levels[0].projection.field,start,0,n,0,1,Geom(0).periodicity());
    for(ax::MFIter m(p.field);m.isValid();++m) {
      const auto mask=fine.support.const_array(m);
      const auto parent=p.parents.const_array(m);
      const auto a=p.field.array(m);
      for(ax::BoxIterator it(m.fabbox());it.ok();++it) if(!mask(it())) {
        const auto j=ax::coarsen(it(),ratio);
        for(int k=0;k<n;++k) a(it(),start+k)=parent(j,k);
      }
    }
  }
  communication+=MPI_Wtime()-tick;
}

// A whole-wave step still has to leave an admissible static outlet after
// the last chemistry, exchange and sample updates. Test the same wet
// traces that the next sweep evaluates, including covered parent faces.
bool GasHierarchy::static_planes(unsigned stage) {
  int failure{};
  bool open=false;
  const auto ns=std::size_t(width-5);
  for(unsigned side=0;side<6;++side) {
    if(!fixed_static(input.grid.ports[side])) continue;
    const int d=side/2,sign=side%2?1:-1;
    for(int l=0;l<=finestLevel();++l) {
      const auto& g=Geom(l);
      if(g.isPeriodic(d) || g.Domain().length(d)==1) continue;
      open=true;
      const int k=sign<0?g.Domain().smallEnd(d):g.Domain().bigEnd(d);
      const auto& u=levels[l].stage(stage);
      for(ax::MFIter m(u);m.isValid();++m) {
        auto plane=m.validbox();
        if(k<plane.smallEnd(d) || k>plane.bigEnd(d)) continue;
        plane.setSmall(d,k);
        plane.setBig(d,k);
        const auto data=u.const_array(m);
        for(ax::BoxIterator it(plane);it.ok() && !failure;++it) {
          if(solid(l,it())) continue;
          const auto port=external_port(l,side,it());
          if(!fixed_static(port)) continue;
          const auto q=cell(data,it(),{scratch.data(),ns},input.amr.thermal_moment);
          if(!check_static(input.gas,port,d,sign,q,{scratch.data()+ns,ns})) failure=1;
        }
      }
    }
  }
  if(open) ax::ParallelDescriptor::ReduceIntMax(failure);
  return !failure;
}

// Include a fast exterior gas or narrow inflow in the initial bound. The
// stage guard repeats this measurement on the actual accepted traces.
bool GasHierarchy::opening_bound(double& wave,double& transport,PressurePass pass) {
  opening_wave=0.;
  for(double& x:pressure_rates) x=0.;
  double diffusion{};
  for(int l=0;l<=finestLevel();++l) {
    const auto& g=Geom(l);
    const auto& u=levels[l].stage(pass==PressurePass::endpoint?3:0);
    for(int d=0;d<3;++d) {
      if(g.isPeriodic(d) || g.Domain().length(d)==1) continue;
      for(int side:{-1,1}) {
        const unsigned boundary=2*d+(side>0);
        if(!perforated[boundary] && gas_wall(input.grid.ports[boundary].kind)) continue;
        const int index=side<0?0:g.Domain().length(d);
        for(ax::MFIter m(u);m.isValid();++m) {
          auto plane=ax::surroundingNodes(m.validbox(),d);
          if(index<plane.smallEnd(d) || index>plane.bigEnd(d)) continue;
          plane.setSmall(d,index);
          plane.setBig(d,index);
          for(ax::BoxIterator it(plane);it.ok();++it)
            if(!pressure_opening(l,m,d,side,it(),0.,pass))
              opening_wave=std::numeric_limits<double>::infinity();
        }
      }
    }
    if(input.grid.transport) diffusion=std::max(diffusion,limits[l].diffusivity);
  }
  double bound[]{transport,opening_wave,pressure_rates[0],pressure_rates[1],pressure_rates[2],diffusion};
  ax::ParallelDescriptor::ReduceRealMax(bound,6);
  if(!std::isfinite(bound[1])) return false;
  if(bound[1]) wave=std::max(wave,bound[1]+bound[5]);
  transport=std::max(bound[0],bound[2]+bound[3]+bound[4]+bound[5]);
  return true;
}

// Couple a physical opening to the pressure stage before constructing the
// cell acceleration. Keep both physical states and the old applied
// face flux available until the coupled velocity has been determined.
bool GasHierarchy::pressure_opening(int l,const ax::MFIter& m,int d,int side,Index j,double h,
                                    PressurePass pass) {
  const bool estimate=pass==PressurePass::estimate || pass==PressurePass::endpoint;
  auto& level=levels[l];
  const Index i=side<0?j:j-Index::TheDimensionVector(d);
  // A projected trace is defined only on the wet part of the opening.
  // Keep dry faces out of both the impedance and the step restriction.
  if(solid(l,i)) return true;
  const unsigned boundary=2*d+(side>0);
  auto port=external_port(l,boundary,i);
  if(gas_wall(port.kind)) return true;
  if(!orient_port(l,boundary,i,port)) return false;
  const auto ns=std::size_t(width-5);
  const auto data=level.stage(pass==PressurePass::endpoint?3:estimate?0:1).const_array(m);
  const auto a=level.projection.field.const_array(m);
  GasRecovery q{};
  if(ns) q.primitive.fractions={scratch.data()+ns,ns};
  const auto state=cell(data,i,{scratch.data(),ns},input.amr.thermal_moment);
  if(!input.gas.recover(state,q)) return false;
  const auto inner=gas_face(state,q);
  GasFace trace[2];
  GasOpening op;
  op.traces=trace;
  if(ns) op.flux.species={scratch.data()+2*ns,ns};
  const auto& g=Geom(l);
  const auto dst=level.flux[d].array(m);
  const bool supply=pass==PressurePass::repeat && port.kind==GasPortKind::mass_flux_inlet &&
                    (l==finestLevel() || leaf.const_array(m)(i));
  PortBalance balance{};
  if(supply) {
    // Remove exactly this plane's last impulse (including pressure)
    // from the last conservative update. D and M still contain all
    // other faces. The first evaluation of a stage has no such history.
    const double k=h/g.CellSize(d);
    balance={inner.density+k*side*dst(j,0),side*data(i,1+d)+k*dst(j,1+d),k};
  }
  if(!gas_opening(input.gas,port,d,side,inner,inner.velocity,
                  estimate?0.:a(i,P::pressure)-inner.pressure_pa,op,supply?&balance:nullptr))
    return false;
  if(supply)
    opening_gap=std::max(opening_gap,std::abs(op.velocity-component(inner.velocity,d))/inner.sound_speed);
  const auto& flux=op.flux;
  const bool diffuse=flux.fallback!=GasFallback::none;
  const auto weights=face_weights(trace[0],trace[1],d,diffuse?GasWave::hlle:GasWave::hllc,flux);
  // HLLC momentum sees the contact speed. In a two-sided HLLE flux
  // remove both incoming advective momenta, even at zero net mass.
  const double speed=weights.volume_left+weights.volume_right;
  const double dx=g.CellSize(d),c=inner.sound_speed;
  for(const auto& t:trace)
    opening_wave=std::max(opening_wave,gas_rate(tuple(g.Domain().size()),spacing(g),
                                                t.velocity,t.sound_speed));
  const double fan=std::max(-flux.left_speed,flux.right_speed)/dx;
  opening_wave=std::max(opening_wave,fan);
  pressure_rates[d]=std::max(pressure_rates[d],diffuse?fan:std::abs(speed)/dx);
  if(estimate) return true;
  const auto f=level.projection.face[d].array(m);
  const auto r=level.projection.rows.array(m);
  const double advective=diffuse?
    weights.mass_left*trace[0].density*component(trace[0].velocity,d)+
    weights.mass_right*trace[1].density*component(trace[1].velocity,d):flux.mass*speed;
  f(j,P::traction)=component(flux.momentum,d)-advective;
  f(j,P::speed)=speed;
  if(!(f(j,P::traction)>0.) || !(op.response>=0.)) return false;
  const double area=g.CellSize((d+1)%3)*g.CellSize((d+2)%3);
  // Volume row (m^3/Pa). The nonnegative acoustic response is zero
  // for specified mass. A split port includes the exterior impedance.
  r(i,P::storage)+=h*area*op.response/(inner.density*c*c);
  const GasTraces pair{trace[0],trace[1],0,true};
  const auto mass=sample_mass(pair,d,side,diffuse?GasWave::hlle:GasWave::hllc,op.origin,flux);
  if(input.amr.thermal_moment) {
    // The pressure work is already in the accepted fan. Add only the
    // material correction and form its remapping image from the same fan.
    const double before=flux.energy;
    const auto view=block_view(m.validbox(),m.fabbox(),g);
    if(!thermal_flux(view,data,dst,j,d,side,false,weights,op.origin,pair,nullptr,op.flux,&inner))
      return false;
    if(run.trace && (l==finestLevel() || leaf.const_array(m)(i))) {
      const double carried=(mass.left+mass.right)*data(i,width)/data(i,0);
      opening_energy[0]+=area*std::abs(carried);
      opening_energy[1]+=area*std::abs((flux.energy-before)-carried);
    }
  }
  dst(j,0)=flux.mass;
  dst(j,1)=flux.momentum.x;
  dst(j,2)=flux.momentum.y;
  dst(j,3)=flux.momentum.z;
  dst(j,4)=flux.energy;
  for(int k=5;k<width;++k) dst(j,k)=flux.species.data[k-5];
  if(input.amr.pdf.fields) {
    // The exterior reservoir has zero deviations. In a split fan the
    // outgoing material is still present even when net mass is zero.
    pdf_flux(data,dst,j,d,mass,0.,{},0);
    if(run.trace && (l==finestLevel() || leaf.const_array(m)(i))) {
      const double inside=mass.left+mass.right;
      opening_samples[0]+=side*inside*area;
      // Both prescribed supply and isentropic backflow use fresh gas.
      // Classify the opening independently of the deviation donor.
      const bool inlet=port.kind==GasPortKind::mass_flux_inlet;
      opening_samples[inlet?1:2]+=side*(inside-flux.mass)*area;
      const int n=input.amr.pdf.fields;
      for(int f=0;f<n;++f) {
        const int slot=sample_begin()+f*(width-4);
        double total{},absolute{};
        for(int k=0;k<width-5;++k) {
          total+=dst(j,slot+k);
          absolute+=std::abs(dst(j,slot+k));
        }
        opening_samples[3]+=.5*area*(absolute+std::abs(total))/n;
      }
    }
  }
  if(face_pressure) dst(j,columns)=0.;
  run.step.downgraded_faces+=diffuse;
  return true;
}

// Return the physical pressure and compact face correction, or apply the
// positive face part of the frozen volume Schur approximation to direction.
bool GasHierarchy::pressure_faces(double h,PressurePass pass) {
  const bool physical=pass!=PressurePass::product;
  const auto tick=MPI_Wtime();
  const int col=physical?P::pressure:P::direction;
  const bool coupled=input.pressure_window().staged_waves();
  int failed{};
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    auto& p=level.projection;
    const auto& g=Geom(l);
    for(ax::MFIter m(p.field);m.isValid();++m) {
      const auto a=p.field.const_array(m);
      const auto support=l?level.support.const_array(m):ax::Array4<const int>{};
      for(int d=0;d<3;++d) {
        const auto length=g.Domain().length(d);
        if(length==1) continue;
        const auto e=Index::TheDimensionVector(d);
        const auto out=p.face[d].array(m);
        const auto own=level.owner[d]->const_array(m);
        const auto dx=g.CellSize(d);
        for(ax::BoxIterator it(ax::surroundingNodes(m.validbox(),d));it.ok();++it) {
          const auto& j=it();
          // Matrix products take both copies of the same ordered pair
        // directly from the halo. Real fluxes still have a single owner.
        if(physical && !own(j)) continue;
          const auto i=j-e;
          if(!g.isPeriodic(d) && (j[d]==0 || j[d]==length)) {
            out(j,P::traction)=physical?a(j[d]?i:j,col):0.;
            out(j,P::speed)=out(j,P::tau)=0.;
            if(physical && input.pressure_window().staged_waves() &&
               !pressure_opening(l,m,d,j[d]?1:-1,j,h,pass)) failed=1;
          } else if(!a(i,P::rho) || !a(j,P::rho)) {
          // A resolved stationary wall has one gas traction and zero
          // volume rate. The frozen pressure row sees no connection.
          out(j,P::traction)=physical?a(a(i,P::rho)?i:j,col):0.;
          out(j,P::speed)=out(j,P::tau)=0.;
        } else if(l && (!support(i) || !support(j))) {
            if(!subfaces(d,j,!support(j),g,refRatio(0),a,out,physical,h,coupled,input.amr.nested)) failed=1;
          } else {
            const double tau=.5*dx/std::max(a(i,P::sound),a(j,P::sound));
            const double r=.5*dx*a(j,P::rho);
            const double acc=(a(i,col)-a(j,col))/(.5*dx*a(i,P::rho)+r);
            if(physical) {
              out(j,P::traction)=a(j,col)+r*acc;
              out(j,P::speed)=tau*acc;
              out(j,P::tau)=tau;
            } else out(j,P::traction)=h*mobility(h,tau,coupled,input.amr.nested)*acc;
          }
        }
      }
    }
  }
  flux_seconds+=MPI_Wtime()-tick;
  const auto t=MPI_Wtime();
  // The geometry is invariant within a stage and was checked on the
  // physical pass. No separate failure reduction in a linear product.
  if(physical) {
    ax::ParallelDescriptor::ReduceIntMax(failed);
    if(failed) return false;
  }
  for(int d=0;d<3;++d) if(Geom(0).Domain().length(d)>1) {
    if(physical) for(int l=0;l<=finestLevel();++l) {
      auto& lev=levels[l];
      ax::MultiFab part(lev.projection.face[d],ax::make_alias,0,P::slots);
      part.OverrideSync(*lev.owner[d],Geom(l).periodicity());
    }
    if(finestLevel()) {
      // Restrict pressure or the normal increment. The actual nonlinear
      // mass and energy fluxes will be restricted separately, once.
      ax::MultiFab fine(levels[1].projection.face[d],ax::make_alias,0,1);
      ax::MultiFab coarse(levels[0].projection.face[d],ax::make_alias,0,1);
      ax::average_down_faces(fine,coarse,refRatio(0),Geom(0));
    }
  }
  communication+=MPI_Wtime()-t;
  return true;
}

// A volume row has units of m^3. Only the frozen, symmetric part is
// inverted here. Upwinding, EOS and all other couplings stay in the
// reconstructed nonlinear trial, including the pressure work.
// Form the local dot product in leaf order as each row is completed.
// Verification still reapplies the full operator to the final increment.
double GasHierarchy::pressure_action(double h,bool verify) {
  double sum{};
  pressure_halo(P::direction,1);
  pressure_faces(h,PressurePass::product);
  for(int l=0;l<=finestLevel();++l) {
    auto& p=levels[l].projection;
    const auto& g=Geom(l);
    for(ax::MFIter m(p.rows);m.isValid();++m) {
      const auto v=block_view(m.validbox(),m.validbox(),g);
      const auto wet=l==finestLevel()?ax::Array4<const int>{}:leaf.const_array(m);
      const auto a=p.field.const_array(m);
      const auto r=p.rows.array(m);
      PressureArray f[3];
      for(int d=0;d<3;++d) f[d]=p.face[d].const_array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        if((l<finestLevel() && !wet(i)) || !a(i,P::rho)) continue;
        double value=r(i,P::storage)*a(i,P::direction);
        for(int d=0;d<3;++d) if(g.Domain().length(d)>1) {
          const auto e=Index::TheDimensionVector(d);
          value+=v.area(d)*(f[d](i+e,P::traction)-f[d](i,P::traction));
        }
        if(verify) {
          if(!(a(i,P::pressure)>0.)) sum=std::numeric_limits<double>::infinity();
          const double x=r(i,P::rhs)-value;
          sum+=x*x/r(i,P::storage);
        } else {
          r(i,P::image)=value;
          sum+=a(i,P::direction)*value;
        }
      }
    }
  }
  return sum;
}

bool GasHierarchy::pressure_solve(double h) {
  // Storage scaling removes volume and bulk modulus jumps from the CG
  // norm. The only all-rank data are scalar products and convergence.
  const auto global=[&](double sum) {
    const auto t=MPI_Wtime();
    ax::ParallelDescriptor::ReduceRealSum(sum);
    reduction(t);
    return sum;
  };
  const auto reduce=[&](auto&& op) {
    double sum{};
    for(int l=0;l<=finestLevel();++l) {
      auto& p=levels[l].projection;
      for(ax::MFIter m(p.rows);m.isValid();++m) {
        const auto wet=l==finestLevel()?ax::Array4<const int>{}:leaf.const_array(m);
        const auto r=p.rows.array(m),a=p.field.array(m);
        for(ax::BoxIterator it(m.validbox());it.ok();++it)
          if((l==finestLevel() || wet(it())) && a(it(),P::rho)) sum+=op(a,r,it());
      }
    }
    return global(sum);
  };
  double rr=reduce([](auto a,auto r,Index i) {
    r(i,P::increment)=0.;
    r(i,P::residual)=r(i,P::rhs);
    a(i,P::direction)=r(i,P::rhs)/r(i,P::storage);
    return a(i,P::direction)*r(i,P::rhs);
  });
  if(!(rr>0.) || !std::isfinite(rr)) return false;
  const double start=rr;
  for(unsigned iter=0;iter<512;++iter) {
    ++run.step.pressure_iterations;
    const double den=global(pressure_action(h,false));
    if(!(den>0.) || !std::isfinite(den)) return false;
    const double alpha=rr/den;
    const double next=reduce([&](auto a,auto r,Index i) {
      r(i,P::increment)+=alpha*a(i,P::direction);
      const double x=(r(i,P::residual)-=alpha*r(i,P::image));
      return x*x/r(i,P::storage);
    });
    if(!std::isfinite(next)) return false;
    const bool done=next<=start*pressure_relative2;
    for(int l=0;l<=finestLevel();++l) {
      auto& p=levels[l].projection;
      for(ax::MFIter m(p.rows);m.isValid();++m) {
        const auto wet=l==finestLevel()?ax::Array4<const int>{}:leaf.const_array(m);
        const auto a=p.field.array(m);
        const auto r=p.rows.const_array(m);
        for(ax::BoxIterator it(m.validbox());it.ok();++it) {
          const auto i=it();
          if((l<finestLevel() && !wet(i)) || !a(i,P::rho)) {
            a(i,P::direction)=0.;
            continue;
          }
          if(done) {
            a(i,P::direction)=r(i,P::increment);
            a(i,P::pressure)+=r(i,P::increment);
          } else a(i,P::direction)=r(i,P::residual)/r(i,P::storage)+(next/rr)*a(i,P::direction);
        }
      }
    }
    if(done) {
      const double actual=global(pressure_action(h,true));
      return check_pressure(run.step.linear,actual,start);
    }
    rr=next;
  }
  return false;
}

} // namespace hundun::detail
