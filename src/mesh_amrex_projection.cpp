// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "discrete_composite_detail.hpp"
#include <AMReX_MultiFabUtil.H>

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
using P=LevelProjection;
using Index=ax::IntVect;
using PressureArray=ax::Array4<const double>;

// At a hanging face the entire family lies in one fine box. AMReX
// constructs every box by refining a disjoint set of parent cells.
// A physical face has a trace but no exterior pressure unknown.
bool subfaces(int d,Index node,bool fine_left,const ax::Geometry& g,
              Index ratio,PressureArray a,ax::Array4<double> out,bool physical,double h) {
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
    } else out(face,P::traction)=h*(h+tau)*rate;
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

// Return the physical pressure and compact face correction, or apply the
// positive face part of the frozen volume Schur approximation to direction.
bool GasHierarchy::pressure_faces(double h,bool physical) {
  const auto tick=MPI_Wtime();
  const int col=physical?P::pressure:P::direction;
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
          } else if(!a(i,P::rho) || !a(j,P::rho)) {
          // A resolved stationary wall has one gas traction and zero
          // volume rate. The frozen pressure row sees no connection.
          out(j,P::traction)=physical?a(a(i,P::rho)?i:j,col):0.;
          out(j,P::speed)=out(j,P::tau)=0.;
        } else if(l && (!support(i) || !support(j))) {
            if(!subfaces(d,j,!support(j),g,refRatio(0),a,out,physical,h)) failed=1;
          } else {
            const double tau=.5*dx/std::max(a(i,P::sound),a(j,P::sound));
            const double r=.5*dx*a(j,P::rho);
            const double acc=(a(i,col)-a(j,col))/(.5*dx*a(i,P::rho)+r);
            if(physical) {
              out(j,P::traction)=a(j,col)+r*acc;
              out(j,P::speed)=tau*acc;
              out(j,P::tau)=tau;
            } else out(j,P::traction)=h*(h+tau)*acc;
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
void GasHierarchy::pressure_action(double h) {
  pressure_halo(P::direction,1);
  pressure_faces(h,false);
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
        r(i,P::image)=value;
      }
    }
  }
}

bool GasHierarchy::pressure_solve(double h) {
  // Storage scaling removes volume and bulk modulus jumps from the CG
  // norm. The only all-rank data are scalar products and convergence.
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
    const auto t=MPI_Wtime();
    ax::ParallelDescriptor::ReduceRealSum(sum);
    reduction(t);
    return sum;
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
    pressure_action(h);
    const double den=reduce([](auto a,auto r,Index i) {
      return a(i,P::direction)*r(i,P::image);
    });
    if(!(den>0.) || !std::isfinite(den)) return false;
    const double alpha=rr/den;
    const double next=reduce([&](auto a,auto r,Index i) {
      r(i,P::increment)+=alpha*a(i,P::direction);
      const double x=(r(i,P::residual)-=alpha*r(i,P::image));
      return x*x/r(i,P::storage);
    });
    if(!std::isfinite(next)) return false;
    const bool done=next<=start*1.e-18;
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
      pressure_action(h);
      const double actual=reduce([](auto a,auto r,Index i) {
        if(!(a(i,P::pressure)>0.)) return std::numeric_limits<double>::infinity();
        const double x=r(i,P::rhs)-r(i,P::image);
        return x*x/r(i,P::storage);
      });
      if(!std::isfinite(actual) || actual>start*1.e-18) return false;
      pressure_linear=std::max(pressure_linear,std::sqrt(actual/start));
      return true;
    }
    rr=next;
  }
  return false;
}

} // namespace hundun::detail
