// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_detail.hpp"
#include "io_case_json_detail.hpp"
#include "supersonic_face_detail.hpp"
#include "supersonic_sweep_detail.hpp"

#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace hundun::detail {

bool read_orifice(yyjson_val* obj,GasCase& c) {
  using namespace case_input;
  auto& plate=c.amr.orifice;
  Real3 lo{},hi{};
  if(!object_has_exact_keys(obj,{"lo_m","hi_m"}) ||
     !parse_real3(yyjson_obj_get(obj,"lo_m"),lo) || !parse_real3(yyjson_obj_get(obj,"hi_m"),hi) ||
     c.control.wall_flux==GasWallFlux::mirror || c.control.scheme!=GasScheme::muscl ||
     c.grid.transport || c.grid.reaction || c.amr.pdf.fields || c.amr.spray.vapor>=0) return false;
  const auto n=c.mesh.exact_cells;
  const int size[]{n.x,n.y,n.z};
  bool solid=false;
  for(int d=0;d<3;++d) {
    const double origin=component(c.mesh.lower,d),length=component(c.mesh.upper,d)-origin;
    const auto units=[&](double x) {
      const double q=(x-origin)/length*size[d];
      // Round a grid coincidence only at floating point accuracy. Both
      // levels then use exactly the same physical edges.
      const double edge=.5*std::round(2.*q);
      return std::abs(q-edge)<=8.*std::numeric_limits<double>::epsilon()*size[d]?edge:q;
    };
    const double a=units(component(lo,d)),b=units(component(hi,d));
    if(!(a>=0. && a<b && b<=size[d])) return false;
    if(!d) {
      if(a<2. || b>n.x-2 || b-a<2. || a!=std::floor(a) || b!=std::floor(b)) return false;
      plate.first=int(a);
      plate.last=int(b);
    } else {
      if(a>0. || b<size[d]) {
        if(a<1. || b>size[d]-1 || b-a<2.) return false;
        solid=true;
      }
      plate.lo[d-1]=a;
      plate.hi[d-1]=b;
    }
  }
  return solid;
}

void CutPlate::define(const GasMeshPlan& plan,int level,const ax::Geometry& g) {
  const auto& plate=plan.orifice;
  first=plate.first*(1+level);
  last=plate.last*(1+level);
  const int station=plate.first+(plate.last-plate.first)/2;
  plane=station*(1+level);
  // When the measurement face coincides with a coarse/fine interface,
  // select the leaf on the refined side of the plane.
  offset=!plan.fine.empty() && station==plan.fine.front().upper.x?1:0;
  for(int t=0;t<2;++t) {
    const int n=g.Domain().length(t+1);
    const int ratio=n==1?1:1+level;
    lower[t]=plate.lo[t]*ratio;
    upper[t]=plate.hi[t]*ratio;
    full[t]=lower[t]==0. && upper[t]==n;
  }
}

CutSection CutPlate::section(const ax::IntVect& i) const {
  if(i[0]<first || i[0]>=last) return {1.,1.};
  const auto width=[&](int t) {
    const double j=i[t+1];
    return full[t]?1.:std::max(0.,std::min(upper[t],j+1.)-std::max(lower[t],j));
  };
  return {width(0),width(1)};
}

double CutPlate::open(const ax::IntVect& i,int d) const {
  if(!d) {
    if(i[0]<first || i[0]>last) return 1.;
    auto in=i;
    in[0]=first;
    return section(in).fraction();
  }
  if(i[0]<first || i[0]>=last) return 1.;
  if(!full[d-1] && (i[d]<=lower[d-1] || i[d]>=upper[d-1])) return 0.;
  return section(i).area(d);
}

bool CutPlate::regular(const ax::IntVect& face,int d) const {
  const auto e=ax::IntVect::TheDimensionVector(d);
  return section(face-e-e).fraction()==1. && section(face-e).fraction()==1. &&
         section(face).fraction()==1. && section(face+e).fraction()==1.;
}

Real3 CutPlate::centre(const ax::IntVect& i,const MeshBlock& view) const {
  auto p=view.centre(tuple(i));
  if(i[0]>=first && i[0]<last && section(i).fraction()>0.) {
    const auto delta=[&](int t) {
      const double j=i[t+1];
      return .5*(std::max(lower[t]-j,0.)+std::min(upper[t]-j,1.)-1.);
    };
    p.y+=delta(0)*view.spacing.y;
    p.z+=delta(1)*view.spacing.z;
  }
  return p;
}

// Flux arrays contain the area-weighted open part. Each fluid cell
// separately owns its impermeable wall pieces and their pressure loads.
bool GasHierarchy::wall_load(int lev,const ax::MFIter& m,const MeshBlock& view) {
  auto& level=levels[lev];
  const auto& cut=level.plate;
  const auto force=level.force.array(m);
  const auto* thermo=input.control.wall_flux==GasWallFlux::thermal?&input.gas.thermo():nullptr;
  for(ax::BoxIterator it(m.validbox());it.ok();++it) {
    const auto& i=it();
    const auto slice=cut.section(i);
    for(int d=0;d<3;++d) {
      force(i,d)=0.;
      if(!slice.fraction() || Geom(lev).Domain().length(d)==1) continue;
      for(int side:{-1,1}) {
        auto face=i;
        if(side>0) ++face[d];
        const double closed=slice.area(d)-cut.open(face,d);
        if(!closed) continue;
        GasFlux f{};
        if(closed<0. || !wall_flux(thermo,traces[view.offset(tuple(i))],d,side,f,run.step.wall_tails))
          return false;
        force(i,d)-=side*view.area(d)*closed*component(f.momentum,d);
      }
    }
  }
  return true;
}

void GasHierarchy::plate_integral(int lev,GasStage clock) {
  const auto& level=levels[lev];
  const auto& cut=level.plate;
  const double dt=clock.integral_s();
  const bool masked=lev<finestLevel();
  const double area=Geom(lev).CellSize(1)*Geom(lev).CellSize(2);
  for(ax::MFIter m(level.state);m.isValid();++m) {
    const auto f=level.force.const_array(m);
    const auto flow=level.flux[0].const_array(m);
    const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      auto i=it();
      if(masked && !active(i)) continue;
      for(int d=0;d<3;++d) {
        const double impulse=dt*f(i,d);
        plate_change[1+d]+=impulse;
        run.step.boundary_change[1+d]+=impulse;
      }
      if(i[0]==cut.plane-cut.offset) {
        i[0]=cut.plane;
        plate_change[0]+=dt*area*flow(i,0);
      }
    }
  }
}

// Average extensive quantities over the parent Cartesian cell, then
// recover the intensive state only where the covered parent contains gas.
void GasHierarchy::restrict_cut(unsigned s) {
  auto& coarse=levels[0];
  auto& fine=levels[1];
  for(ax::MFIter m(fine.state);m.isValid();++m) {
    const auto src=fine.stage(s).const_array(m);
    const auto data=fine.partial.array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const double a=fine.plate.section(it()).fraction();
      for(int k=0;k<width;++k) data(it(),k)=a*src(it(),k);
    }
  }
  ax::average_down(fine.partial,coarse.partial,0,width,refRatio(0));
  for(ax::MFIter m(coarse.state);m.isValid();++m) {
    const auto mask=leaf.const_array(m);
    const auto data=coarse.partial.const_array(m);
    const auto dst=coarse.stage(s).array(m);
    for(ax::BoxIterator it(m.validbox());it.ok();++it) {
      const double a=coarse.plate.section(it()).fraction();
      if(mask(it()) || !a) continue;
      for(int k=0;k<width;++k) dst(it(),k)=data(it(),k)/a;
    }
  }
}

std::string GasHierarchy::plate_rows(std::uint64_t step,double time) const {
  // Leaf volume, throat, area by outward normal, integrated mass and impulses.
  double q[12]{};
  double minimum=1.;
  for(int l=0;l<=finestLevel();++l) {
    const auto& level=levels[l];
    const auto& cut=level.plate;
    const bool masked=l<finestLevel();
    for(ax::MFIter m(level.state);m.isValid();++m) {
      const auto view=block_view(m.validbox(),m.fabbox(),Geom(l));
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto& i=it();
        const auto slice=cut.section(i);
        if((masked && !active(i)) || !slice.fraction()) continue;
        q[0]+=view.volume()*slice.fraction();
        minimum=std::min(minimum,slice.fraction());
        if(i[0]==cut.plane-cut.offset) q[1]+=view.area(0)*slice.fraction();
        for(int d=0;d<3;++d) for(int side=0;side<2;++side) {
          auto face=i;
          face[d]+=side;
          q[2+2*d+side]+=view.area(d)*(slice.area(d)-cut.open(face,d));
        }
      }
    }
  }
  std::copy(plate_change.begin(),plate_change.end(),q+8);
  ax::ParallelDescriptor::ReduceRealSum(q,12);
  ax::ParallelDescriptor::ReduceRealMin(minimum);
  std::ostringstream out;
  out<<std::setprecision(17)<<step<<','<<time<<','<<minimum;
  for(double x:q) out<<','<<x;
  out<<','<<(run.step.dt>0.?q[8]/run.step.dt:0.)<<'\n';
  return out.str();
}

}  // namespace hundun::detail
