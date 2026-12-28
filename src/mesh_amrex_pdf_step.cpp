// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "pdf_ensemble_detail.hpp"
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>

namespace hundun::detail {

bool GasHierarchy::pdf_relax(int lev,const ax::MFIter& m,const MeshBlock& view,double dt) {
  const auto& g=Geom(lev);
  const bool masked=lev<finestLevel();
  const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
  const auto& opt=input.amr.pdf;
  auto& tr=input.transport;
  const int ns=width-5,n=opt.fields;
  const auto a=levels[lev].work[1].const_array(m);
  const auto b=levels[lev].stage(3).array(m);
  const auto v=view.volume();
  const auto value=[&](const PdfIndex& j,int k,int slot) {
    const double r=a(j,0);
    if(k!=ns) return (a(j,5+k)+a(j,slot+k))/r;
    const double ux=a(j,1)/r,uy=a(j,2)/r,uz=a(j,3)/r;
    const double reserve=input.amr.thermal_moment?a(j,width):0.;
    return (a(j,4)-reserve+a(j,slot+k))/r-.5*(ux*ux+uy*uy+uz*uz);
  };
  for(ax::BoxIterator it(m.validbox());it.ok();++it) {
    const auto i=it();
    if(masked && !active(i)) continue;
    const auto at=view.offset(tuple(i));
    const auto& q=traces[at];
    const double rho=a(i,0),mass=v*rho;
    const double mu=tr.vreman()?tr.eddy[at]:0.;
    pdf.before+=mass*pdf_variance(a,i);
    if(mu>0.) {
      const double scale=rho*std::sqrt(2.*mu*dt/rho);
      for(int f=0;f<n;++f) for(int k=0;k<=ns;++k) {
        const int base=f*(ns+1),slot=sample_begin()+base;
        double rate{};
        for(int d=0;d<3;++d) {
          const auto length=g.Domain().length(d);
          if(length==1 || (!g.isPeriodic(d) && (!i[d] || i[d]==length-1))) continue;
          const auto e=ax::IntVect::TheDimensionVector(d);
          rate+=pdf.signs[f+n*d]*(value(i+e,k,slot)-value(i-e,k,slot))/(2.*g.CellSize(d));
        }
        const double sc=k==ns?tr.turbulence.turbulent_prandtl:tr.turbulence.turbulent_schmidt;
        pdf.increment[base+k]=scale*rate/std::sqrt(sc);
      }
      // Remove the finite-sample mean of this realization, in deviations,
      // before any limiting. No stochastic source enters the carrier.
      for(int k=0;k<=ns;++k) {
        double avg{};
        for(int f=0;f<n;++f) avg+=pdf.increment[f*(ns+1)+k];
        for(int f=0;f<n;++f) {
          const int j=f*(ns+1)+k;
          b(i,sample_begin()+j)+=pdf.increment[j]-avg/n;
        }
      }
      pdf.noisy+=1.;
      if(!pdf_project(b,i,v,&a)) return false;
    }
    const double variance=pdf_variance(b,i);
    pdf.forced+=mass*variance;
    const double reserve=input.amr.thermal_moment?a(i,width):0.;
    MolecularTransportState mat{};
    double density{};
    if(input.grid.transport && !(tr.mechanism?
       tr.mechanism->evaluate(q.pressure_pa,q.temperature_k,q.fractions,mat,density):
       tr.material.evaluate(q.temperature_k,q.fractions,mat))) return false;
    double kappa=1.;
    const double cd=opt.dynamic?levels[lev].coefficient.const_array(m)(i):opt.cd;
    if(opt.root && !pdf_root(b,i,mass,cd,kappa,reserve)) return false;
    esf::detail::IemSource source{};
    if(esf::detail::iem_source(v,mat.viscosity,mu,cd,kappa,0.,source)!=portable::Status::success)
      return false;
    double alpha=1.;
    if(source.implicit_sink_density>0. &&
       esf::detail::iem_factor(dt,.5*rho/source.implicit_sink_density,1.,alpha)!=
       portable::Status::success) return false;
    for(int k=sample_begin();k<sample_begin()+n*(ns+1);++k) b(i,k)*=alpha;
    if(input.amr.thermal_moment && (mu>0. || alpha!=1.) &&
       !pdf_moment(b,i,reserve)) return false;
    const double after=pdf_variance(b,i);
    pdf.mixed+=mass*after;
    pdf.residual=std::max(pdf.residual,std::abs(after-variance*alpha*alpha));
  }
  return true;
}

// Before the test filter reuses the parent buffer, populate only the
// axial derivative ghosts of the immutable forcing snapshot.
void GasHierarchy::pdf_stencil() {
  auto& level=levels[1];
  for(ax::MFIter m(level.work[1]);m.isValid();++m) {
    const auto mask=level.support.const_array(m);
    const auto parent=level.parents.const_array(m);
    const auto out=level.work[1].array(m);
    for(int d=0;d<3;++d) for(int side:{-1,1}) {
      if(Geom(1).Domain().length(d)==1) continue;
      auto strip=m.validbox();
      const int edge=side<0?strip.smallEnd(d):strip.bigEnd(d);
      strip.setSmall(d,edge).setBig(d,edge);
      const auto e=PdfIndex::TheDimensionVector(d);
      for(ax::BoxIterator it(strip);it.ok();++it) {
        const auto j=side<0?it()-e:it()+e;
        if(mask(j)!=0) continue;
        pdf_offset(out,parent,it(),j);
        for(int k=0;k<int(pdf.offset.size());++k) out(j,sample_begin()+k)+=out(j,0)*pdf.offset[k];
      }
    }
  }
}

bool GasHierarchy::pdf_finish(double dt) {
  pdf.roots={};
  pdf.noise_limited=pdf.noise_loss=pdf.noise_gain=0.;
  pdf.before=pdf.mixed=pdf.forced=pdf.limited=pdf.noisy=pdf.loss=pdf.residual=0.;
  int failed{};
  // Projection at the end of deterministic transport precedes a common
  // immutable gradient snapshot, including the limited coarse averages.
  for(int l=0;l<=finestLevel();++l) {
    auto& state=levels[l].stage(3);
    const bool masked=l<finestLevel();
    for(ax::MFIter m(state);m.isValid();++m) {
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      const auto a=state.array(m);
      const auto v=block_view(m.validbox(),m.fabbox(),Geom(l)).volume();
      for(ax::BoxIterator it(m.validbox());it.ok();++it)
        if(!(masked && !active(it())) && !pdf_project(a,it(),v)) failed=1;
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failed);
  if(failed) return false;
  if(finestLevel() && !average(3)) return false;
  for(int l=0;l<=finestLevel();++l) {
    fill(l,3,input.control.time_s+dt);
    auto& level=levels[l];
    ax::MultiFab::Copy(level.work[1],level.stage(3),0,0,columns,halo);
  }
  if(finestLevel() && levels[1].support.isDefined() && input.transport.vreman()) pdf_stencil();
  if(input.amr.thermal_moment && !pdf_reserves()) return false;
  if(input.amr.pdf.dynamic && !pdf_filter()) return false;
  for(int l=0;l<=finestLevel();++l) {
    for(ax::MFIter m(levels[l].stage(3));m.isValid();++m) {
      MeshBlock view{};
      GasGrid grid{};
      if(!decode(l,3,m,view,grid) || !pdf_relax(l,m,view,dt)) {failed=1;break;}
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(failed);
  if(failed) return false;
  if(finestLevel() && !average(3,!input.grid.reaction)) return false;
  return true;
}
}  // namespace hundun::detail
