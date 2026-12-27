// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "pdf_mix_tcr_detail.hpp"
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>

namespace hundun::detail {
namespace {
// At a physical low edge take the forward pair, elsewhere the backward
// pair. Degenerate directions contribute just once.
template<class F>
void neighbors(const PdfIndex& i,const ax::Geometry& g,F visit) {
  const auto n=g.Domain().size();
  const auto jump=[&](int d){return !g.isPeriodic(d) && !i[d]?1:-1;};
  for(int z=0;z<std::min(2,n[2]);++z)
    for(int y=0;y<std::min(2,n[1]);++y)
      for(int x=0;x<std::min(2,n[0]);++x)
        visit(i+PdfIndex(x*jump(0),y*jump(1),z*jump(2)));
}
}

// Unit-volume densities on the leaf mesh. Restriction integrates child
// overlaps. A partial coarse donor contributes only the target volume,
// but retains its own physical filter length in its moments.
void GasHierarchy::pdf_ghosts(ax::MultiFab GasLevel::* member) {
  auto& coarse=levels[0].*member;
  auto& fine=levels[1].*member;
  const auto n=coarse.nComp();
  if(finestLevel()) ax::average_down(fine,coarse,0,n,refRatio(0));
  coarse.FillBoundary(Geom(0).periodicity());
  if(!finestLevel()) return;
  const auto r=refRatio(0);
  fine.FillBoundary(Geom(1).periodicity());
  auto& parents=levels[1].parents;
  parents.ParallelCopy(coarse,0,0,n,0,1,Geom(0).periodicity());
  for(ax::MFIter m(fine);m.isValid();++m) {
    const auto fill=levels[1].support.const_array(m);
    const auto parent=parents.const_array(m);
    const auto out=fine.array(m);
    for(ax::BoxIterator it(m.fabbox());it.ok();++it) {
      const auto i=it();
      if(fill(i)!=0) continue;
      const auto j=ax::coarsen(i,r);
      for(int k=0;k<n;++k) out(i,k)=parent(j,k);
    }
  }
}

bool GasHierarchy::pdf_filter() {
  namespace model=tcr::detail;
  const auto fuel=input.amr.pdf.fuel;
  int bad{};
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    const auto& g=Geom(l);
    for(ax::MFIter m(level.test);m.isValid();++m) {
      const auto a=level.work[1].const_array(m);
      const auto b=level.test.array(m);
      const auto volume=block_view(m.validbox(),m.fabbox(),g).volume();
      const double h2=std::pow(volume,2./3.);
      auto y=[&](const PdfIndex& j){return pdf_component(a,j,5,width-5,fuel,a(j,0))/a(j,0);};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        const double rho=a(i,0),q=y(i);
        double energy{};
        b(i,0)=rho;
        b(i,1)=rho*rho;
        b(i,2)=rho*h2;
        b(i,3)=rho*q;
        b(i,4)=rho*rho*q;
        b(i,5)=rho*rho*q*q;
        for(int d=0;d<3;++d) {
          const auto e=ax::IntVect::TheDimensionVector(d);
          auto left=i-e,right=i+e;
          if(!g.isPeriodic(d)) {
            if(!g.Domain().contains(left)) left=i;
            if(!g.Domain().contains(right)) right=i;
          }
          const double grad=g.Domain().length(d)>1?
            (y(right)-y(left))/((right[d]-left[d])*g.CellSize(d)):0.;
          b(i,7+d)=rho*grad;
          energy+=grad*grad;
        }
        b(i,6)=rho*rho*h2*energy;
      }
    }
  }
  pdf_ghosts(&GasLevel::test);
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    const auto& g=Geom(l);
    const bool masked=l<finestLevel();
    for(ax::MFIter m(level.test);m.isValid();++m) {
      const auto a=level.test.const_array(m);
      const auto b=level.products.array(m);
      const double h2=std::pow(block_view(m.validbox(),m.fabbox(),g).volume(),2./3.);
      const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        const auto i=it();
        if(masked && !active(i)) {b(i,0)=b(i,1)=0.;continue;}
        long double sums[10]{};
        bool crossed=false;
        neighbors(i,g,[&](const PdfIndex& j) {
          for(int k=0;k<10;++k) sums[k]+=a(j,k);
          if(std::abs(a(j,2)/a(j,0)-h2)>1.e-10*h2) crossed=true;
        });
        if(crossed) ++pdf.roots.cross;
        model::DynamicFilterMoments v{};
        const auto mass=sums[0];
        v.density=double(1.e6L*sums[1]/mass);
        v.delta_squared=double(sums[2]/mass);
        const auto mean=sums[3]/mass;
        v.scalar=double(mean);
        v.density_scalar_squared=double(1.e6L*sums[5]/mass);
        v.density_delta_squared_gradient_squared=double(1.e6L*sums[6]/mass);
        for(int d=0;d<3;++d) {
          const auto grad=sums[7+d]/mass;
          v.gradient_squared+=double(grad*grad);
        }
        long double difference{};
        neighbors(i,g,[&](const PdfIndex& j) {
          // Between-donor changes about the actual Favre mean and the
          // unresolved contribution within a restricted donor.
          const auto y=static_cast<long double>(a(j,3))/a(j,0);
          const auto dy=y-mean;
          difference+=a(j,1)*dy*dy+2.*mean*dy*(a(j,1)-a(j,0)*sums[1]/mass);
          if(a(j,2)/a(j,0)<h2*(1.-1.e-10))
            difference+=a(j,5)-a(j,1)*y*y;
        });
        v.centered_scalar_difference=true;
        v.scalar_difference=double(1.e6L*difference/mass);
        const auto pair=model::dynamic_filter_products(v);
        if(!pair.available) bad=1;
        b(i,0)=pair.m_squared;
        b(i,1)=pair.l_times_m;
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(bad);
  if(bad) return false;
  pdf_ghosts(&GasLevel::products);
  for(int l=0;l<=finestLevel();++l) {
    auto& level=levels[l];
    for(ax::MFIter m(level.products);m.isValid();++m) {
      const auto source=level.products.const_array(m);
      const auto cd=level.coefficient.array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        double m2{},lm{};
        neighbors(it(),Geom(l),[&](const PdfIndex& j){m2+=source(j,0);lm+=source(j,1);});
        cd(it())=model::dynamic_cd_from_products(m2,lm);
        if(!std::isfinite(cd(it()))) bad=1;
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(bad);
  return bad==0;
}
}  // namespace hundun::detail
