// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include <AMReX_ParallelDescriptor.H>
#include <cmath>
#include <algorithm>
#include <limits>

namespace hundun::detail {

bool GasHierarchy::pdf_draw(std::uint64_t index) {
  return pdf.draw(input.amr.pdf,run.comm,run.rank,index);
}

void GasHierarchy::pdf_state(const ax::Array4<double>& a,const PdfIndex& i) {
  const auto delta=SamplePhysics{input,input.amr.pdf,pdf,width,input.amr.thermal_moment,revision}.seed(a,i);
  if(input.amr.thermal_moment && !pdf_seed(a,i,delta)) pdf.bad_seed=true;
}

// Each species sees the carrier's MUSCL slope on both sides of the
// donor. Share the part that every realization can afford. Distribute
// only the excess according to the available partial densities.
bool GasHierarchy::pdf_trace(const PdfArray& a,const PdfIndex& cell,
                             const GasFace& face,double* shift,const double*& correction) {
  const int ns=width-5,n=input.amr.pdf.fields;
  const double rho=a(cell,0);
  const double ratio=2.*rho/face.density-1.;
  if(!(ratio>0.)) return false;
  // Reuse the mixing workspace. No sample gradients or per-face allocation.
  auto& room=pdf.mean;
  auto& residual=pdf.rates;
  std::fill(residual.begin(),residual.end(),0.);
  double last=1.,total{};
  bool correct=false;
  for(int k=0;k<=ns;++k) {
    const double y=pdf_component(a,cell,5,ns,k,rho);
    const double value=k==ns?last:face.fractions.data[k];
    last-=value;
    const double delta=rho*value-y;
    double low=0.;
    for(int f=0;f<n;++f) {
      const int at=f*(ns+1);
      const double v=pdf_component(a,cell,sample_begin()+at,ns,k,0.);
      low=std::min(low,v);
      shift[at+k]=v;
    }
    const double floor=std::max(0.,y+low);
    room[k]=std::max(0.,std::min(floor+delta,ratio*floor-delta));
    total+=room[k];
    double scale{};
    if(low<0. && y>floor) {
      if(delta< -floor) scale=(delta+floor)/(y-floor);
      if(delta>ratio*floor) scale=(delta-ratio*floor)/(y-floor);
    }
    correct=correct || scale!=0.;
    for(int f=0;f<n;++f) {
      auto& v=shift[f*(ns+1)+k];
      v*=scale;
      residual[f]+=v;
    }
  }
  if(!correct) return true;
  // Balance each realization, including the dependent species. The
  // weights are common to all samples, so each column still sums to zero.
  for(int f=0;f<n;++f) {
    if(std::abs(residual[f])>total) return false;
    const double share=total>0.?residual[f]/total:0.;
    for(int k=0;k<ns;++k) shift[f*(ns+1)+k]-=share*room[k];
    shift[f*(ns+1)+ns]=0.; // total-energy deviation has no species slope
  }
  correction=shift;
  return true;
}

// A missing fine neighbour is half a fine cell away from the centre
// of its coarse donor in each refined direction. Reconstruct only the
// *specific deviations* used by derivatives. Retain the old conservative
// advective donor and the transported branch history. Every valid box
// contains complete sibling groups, including after redistribution.
void GasHierarchy::pdf_offset(const PdfArray& a,const PdfArray& parent,
                              const PdfIndex& i,const PdfIndex& j) {
  const auto r=refRatio(0);
  const auto p=ax::coarsen(j,r);
  const auto& g=Geom(0);
  const int n=input.amr.pdf.fields,stride=width-4;
  auto& step=pdf.offset;
  std::fill(step.begin(),step.end(),0.);
  for(int d=0;d<3;++d) {
    if(r[d]==1 || (!g.isPeriodic(d) && (p[d]==0 || p[d]==g.Domain().bigEnd(d)))) continue;
    const auto e=PdfIndex::TheDimensionVector(d);
    const int sign=i[d]%2?1:-1;
    const auto sibling=sign>0?i-e:i+e;
    const double shift=(j[d]-r[d]*p[d])?.25:-.25;
    for(int k=0;k<n*stride;++k) {
      const int slot=sample_begin()+k;
      const double mid=parent(p,slot)/parent(p,0);
      const double left=mid-parent(p-e,slot)/parent(p-e,0);
      const double right=parent(p+e,slot)/parent(p+e,0)-mid;
      const double inside=2.*sign*(a(i,slot)/a(i,0)-a(sibling,slot)/a(sibling,0));
      if((left>0. && right>0. && inside>0.) || (left<0. && right<0. && inside<0.))
        step[k]+=shift*std::copysign(std::min({std::abs(left),std::abs(right),std::abs(inside)}),left);
    }
  }
  // Component-wise limiting need not preserve the ensemble mean.
  for(int k=0;k<stride;++k) {
    double avg{};
    for(int f=0;f<n;++f) avg+=step[f*stride+k];
    for(int f=0;f<n;++f) step[f*stride+k]-=avg/n;
  }
}

// The mean already carries molecular and SGS fluxes. Apply the resolved
// molecular flux equally to all samples. Only the extra SGS diffusion of
// fluctuations is needed below. Inflow has no imposed fluctuations.
void GasHierarchy::pdf_flux(const PdfArray& a,const ax::Array4<double>& out,
                             const PdfIndex& i,unsigned d,SampleMass mass,double mu,SampleSlope slope,int ghost) const {
  const auto l=i-ax::IntVect::TheDimensionVector(d);
  const auto& t=input.transport.turbulence;
  for(int k=sample_begin();k<columns;++k) {
    const bool sample=k<sample_begin()+input.amr.pdf.fields*(width-4);
    // A blended fan may export two distinct reconstructed materials,
    // including when the net mass vanishes. Root votes use no slope.
    const int j=k-sample_begin();
    double value=0.;
    if(mass.left) {
      const double shift=sample && slope.left?slope.left[j]:0.;
      value=mass.left*((a(l,k)+shift)/a(l,0));
    }
    if(mass.right) {
      const double shift=sample && slope.right?slope.right[j]:0.;
      value+=mass.right*((a(i,k)+shift)/a(i,0));
    }
    if(mu>0. && sample) {
      const bool energy=(k-sample_begin())%(width-4)==width-5;
      const double sc=energy?t.turbulent_prandtl:t.turbulent_schmidt;
      const double shift=ghost?ghost*pdf.offset[k-sample_begin()]:0.;
      value-=mu/sc*(a(i,k)/a(i,0)-a(l,k)/a(l,0)+shift);
    }
    out(i,k)=value;
  }
}

double GasHierarchy::pdf_variance(const PdfArray& a,const PdfIndex& i) const {
  return field_variance(a,i,input.amr.pdf,width,sample_begin());
}

bool GasHierarchy::pdf_project(const ax::Array4<double>& a,const PdfIndex& i,double volume,
                               const PdfArray* transported) {
  return SamplePhysics{input,input.amr.pdf,pdf,width,input.amr.thermal_moment,revision}.project(a,i,volume,transported);
}

FuelMoment fuel_moment(const PdfArray& a,const ax::Box& children,int width,const GasMeshPlan& plan) {
  const auto& pdf=plan.pdf;
  const int ns=width-5;
  FuelMoment result{};
  for(int f=0;f<pdf.fields;++f) {
    const int slot=plan.sample_begin(width)+f*(ns+1);
    double mean{},mass{};
    for(ax::BoxIterator it(children);it.ok();++it) {
      const double rho=a(it(),0);
      const double bulk=pdf_component(a,it(),5,ns,pdf.fuel,rho);
      const double dev=pdf_component(a,it(),slot,ns,pdf.fuel,0.);
      const double delta=(bulk+dev)/rho-mean;
      const double weight=rho/(mass+rho);
      // Weighted recurrence avoids subtracting nearly equal raw moments.
      result.loss_density+=mass*weight*delta*delta;
      mean+=weight*delta;
      mass+=rho;
    }
    result.density_sum=mass;
  }
  result.loss_density/=pdf.fields;
  return result;
}

bool GasHierarchy::pdf_valid() const {
  const auto ns=std::size_t(width-5);
  std::vector<double> tmp(2*ns);
  int bad=int(pdf.bad_seed);
  for(int l=0;l<=finestLevel();++l) {
    const auto& state=levels[l].state;
    for(ax::MFIter m(state);m.isValid();++m) {
      const auto a=state.const_array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        double reserve{};
        if(!sample_reserve(input,a,it(),{tmp.data(),ns},{tmp.data()+ns,ns},reserve)) {bad=1;break;}
        GasRecovery q{};
        q.primitive.fractions={tmp.data()+ns,ns};
        for(int f=0;f<input.amr.pdf.fields;++f)
          if(!input.gas.recover(pdf_sample(a,it(),sample_begin()+f*(width-4),{tmp.data(),ns},reserve),q)) bad=1;
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(bad);
  return bad==0;
}
}  // namespace hundun::detail
