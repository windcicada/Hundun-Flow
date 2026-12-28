// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include "pdf_counter_detail.hpp"
#include "pdf_ensemble_detail.hpp"
#include <AMReX_ParallelDescriptor.H>
#include <cmath>
#include <algorithm>
#include <limits>

namespace hundun::detail {

bool GasHierarchy::pdf_draw(std::uint64_t index) {
  const auto& opt=input.amr.pdf;
  const int n=opt.fields;
  pdf.index=index;
  pdf.next=opt.stream;
  int ok=1;
  if(!run.rank) {
    if(opt.coast) ok=coast_signs(pdf.next.data(),n,pdf.signs.data());
    else {
      std::array<std::array<double,3>,esf::maximum_fields> pairs{};
      ok=esf::detail::balanced_wiener(n,1.,{opt.seed,index,0,0,0,1},
              pairs.data(),pairs.size())==portable::Status::success;
      for(int f=0;f<n;++f) for(int j=0;j<3;++j)
        pdf.signs[f+n*j]=float(pairs[f][j]);
    }
    if(!ok) std::fprintf(stderr,"Requested PDF stream unavailable\n");
  }
  if(MPI_Bcast(&ok,1,MPI_INT,0,run.comm)!=MPI_SUCCESS || !ok) return false;
  if(opt.coast && MPI_Bcast(pdf.next.data(),8,MPI_INT,0,run.comm)!=MPI_SUCCESS) return false;
  return MPI_Bcast(pdf.signs.data(),3*n,MPI_FLOAT,0,run.comm)==MPI_SUCCESS;
}

void GasHierarchy::pdf_state(const ax::Array4<double>& a,const PdfIndex& i) const {
  const auto& opt=input.amr.pdf;
  const int ns=width-5;
  const double delta=opt.spread*std::min(pdf_component(a,i,5,ns,opt.fuel,a(i,0)),
                                         pdf_component(a,i,5,ns,opt.oxidizer,a(i,0)));
  for(int k=width;k<columns;++k) a(i,k)=0.;
  for(int f=0;f<opt.fields;++f) {
    const int offset=width+f*(ns+1);
    const double signed_value=f%2?-delta:delta;
    if(opt.fuel<ns) a(i,offset+opt.fuel)=signed_value;
    if(opt.oxidizer<ns) a(i,offset+opt.oxidizer)=-signed_value;
  }
}

// The mean already carries molecular and SGS fluxes. Apply the resolved
// molecular flux equally to all samples. Only the extra SGS diffusion of
// fluctuations is needed below. Inflow has no imposed fluctuations.
void GasHierarchy::pdf_flux(const PdfArray& a,const ax::Array4<double>& out,
                             const PdfIndex& i,unsigned d,int side,double mass,double mu) const {
  const auto l=i-ax::IntVect::TheDimensionVector(d);
  const auto donor=mass>=0.?l:i;
  const bool incoming=side && side*mass<=0.;
  const auto& t=input.transport.turbulence;
  for(int k=width;k<columns;++k) {
    double value=incoming?0.:mass*(a(donor,k)/a(donor,0));
    if(mu>0. && k<width+input.amr.pdf.fields*(width-4)) {
      const bool energy=(k-width)%(width-4)==width-5;
      const double sc=energy?t.turbulent_prandtl:t.turbulent_schmidt;
      value-=mu/sc*(a(i,k)/a(i,0)-a(l,k)/a(l,0));
    }
    out(i,k)=value;
  }
}

double GasHierarchy::pdf_variance(const PdfArray& a,const PdfIndex& i) const {
  double sum{};
  const auto& opt=input.amr.pdf;
  for(int f=0;f<opt.fields;++f) {
    const auto v=pdf_component(a,i,width+f*(width-4),width-5,opt.fuel,0.);
    sum+=v*v;
  }
  return sum/(opt.fields*a(i,0)*a(i,0));
}

// The deterministic trial is limited towards the carrier. For a stochastic
// trial the last realizable state is the transported ensemble, so limit just
// the centered increment. All samples, species and energies share one factor.
bool GasHierarchy::pdf_project(const ax::Array4<double>& a,const PdfIndex& i,double volume,
                               const PdfArray* transported) {
  const int n=input.amr.pdf.fields,ns=width-5;
  const double rho=a(i,0);
  for(int k=0;k<=ns;++k) {
    double mean{};
    for(int f=0;f<n;++f) mean+=a(i,width+f*(ns+1)+k);
    if(!std::isfinite(mean)) return false;
    for(int f=0;f<n;++f) a(i,width+f*(ns+1)+k)-=mean/n;
  }
  const double before=pdf_variance(a,i);
  double theta=1.;
  for(int k=0;k<=ns;++k) {
    const double y=pdf_component(a,i,5,ns,k,rho);
    for(int f=0;f<n;++f) {
      const int slot=width+f*(ns+1);
      const double v=pdf_component(a,i,slot,ns,k,0.);
      if(y+v<0.) {
        const double start=transported?pdf_component(*transported,i,slot,ns,k,0.):0.;
        const double bound=start>v?std::max(y+start,0.)/(start-v):0.;
        theta=std::min(theta,bound*(1.-1.e-13));
      }
    }
  }
  const auto contract=[&](double fraction) {
    for(int k=width;k<width+n*(ns+1);++k) {
      const double start=transported?(*transported)(i,k):0.;
      a(i,k)=start+fraction*(a(i,k)-start);
    }
  };
  if(theta<1.) contract(theta);
  auto valid=[&]() {
    GasRecovery q{};
    q.primitive.fractions={pdf.sample.data()+ns,std::size_t(ns)};
    for(int f=0;f<n;++f) {
      auto u=pdf_sample(a,i,width+f*(ns+1),{pdf.sample.data(),std::size_t(ns)});
      if(!input.gas.recover(u,q)) return false;
    }
    return true;
  };
  for(int r=0;!valid();++r) {
    if(r==24 || theta==0.) return false;
    contract(.5);
    theta*=.5;
  }
  if(theta<1.) {
    const double change=rho*volume*(pdf_variance(a,i)-before);
    pdf.loss+=std::max(0.,-change);
    pdf.limited+=1.;
    if(transported) {
      // Shortening a negative covariance increment can also increase variance.
      pdf.noise_limited+=1.;
      pdf.noise_loss+=std::max(0.,-change);
      pdf.noise_gain+=std::max(0.,change);
    }
  }
  return true;
}

FuelMoment fuel_moment(const PdfArray& a,const ax::Box& children,int width,const GasPdf& pdf) {
  const int ns=width-5;
  FuelMoment result{};
  for(int f=0;f<pdf.fields;++f) {
    const int slot=width+f*(ns+1);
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
  int bad{};
  for(int l=0;l<=finestLevel();++l) {
    const auto& state=levels[l].state;
    for(ax::MFIter m(state);m.isValid();++m) {
      const auto a=state.const_array(m);
      for(ax::BoxIterator it(m.validbox());it.ok();++it) {
        GasRecovery q{};
        q.primitive.fractions={tmp.data()+ns,ns};
        for(int f=0;f<input.amr.pdf.fields;++f)
          if(!input.gas.recover(pdf_sample(a,it(),width+f*(width-4),{tmp.data(),ns}),q)) bad=1;
      }
    }
  }
  ax::ParallelDescriptor::ReduceIntMax(bad);
  return bad==0;
}
}  // namespace hundun::detail
