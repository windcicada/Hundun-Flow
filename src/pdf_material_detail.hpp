// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "pdf_work_detail.hpp"
#include "pdf_mix_tcr_detail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace hundun::detail {

// U occupies the first width slots. Samples store rho*dY (closure
// implicit) and d(rho E), followed by four optional root moments.
// Only the accessor differs between compact wet arrays and MultiFab.
template<class Array,class Index>
inline double pdf_component(const Array& a,const Index& i,int start,int count,
                            int k,double sum) {
  if(k<count) return a(i,start+k);
  for(int j=0;j<count;++j) sum-=a(i,start+j);
  return sum; // omitted species, also for zero-sum deviations
}

template<class Array,class Index>
inline GasConserved pdf_sample(const Array& a,const Index& i,int offset,Span<double> y,
                               double reserve=0.) {
  GasConserved u{a(i,0),{a(i,1),a(i,2),a(i,3)},a(i,4),y};
  for(int k=0;k<int(y.size);++k) y.data[k]=a(i,k+5);
  if(offset<0) u.energy_density-=reserve;
  else {
    u.energy_density+=a(i,offset+int(y.size))-reserve;
    for(int k=0;k<int(y.size);++k) y.data[k]+=a(i,offset+k);
  }
  return u;
}

template<class Array,class Index>
double field_variance(const Array& a,const Index& i,const GasPdf& opt,int width,int begin) {
  double sum{};
  for(int f=0;f<opt.fields;++f) {
    const auto v=pdf_component(a,i,begin+f*(width-4),width-5,opt.fuel,0.);
    sum+=v*v;
  }
  return sum/(opt.fields*a(i,0)*a(i,0));
}

struct SamplePhysics {
  const GasCase& input;
  const GasPdf& opt;
  PdfWork& pdf;
  int width;
  bool thermal;
  std::uint64_t revision;
  const int begin=width+int(thermal);
  const int columns=begin+opt.extra(width);

  template<class Array,class Index>
  double seed(const Array& a,const Index& i) const {
    const int ns=width-5;
    const double delta=opt.spread*std::min(pdf_component(a,i,5,ns,opt.fuel,a(i,0)),
                                           pdf_component(a,i,5,ns,opt.oxidizer,a(i,0)));
    for(int k=begin;k<columns;++k) a(i,k)=0.;
    for(int f=0;f<opt.fields;++f) {
      const int offset=begin+f*(ns+1);
      const double signed_value=f%2?-delta:delta;
      if(opt.fuel<ns) a(i,offset+opt.fuel)=signed_value;
      if(opt.oxidizer<ns) a(i,offset+opt.oxidizer)=-signed_value;
    }
    return delta;
  }

  template<class Array,class Index>
  double variance(const Array& a,const Index& i) const {
    return field_variance(a,i,opt,width,begin);
  }

  // The same contraction per species on every sample preserves its ensemble
  // mean. Absorb each row correction in a single unconstrained species with
  // enough room on ALL samples. A free closure needs no stored adjustment.
  // Use work space first so a failed allocation leaves the old trial intact.
  template<class Array,class Index,class Previous>
  bool redistribute(const Array& a,const Index& i,const Previous* prev) const {
    const int n=opt.fields,ns=width-5;
    const double rho=a(i,0);
    std::array<double,esf::maximum_fields> charge{};
    double largest{};
    for(int f=0;f<n;++f) {
      const int j=f*(ns+1),slot=begin+j;
      for(int k=0;k<=ns;++k) {
        const double factor=pdf.mean[k];
        const double v=pdf_component(a,i,slot,ns,k,0.);
        if(factor==1.) {
          pdf.increment[j+k]=v;
          continue;
        }
        const double start=prev?pdf_component(*prev,i,slot,ns,k,0.):0.;
        const double projected=start+factor*(v-start);
        const double change=projected-v;
        if(!(pdf_component(a,i,5,ns,k,rho)+projected>=0.)) return false;
        pdf.increment[j+k]=projected;
        charge[f]+=change;
        largest=std::max(largest,std::abs(change));
      }
    }
    int buffer=-1;
    double best{};
    for(int k=0;k<=ns;++k) {
      if(pdf.mean[k]!=1.) continue;
      const double y=pdf_component(a,i,5,ns,k,rho);
      double margin=rho;
      for(int f=0;f<n;++f)
        margin=std::min(margin,y+pdf.increment[f*(ns+1)+k]-charge[f]);
      if(margin>best) {
        buffer=k;
        best=margin;
      }
    }
    if(buffer<0) return false;
    for(int f=0;f<n;++f) {
      const int j=f*(ns+1);
      pdf.increment[j+buffer]-=charge[f];
      largest=std::max(largest,std::abs(charge[f]));
      for(int k=0;k<ns;++k) a(i,begin+j+k)=pdf.increment[j+k];
    }
    ++pdf.balanced;
    pdf.max_transfer=std::max(pdf.max_transfer,largest/rho);
    return true;
  }

  // The deterministic trial is limited towards the carrier. For a stochastic
  // trial the last realizable state is the transported ensemble, so limit just
  // the centered increment. Keep the joint factor for thermodynamic
  // feasibility and for a composition with no common free species.
  template<class Array,class Index,class Previous>
  bool project(const Array& a,const Index& i,double volume,const Previous* transported,
               bool components=false) const {
    const int n=opt.fields,ns=width-5;
    const double rho=a(i,0);
    for(int k=0;k<=ns;++k) {
      double mean{};
      for(int f=0;f<n;++f) mean+=a(i,begin+f*(ns+1)+k);
      if(!std::isfinite(mean)) return false;
      for(int f=0;f<n;++f) a(i,begin+f*(ns+1)+k)-=mean/n;
    }
    const double before=variance(a,i);
    double theta=1.;
    if(components) std::fill(pdf.mean.begin(),pdf.mean.end(),1.);
    for(int k=0;k<=ns;++k) {
      const double y=pdf_component(a,i,5,ns,k,rho);
      for(int f=0;f<n;++f) {
        const int slot=begin+f*(ns+1);
        const double v=pdf_component(a,i,slot,ns,k,0.);
        if(y+v<0.) {
          const double start=transported?pdf_component(*transported,i,slot,ns,k,0.):0.;
          const double bound=start>v?std::max(y+start,0.)/(start-v):0.;
          const auto limit=bound*(1.-1.e-13);
          theta=std::min(theta,limit);
          if(components) pdf.mean[k]=std::min(pdf.mean[k],limit);
        }
      }
    }
    const auto contract=[&](double fraction) {
      for(int k=begin;k<begin+n*(ns+1);++k) {
        const double start=transported?(*transported)(i,k):0.;
        a(i,k)=start+fraction*(a(i,k)-start);
      }
    };
    const bool repaired=components && theta<1. && redistribute(a,i,transported);
    if(repaired) theta=1.;
    if(theta<1.) contract(theta);
    // For deterministic transport the new B is not known yet. Require
    // the pressure constraint on the complete projected snapshot below.
    // Stochastic increments instead start from the already solved B.
    auto valid=[&]() {
      if(thermal && !transported) return true;
      const double reserve=thermal?(*transported)(i,width):0.;
      GasRecovery q{};
      q.primitive.fractions={pdf.sample.data()+ns,std::size_t(ns)};
      for(int f=0;f<n;++f) {
        auto u=pdf_sample(a,i,begin+f*(ns+1),{pdf.sample.data(),std::size_t(ns)},reserve);
        if(!input.gas.recover(u,q)) return false;
      }
      return true;
    };
    for(int r=0;!valid();++r) {
      if(r==24 || theta==0.) return false;
      contract(.5);
      theta*=.5;
    }
    if(repaired || theta<1.) {
      if(theta<1.) ++pdf.contracted;
      const double change=rho*volume*(variance(a,i)-before);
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

  // Moments transported with the carrier are only continuity evidence.
  // Recompute the equation on the present, unmixed CV states every time.
  template<class Array,class Index>
  bool select(const Array& a,const Index& i,double mass,double cd,double& kappa,double reserve) const {
    namespace model=tcr::detail;
    const auto& p=opt;
    const int at=columns-4;
    const auto ns=std::size_t(width-5);
    const double rho=a(i,0);
    const double vote=a(i,at+1);
    const auto threshold=64.*std::numeric_limits<double>::epsilon()*rho;
    const bool known=a(i,at)>threshold && std::abs(vote)>threshold;
    const int sign=known?(vote>0.?1:-1):p.sign;
    auto& stats=pdf.roots;
    stats.cd+=mass*cd;
    stats.mass+=mass;
    stats.minimum=std::min(stats.minimum,cd);
    stats.maximum=std::max(stats.maximum,cd);
    for(int k=at;k<columns;++k) a(i,k)=0.;
    auto progress=[&](int f,double& value) {
      GasRecovery state{};
      auto& q=state.primitive;
      q.fractions={pdf.sample.data()+ns,ns};
      const Span<double> y{pdf.sample.data(),ns};
      auto u=pdf_sample(a,i,f<0?-1:begin+f*(width-4),y,reserve);
      if(!input.gas.recover(u,state)) return false;
      if(f<0) {
        double total{};
        for(std::size_t k=0;k<ns;++k) {
          pdf.mean[k]=q.fractions.data[k];
          total+=pdf.mean[k];
        }
        pdf.mean[ns]=1.-total;
      }
      value=0.;
      if(q.temperature_k<GasReaction::minimum_k || q.temperature_k>GasReaction::maximum_k)
        return true;
      if(!input.mechanism.production(q.pressure_pa,q.temperature_k,
                                      {q.fractions.data,ns},pdf.omega.data())) return false;
      value=pdf.omega[p.fuel];
      return std::isfinite(value);
    };
    double reference{};
    if(!progress(-1,reference)) return false;
    for(int f=0;f<p.fields;++f) if(!progress(f,pdf.rates[f])) return false;
    std::size_t indices[]{std::size_t(p.fuel),std::size_t(p.oxidizer)};
    model::ReactantMappingInput data{};
    data.revision=data.expected_revision={pdf.index-1,revision,1};
    data.composition_fingerprint=data.rate_composition_fingerprint=input.gas.thermo().fingerprint();
    data.mean_mass_fractions=pdf.mean.data();
    data.molecular_weights_kg_per_kmol=input.mechanism.weights().data();
    data.species_count=ns+1;
    data.reactant_indices=indices;
    data.reactant_count=2;
    data.field_progress_rates=pdf.rates.data();
    data.field_count=pdf.rates.size();
    data.psr_progress_rate=reference;
    data.weak_rate_absolute_threshold=p.weak;
    const auto mapped=model::ideal_gas_reactant_mole_fraction(data);
    // Weak and undefined states carry no sign into the following step.
    // Their ordinary IEM relaxation is reported separately from real roots.
    kappa=1.;
    if(mapped.status==model::Status::weak_denominator) ++stats.weak;
    else if(mapped.status!=model::Status::success) {
      ++stats.unresolved;
      if(mapped.opposite_rates) ++stats.opposite;
    }
    else {
      auto root=model::algebra(mapped.input);
      if(root.status==model::Status::branch_required) {
        root=model::algebra(mapped.input,sign);
        if(known) ++stats.continued;
        else ++stats.seeded;
      } else if(root.status==model::Status::success) {
        ++stats.single;
        if(known && root.selected_sign!=sign) ++stats.conflict;
      }
      if(root.status!=model::Status::success) {
        ++stats.unresolved;
        if(root.status==model::Status::negative_discriminant) ++stats.negative;
        if(root.status==model::Status::no_admissible_root) ++stats.inadmissible;
        if(root.status==model::Status::fold_unresolved) ++stats.fold;
      }
      else {
        kappa=root.control;
        const auto& x=mapped.input;
        const double error=std::abs((1.-x.eta)*kappa*kappa-kappa+x.eta*x.rate_ratio);
        if(!(error<1.e-11)) return false;
        stats.residual=std::max(stats.residual,error);
        a(i,at)=rho;
        a(i,at+1)=rho*root.selected_sign;
        a(i,at+2)=rho*root.signed_root;
        a(i,at+3)=rho*kappa;
      }
    }
    stats.kappa+=mass*kappa;
    return true;
  }

  // The finite-sample forcing is centered before the joint constraint.
  template<class Array,class Index>
  void center(const Array& b,const Index& i) const {
    const int n=opt.fields,ns=width-5;
    for(int k=0;k<=ns;++k) {
      double avg{};
      for(int f=0;f<n;++f) avg+=pdf.increment[f*(ns+1)+k];
      for(int f=0;f<n;++f) {
        const int j=f*(ns+1)+k;
        b(i,begin+j)+=pdf.increment[j]-avg/n;
      }
    }
    pdf.noisy+=1.;
  }

  template<class Array,class Index>
  bool relax(const Array& b,const Index& i,double v,double mu,double viscosity,
             double cd,double dt,double reserve,double& alpha) const {
    const int n=opt.fields,ns=width-5;
    const double rho=b(i,0),mass=v*rho;
    const double before=variance(b,i);
    pdf.forced+=mass*before;
    double kappa=1.;
    if(opt.root && !select(b,i,mass,cd,kappa,reserve)) return false;
    esf::detail::IemSource source{};
    if(esf::detail::iem_source(v,viscosity,mu,cd,kappa,0.,source)!=portable::Status::success)
      return false;
    alpha=1.;
    if(source.implicit_sink_density>0. &&
       esf::detail::iem_factor(dt,.5*rho/source.implicit_sink_density,1.,alpha)!=
       portable::Status::success) return false;
    for(int k=begin;k<begin+n*(ns+1);++k) b(i,k)*=alpha;
    const double after=variance(b,i);
    pdf.mixed+=mass*after;
    pdf.residual=std::max(pdf.residual,std::abs(after-before*alpha*alpha));
    return true;
  }
};
}  // namespace hundun::detail
