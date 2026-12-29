// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <sstream>

namespace hundun::detail {

// Integrate each leaf exactly once per pass. Subtracting raw second
// moments loses weak fluctuations and can even reverse a covariance.
std::array<double,10> GasHierarchy::pdf_totals() const {
  const auto& plan=input.amr.pdf;
  const auto ns=std::size_t(width-5);
  auto visit=[&](auto sample) {
    for(int l=0;l<=finestLevel();++l) {
      const auto& state=levels[l].state;
      const bool masked=l<finestLevel();
      for(ax::MFIter m(state);m.isValid();++m) {
        const auto a=state.const_array(m);
        const auto v=block_view(m.validbox(),m.fabbox(),Geom(l)).volume();
        const auto active=masked?leaf.const_array(m):ax::Array4<const int>{};
        for(ax::BoxIterator it(m.validbox());it.ok();++it) {
          const auto i=it();
          if(masked && !active(i)) continue;
          const double rho=a(i,0);
          sample(a,i,v,rho,pdf_component(a,i,5,int(ns),plan.fuel,rho),
                           pdf_component(a,i,5,int(ns),plan.oxidizer,rho));
        }
      }
    }
  };

  // A common mass-weighted center is also required across MPI ranks.
  std::array<long double,10> local{};
  visit([&](const auto&,auto,double v,double rho,double fuel,double ox) {
    local[0]+=v*rho;
    local[1]+=v*fuel;
    local[2]+=v*ox;
  });
  std::array<double,10> x{};
  std::copy_n(local.begin(),3,x.begin());
  ax::ParallelDescriptor::ReduceRealSum(x.data(),3);
  x[1]/=x[0];
  x[2]/=x[0];

  std::vector<double> storage(3*ns+1);
  visit([&](const auto& a,auto i,double v,double rho,double fuel,double ox) {
    const long double w=v*rho;
    const auto center=static_cast<long double>(fuel)/rho-x[1];
    const auto other=static_cast<long double>(ox)/rho-x[2];
    local[3]+=w*pdf_variance(a,i);
    local[4]+=w*center*center;
    local[6]+=w*center*other;
    double reserve{};
    if(!sample_reserve(input,a,i,{storage.data(),ns},{storage.data()+ns,ns},reserve)) {
      local[9]=NAN;
      return;
    }
    for(int f=0;f<plan.fields;++f) {
      const int slot=sample_begin()+f*(width-4);
      const double df=pdf_component(a,i,slot,int(ns),plan.fuel,0.)/rho;
      const double dy=pdf_component(a,i,slot,int(ns),plan.oxidizer,0.)/rho;
      local[5]+=w*df*dy/plan.fields;
      // An independent total still checks the within/between split.
      local[7]+=w*(center+df)*(center+df)/plan.fields;
      local[8]+=w*dy*dy/plan.fields;
      if(!input.grid.reaction) continue;
      GasRecovery q{};
      q.primitive.fractions={storage.data()+ns,ns};
      const auto u=pdf_sample(a,i,slot,{storage.data(),ns},reserve);
      if(!input.gas.recover(u,q)) {local[9]=NAN;continue;}
      const auto& p=q.primitive;
      if(p.temperature_k<GasReaction::minimum_k || p.temperature_k>GasReaction::maximum_k)
        continue;
      auto* rates=storage.data()+2*ns;
      if(!input.mechanism.production(p.pressure_pa,p.temperature_k,
                                     {p.fractions.data,ns},rates)) {local[9]=NAN;continue;}
      local[9]+=v*rates[plan.fuel]/plan.fields;
    }
  });
  std::copy(local.begin()+3,local.end(),x.begin()+3);
  ax::ParallelDescriptor::ReduceRealSum(x.data()+3,7);
  for(int k=3;k<9;++k) x[k]/=x[0];
  return x;
}

bool GasHierarchy::pdf_remap(const std::array<double,10>& a,const std::array<double,10>& b,
                              std::uint64_t step,double time) {
  const bool states=pdf_valid();
  if(!states) return false;
  std::ostringstream text;
  text<<std::setprecision(17);
  for(auto* sample:{&a,&b}) {
    const auto& x=*sample;
    for(auto v:x) if(!std::isfinite(v)) return false;
    if(std::abs(x[3]+x[4]-x[7])>1.e-11) return false;
    text<<step<<','<<time<<','<<(sample==&a?"before":"after");
    for(double v:x) text<<','<<v;
    text<<'\n';
  }
  if(std::abs(a[0]-b[0])>1.e-11*a[0] || std::abs(a[1]-b[1])>1.e-11 ||
     std::abs(a[2]-b[2])>1.e-11) return false;
  if(!run.rank) pdf.remap+=text.str();
  return true;
}

std::string GasHierarchy::pdf_rows(std::uint64_t step,double time,std::string& projection) const {
  const auto stats=pdf_totals();
  double q[]{pdf.before,pdf.forced,pdf.mixed,pdf.limited,pdf.loss,pdf.noisy,
             pdf.noise_limited,pdf.noise_loss,pdf.noise_gain};
  double error=pdf.residual;
  ax::ParallelDescriptor::ReduceRealSum(q,9);
  ax::ParallelDescriptor::ReduceRealMax(error);
  const auto& r=pdf.roots;
  double sums[]{r.single,r.seeded,r.continued,r.weak,r.unresolved,r.conflict,
                r.kappa,r.cd,r.cross,r.mass};
  double peaks[]{r.residual,-r.minimum,r.maximum};
  if(input.amr.pdf.root) {
    ax::ParallelDescriptor::ReduceRealSum(sums,10);
    ax::ParallelDescriptor::ReduceRealMax(peaks,3);
    if(run.trace && sums[4]>0.) {
      double cause[]{r.opposite,r.negative,r.inadmissible,r.fold};
      ax::ParallelDescriptor::ReduceRealSum(cause,4);
      if(!run.rank) std::printf("AMR pdf_fallback step=%llu opposite=%.0f negative=%.0f "
          "inadmissible=%.0f fold=%.0f other=%.0f\n",static_cast<unsigned long long>(step),
          cause[0],cause[1],cause[2],cause[3],sums[4]-cause[0]-cause[1]-cause[2]-cause[3]);
    }
  }
  if(run.rank) return {};
  std::ostringstream text;
  text<<std::setprecision(17)<<step<<','<<time<<',';
  for(float s:pdf.signs) text<<(s>0.?'+':s<0.?'-':'0');
  for(double v:stats) text<<','<<v;
  for(int k=0;k<6;++k) text<<','<<q[k];
  std::ostringstream details;
  details<<std::setprecision(17)<<step<<','<<time<<','<<q[3]-q[6]<<','
         <<q[4]-q[7]<<','<<q[6]<<','<<q[7]<<','<<q[8]<<'\n';
  projection=details.str();
  text<<','<<error;
  if(input.amr.pdf.root) {
    for(int k=0;k<6;++k) text<<','<<sums[k];
    const double mass=sums[9]>0.?sums[9]:1.;
    text<<','<<sums[6]/mass<<','<<sums[7]/mass<<','<<sums[8]
        <<','<<peaks[0]<<','<<(sums[9]>0.?-peaks[1]:0.)<<','<<peaks[2];
  }
  text<<'\n';
  return text.str();
}
}  // namespace hundun::detail
