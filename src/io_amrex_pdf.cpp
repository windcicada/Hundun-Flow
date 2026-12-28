// SPDX-License-Identifier: Apache-2.0
#include "mesh_amrex_pdf_detail.hpp"
#include <AMReX_ParallelDescriptor.H>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace hundun::detail {

// Composite-domain moments, integrated once on valid leaf cells.
// All variances and covariances use population normalization.
std::array<double,10> GasHierarchy::pdf_totals() const {
  const auto& plan=input.amr.pdf;
  const auto ns=std::size_t(width-5);
  std::vector<double> storage(3*ns+1);
  std::array<long double,10> local{};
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
        const double rho=a(i,0),w=v*rho;
        const double fuel=pdf_component(a,i,5,int(ns),plan.fuel,rho)/rho;
        const double ox=pdf_component(a,i,5,int(ns),plan.oxidizer,rho)/rho;
        local[0]+=w;
        local[1]+=w*fuel;
        local[2]+=w*ox;
        local[3]+=w*pdf_variance(a,i);
        local[4]+=w*fuel*fuel;
        local[6]+=w*fuel*ox;
        for(int f=0;f<plan.fields;++f) {
          const int slot=width+f*(width-4);
          const double df=pdf_component(a,i,slot,int(ns),plan.fuel,0.)/rho;
          const double dy=pdf_component(a,i,slot,int(ns),plan.oxidizer,0.)/rho;
          local[5]+=w*df*dy/plan.fields;
          local[7]+=w*(fuel+df)*(fuel+df)/plan.fields;
          local[8]+=w*dy*dy/plan.fields;
          if(!input.grid.reaction) continue;
          GasRecovery q{};
          q.primitive.fractions={storage.data()+ns,ns};
          const auto u=pdf_sample(a,i,slot,{storage.data(),ns});
          if(!input.gas.recover(u,q)) {local[9]=NAN;continue;}
          const auto& p=q.primitive;
          if(p.temperature_k<GasReaction::minimum_k || p.temperature_k>GasReaction::maximum_k)
            continue;
          auto* rates=storage.data()+2*ns;
          if(!input.mechanism.production(p.pressure_pa,p.temperature_k,
                                         {p.fractions.data,ns},rates)) {local[9]=NAN;continue;}
          local[9]+=v*rates[plan.fuel]/plan.fields;
        }
      }
    }
  }
  std::array<double,10> x{};
  std::copy(local.begin(),local.end(),x.begin());
  ax::ParallelDescriptor::ReduceRealSum(x.data(),int(x.size()));
  for(int k=1;k<9;++k) x[k]/=x[0];
  x[4]-=x[1]*x[1];
  x[6]-=x[1]*x[2];
  x[7]-=x[1]*x[1];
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
