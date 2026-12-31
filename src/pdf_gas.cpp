// SPDX-License-Identifier: Apache-2.0
#ifdef HUNDUN_COAST_RUNTIME
#include "pdf_gas_detail.hpp"
#include "pdf_shared_detail.hpp"
#include "io_coast_detail.hpp"
#include "pdf_reaction_detail.hpp"
#include <cstdio>
#include <numeric>

namespace hundun::detail {
void PdfGas::bind(CoastBlock& a,bool from_profile) {
  link_=a.shared ? &a.shared->phase : nullptr;
  const auto& id=link_ ? link_->identity() : phase.identity();
  rank_=a.rank;
  species_=a.pdf.species;
  fields_=a.pdf.fields;
  stride_=a.pdf.components;
  closure_=link_ ? link_->closure() : phase.closure();
  weights_=id.molecular_weights_kg_per_kmol;
  if (int(weights_.size())!=species_ || id.species_names!=a.pdf.names ||
      closure_>=weights_.size() || (!link_ && !a.has("inlet_blend")))
    throw std::runtime_error("invalid transported gas layout");
  y_.resize(species_); after_.resize(species_); delta_.resize(stride_); before_.resize(species_);
  fuel_={};
  if (link_) {
    const auto k=std::size_t(a.shared->fuel);
    fuel_.origin=from_profile ? "initial-stream" : "archived-stream";
    fuel_.reference.assign(species_,0.);
    fuel_.reference[k]=1.;
    fuel_.components.push_back({k,weights_.at(k)*double(1.e-16f)});
    beta_=a.shared->bilger;
    intercept_=a.shared->air;
    if (!rank_) fuel_.describe(id,true);
    return;
  }
  const auto* inlet=a.f("inlet_blend");
  fuel_.reference.resize(species_);
  fuel_.origin="immersed-inlet";
  for (int j=0;j<species_;++j) {
    fuel_.reference[j]=double(inlet[j])*weights_[j];
    if (inlet[j]>0 && FuelMap::beta(id,j)>0)
      fuel_.components.push_back({std::size_t(j),weights_[j]*double(1.e-16f)});
  }
  intercept_=*a.f("f_o2");
  if (fuel_.components.empty() || !(intercept_>0.) || !fuel_.bilger(id,beta_,intercept_))
    throw std::runtime_error("missing gas inlet or oxidizer endpoint");
  for (int j=0;j<species_;++j) beta_[j]*=weights_[j];
  if (!rank_) fuel_.describe(id,true);
}

float PdfGas::fraction(const float* q) const {
  const auto z=float(std::inner_product(beta_.begin(),beta_.end(),q,intercept_));
  return link_ ? std::clamp(z,0.f,1.f) : z;
}

// The transported coordinates are kmol/kg. Close the physical fields
// against the requested remainder. For property queries of the auxiliary
// field normalize a scratch copy only: it is not a fifth physical field.
bool PdfGas::unpack(const float* q,int pitch,bool close) {
  double sum=0.;
  for (int j=0;j<species_;++j) {
    const double value=weights_[j]*q[j*pitch];
    if (!std::isfinite(value)) return false;
    y_[j]=std::max(0.,value);
    if (close) max_negative_=std::max(max_negative_,-value);
    if (!close || std::size_t(j)!=closure_) sum+=y_[j];
  }
  if (close) {
    if (sum>1.) {
      // Pure fuel can round above unity in the FP32 transport coordinate.
      if (sum-1.>std::numeric_limits<float>::epsilon()) return false;
      for (auto& y:y_) y/=sum;
      sum=1.;
    }
    y_[closure_]=1.-sum;
  } else {
    if (!(sum>0.)) return false;
    for (auto& y:y_) y/=sum;
  }
  return true;
}

bool PdfGas::error(const char* where,int cell,int field,double p,double h) const {
  std::fprintf(stderr,"GAS_FAILURE rank=%d cell=%d field=%d stage=%s p=%.12g h=%.12g sum=%.15g\n",
      rank_,cell,field,where,p,h,std::accumulate(y_.begin(),y_.end(),0.));
  return false;
}

bool PdfGas::viscosity(CoastBlock& a) {
  const auto *mean=a.f("fsc"),*t=a.f("temp"),*pressure=a.f("p");
  const auto *flag=a.i("imbflag");
  auto* mu=a.f("visc");
  const auto reference=*a.f("inlet_pressure");
  bool ok=true;
  a.each([&](int p,int,int,int) {
    if (!ok) return;
    double value=0.;
    const double P=flag[p]==1 ? pressure[p] : reference;
    if (!unpack(mean+p*stride_,1,false) || !(link_ ?
        link_->viscosity(t[p],y_.data(),value) : phase.viscosity(P,t[p],y_.data(),value)) ||
        !(value>0. && std::isfinite(value))) {
      ok=error("viscosity",p,0,P,t[p]);
      return;
    }
    mu[p]=float(value);
  });
  if (!a.minimum(ok ? 1.f : 0.f)) return false;
  a.exchange(mu,1);
  return true;
}

bool PdfGas::react(int p,bool allowed,ReactingFields& fields,float dt,ReactingWork& work,
                   const CoastActivation& activation) {
  std::fill(delta_.begin(),delta_.end(),0.);
  const int offset=(fields_+1)*p;
  std::fill_n(fields.heat+offset,fields_+1,0.f);
  if (fields.flag[p]!=1) return true;
  const double pressure=fields.pressure[p];
  for (int i=1;i<=fields_;++i) {
    auto** q=fields.scalar.data()+i*stride_;
    const double h=q[species_][p];
    for (int j=0;j<species_;++j) before_[j]=q[j][p];
    if (!unpack(before_.data(),1,true)) return error("mass",p,i,pressure,h);
    double defect=0.;
    for (int j=0;j<species_;++j) {
      defect+=std::max(0.,double(before_[j]))*weights_[j];
      before_[j]=q[j][p]=float(y_[j]/weights_[j]);
    }
    work.defect=std::max(work.defect,float(std::abs(1.-defect)));
    ++closures_;
    GasPoint mixed;
    if (link_) {
      if (!link_->ph(pressure,h,y_.data(),mixed)) return error("mixed PH",p,i,pressure,h);
      fields.temperature[offset+i]=float(mixed.t);
      fields.density[offset+i]=float(mixed.rho);
    }
    if (!allowed || !fuel_.active(y_.data())) continue;
    // Native history used the stored float temperature. A new gas.in run
    // screens the PH state inside the reactor, after mixing and closure.
    const bool at_entry=!link_ && !activation.legacy;
    const double temperature=activation.legacy ? fields.temperature[offset+i] : mixed.t;
    if (!at_entry && !activation.range.enabled(temperature)) {
      ++work.temperature_skips;
      continue;
    }
    GasPoint end;
    unsigned steps=0;
    double heat=0.;
    const bool ok=link_ ? link_->react(pressure,mixed,y_.data(),dt,after_.data(),heat,steps) :
                          phase.react(pressure,h,y_.data(),dt,after_.data(),end,heat,steps,
                                      at_entry ? &activation.range : nullptr);
    if (!ok) {
      work.status=-1;
      return error("reactor",p,i,pressure,h);
    }
    if (at_entry && !steps) {
      ++work.temperature_skips;
      continue;
    }
    ++work.active;
    work.steps+=steps;
    fields.heat[offset+i]=float(heat/dt);
    max_heat_=std::max(max_heat_,std::abs(heat/dt));
    double closed=0.;
    for (int j=0;j<species_;++j) {
      q[j][p]=float(after_[j]/weights_[j]);
      delta_[j]+=double(q[j][p])-before_[j];
      closed+=double(q[j][p])*weights_[j];
    }
    max_closed_=std::max(max_closed_,std::abs(closed-1.));
  }
  for (int j=0;j<species_;++j) {
    delta_[j]/=fields_;
    fields.scalar[j][p]+=float(delta_[j]);
    delta_[j]/=dt;
  }
  return true;
}

bool PdfGas::refresh(int p,ReactingFields& fields,float* mean,float* variance,
                     float& t,float& rho,float& derivative) {
  const int offset=(fields_+1)*p;
  auto** x=fields.scalar.data();
  mean+=p*stride_;
  if (variance) variance+=p*stride_;
  if (fields.flag[p]!=1) {
    // The solid background is established once from the imported air end.
    derivative=0.f;
    std::fill_n(fields.heat+offset,fields_+1,0.f);
    return t>0 && rho>0;
  }
  const double pressure=fields.pressure[p];
  double volume=0.,weighted=0.;
  for (int i=0;i<=fields_;++i) {
    const auto q=x+i*stride_;
    double sum=0.;
    for (int j=0;j<species_;++j) {
      before_[j]=q[j][p];
      sum+=double(before_[j])*weights_[j];
    }
    if (!i) {
      max_aux_=std::max(max_aux_,std::abs(sum-1.));
      if (std::abs(sum-1.)>1.e-6) ++projected_;
    }
    GasPoint point;
    const double h=q[species_][p];
    if (!unpack(before_.data(),1,false) || !(link_ ?
        link_->ph(pressure,h,y_.data(),point) : phase.ph(pressure,h,y_.data(),point)))
      return error("PH",p,i,pressure,h);
    fields.temperature[offset+i]=float(point.t);
    fields.density[offset+i]=float(point.rho);
    if (i) {volume+=1./point.rho;weighted+=point.t/point.rho;}
  }
  t=float(weighted/volume);
  rho=float(fields_/volume);
  derivative=float(rho/pressure);
  for (int j=0;j<stride_;++j) {
    double sum=0.,square=0.;
    for (int i=1;i<=fields_;++i) {
      const double v=x[i*stride_+j][p];
      sum+=v; square+=v*v;
    }
    const double m=sum/fields_;
    mean[j]=float(m);
    if (variance) variance[j]=float(std::max(0.,square/fields_-m*m));
  }
  return true;
}

void PdfGas::diagnostics(CoastBlock& a,int step) {
  double peaks[]={max_negative_,max_aux_,max_closed_,max_heat_};
  long long counts[]={closures_,projected_};
  MPI_Allreduce(MPI_IN_PLACE,peaks,4,MPI_DOUBLE,MPI_MAX,a.comm);
  MPI_Allreduce(MPI_IN_PLACE,counts,2,MPI_LONG_LONG_INT,MPI_SUM,a.comm);
  if (!a.rank) std::printf("GAS_CHECK step=%d tuples=%lld negative_Y=%.9g auxiliary_mass_defect=%.9g "
    "auxiliary_over_1e-6=%lld reacted_mass_defect=%.9g abs_heat_W_m3=%.9g\n",
    step,counts[0],peaks[0],peaks[1],counts[1],peaks[2],peaks[3]);
  if (link_) {
    double error[]={link_->peak_negative(),link_->peak_mass(),link_->peak_element()};
    MPI_Allreduce(MPI_IN_PLACE,error,3,MPI_DOUBLE,MPI_MAX,a.comm);
    if (!a.rank) std::printf("GAS_ENDPOINT_PEAK step=%d repair_kmol_kg=%.9g mass=%.9g element_kmol_kg=%.9g\n",
                             step,error[0],error[1],error[2]);
  }
  max_negative_=max_aux_=max_closed_=max_heat_=0.;
  projected_=closures_=0;
}
} // namespace hundun::detail
#endif
