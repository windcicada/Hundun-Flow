// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "pdf_recovery_detail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <utility>

namespace hundun::detail {

// Tangent of M - V rho at fixed pressure for a donor mass increment.
// For constant cp and R, T' = (T_d - T)/M and rho' = -rho T'/T.
// Use p/rho [J/kg] at a common pressure as a positive secant for a PDF.
// This scales the pressure Jacobian only, never the physical mass flux.
inline double material_gain(double donor_rt,double mixed_rt) noexcept {
  return donor_rt/mixed_rt;
}

// Physical realizations only. Temperatures in K, densities in kg/m^3,
// formation-inclusive specific enthalpy and work in J/kg, cp in J/(kg K).
template<std::size_t Fields>
struct AcousticState {
  std::array<double,Fields> h{}, rho{}, t{}, cp{}, rho_old{};
  double density{}, temperature{}, old_density{};
  double drhodp{}, sound{}; // kg/(m^3 Pa), m/s
  double work{}, energy_error{}, mass_error{}; // J/kg, J/kg, dimensionless
};

namespace acoustic {

// Form a single mixture polynomial on the common temperature interval
// of the active species. A pressure trial normally reuses this interval.
template<std::size_t Species, std::size_t Fields, class Scalar>
class Mixture {
  const PdfRecovery<Species,Fields>& model;
  const Scalar& q;
  double lower{}, upper{};
  std::array<double,6> a{};

  void select(double t) noexcept {
    lower=0.;
    upper=model.maximum_temperature;
    a.fill(0.);
    for (std::size_t j=0;j<Species;++j) {
      if (q[j]==0.) continue;
      const auto& row=model.table[j];
      const bool high=t>row.split;
      if (high) lower=std::max(lower,row.split);
      else upper=std::min(upper,row.split);
      const auto& coeff=high ? row.high : row.low;
      for (std::size_t k=0;k<a.size();++k) a[k]+=double(q[j])*coeff[k];
    }
    // Invalidate cached mixture coefficients on either crossing, including
    // the pressure-work inversion that follows the unworked state.
    if (t<=model.cold.edge) {
      upper=std::min(upper,model.cold.edge);
      model.cold.apply(q,a);
    } else lower=std::max(lower,model.cold.edge);
  }

public:
  double gas{}; // mixture gas constant, J/(kg K)

  Mixture(const PdfRecovery<Species,Fields>& m,const Scalar& field) noexcept
      : model(m), q(field) {}

  bool prepare() noexcept {
    double sum=0.;
    for (std::size_t j=0;j<Species;++j) {
      if (!(q[j]>=0.) || !std::isfinite(model.table[j].split)) return false;
      sum+=double(q[j]);
    }
    gas=model.gas_constant*sum;
    return gas>0. && std::isfinite(gas);
  }

  // Evaluate h and its derivative on the same branch of the NASA7 table.
  // Safeguard Newton steps in T without clipping or repairing the target h.
  bool invert(double target,double& t,double& cp,double& error) noexcept {
    if (!std::isfinite(target)) return false;
    double lo=model.minimum_temperature, hi=model.maximum_temperature;
    for (int it=0;it<64;++it) {
      if (!(t>lower && t<=upper)) select(t);
      double h=t*a[4]/5.;
      cp=a[4];
      for (int j=4;j>0;--j) {
        h=(a[j-1]/j+h)*t;
        cp=a[j-1]+cp*t;
      }
      cp*=model.gas_constant;
      error=(h+a[5])*model.gas_constant-target;
      if (!(cp>gas) || !std::isfinite(cp) || !std::isfinite(error)) return false;
      const double scale=std::max(std::abs(target),cp*t);
      if (std::abs(error)<=32.*std::numeric_limits<double>::epsilon()*scale)
        return true;
      if (error>0.) hi=t;
      else lo=t;
      const double trial=t-error/cp;
      const double next=trial>=lo && trial<=hi ? trial : .5*(lo+hi);
      if (next==t) return false;
      t=next;
    }
    return false;
  }
};
// Temporary mixtures borrow the field arrays in one cell. Their piecewise
// coefficients remain valid only as long as these compositions do not change.
template<class Model,class Ensemble,std::size_t... I>
auto mixtures(const Model& model,const Ensemble& y,std::index_sequence<I...>) {
  return std::array{Mixture(model,y[I])...};
}
} // namespace acoustic

// Each y[i] holds specific moles [kmol/kg] followed by h [J/kg] after
// transport and chemistry but BEFORE pressure work. Every trial reuses
// this same input. p0 is absolute, p_old and p_now are gauge pressures,
// and adv_pa is pressure advection or the conservative mechanical
// contribution expressed at the old specific volume. All are in Pa.
// response is d(pressure impulse)/d(p_now) at fixed transport.
// The caller owns the temporal mass history separately from old_density,
// which refers to this unworked mixture at the old absolute pressure.
template<std::size_t Species, std::size_t Fields, class Ensemble, class Project=std::nullptr_t>
bool acoustic_state(const PdfRecovery<Species,Fields>& model,const Ensemble& y,
                    double p0,double p_old,double p_now,double adv_pa,
                    AcousticState<Fields>& out,double response=1.,Project project=nullptr,
                    typename PdfEnthalpy<Species,Fields>::Transfer* transfer=nullptr) noexcept {
  if(transfer)*transfer={};
  const double initial=p0+p_old, pressure=p0+p_now;
  double impulse=(p_now-p_old)+adv_pa;
  if (!(p0>0. && initial>0. && pressure>0. && model.gas_constant>0. &&
        model.minimum_temperature>0. && model.minimum_temperature<model.maximum_temperature) ||
      !std::isfinite(initial) || !std::isfinite(pressure) ||
      !std::isfinite(impulse)) return false;
  AcousticState<Fields> state{};
  double old_volume=0., volume=0., weighted=0., slope=0.;
  struct Initial { double t,cp,error,old_v; };
  auto prepare=[&](std::size_t i,auto& mix,Initial& x) {
    x.t=std::max(300.,model.minimum_temperature);
    if (!mix.prepare() || !mix.invert(y[i][Species],x.t,x.cp,x.error)) return false;
    x.old_v=mix.gas*x.t/initial;
    old_volume+=x.old_v;
    return true;
  };
  bool cold=false;
  auto apply=[&](std::size_t i,auto& mix,Initial x,double move=0.,double tangent=0.) {
    const auto& field=y[i];
    auto [t,cp,error,old_v]=x;
    const double dh=impulse*old_v;
    state.rho_old[i]=1./old_v;
    state.h[i]=double(field[Species])+dh+move;
    if ((dh!=0. || move!=0.) && !mix.invert(state.h[i],t,cp,error)) {
      cold=transfer && dh<0. && cp>mix.gas && std::isfinite(error) &&
           t==model.minimum_temperature && error>0.;
      return false;
    }
    const double v=mix.gas*t/pressure;
    state.t[i]=t;
    state.cp[i]=cp;
    state.rho[i]=1./v;
    if (!(state.rho[i]>0. && state.rho_old[i]>0.) ||
        !std::isfinite(state.rho[i]) || !std::isfinite(state.rho_old[i])) return false;
    volume+=v;
    weighted+=v*t;
    slope+=mix.gas*(old_v+tangent)/cp;
    state.energy_error+=((state.h[i]-field[Species])-dh)+error;
    return true;
  };
  if constexpr(std::is_same_v<Project,std::nullptr_t>) {
    for (std::size_t i=0;i<Fields;++i) {
      acoustic::Mixture mix(model,y[i]);
      Initial x{};
      if(!prepare(i,mix,x))return false;
      if(!apply(i,mix,x)){
        if(cold)break;
        return false;
      }
    }
  } else {
    // Gas total energy needs the unworked harmonic density of this
    // particular trial composition. Prepare all realizations here, then
    // reuse their temperatures and NASA branches for the worked state.
    auto mix=acoustic::mixtures(model,y,std::make_index_sequence<Fields>{});
    std::array<Initial,Fields> saved{};
    for(std::size_t i=0;i<Fields;++i)
      if(!prepare(i,mix[i],saved[i]))return false;
    if(!(old_volume>0.) || !std::isfinite(old_volume))return false;
    response=project(double(Fields)/old_volume,adv_pa);
    impulse=(p_now-p_old)+adv_pa;
    if(!(response>0.) || !std::isfinite(impulse))return false;
    for(std::size_t i=0;i<Fields;++i){
      if(!apply(i,mix[i],saved[i])){
        if(cold)break;
        return false;
      }
    }
  }
  if(cold){
    // A feasible cell can have an individually infeasible work increment.
    // Minimize the change to the realization enthalpies at fixed sum. The
    // composition is fixed, so the active bounds have zero pressure slope.
    const PdfEnthalpy<Species,Fields> bound(model);
    std::array<Initial,Fields> saved{};
    std::array<double,Fields> slack{};
    auto mix=acoustic::mixtures(model,y,std::make_index_sequence<Fields>{});
    old_volume=volume=weighted=slope=0.;
    state={};
    double mean=0.,available=0.;
    for(std::size_t i=0;i<Fields;++i){
      if(!prepare(i,mix[i],saved[i]))return false;
      const double h=double(y[i][Species])+impulse*saved[i].old_v;
      // Represent the active bound in both the float archive and the
      // high + low parts used by the EOS. Do not change the gas table.
      const double low=std::nextafter(float(bound.minimum(y[i])),
                                      std::numeric_limits<float>::infinity());
      slack[i]=h-low;
      mean+=h/Fields;
      available+=slack[i];
    }
    if(!(available>0.) || !std::isfinite(available))return false;
    const double share=bound.donor_share(slack);
    double held=0.;
    unsigned free=0;
    for(std::size_t i=0;i<Fields;++i){
      if(slack[i]<=share)held+=saved[i].old_v;
      else ++free;
    }
    if(!free || !(share>0.))return false;
    for(std::size_t i=0;i<Fields;++i){
      const double move=-std::min(share,slack[i]);
      const double tangent=slack[i]<=share ? -saved[i].old_v : held/free;
      if(!apply(i,mix[i],saved[i],move,tangent))return false;
      const double h=double(y[i][Species])+impulse*saved[i].old_v;
      const double delta=state.h[i]-h;
      transfer->receivers+=delta>0.;
      transfer->gained+=std::max(delta,0.)/Fields;
      transfer->defect+=delta/Fields;
      transfer->variance+=(h-mean)*(h-mean)/Fields;
      transfer->change+=delta*(2.*(h-mean)+delta)/Fields;
    }
  }
  state.old_density=double(Fields)/old_volume;
  state.density=double(Fields)/volume;
  state.temperature=weighted/volume;
  state.work=impulse*old_volume/double(Fields);
  state.energy_error/=double(Fields);
  state.mass_error=state.density*volume/double(Fields)-1.;
  // d(1/H)/dp = (response * <R_i v_old,i / cp_i> - <v_i>)/p_abs.
  state.drhodp=(state.density/pressure)*(1.-response*slope/volume);
  if (!(state.drhodp>0.) || !std::isfinite(state.drhodp)) return false;
  state.sound=1./std::sqrt(state.drhodp);
  if (!std::isfinite(state.temperature) || !std::isfinite(state.old_density) ||
      !std::isfinite(state.work) || !std::isfinite(state.energy_error)) return false;
  out=state;
  return true;
}
} // namespace hundun::detail
